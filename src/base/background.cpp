// The threads that calculate, their queues, and the budget of the window. See background.h
#include "base/background.h"

#include <algorithm>
#include <condition_variable>
#include <deque>
#include <exception>
#include <list>
#include <mutex>
#include <thread>
#include <vector>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#elif defined(__linux__)
#include <sys/resource.h>
#endif

namespace {

// What the calculations of a thread belong to. The threads that help it have the same
struct Context { std::atomic<long>* budget = nullptr; Job* job = nullptr; std::shared_ptr<const Facts> facts; };
thread_local Context context;

// Only the time that nobody else needs. With a higher priority they delay the driver of the graphics card,
// and the window takes 0.1 s to draw a frame
void lowerPriority() {
#if defined(_WIN32)
    SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_IDLE);
#elif defined(__linux__)
    setpriority(PRIO_PROCESS, 0, 19);              // in Linux it is only this thread
#endif
}

// Threads that wait for work, because starting them takes longer than many of the works. When there are
// several works they take one piece of each, so a long one does not stop the others
class Pool {
public:
    explicit Pool(bool low) {
        const int count = std::max(1, (int)std::thread::hardware_concurrency()) - 1;
        for (int i = 0; i < count; i++) threads_.emplace_back([this, low] { if (low) lowerPriority(); wait(); });
    }
    ~Pool() {
        { std::lock_guard<std::mutex> lock(mutex_); stop_ = true; }
        start_.notify_all();
        for (std::thread& t : threads_) t.join();
    }
    void run(int count, const std::function<void(int)>& work) {
        if (count <= 1 || threads_.empty()) { for (int i = 0; i < count; i++) work(i); return; }
        Group group{&work, count, context};
        std::list<Group*>::iterator place;
        {
            std::lock_guard<std::mutex> lock(mutex_);
            place = groups_.insert(groups_.end(), &group);
        }
        start_.notify_all();
        while (group.next < count) group.take();
        std::unique_lock<std::mutex> lock(mutex_);
        groups_.erase(place);
        finished_.wait(lock, [&] { return group.inside == 0; });
        if (group.error) std::rethrow_exception(group.error);
    }

private:
    struct Group {
        const std::function<void(int)>* work;
        int count;
        Context owner;
        std::atomic<int> next{0};
        int inside = 0;                            // threads that are helping, with the mutex
        std::mutex errorMutex;
        std::exception_ptr error;
        Group(const std::function<void(int)>* w, int c, Context o) : work(w), count(c), owner(o) {}

        void take() {
            const int i = next++;
            if (i >= count) return;
            try { (*work)(i); }
            catch (...) {
                std::lock_guard<std::mutex> lock(errorMutex);
                if (!error) error = std::current_exception();
                next = count;                      // the other pieces are not needed
            }
        }
    };
    std::vector<std::thread> threads_;
    std::list<Group*> groups_;
    std::mutex mutex_;
    std::condition_variable start_, finished_;
    bool stop_ = false;

    Group* choose() {
        for (auto it = groups_.begin(); it != groups_.end(); ++it)
            if ((*it)->next < (*it)->count) { groups_.splice(groups_.end(), groups_, it); return groups_.back(); }
        return nullptr;
    }
    void wait() {
        std::unique_lock<std::mutex> lock(mutex_);
        while (true) {
            Group* group = nullptr;
            start_.wait(lock, [&] { return stop_ || (group = choose()); });
            if (stop_) return;
            group->inside++;
            lock.unlock();
            context = group->owner;
            const auto start = std::chrono::steady_clock::now();
            // Several small pieces, because asking for the mutex also takes time
            do group->take();
            while (group->next < group->count && std::chrono::steady_clock::now() - start < std::chrono::milliseconds(2));
            context = {};
            lock.lock();
            if (--group->inside == 0) finished_.notify_all();
        }
    }
};

// Threads that start the Jobs
class Lane {
public:
    struct Item { JobPtr job; std::function<void()> work; void (*run)(Item&); };
    explicit Lane(int count) { for (int i = 0; i < count; i++) threads_.emplace_back([this] { lowerPriority(); wait(); }); }
    ~Lane() { finish(); }
    void add(Item item) {
        { std::lock_guard<std::mutex> lock(mutex_); if (stop_) return; items_.push_back(std::move(item)); }
        start_.notify_one();
    }
    void finish() {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            stop_ = true;
            items_.clear();
            for (const JobPtr& j : running_) j->cancel();
        }
        start_.notify_all();
        for (std::thread& t : threads_) if (t.joinable()) t.join();
    }

private:
    std::vector<std::thread> threads_;
    std::deque<Item> items_;
    std::list<JobPtr> running_;
    std::mutex mutex_;
    std::condition_variable start_;
    bool stop_ = false;

    void wait() {
        std::unique_lock<std::mutex> lock(mutex_);
        while (true) {
            start_.wait(lock, [&] { return stop_ || !items_.empty(); });
            if (stop_) return;
            Item item = std::move(items_.front());
            items_.pop_front();
            const auto place = running_.insert(running_.end(), item.job);
            lock.unlock();
            context = {nullptr, item.job.get()};
            item.run(item);
            context = {};
            item.work = nullptr;
            lock.lock();
            running_.erase(place);
        }
    }
};

// The Pools must exist before the Lanes, because they are destroyed in the opposite order
Pool& pool(bool low) {
    static Pool normal(false), background(true);
    return low ? background : normal;
}
enum { Slow, Quick, Alone };
Lane& lane(int which) {
    pool(true);
    static Lane slow(3), fast(1), alone(1);
    return which == Quick ? fast : which == Alone ? alone : slow;
}
std::atomic<bool> used{false};

} // namespace

std::function<void()> Background::wake;

void parallelFor(int count, const std::function<void(int)>& work) { pool(context.job != nullptr).run(count, work); }

static JobPtr startIn(int which, std::function<void()> work) {
    auto job = std::make_shared<Job>();
    used = true;
    lane(which).add({job, std::move(work), [](Lane::Item& item) {
        try { if (!item.job->cancelled()) item.work(); }
        catch (...) {}                             // Cancelled. The work saves its own errors
        Background::end(*item.job);
    }});
    return job;
}
void Background::end(Job& job) { job.done_ = true; changed(); }
std::shared_ptr<const Facts>& Background::facts() { return context.facts; }
// The work knows the same of the letters as who starts it
static std::function<void()> withFacts(std::function<void()> work) {
    if (!context.facts) return work;
    return [facts = context.facts, work = std::move(work)] { context.facts = facts; work(); };
}
JobPtr Background::start(std::function<void()> work, bool quick) { return startIn(quick ? Quick : Slow, withFacts(std::move(work))); }
JobPtr Background::startAlone(std::function<void()> work) { return startIn(Alone, withFacts(std::move(work))); }

void Background::finish() {
    if (!used) return;
    for (const int which : {Alone, Slow, Quick}) lane(which).finish();
}

void Background::spend(long steps) {
    if (context.job && context.job->cancelled_) throw Cancelled{};
    if (context.budget && (*context.budget -= steps) < 0) throw TooHeavy{};
}

void Background::progress(double part) { if (context.job) context.job->progress_ = (float)part; }
void Background::changed() { if (wake) wake(); }

Budget::Budget(long steps) : left_(steps), before_(context.budget) { context.budget = &left_; }
Budget::~Budget() { context.budget = before_; }
