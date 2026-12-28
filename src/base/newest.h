#ifndef NEWEST_H
#define NEWEST_H

#include "base/background.h"

#include <functional>
#include <memory>
#include <mutex>
#include <string>

// Calculates the picture of the last request in another thread. A request has key(), which is equal only when the result is equal.
// A calculation can send several pictures, each one better than the last. Until there is something new, the old one stays.
template <class Request, class Picture> class Newest {
public:
    using Send = std::function<void(Picture)>;
    explicit Newest(void (*solve)(const Request&, const Send&)) : solve_(solve) {}
    ~Newest() { clear(); }
    void ask(const Request& request) {
        std::string key = request.key();
        if (key == wanted_) return;
        if (job_ && !job_->done()) {
            if (!channel_->useful && job_->seconds() < 3) return;       // so something is seen while a slider moves
            job_->cancel();
        }
        wanted_ = std::move(key);
        channel_ = std::make_shared<Channel>();
        job_ = Background::start([request, solve = solve_, channel = channel_] {
            solve(request, [&](Picture p) {
                { std::lock_guard<std::mutex> lock(channel->mutex); channel->next = std::make_shared<Picture>(std::move(p)); }
                channel->useful = true;
                Background::changed();
            });
        });
    }
    bool receive() {                             // true when now() is another one
        if (!channel_) return false;
        std::shared_ptr<Picture> next;
        { std::lock_guard<std::mutex> lock(channel_->mutex); next.swap(channel_->next); }
        if (!next) return false;
        now_ = next;
        return true;
    }
    void clear() {
        if (job_) job_->cancel();
        job_ = nullptr; channel_ = nullptr; now_ = nullptr;
        wanted_.clear();
    }
    const std::shared_ptr<const Picture>& now() const { return now_; }
    JobPtr job() const { return job_ && !job_->done() ? job_ : nullptr; }

private:
    struct Channel { std::mutex mutex; std::shared_ptr<Picture> next; std::atomic<bool> useful{false}; };
    void (*solve_)(const Request&, const Send&);
    std::string wanted_;
    JobPtr job_;
    std::shared_ptr<Channel> channel_;
    std::shared_ptr<const Picture> now_;
};

#endif // NEWEST_H
