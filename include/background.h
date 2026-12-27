#ifndef BACKGROUND_H
#define BACKGROUND_H

#include <atomic>
#include <chrono>
#include <functional>
#include <memory>

// Work in other threads. The window never waits for a long calculation: it has a budget, and when
// it is over the same calculation starts again as a Job, with less priority and without a limit.

// Calls work(i) for every i < count, with all the cores of the processor. It can be used inside a Job, and
// inside another parallelFor
void parallelFor(int count, const std::function<void(int)>& work);

struct Facts;

struct TooHeavy {};                          // the budget is over
struct Cancelled {};                         // nobody needs this Job now

class Job {
public:
    bool done() const { return done_; }
    void cancel() { cancelled_ = true; }
    bool cancelled() const { return cancelled_; }
    float progress() const { return progress_; }           // from 0 to 1, or less than 0 when it is not known
    double seconds() const { return std::chrono::duration<double>(std::chrono::steady_clock::now() - start_).count(); }

private:
    std::atomic<bool> done_{false}, cancelled_{false};
    std::atomic<float> progress_{-1};
    const std::chrono::steady_clock::time_point start_ = std::chrono::steady_clock::now();
    friend struct Background;
};
using JobPtr = std::shared_ptr<Job>;

struct Background {
    // quick: for small works, which do not wait for the long ones
    static JobPtr start(std::function<void()> work, bool quick = false);
    static JobPtr startAlone(std::function<void()> work);      // for one that can take hours, so the others do not wait for it
    static void finish();                    // cancels everything and waits. Call it before the end of the program
    static std::function<void()> wake;       // called from other threads when there is something new to draw

    // Inside a calculation, every few thousand steps. It throws TooHeavy or Cancelled
    static void spend(long steps);
    static void progress(double part);       // of the Job that is running
    static void changed();                   // a part of the result is ready
    static std::shared_ptr<const Facts>& facts();              // what is known of the letters, see facts.h
    static void end(Job& job);               // only for background.cpp
};

// The calculations of this thread have this many steps while it exists. A step takes about 10 or 20 ns
class Budget {
public:
    explicit Budget(long steps);
    ~Budget();
    Budget(const Budget&) = delete;

private:
    std::atomic<long> left_;
    std::atomic<long>* before_;
};

#endif // BACKGROUND_H
