#ifndef MONITOR_H
#define MONITOR_H

#include <condition_variable>
#include <mutex>
#include <string>
#include <thread>

// What the program and the computer are using. NaN when Windows does not give the value to normal programs
struct Usage {
    double processor, processorAll;       // percentage of all the cores: the program, and everything
    double memory, memoryAll, memorySize; // MB
    double graphics, graphicsAll;         // percentage of the 3D engine
    double graphicsMemory;                // MB
    double temperature;                   // Celsius
    std::string sensor;                   // where the temperature comes from
    Usage();
};

// Reads the counters twice each second in another thread, because some of them take several milliseconds
class Monitor {
public:
    ~Monitor() { stop(); }
    void start();
    void stop();
    bool running() const { return thread_.joinable(); }
    Usage now() const;
    static double processMemory();        // MB, of this program
    static double processSeconds();       // of processor, since the program started

private:
    void run();
    std::thread thread_;
    mutable std::mutex mutex_;
    std::condition_variable wake_;
    bool stop_ = false;
    Usage usage_;
};

#endif // MONITOR_H
