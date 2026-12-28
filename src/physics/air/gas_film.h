#ifndef GAS_FILM_H
#define GAS_FILM_H

#include "base/background.h"
#include "physics/air/gas.h"

#include <atomic>
#include <cstdio>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

// What a gas did, saved in a file: a picture of each moment, that is added when it is calculated. If the program closes, what was
// already calculated is still there, and it can continue from the last state. See docs/GAS.md

struct GasFilmInfo {
    std::string key;                             // of the problem. Another problem has another one
    std::string name, graph;                     // the graph that made it, and its text
    int c[3] = {1, 1, 1};
    double step = 1;                             // metres
    glm::dvec3 low{0};                           // corner of the first brick, in metres
    double unit = 1;                             // metres of 1 in the graph
    double span = 1;                             // seconds
    int frames = 1;                              // without the one of the beginning
    double kelvin = 293.15, density = 1.2, speed = 1, sound = 343, realSound = 343, size = 1, viscosity = 1.5e-5;     // speed and size: the ones of its Reynolds number
    std::vector<int> bodies;                     // id of the line of each one
    bool heats = false;                          // it has the temperature of the solids, that become warm "faster" times faster than the real ones
    double faster = 1, depth = 0;                // depth: metres along z of what is seen in the plane, or 0 when it is not known
    bool flat() const { return c[2] == 1; }
    size_t bricks() const { return (size_t)c[0] * c[1] * c[2]; }
    std::string text() const;
    bool read(const std::string& text);
};

// The channels of GasChannel in 8 bits. In 3D SpeedX has the size of the speed, and there is no SpeedY or SpeedZ
struct GasFrame {
    double time = 0, mach = 0, mass = 1, thinnest = 1;
    float high[GAS_CHANNELS] = {};               // of the largest value
    std::vector<unsigned char> part[GAS_CHANNELS];       // empty when all is 0
    std::vector<glm::dvec3> force;
    std::vector<GasHeat> heat;                   // of each body
    std::vector<unsigned char> light;            // how much of the one of above arrives to each brick. It is not in the file

    static bool both(int channel) { return channel == Warm || channel == Press || channel == Swirl || channel == SpeedX || channel == SpeedY; }      // it can be negative. Warm: over the air outside
    double value(int channel, size_t brick) const;
    size_t bytes() const;
};
GasFrame frameOf(const GasSolver& solver, const GasProblem& p);
// Without a loss: each value is predicted from the ones around it, and only the difference is written, with few bits when it is small
std::vector<unsigned char> squeeze(const std::vector<unsigned char>& values, int width);
bool expand(const unsigned char* from, size_t size, int width, std::vector<unsigned char>& values);      // values: with its size

class GasFilm {
public:
    static std::shared_ptr<GasFilm> open(const std::string& path);             // null when it is not one
    static std::shared_ptr<GasFilm> create(const std::string& path, const GasFilmInfo& info, std::string& error);
    ~GasFilm();
    const GasFilmInfo info;
    const std::string path;
    int count() const;
    double time(int k) const;
    double bytes() const;
    struct Moment { double time = 0; std::vector<glm::dvec3> force; std::vector<GasHeat> heat; };
    std::vector<Moment> moments() const;         // what each picture says about the solids
    static double pace(const std::vector<Moment>& moments, size_t body, const glm::dvec3& way);     // how many times each second its force goes and returns, or 0 without a rhythm
    bool finished() const { return count() > info.frames; }
    std::shared_ptr<GasFrame> read(int k) const;
    bool add(const GasFrame& frame);             // false when the disk is full
    void cut(double time);                       // removes what is after it
    // The whole gas at one moment, in another file
    bool saveState(const std::vector<float>& state) const;
    bool readState(std::vector<float>& state) const;
    bool hasState() const;

private:
    GasFilm(const GasFilmInfo& i, const std::string& p, std::FILE* f) : info(i), path(p), file_(f) {}
    struct Place { long long at; unsigned size; Moment is; };
    mutable std::mutex mutex_;
    std::FILE* file_;
    std::vector<Place> places_;
    long long end_ = 0;
};

namespace films {
std::string folder();                            // "" when there is no place for them
std::string pathOf(const std::string& key, const std::string& name);
struct Saved { std::string path, name; double bytes = 0; int frames = 0, wanted = 0; long long date = 0; };
std::vector<Saved> all();                        // the newest first
std::string find(const std::string& key);        // or ""
bool remove(const std::string& path);            // and its state
double freeDisk();                               // MB
double freeMemory();                             // MB
}

// The calculation, in its own thread. It is only started by the user, and it can stop and continue at any moment
class GasRun {
public:
    enum State { Idle, Starting, Running, Paused, Saving, Finished, Stopped, Failed };
    struct Report {
        State state = Idle;
        std::string message;                     // why it stopped
        double time = 0, seconds = 0, left = NAN, rate = 0;      // of the gas, of the clock, and bricks by steps in each second
        double last = 0, mach = 0, mass = 1, careful = 1, thinnest = 1;
        long steps = 0, repaired = 0;
        int retries = 0;
    };
    ~GasRun() { stop(); }
    // It continues from the state of the film when it has one
    void start(std::shared_ptr<GasFilm> film, std::function<GasProblem()> make);
    void forget() { if (!busy()) shared_ = nullptr; }
    void pause(bool on) { if (shared_) shared_->pause = on; }
    void stop() { if (shared_) shared_->stop = true; }
    void wait();                                 // until it is over
    bool busy() const { return job_ && !job_->done(); }
    Report report() const;
    std::shared_ptr<GasFilm> film() const { return shared_ ? shared_->film : nullptr; }

private:
    struct Shared { std::atomic<bool> pause{false}, stop{false}; std::mutex mutex; Report report; std::shared_ptr<GasFilm> film; };
    static void work(Shared& s, const GasProblem& p, const JobPtr& job);
    std::shared_ptr<Shared> shared_;
    JobPtr job_;
};

#endif // GAS_FILM_H
