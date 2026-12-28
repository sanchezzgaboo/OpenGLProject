#ifndef GAS_H
#define GAS_H

#include <functional>
#include <glm/glm.hpp>
#include <memory>
#include <string>
#include <vector>

// A gas that can be compressed, with the complete equations of Navier and Stokes: slow smoke, hot air that goes up, sound and shock waves.
// Finite volumes in equal bricks. The values at the faces come from TENO5, what goes through them from HLLC, and each step has four parts
// (SSPRK). It uses single precision, and all the cores of the processor. See docs/GAS.md
struct GasProblem {
    int c[3] = {1, 1, 1};                        // bricks. One along z is a flow in the plane
    double step = 1;                             // side of a brick, in metres
    std::vector<short> body;                     // of each brick, x first: -1 for the air, or its position in "bodies"
    struct Body {
        double kelvin = NAN; bool slips = false;           // kelvin: something keeps it. slips: the air goes along it without friction
        // The rest is only used with "heats". W/(m K), J/(m3 K), and W of all of it, or for each metre in the plane. begins: NAN for the one of the air
        double conduction = 1, capacity = 2e6, watts = 0, begins = NAN, emits = 0, takes = 0.7, clear = 0;      // the last three as in flow.h
    };
    std::vector<Body> bodies;
    // A brick of a solid near a surface that does not follow the bricks: where it is, and its direction to the air. The others are flat
    struct Slope { int brick; glm::vec3 normal; float deep; };       // deep: bricks until the surface
    std::vector<Slope> slopes;
    // The temperature inside of the solids is also calculated, see gas_heat.h. Without it, no heat goes through the surface of a body without "kelvin"
    bool heats = false;
    // The solids need minutes or hours, and the air seconds. With 100, they become warm 100 times faster than the real ones: where they end is the same
    double faster = 1;
    glm::dvec3 sun{0};                           // towards it, with a length of W/m2
    // Air that is kept at some values, or only at the beginning. NAN: free. watts: the heat that appears in it, of all of it or for each metre. stops: it
    // is a real fan, with its speed when nothing stops the air, and this is the pressure that stops all of it. Between them, a line
    struct Source { std::vector<int> bricks; glm::dvec3 speed{NAN}; double kelvin = NAN, pressure = NAN; glm::vec3 smoke{NAN}; bool once = false; double watts = 0, stops = NAN; };
    std::vector<Source> sources;
    enum Side { Open, Wall, Slip, Loop };        // Slip: a wall without friction. Loop: what leaves enters at the other side
    Side side[3][2] = {{Open, Open}, {Open, Open}, {Open, Open}};
    glm::dvec3 wind{0}, gravity{0};              // m/s of the air outside, m/s2
    std::function<glm::vec3(glm::dvec3)> smoke;  // of the air that enters at each place, or null
    double kelvin = 293.15, pressure = 101325;   // of the air outside
    double viscosity = 1.516e-5;                 // m2/s
    // Slow air has almost no change if its sound is slower than the real one, and the steps are longer. 0: the real one
    double sound = 0;
    double noise = 0;                            // part of the wind that is random at the beginning, or the two halves of a wake are equal for a long time
    double sway = 0;                             // part of the wind that goes to one side and to the other one at the beginning, for the same reason
    bool calm = false;                           // near the side where the wind goes out its whirls fade, so they do not come back
    std::function<void(glm::dvec3 place, double& density, glm::dvec3& speed, double& pressure)> begins;      // or null. For the tests

    size_t bricks() const { return (size_t)c[0] * c[1] * c[2]; }
    double realSound() const;
    double density() const;                      // kg/m3 of the air outside
    double airConduction() const;                // W/(m K)
};

// What is kept of each moment, in m/s, K, Pa, 1/s and 1/m. Swirl: how fast the air turns. In the plane it has a sign. Edge: change of the density in each metre, by the density
enum GasChannel { Smoke1, Smoke2, Smoke3, Warm, SpeedX, SpeedY, SpeedZ, Press, Swirl, Edge, GAS_CHANNELS };

// Of a solid, with "heats". gives, radiates, sun: W, or W for each metre in the plane, to the air, to other surfaces, and from the sun
struct GasHeat { double warm = 0, hottest = 0, coldest = 0, gives = 0, radiates = 0, sun = 0; };

struct GasStatus {
    double time = 0, last = 0;                   // seconds, and the ones of the last step
    long steps = 0;
    double mach = 0;                             // the largest one, with the sound that is used
    double thinnest = 1, weakest = 1;            // least density and pressure, by the ones of the air outside
    double mass = 1;                             // of all the air, by the one at the beginning
    long repaired = 0;                           // bricks that had a density or a pressure that is not possible
    bool broken = false;                         // there are values that are not numbers
    std::vector<glm::dvec3> force;               // N on each body, or N for each metre in the plane: the mean since the last call of restart()
};

class GasSolver {
public:
    explicit GasSolver(const GasProblem& p);
    ~GasSolver();
    void step(double most = 1e300);              // seconds that it cannot go over
    std::vector<float> channel(GasChannel which) const;
    const GasStatus& status() const;
    void meanForces(std::vector<glm::dvec3>& out);           // since the last time that it was called
    void meanHeat(std::vector<GasHeat>& out);    // the same. Nothing without "heats"
    double careful = 1;                          // part of the usual length of the steps
    // All what is needed to continue later. The same numbers as if it had not stopped
    void keep(std::vector<float>& out) const;
    bool resume(const std::vector<float>& from);
    static double memory(const GasProblem& p);   // MB

private:
    struct Work;
    std::unique_ptr<Work> w;
};

// The slopes of the solids whose surface is where "distance" is 0, less than 0 inside of them. Only of the bodies with "curved". Places in metres
void findSlopes(GasProblem& p, const std::vector<char>& curved, const std::function<double(int body, glm::dvec3 place)>& distance);

#endif // GAS_H
