#ifndef FLOW_H
#define FLOW_H

#include <functional>
#include <glm/glm.hpp>
#include <string>
#include <vector>

// Air that moves, and the heat that it takes from solid bodies. Finite volumes on bricks: the pressure and the temperature are at the center of
// each brick, and each part of the velocity is at the faces that it crosses (Harlow and Welch, 1965). The pressure is the one that makes the air
// that enters in each brick equal to the one that leaves it (SIMPLEC, Van Doormaal and Raithby, 1984). The air has always the same density,
// except for its weight, so it goes up when it is warm (Boussinesq). See docs/FLOW.md
struct FlowProblem {
    std::vector<double> lines[3];                // faces of the bricks, in metres. One brick along z is a flow in the plane
    std::vector<short> body;                     // of each brick, x first: -1 for the air, or its position in "bodies"
    struct Body { double conduction = 1, capacity = 2e6, watts = 0; bool fixed = false; double temperature = 0, emits = 0, takes = 0.7, clear = 0; };        // watts: of all of it. emits: part of the heat of a black body that its surface radiates. takes, clear: part of the light of the sun that stays in its surface, and that goes through it
    std::vector<Body> bodies;
    std::vector<float> heat;                     // W/m3 of each brick, also of the air, more than the ones of the bodies. Or empty
    std::vector<float> begins;                   // temperature of each brick at the beginning, or NAN for the usual one. Or empty
    // The velocity through some faces is known. The face is the lower one of the brick
    // With a pressure it is a real fan: "speed" is the one when nothing stops the air, and "pressure" the one that stops all of it. Between them, a line
    struct Fan { int axis = 0, brick = 0; double speed = 0, pressure = 0; int group = 0; };     // group: all the faces of the same fan
    std::vector<Fan> fans;
    // The outside: a wall (that can slide), a mirror, the air of a wind, or air that can enter and leave
    enum Side { Wall, Mirror, Wind, Open };
    int side[3][2] = {{Open, Open}, {Open, Open}, {Open, Open}};
    glm::dvec3 slides[3][2] = {};
    double warm[3][2] = {{NAN, NAN}, {NAN, NAN}, {NAN, NAN}};     // temperature of a wall. NAN: no heat goes through it
    glm::dvec3 wind{0}, gravity{0};
    glm::dvec3 sun{0};                           // towards it, with a length of W/m2
    double air = 20;                             // temperature of what enters
    double density = 1.2, viscosity = 1.5e-5, conduction = 0.026, capacity = 1206;    // kg/m3, m2/s, W/(m K), J/(m3 K)
    double expansion = NAN;                      // 1 / K. NAN: of a gas at that temperature
    // Turbulence. Smooth: only the bricks. Rooms: Chen and Xu, 1998. Layers: LVEL, Agonafer and others, 1996
    enum Model { Smooth, Rooms, Layers };
    int model = Smooth;
};
struct FlowState {
    int c[3] = {}, stride[3] = {}, n = 0;        // bricks, and the arrays, that have one more at each side
    std::vector<double> u[3];                    // through the lower face of each brick, m/s
    std::vector<double> p, t;                    // pressure in Pa without the weight of the air, and degrees
    std::vector<float> swirl;                    // viscosity by the one of the air
    struct Body { glm::dvec3 push{0}, drag{0}, torque{0}; double gives = 0, radiates = 0, sun = 0, warm = 0, hottest = -1e300; };      // forces of the pressure and of the friction, N, around the origin. gives: watts to the air. radiates: the ones that it loses as light. sun: the ones that it takes from it
    std::vector<Body> bodies;
    struct Fan { double flow = 0, pressure = 0; };          // m3/s, and the static pressure that it makes, Pa
    std::vector<Fan> fans;                       // of each group
    std::vector<double> age;                     // seconds, see "ages"
    double fastest = 0, leak = 0, moved = 1, warmed = 1;     // leak: part of the air that is lost. moved, warmed: change in the last round
    int rounds = 0, steps = 0;                   // steps: of the pressure, all together
    double time = 0;
    std::string error;
    int at(int i, int j, int k) const { return i + 1 + stride[1] * (j + 1) + stride[2] * (k + 1); }
};
class FlowSolver {
public:
    explicit FlowSolver(const FlowProblem& problem);
    ~FlowSolver();
    FlowSolver(const FlowSolver&) = delete;
    FlowSolver& operator=(const FlowSolver&) = delete;
    void start(const FlowState& other, const FlowProblem& its);      // from the result with other bricks
    void round();                                // one correction of everything, towards the flow that does not change
    void advance(double seconds, int rounds = 3);
    bool still(double tolerance) const;
    void results();                              // forces and watts
    // How long the air has been inside: since it entered from the outside, or in the bricks that are not 0 here. For a flow that does not change
    void ages(const std::vector<char>& inside = {});
    FlowState s;
private:
    void surfaces();
    double later(const std::vector<double> (&u)[3], const std::vector<double>& x, int e, int up, int q, int at, double flow) const;
    struct Work;
    Work* w;
};

#endif // FLOW_H
