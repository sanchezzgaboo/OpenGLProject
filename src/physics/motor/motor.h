#ifndef MOTOR_H
#define MOTOR_H

#include "base/newest.h"
#include "language/tape.h"
#include "physics/motor/tooth.h"

#include <array>
#include <string>
#include <vector>

// A hybrid stepper motor, such as the NEMA 17 of a 3D printer: two coils, 8 poles with teeth, and a rotor with a magnet between two
// wheels of 50 teeth, where one is turned half a tooth from the other one. In metres, amperes, volts, newtons and kilograms.
//
// The magnetism has two parts. A tooth with its air is calculated with finite elements (tooth.h). Those teeth are the branches of a
// network with the poles, the magnet and the coils, for each angle and each current. All the results come from only one function,
// the coenergy W(angle, ia, ib): the torque is its slope with the angle, and the flux of each coil its slope with the current.

struct MotorData {                               // what a maker writes, and the sizes
    std::string id, name, source;                // source: where the numbers are from
    double amperes = 1;                          // of each coil, RMS. The largest value of a sine is 1.414 times this one
    double ohms = 5, henries = 8e-3, holding = 0.49, inertia = 68e-7, body = 0.049, grams = 350;
    // Estimated, because makers do not write them
    int teeth = 50, perPole = 6, stacks = 2;     // stacks: magnets, with two wheels each one
    double radius = 0.012, gap = 0.065e-3;       // of the rotor, and of the air
    double toothStator = 0.42, toothRotor = 0.42, depth = 0.63e-3, vernier = 1;      // vernier: distance of the teeth of a pole, divided by the one of the rotor
    double thick = 2e-3;                         // of each magnet
    double pole = 4e-3, tall = 5e-3, outer = 0.021;     // width and height of the body of a pole, and radius of the stator
    // Found so the inductance and the holding torque are the written ones. 0: not yet
    double turns = 0, remanence = 0;             // of each pole, and of the magnet

    double wheel() const;                        // length of each wheel
    double length() const { return 2 * stacks * wheel(); }      // of all the teeth
    double turn() const;                         // metres of wire in one turn
    double wire() const;                         // diameter of the wire, so the resistance is the written one
    double fill() const;                         // part of the place of the coil that is copper
    std::string key() const;
};
const std::vector<MotorData>& motorList();

// The network, for one angle and two currents
class MotorNetwork {
public:
    MotorNetwork(const MotorData& d, std::shared_ptr<const ToothTable> teeth);
    static ToothShape shape(const MotorData& d);
    struct State {
        double coenergy = 0, torque = 0;
        std::array<double, 2> flux{};            // of each coil, in Wb
        double rotor[2] = {};                    // potential of the wheels, in amperes
        std::array<double, 8> tip{};             // and of the end of each pole
        std::array<std::array<double, 2>, 8> through{};      // Wb of each pole in each wheel, towards the outside
    };
    // electric: 50 times the angle of the rotor. In 0 the teeth of the first wheel are in front of the ones of the first pole
    State solve(double electric, double ia, double ib, const State* near = nullptr) const;
    double leakage() const { return leakage_; }  // henries of the field of a coil that does not cross the rotor
    const MotorData data;
    const std::shared_ptr<const ToothTable> teeth;

private:
    double leakage_ = 0;
    std::vector<double> keeps_;
    double curveA_, curveC_;
};
// Finds the turns and the magnet
MotorData fitMotor(MotorData d, std::string* error = nullptr);

// The coenergy as a smooth function of three numbers, that can be evaluated millions of times
class MotorTable {
public:
    static std::shared_ptr<const MotorTable> make(const MotorData& d, double most);      // most: amperes
    struct Value { double coenergy, torque, fa, fb, laa, lab, lbb, ka, kb, stiff; };      // l: dflux/di. k: dflux/d angle of the rotor. stiff: dtorque/d angle
    Value at(double angle, double ia, double ib) const;      // angle of the rotor, in radians
    double torque(double angle, double ia, double ib) const { return at(angle, ia, ib).torque; }
    std::shared_ptr<const MotorNetwork> network;
    double most = 0;
    // What a maker measures
    double holding = 0, detent = 0, inductance = 0, linked = 0;       // linked: Wb of the magnet in a coil, the largest one of its first harmonic
    double hysteresis = 0, eddy = 0;             // torque of the losses in the iron: a constant part, and one for each rad/s
    double seconds = 0;

private:
    int turns_ = 0, side_ = 0;                   // points of the angle and of each current
    double cell_ = 0;
    std::vector<double> c_;
};

// ------------------------------------------------------------------ The movement and its drive

struct MotorOptions {
    enum Look { Moving, Angle, Speed, Wave };    // in time, and the torque by the angle, the one by the speed, and the shape of the currents
    enum Shape { Sine, Corrected, Own };         // Own: A(u) and B(u) of the list. u: 90 degrees for each full step
    enum Drive { Linear, Chopper, Voltage };     // Linear: the perfect one. Voltage: nothing measures the current
    int look = Moving, shape = Sine, drive = Chopper;
    int micro = 16;                              // steps of the drive in each full step. 0: the currents do not go in steps
    int decay = 1;                               // of the chopper: 0 slow, 1 mixed, 2 fast
    bool position = true, error = true, current = true, voltage = false, torque = false, speeds = false;     // graphs
    bool inside = true, back = false;            // the field between the teeth, and the other wheel of the rotor
    std::string motor = "qsh49";                 // the id of one of the list, or "own"
    std::string amperes, volts, speed, ramp, travel, span, load, extra, friction, off, last;
    std::string ohms, henries, holding, inertia, rated, radius;      // of "own"
    // Calculated from the texts
    MotorData data;
    double A = 1, V = 24, rate = 200, faster = 0, steps = 0, seconds = 0.1, M = 0, J = 0, rubs = 2e-3, pause = 20e-6, fastest = 10000;
    bool goes = false;                           // "steps" was written: it stops there
    std::string text() const;
    void set(const std::string& name, const std::string& value);
};
struct MotorRequest {
    MotorOptions options;
    std::shared_ptr<const Tape> A, B, angle, load;       // A(u) and B(u), theta(t) in degrees, and M(t) in N m. Null: not written
    std::string content;
    std::string key() const;
};
struct MotorPicture {
    MotorRequest request;
    std::string error, doing;
    std::shared_ptr<const MotorTable> table;
    MotorData data;
    // In time. Positions in full steps from the start
    struct Sample { float ia, ib, ra, rb, va, vb, position, wanted, speed, torque; };        // ra and rb: the currents that the drive wants. speed: rad/s
    std::vector<double> times;
    std::vector<Sample> samples;
    double seconds = 0;                          // of all the movement, also while it is not finished
    bool finished = false;
    double worst = 0, usual = 0, ends = 0;       // full steps: largest error, RMS one, and the one of the end
    int lost = 0;                                // full steps
    double given = 0, heat = 0, moved = 0, rubbed = 0, kinetic = 0, stored = 0, wrong = 0;       // joules, and the part that is lost by the calculation
    // Curves of the other looks
    struct Curve { std::string name; int color = 0; bool dots = false; std::vector<double> x, y; };
    std::vector<Curve> curves;
    std::vector<double> bends;                   // degrees that the corrected shape adds to the angle of the currents, by sin(4u), cos(4u), sin(8u)...
    double before = 0, after = 0;                // largest error of the static positions with a sine and with that shape, in degrees of the shaft
    double natural = 0;                          // Hz of the rotor around a step
};
// Currents that make the motor stop exactly where they say
std::vector<double> correctShape(const MotorTable& t, double peak, int count);       // radians that are added to u, for "count" values of u
// The largest torque that it can give while it turns, and the lag of the rotor. rate: full steps for each second
double pullOut(const MotorTable& t, double peak, double volts, double rate, double* lag = nullptr);
void solveMotor(const MotorRequest& request, const std::function<void(MotorPicture)>& send);
using MotorSolver = Newest<MotorRequest, MotorPicture>;

#endif // MOTOR_H
