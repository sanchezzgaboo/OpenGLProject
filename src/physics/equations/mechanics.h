#ifndef MECHANICS_H
#define MECHANICS_H

#include "language/expression.h"

#include <memory>
#include <string>
#include <vector>

// The movement of a system from only one function: its Lagrangian L(q, q', t), or its Hamiltonian H(q, p, t). The equations of Euler and
// Lagrange, or the ones of Hamilton, are found with algebra, and then they are followed in time.
//
//   d/dt (dL/dq') = dL/dq + Q - dD/dq' + G^T lambda,     g(q, t) = 0,     G = dg/dq
//
// The steps are not the ones of a general method. The action, the integral of L, is written with the places at the start and at the end
// of each step, and the movement is the one that makes that sum stationary: a variational integrator (Marsden and West, Discrete mechanics
// and variational integrators, 2001). So the momentum that a symmetry keeps is kept with all its digits, and the energy does not drift
// away. Nine of those steps together, some of them backwards, have order 6 (Kahan and Li, 1997).
struct Mechanics {
    bool hamiltonian = false;
    NodePtr energy;                              // L or H
    std::vector<std::string> q, v;               // the coordinates, such as x, and their speeds, x_t. With H their momenta
    std::vector<NodePtr> force;                  // Q of each one: what is not in the energy, such as a motor. Null: nothing
    NodePtr friction;                            // D, half of the power that is lost, such as b x'^2/2. Null: nothing
    std::vector<NodePtr> restrictions;           // g = 0
    std::vector<int> owners;                     // number of the line of each one
    std::string content(const Values& constants, const Functions& functions) const;
};

// What the user reads
struct MotionLaws {
    std::vector<std::string> equations;          // LaTeX
    std::vector<std::string> kept;               // LaTeX of what does not change with time. The energy is "E"
};
MotionLaws lawsOf(const Mechanics& m, const Functions& functions);

// The same for something with a value in each place, such as a string. The function is the Lagrangian of each metre: u_t^2/2 - u_x^2/2 gives
// u_tt = u_xx. Gives the right side of the equation of each field. orders: 1 or 2 in time. Throws ExpressionError
std::vector<NodePtr> fieldEquations(const NodePtr& density, const std::vector<std::string>& fields, const std::vector<NodePtr>& force, const NodePtr& friction,
                                    int dimensions, const Functions& functions);
std::string derivativeName(const std::string& name, const std::string& letters);     // x, tt: x_tt. x_1, t: x_1t

class Motion {
public:
    Motion(const Mechanics& m, const Values& constants, const Functions& functions);     // throws ExpressionError
    ~Motion();
    using State = std::vector<double>;
    // q and v, or q and p. The start is moved to the nearest one that respects the restrictions. True when it had to
    bool begin(double t, State& q, State& v);
    void advance(double t, double to, State& q, State& v);       // throws ExpressionError when it cannot continue
    double energy(double t, const State& q, const State& v);
    std::vector<double> multipliers(double t, const State& q, const State& v);
    long steps = 0, evaluations = 0;

private:
    struct Parts;
    std::unique_ptr<Parts> parts_;
};

#endif // MECHANICS_H
