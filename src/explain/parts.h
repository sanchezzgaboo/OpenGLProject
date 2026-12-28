#ifndef EXPLAIN_PARTS_H
#define EXPLAIN_PARTS_H

// The explanations of each subject. Only for the files of explain/

#include "explain/tools.h"

struct SimulationRequest;

// The explanations, by subject. Each one adds its parts to "out", and it adds nothing when it cannot do it. There is an Algebra already
namespace byhand {

// equations.cpp
void solveSteps(Worked& out, const Question& q, const Context& c);
// The roots of a polynomial, with the formula or the method of its degree. c: from the constant to the highest power
std::vector<std::complex<double>> polynomialSteps(Writer& w, std::vector<Ex> c, const std::string& x, const Values& values);
void newtonSteps(Worked& out, Ex f, const std::string& x, double answer, const Values& values);
void bracketSteps(Worked& out, Ex f, const std::string& x, double answer, const Values& values);

// systems.cpp
void systemSteps(Worked& out, const std::vector<Ex>& zeros, const std::vector<std::string>& unknowns, const Values& values);

// Newton-Raphson from a rounded place that goes to that answer
void newtonSystem(Worked& out, const std::vector<Ex>& zeros, const std::vector<std::string>& unknowns, const std::vector<double>& answer, const Values& values);

// matrices.cpp
bool matrixSteps(Worked& out, const Question& q, const Context& c);

// calculus.cpp
void derivativeSteps(Worked& out, Ex f, const std::string& x, int order, const Context& c);
void integralSteps(Worked& out, const NodePtr& integral, const Context& c);
void taylorSteps(Worked& out, const Question& q, const Context& c);

// limits.cpp
void limitSteps(Worked& out, const NodePtr& limit, const Context& c);
void manyLimitSteps(Worked& out, const Question& q, const Context& c);     // of a point of the plane or of the space
void sumSteps(Worked& out, const NodePtr& sum, const Context& c);
void transformSteps(Worked& out, const NodePtr& transform, const Context& c);

// several.cpp
void fieldSteps(Worked& out, const Question& q, const Context& c);          // grad, div, curl...
void extremeSteps(Worked& out, const Question& q, const Context& c);
void pathSteps(Worked& out, const Question& q, const Context& c);           // integrals over a curve and a surface

// changes.cpp
void odeSteps(Worked& out, const Question& q, const Context& c);
void stepInTime(Worked& out, const SimulationRequest& r);
void fitSteps(Worked& out, const Question& q, const Context& c);
void digitsSteps(Worked& out, const Question& q, const Context& c);

} // namespace byhand

#endif // EXPLAIN_PARTS_H
