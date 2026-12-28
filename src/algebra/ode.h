#ifndef ODE_H
#define ODE_H

#include "algebra/algebra.h"

// Differential equations with a formula. The functions are letters: y, and its derivatives y', y''...
//
// A linear one with constant numbers uses the roots of its characteristic polynomial, and for the other side it tries a function of
// the same family (undetermined coefficients), then the variation of the constants, and with switches the transform of Laplace. An
// equation of first order can also be linear with any function of t, separable, of Bernoulli, or one of y/t. There are also the ones
// of Euler and of Bessel. Systems of linear equations use the transform of Laplace. Every answer is put back in its equation, with
// random letters, before it is given.

struct OdeProblem {
    std::string t;
    std::vector<std::string> functions;
    std::vector<Ex> zeros;                             // each one must be 0
    struct Condition { size_t function; int order; Ex at, value; };        // y'(at) = value
    std::vector<Condition> conditions;
};
struct OdeAnswer {
    std::vector<Ex> functions;                         // of t. Empty when only a relation between y and t is known
    std::vector<std::vector<Ex>> others;               // more answers of an equation that is not linear
    Ex relation = nullptr, relationValue = nullptr;    // f(y, t) = this
    std::vector<std::string> constants;                // C_1, C_2: any number
    std::string method;
    std::vector<Ex> roots;                             // of the characteristic polynomial
    Ex natural = nullptr, forced = nullptr;            // what dies away or not alone, and what the other side makes
};
OdeAnswer solveOde(const OdeProblem& problem);         // throws ExpressionError

#endif // ODE_H
