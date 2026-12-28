#ifndef SOLVE_H
#define SOLVE_H

#include "algebra/algebra.h"

#include <complex>

// The answers of equations, of systems of them and of inequalities.
//
// An equation f = 0 goes through the methods of a book: factors, the formulas of degree 1, 2 and 3 (and 4 when its resolvent has a
// rational root), a part that repeats is called u, the function that has x is undone from the outside to the inside, waves use
// t = tan(x/2), and x with e^x together need the function of Lambert. Systems lose one unknown each time: by substitution, or with
// the resultant of two polynomials. Some of these steps can invent answers, as squaring both sides, so each one is put back in the
// equation with random letters before it is given. What has no formula is searched with numbers.

struct Solved {
    struct Answer {
        std::vector<Ex> exact;                         // one for each unknown. Empty when it was only found with numbers
        std::vector<Value> numbers;                    // then they are here
    };
    std::vector<Answer> answers;
    std::string whole;                                 // the letter that is any whole number in them, or empty
    bool always = false;                               // any value is an answer
    bool all = true;                                   // it is known that there are no others
    std::string note;
};
// Each one is an expression that must be 0
Solved solveEquations(const std::vector<Ex>& zeros, const std::vector<std::string>& unknowns);

struct Ranges {
    struct Range { Ex low = nullptr, high = nullptr; bool withLow = false, withHigh = false; };    // null: it has no end there
    std::vector<Range> ranges;
    std::string whole;                                 // the same ranges again after each period
    std::string note;
};
// Where all of the conditions are true. Its letters need a value, because the order of the ends depends on them
Ranges solveInequality(const std::vector<Ex>& conditions, const std::string& x);

std::vector<Ex> exactRoots(Ex f, const std::string& x, bool& all);     // only the ones with a formula, also complex ones
Ex squareRoot(Ex e);                                   // of a square of letters, such as a^2 - 2 a b + b^2. Null when it is not one
bool polynomialIn(Ex e, const std::string& x, std::vector<Ex>& coefficients);   // from the constant to the highest power
std::vector<std::complex<double>> polynomialRoots(std::vector<std::complex<double>> coefficients);       // with numbers
Value valueOf(Ex e, const Values& values);             // NaN when it is not possible

#endif // SOLVE_H
