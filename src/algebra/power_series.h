#ifndef POWER_SERIES_H
#define POWER_SERIES_H

#include "algebra/algebra.h"

// The series of Taylor and of Laurent of an expression around a point: c0 + c1 (x - a) + c2 (x - a)^2 + ...
//
// The coefficients are exact. The series of x is x itself, and each sum, product, power or function of the expression has a rule
// that gives its coefficients from the ones that are inside (D. Knuth, "The Art of Computer Programming", volume 2, 4.7). When some
// terms cancel, as in (1 - cos x)/x^2, it starts again with more of them.
//
// It converges until the nearest place of the complex plane where the function is not smooth. The candidates are the zeros of the
// denominators and of what is inside of roots and logarithms, and the integral of Cauchy on circles says which ones are real.

struct PowerSeries {
    struct Term { Rational power; Ex c; };             // without the ones that are 0
    std::vector<Term> terms;
    Term next{0, nullptr};                             // the first one that is left out. Null when none was found
    bool whole = false;                                // there are no more: it is a polynomial
    bool logs = false;                                 // some coefficient has ln(x - a), so it is not a series of powers alone
    bool far = false;                                  // around infinity, with powers of 1/x: the powers are the ones of x with the other sign
    Ex base = nullptr;                                 // x - a, or x around infinity
    double radius = NAN;                               // of convergence. Infinity when it always converges, and NaN when it is not known
    std::complex<double> edge = 0;                     // the place that ends it
};
// Until the power last. It throws ExpressionError when there is no series
PowerSeries powerSeries(Ex f, const std::string& x, Ex at, int last);

#endif // POWER_SERIES_H
