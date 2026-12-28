#ifndef TRANSFORMS_H
#define TRANSFORMS_H

#include "algebra/algebra.h"

// Transforms of Laplace and Fourier, residues and integrals around a circle of the complex plane.
// Each one gives a formula when it is known. If not, it gives a Loop that the processor calculates with numbers:
//   S  the integral of the definition
//   T  the inverse transform of Laplace, with a contour of Talbot. See Talbot in expression.cpp
//   R  a residue, with the trapezoidal rule around the point
//
// The rules of Laplace are the ones of a table: linear, delays, e^(at), t^n, periodic functions, convolutions... The inverse
// writes F as partial fractions, whose coefficients are the residues of F(s) e^(st) at each pole.

// which: L laplace, l its inverse, F fourier, f its inverse, R residue at first, O around the circle with center first and
// radius second. body has the variable x, and first is the place where the result is wanted
Ex transformOf(char which, Ex body, const std::string& x, Ex first, Ex second);

#endif // TRANSFORMS_H
