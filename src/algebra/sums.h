#ifndef SUMS_H
#define SUMS_H

#include "algebra/algebra.h"

// Sums and products with a formula, also without an end, and whether they converge.
//
// Finite sums use the algorithm of R. W. Gosper ("Decision procedure for indefinite hypergeometric summation", PNAS 75, 1978): it
// finds the formula of a sum of powers, fractions, factorials and exponentials when there is one, or shows that there is none. The
// fractions that have none are written with harmonic(x) and zeta(s, a).
//
// The ones without an end are first tested: the limit of their terms, the ratio of two of them, and how fast they decrease compared
// with 1/n^p. Waves use the tests of Leibniz and Dirichlet. Then their value is looked for:
//   fractions                  partial fractions, with harmonic, zeta, and pi cot(pi p) when the poles are symmetric
//   powers with factorials     they are hypergeometric series: e^x, cos, sin, ln, atan, Bessel...
//   waves over powers of n     polynomials of Bernoulli and logarithms: they are the Fourier series of books
// The program compares each formula with the sum done with numbers before using it.

struct Series {
    Ex value = nullptr;            // null when it is not known. It can be infinity() or its negative
    int converges = 0;             // 1 yes, -1 no, 0 not known
    Ex condition = nullptr;        // it only converges there, such as |x| < 1
    std::string why;               // the test, for the user
};
// One of the ends is infinite, or both. op: + or *
Series seriesOf(char op, Ex term, const std::string& n, Ex first, Ex last);
// With two ends that can be letters, or null
Ex closedSum(char op, Ex term, const std::string& n, Ex first, Ex last);

// With numbers. f receives the index. state: 1 it converges, -1 not, 0 not known
struct NumberSum { Value value = std::nan(""); double error = 1; int state = 0; };
NumberSum sumNumber(const std::function<Value(double)>& f, double first, bool product);

// zeta(s, a) = sum of 1/(n + a)^s from n = 0, harmonic(x) = 1 + 1/2 + ... + 1/x also between whole numbers, and
// polylog(s, x) = sum of x^n/n^s from n = 1
double zetaOf(double s, double a);
double harmonicOf(double x);
double polylogOf(double s, double x);
double lambertOf(double k, double x);                  // the answer w of w e^w = x. k: 0, or -1 for the one under -1
// Their exact values, or null
Ex exactZeta(Ex s, Ex a);
Ex exactHarmonic(Ex x);
Ex exactPolylog(Ex s, Ex x);
Rational bernoulli(int n);

#endif // SUMS_H
