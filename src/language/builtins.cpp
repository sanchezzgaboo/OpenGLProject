// The functions that have a name, such as sin, ellipK or besselJ: their values with real and complex numbers, and the name of
// each one in the code for the graphics card. A new function is a row of BUILTINS, a row of help.cpp, and a test
#include "language/builtins.h"
#include "algebra/sums.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>

using namespace language;

double (*builtinOfTwo(const std::string& name))(double, double);        // below

// The sum of 0 changes -0 to 0: without it, sqrt(-4) could be -2j
static Complex positiveZero(const Complex& a) { return {a.real() + 0.0, a.imag() + 0.0}; }
Complex language::logarithm(const Complex& a) { return std::log(positiveZero(a)); }

namespace {

double sign(double a) { return std::isnan(a) ? a : (a > 0) - (a < 0); }
Complex root(const Complex& a) { return std::sqrt(positiveZero(a)); }
Complex timesJ(const Complex& a) { return {-a.imag(), a.real()}; }
Complex arcsine(const Complex& a) {
    if (a.imag() > 0 || (a.imag() == 0 && a.real() < 0)) return -arcsine(-a);    // so the sum has no cancellation
    if (std::abs(a) > 1e150) { const Complex r = logarithm(timesJ(a)) + std::log(2.0); return {r.imag(), -r.real()}; }
    const Complex r = logarithm(timesJ(a) + root(1.0 - a * a));
    return {r.imag(), -r.real()};
}
Complex arctangent(const Complex& a) {
    const Complex r = logarithm(1.0 - timesJ(a)) - logarithm(1.0 + timesJ(a));
    return {-r.imag() / 2, r.real() / 2};
}
// The hyperbolic ones: asin(jz) = j asinh(z)
Complex hyperbolicArcsine(const Complex& a) { const Complex r = arcsine(timesJ(a)); return {r.imag(), -r.real()}; }
Complex hyperbolicArccosine(const Complex& a) { return logarithm(a + root(a - 1.0) * root(a + 1.0)); }
Complex hyperbolicArctangent(const Complex& a) { const Complex r = arctangent(timesJ(a)); return {r.imag(), -r.real()}; }

// Symmetric elliptic integrals, with the duplication method of B. C. Carlson, "Numerical
// computation of real or complex elliptic integrals", 1995. Each step divides by 4 the
// differences between the variables, and a short series gives the rest.
double carlsonF(double x, double y, double z) {
    if (!(x >= 0 && y >= 0 && z >= 0) || (x == 0) + (y == 0) + (z == 0) > 1) return x < 0 || y < 0 || z < 0 ? NOT_A_NUMBER : std::numeric_limits<double>::infinity();
    const double start = (x + y + z) / 3;
    double a = start, scale = 1;
    const double Q = 400 * std::max({std::fabs(a - x), std::fabs(a - y), std::fabs(a - z)}), x0 = x, y0 = y;   // (3 eps)^(-1/6)
    while (scale * Q > a) {
        const double sx = std::sqrt(x), sy = std::sqrt(y), sz = std::sqrt(z), l = sx * sy + sx * sz + sy * sz;
        x = (x + l) / 4; y = (y + l) / 4; z = (z + l) / 4; a = (a + l) / 4; scale /= 4;
    }
    const double X = (start - x0) * scale / a, Y = (start - y0) * scale / a, Z = -X - Y, e2 = X * Y - Z * Z, e3 = X * Y * Z;
    return (1 - e2 / 10 + e3 / 14 + e2 * e2 / 24 - 3 * e2 * e3 / 44) / std::sqrt(a);
}
double carlsonC(double x, double y) {                // R_F(x, y, y)
    if (!(x >= 0 && y > 0)) return NOT_A_NUMBER;
    const double d = std::sqrt(std::fabs(y - x));
    if (d < 1e-4 * std::sqrt(y)) { const double s = (y - x) / y; return (1 + s / 6 + 3 * s * s / 40) / std::sqrt(y); }
    return x < y ? std::atan2(d, std::sqrt(x)) / d : std::log((std::sqrt(x) + d) / std::sqrt(y)) / d;
}
double carlsonJ(double x, double y, double z, double p) {      // with p = z it is R_D
    if (!(x >= 0 && y >= 0 && z >= 0 && p > 0) || (x == 0) + (y == 0) + (z == 0) > 1) return NOT_A_NUMBER;
    const double start = (x + y + z + 2 * p) / 5, x0 = x, y0 = y, z0 = z;
    double a = start, scale = 1, sum = 0;
    const double Q = 400 * std::max({std::fabs(a - x), std::fabs(a - y), std::fabs(a - z), std::fabs(a - p)});
    double delta = (p - x) * (p - y) * (p - z);
    while (scale * Q > a) {
        const double sx = std::sqrt(x), sy = std::sqrt(y), sz = std::sqrt(z), sp = std::sqrt(p), l = sx * sy + sx * sz + sy * sz;
        const double d = (sp + sx) * (sp + sy) * (sp + sz);
        sum += scale / d * carlsonC(1, 1 + delta / (d * d));
        x = (x + l) / 4; y = (y + l) / 4; z = (z + l) / 4; p = (p + l) / 4; a = (a + l) / 4; scale /= 4; delta /= 64;
    }
    const double X = (start - x0) * scale / a, Y = (start - y0) * scale / a, Z = (start - z0) * scale / a, P = -(X + Y + Z) / 2;
    const double e2 = X * Y + X * Z + Y * Z - 3 * P * P, e3 = X * Y * Z + 2 * e2 * P + 4 * P * P * P;
    const double e4 = (2 * X * Y * Z + e2 * P + 3 * P * P * P) * P, e5 = X * Y * Z * P * P;
    return scale / (a * std::sqrt(a)) * (1 - 3 * e2 / 14 + e3 / 6 + 9 * e2 * e2 / 88 - 3 * e4 / 22 - 9 * e2 * e3 / 52 + 3 * e5 / 26) + 6 * sum;
}
// Complete integrals of modulus k, with the arithmetic-geometric mean: the correct digits double in each step
double completeE(double k, double* first = nullptr) {
    if (!(std::fabs(k) <= 1)) { if (first) *first = NOT_A_NUMBER; return NOT_A_NUMBER; }
    if (std::fabs(k) == 1) { if (first) *first = std::numeric_limits<double>::infinity(); return 1; }
    double a = 1, b = std::sqrt((1 - k) * (1 + k)), c = k, power = 0.5, sum = 0.5 * k * k;
    while (std::fabs(c) > 1e-9 * a) {
        c = (a - b) / 2;
        const double next = (a + b) / 2;
        b = std::sqrt(a * b); a = next; power *= 2; sum += power * c * c;
    }
    const double K = PI / (2 * a);
    if (first) *first = K;
    return K * (1 - sum);
}
double completeK(double k) { double K; completeE(k, &K); return K; }
double incomplete(double phi, double k, bool second) {
    const double turns = std::floor(phi / PI + 0.5), angle = phi - turns * PI, s = std::sin(angle), c = std::cos(angle);
    const double q = (1 - k * s) * (1 + k * s);
    double r = q < 0 ? NOT_A_NUMBER : s * carlsonF(c * c, q, 1);
    if (second) r -= k * k * s * s * s / 3 * carlsonJ(c * c, q, 1, 1);
    if (second && q == 0 && c == 0) r = s;
    return turns == 0 ? r : r + 2 * turns * (second ? completeE(k) : completeK(k));
}

// Integrals of sin(t)/t, cos(t)/t and e^t/t: a series near 0 and a continued fraction or an asymptotic series
// far from it. See W. Press et al., "Numerical Recipes", chapter 6
const double EULER = 0.57721566490153286061;
void sineCosineIntegral(double x, double& S, double& C) {
    const double t = std::fabs(x);
    if (t == 0) { S = 0; C = -std::numeric_limits<double>::infinity(); return; }
    if (std::isinf(t)) { S = PI / 2; C = 0; }
    else if (t > 2) {                                // E1(j t)
        Complex b(1, t), c = 1e300, d = 1.0 / b, h = d;
        for (int i = 1; i < 400; i++) {
            const double a = -(double)i * i;
            b += 2.0; d = 1.0 / (a * d + b); c = b + a / c;
            const Complex step = c * d;
            h *= step;
            if (std::fabs(step.real() - 1) + std::fabs(step.imag()) < 1e-16) break;
        }
        h *= Complex(std::cos(t), -std::sin(t));
        C = -h.real(); S = PI / 2 + h.imag();
    } else {
        double term = t; S = t; C = std::log(t) + EULER;
        for (int k = 2; k < 60; k++) { term *= t / k; (k % 2 ? S : C) += (k % 4 >= 2 ? -1 : 1) * term / k; if (term < 1e-18) break; }
    }
    if (x < 0) S = -S;
}
double exponentialIntegral(double x) {
    if (x == 0) return -std::numeric_limits<double>::infinity();
    if (x < -1) {
        const double t = -x;
        double b = t + 1, c = 1e300, d = 1 / b, h = d;
        for (int i = 1; i < 400; i++) { const double a = -(double)i * i; b += 2; d = 1 / (a * d + b); c = b + a / c; h *= c * d; if (std::fabs(c * d - 1) < 1e-16) break; }
        return -h * std::exp(-t);
    }
    if (x < 38) { double sum = 0, term = 1; for (int k = 1; k < 500; k++) { term *= x / k; sum += term / k; if (std::fabs(term) < 1e-17 * std::fabs(sum)) break; } return EULER + std::log(std::fabs(x)) + sum; }
    double sum = 1, term = 1;
    for (int k = 1; k < 100; k++) { const double next = term * k / x; if (next > term || next < 1e-17) break; term = next; sum += term; }
    return std::exp(x) / x * sum;
}
double scaledErf(double x) {                         // erfcx(x) = e^(x^2) (1 - erf(x)), which is not a large number by 0
    if (x < 25) return std::exp(x * x) * std::erfc(x);
    const double u = 1 / (2 * x * x);
    return (1 - u * (1 - 3 * u * (1 - 5 * u * (1 - 7 * u * (1 - 9 * u))))) / (x * std::sqrt(PI));
}
double imaginaryErf(double x) {                      // erfi(x) = erf(j x)/j
    if (std::fabs(x) > 27) return x > 0 ? std::numeric_limits<double>::infinity() : -std::numeric_limits<double>::infinity();
    double term = x, sum = x;
    for (int k = 1; k < 3000; k++) { term *= x * x / k; sum += term / (2 * k + 1); if (std::fabs(term) < 1e-17 * std::fabs(sum)) break; }
    return sum * 2 / std::sqrt(PI);
}

// Orthogonal polynomials, with n = 0, 1, 2...
bool isOrder(double n) { return n >= 0 && n < 10000 && n == std::floor(n); }
double legendre(double n, double x) {
    if (!isOrder(n)) return NOT_A_NUMBER;
    double a = 1, b = x;
    if (n == 0) return 1;
    for (double k = 1; k < n; k++) { const double c = ((2 * k + 1) * x * b - k * a) / (k + 1); a = b; b = c; }
    return b;
}
double hermite(double n, double x) {
    if (!isOrder(n)) return NOT_A_NUMBER;
    double a = 1, b = 2 * x;
    if (n == 0) return 1;
    for (double k = 1; k < n; k++) { const double c = 2 * x * b - 2 * k * a; a = b; b = c; }
    return b;
}
double laguerre(double n, double x) {
    if (!isOrder(n)) return NOT_A_NUMBER;
    double a = 1, b = 1 - x;
    if (n == 0) return 1;
    for (double k = 1; k < n; k++) { const double c = ((2 * k + 1 - x) * b - k * a) / (k + 1); a = b; b = c; }
    return b;
}
double chebyshev(double n, double x) {
    if (!isOrder(n)) return NOT_A_NUMBER;
    double a = 1, b = x;
    if (n == 0) return 1;
    for (double k = 1; k < n; k++) { const double c = 2 * x * b - a; a = b; b = c; }
    return b;
}
// kind: J, Y, I or K. The library needs n >= 0 and x >= 0
double bessel(char kind, double n, double x) {
    if (std::isnan(n) || std::isnan(x)) return NOT_A_NUMBER;
    const bool whole = n == std::floor(n), odd = std::fmod(std::fabs(n), 2) == 1;
    double sign = 1;
    if (n < 0) {
        if (kind != 'K' && !whole) {                      // from the two functions of the positive order
            if (x < 0) return NOT_A_NUMBER;
            const double v = -n, r = std::fmod(v, 2), half = r == 0.5 || r == 1.5, s = half ? (r == 0.5 ? 1 : -1) : std::sin(PI * r), c = half ? 0 : std::cos(PI * r);
            if (x == 0) return kind == 'Y' ? (half ? 0 : -c * INFINITY) : s * INFINITY;
            if (kind == 'I') return bessel('I', v, x) + 2 / PI * s * bessel('K', v, x);
            const double first = bessel('J', v, x), second = bessel('Y', v, x);
            return kind == 'J' ? c * first - (s == 0 ? 0 : s * second) : s * first + (c == 0 ? 0 : c * second);
        }
        if (odd && (kind == 'J' || kind == 'Y')) sign = -sign;
        n = -n;
    }
    if (x < 0) {
        if (!whole || kind == 'Y' || kind == 'K') return NOT_A_NUMBER;
        if (odd) sign = -sign;
        x = -x;
    }
    if (x == 0 && kind == 'Y') return -sign * INFINITY;
    if (x == 0 && kind == 'K') return INFINITY;
    if (kind == 'K' && x > 700) return 0;
    if (kind == 'I' && x > 700) return sign * INFINITY;
    // Far away the library takes too long, and this is exact
    if ((kind == 'J' || kind == 'Y') && x > 1000 && x > 10 * n * n) {
        const double m = 4 * n * n, z = 8 * x, phase = x - (n / 2 + 0.25) * PI;
        const double p = 1 - (m - 1) * (m - 9) / (2 * z * z), q = (m - 1) / z - (m - 1) * (m - 9) * (m - 25) / (6 * z * z * z);
        return sign * std::sqrt(2 / (PI * x)) * (kind == 'J' ? p * std::cos(phase) - q * std::sin(phase) : p * std::sin(phase) + q * std::cos(phase));
    }
    return sign * (kind == 'J' ? std::cyl_bessel_j(n, x) : kind == 'Y' ? std::cyl_neumann(n, x) : kind == 'I' ? std::cyl_bessel_i(n, x) : std::cyl_bessel_k(n, x));
}

double completePi(double n, double k) {
    const double q = (1 - k) * (1 + k);
    return n >= 1 || q <= 0 ? NOT_A_NUMBER : completeK(k) + n / 3 * carlsonJ(0, q, 1, 1 - n);
}

// The function of Faddeeva, e^(-z^2) erfc(-j z), above the real axis: rational series of J. A. C. Weideman, "Computation of the
// complex error function", SIAM J. Numer. Anal. 31, 1994
Complex faddeeva(const Complex& z) {
    static const int N = 40, M = 2 * N;
    static const double L = std::sqrt(N / std::sqrt(2.0));
    static const std::vector<double> c = [] {
        std::vector<double> all(N);
        for (int n = 1; n <= N; n++) for (int k = -M + 1; k < M; k++) { const double angle = k * PI / M, t = L * std::tan(angle / 2); all[n - 1] += std::exp(-t * t) * (L * L + t * t) * std::cos(n * angle) / (2 * M); }
        return all;
    }();
    const Complex below = L - timesJ(z), q = (L + timesJ(z)) / below;
    Complex sum = 0;
    for (int n = N; n-- > 0;) sum = sum * q + c[n];
    return (2.0 * sum / below + 1 / std::sqrt(PI)) / below;
}
Complex complexErf(const Complex& z) {
    if (z.real() < 0) return -complexErf(-z);
    if (std::abs(z) < 1.5) {
        Complex term = z, sum = z;
        for (int n = 1; n < 40; n++) { term *= -z * z / (double)n; sum += term / (2.0 * n + 1); }
        return sum * 2.0 / std::sqrt(PI);
    }
    return 1.0 - std::exp(-z * z) * faddeeva(timesJ(z));
}
Complex complexErfcx(const Complex& z) { return z.real() < 0 ? 2.0 * std::exp(z * z) - faddeeva(timesJ(-z)) : faddeeva(timesJ(z)); }

// n (n - 1)...(n - k + 1)/k!, also for numbers that are not whole
double binomialOf(double n, double k) {
    const bool whole = n == std::floor(n);
    if (k != std::floor(k)) return std::tgamma(n + 1) / (std::tgamma(k + 1) * std::tgamma(n - k + 1));
    if (k < 0 || (whole && n >= 0 && k > n)) return 0;
    if (whole && n >= 0) k = std::min(k, n - k);
    if (k > 3000) return whole && n >= 0 ? std::exp(std::lgamma(n + 1) - std::lgamma(k + 1) - std::lgamma(n - k + 1)) : NOT_A_NUMBER;
    double r = 1;
    for (double i = 1; i <= k; i++) { r = r * (n - k + i) / i; if (whole && std::fabs(r) < 9e15) r = std::round(r); }
    return r;
}

#define REAL [](double a) -> double
#define COMPLEX [](const Complex& a) -> Complex
const Builtin BUILTINS[] = {
    {"sin", "sin", 1, 1, REAL { return std::sin(a); }, "c_sin", COMPLEX { return std::sin(a); }},
    {"cos", "cos", 1, 1, REAL { return std::cos(a); }, "c_cos", COMPLEX { return std::cos(a); }},
    {"tan", "tan", 1, 1, REAL { return std::tan(a); }, "c_tan", COMPLEX { return std::tan(a); }},
    {"sec", "m_sec", 1, 1, REAL { return 1 / std::cos(a); }, "c_sec", COMPLEX { return 1.0 / std::cos(a); }},
    {"csc", "m_csc", 1, 1, REAL { return 1 / std::sin(a); }, "c_csc", COMPLEX { return 1.0 / std::sin(a); }},
    {"cot", "m_cot", 1, 1, REAL { return std::cos(a) / std::sin(a); }, "c_cot", COMPLEX { return std::cos(a) / std::sin(a); }},
    {"asin", "m_asin", 1, 1, REAL { return std::asin(a); }, "c_asin", COMPLEX { return arcsine(a); }},
    {"acos", "m_acos", 1, 1, REAL { return std::acos(a); }, "c_acos", COMPLEX { return PI / 2 - arcsine(a); }},
    {"atan", "m_atan", 1, 2, REAL { return std::atan(a); }, "c_atan", COMPLEX { return arctangent(a); }},
    {"arcsin", "m_asin", 1, 1, REAL { return std::asin(a); }, "c_asin", COMPLEX { return arcsine(a); }},
    {"arccos", "m_acos", 1, 1, REAL { return std::acos(a); }, "c_acos", COMPLEX { return PI / 2 - arcsine(a); }},
    {"arctan", "m_atan", 1, 2, REAL { return std::atan(a); }, "c_atan", COMPLEX { return arctangent(a); }},
    {"sinh", "sinh", 1, 1, REAL { return std::sinh(a); }, "c_sinh", COMPLEX { return std::sinh(a); }},
    {"cosh", "cosh", 1, 1, REAL { return std::cosh(a); }, "c_cosh", COMPLEX { return std::cosh(a); }},
    {"tanh", "m_tanh", 1, 1, REAL { return std::tanh(a); }, "c_tanh", COMPLEX { return std::tanh(a); }},
    {"asinh", "m_asinh", 1, 1, REAL { return std::asinh(a); }, "c_asinh", hyperbolicArcsine}, {"arcsinh", "m_asinh", 1, 1, REAL { return std::asinh(a); }, "c_asinh", hyperbolicArcsine},
    {"acosh", "m_acosh", 1, 1, REAL { return std::acosh(a); }, "c_acosh", hyperbolicArccosine}, {"arccosh", "m_acosh", 1, 1, REAL { return std::acosh(a); }, "c_acosh", hyperbolicArccosine},
    {"atanh", "m_atanh", 1, 1, REAL { return std::atanh(a); }, "c_atanh", hyperbolicArctangent}, {"arctanh", "m_atanh", 1, 1, REAL { return std::atanh(a); }, "c_atanh", hyperbolicArctangent},
    {"exp", "exp", 1, 1, REAL { return std::exp(a); }, "c_exp", COMPLEX { return std::exp(a); }},
    {"ln", "m_ln", 1, 1, REAL { return std::log(a); }, "c_ln", COMPLEX { return logarithm(a); }},
    {"log", "m_log", 1, 2, REAL { return std::log10(a); }, "c_log", COMPLEX { return logarithm(a) / std::log(10.0); }},
    {"sqrt", "m_sqrt", 1, 1, REAL { return std::sqrt(a); }, "c_sqrt", COMPLEX { return root(a); }},
    {"cbrt", "m_cbrt", 1, 1, REAL { return std::cbrt(a); }},
    {"abs", "abs", 1, 1, REAL { return std::fabs(a); }, "length", COMPLEX { return std::abs(a); }, true},
    {"floor", "floor", 1, 1, REAL { return std::floor(a); }},
    {"ceil", "ceil", 1, 1, REAL { return std::ceil(a); }},
    {"round", "m_round", 1, 1, REAL { return std::floor(a + 0.5); }},
    {"sign", "sign", 1, 1, REAL { return sign(a); }},
    {"binom", "m_binom", 2, 2, nullptr},               // of n things take k
    {"fact", "m_fact", 1, 1, REAL { return a < 0 && a == std::floor(a) ? NOT_A_NUMBER : std::tgamma(a + 1); }},   // n!
    // Elliptic integrals. k is the modulus: ellipK(k) = int_0^(pi/2) 1/sqrt(1 - k^2 sin(t)^2) dt
    {"ellipK", "m_ellipK", 1, 1, completeK}, {"ellipE", "m_ellipE", 1, 2, REAL { return completeE(a); }},
    {"ellipF", "m_ellipF", 2, 2, nullptr}, {"ellipPi", "m_ellipPi", 2, 2, nullptr},
    {"erf", "m_erf", 1, 1, REAL { return std::erf(a); }, nullptr, complexErf},
    {"erfi", "m_erfi", 1, 1, imaginaryErf, nullptr, COMPLEX { const Complex r = complexErf(timesJ(a)); return {r.imag(), -r.real()}; }},
    {"erfcx", "m_erfcx", 1, 1, scaledErf, nullptr, complexErfcx},
    {"Si", "m_Si", 1, 1, REAL { double s, c; sineCosineIntegral(a, s, c); return s; }},     // int_0^x sin(t)/t dt
    {"Ci", "m_Ci", 1, 1, REAL { if (a < 0) return NOT_A_NUMBER; double s, c; sineCosineIntegral(a, s, c); return c; }},
    {"Ei", "m_Ei", 1, 1, exponentialIntegral},
    // Orthogonal polynomials and Bessel functions: the order goes first. The ones without a GLSL name are done by the processor
    {"legendre", "m_legendre", 2, 2, nullptr}, {"hermite", "m_hermite", 2, 2, nullptr}, {"laguerre", "m_laguerre", 2, 2, nullptr}, {"chebyshev", "m_chebyshev", 2, 2, nullptr},
    {"besselJ", "", 2, 2, nullptr}, {"besselY", "", 2, 2, nullptr}, {"besselI", "", 2, 2, nullptr}, {"besselK", "", 2, 2, nullptr},
    // Of sums, see sums.h
    {"zeta", "", 1, 2, REAL { return zetaOf(a, 1); }}, {"harmonic", "", 1, 1, harmonicOf}, {"polylog", "", 2, 2, nullptr},
    // w e^w = x, from the largest answer. lambertw(-1, x) is the other one
    {"lambertw", "m_lambertw", 1, 2, REAL { return lambertOf(0, a); }},
    // Signals. sinc(x) = sin(pi x)/(pi x), as in signal processing
    {"sinc", "m_sinc", 1, 1, REAL { return a == 0 ? 1 : std::sin(PI * a) / (PI * a); }},
    {"rect", "m_rect", 1, 1, REAL { return std::fabs(a) < 0.5 ? 1 : std::fabs(a) == 0.5 ? 0.5 : a * 0; }},
    {"step", "m_step", 1, 1, REAL { return a > 0 ? 1 : a == 0 ? 0.5 : a * 0; }},
    // delta(x) and delta[n], see impulses.h. Integrals and graphs take out the first one before calculating it
    {"dirac", "m_dirac", 1, 1, REAL { return a == 0 ? INFINITY : a * 0; }},
    {"kronecker", "m_kronecker", 1, 1, REAL { return std::fabs(a) < 1e-9 ? 1 : a * 0; }},
    // Colors: they are not numbers, and Graph reads them
    {"rgb", "", 3, 3, nullptr}, {"hsv", "", 3, 3, nullptr}, {"okhsv", "", 3, 3, nullptr}, {"oklab", "", 3, 3, nullptr}, {"oklch", "", 3, 3, nullptr},
    {"min", "min", 2, 2, nullptr}, {"max", "max", 2, 2, nullptr}, {"mod", "m_mod", 2, 2, nullptr},
    // Complex numbers
    {"re", "m_re", 1, 1, REAL { return a; }, "c_re", COMPLEX { return a.real(); }, true},
    {"im", "m_im", 1, 1, REAL { return a * 0; }, "c_im", COMPLEX { return a.imag(); }, true},
    {"real", "m_re", 1, 1, REAL { return a; }, "c_re", COMPLEX { return a.real(); }, true},
    {"imag", "m_im", 1, 1, REAL { return a * 0; }, "c_im", COMPLEX { return a.imag(); }, true},
    {"arg", "m_arg", 1, 1, REAL { return a < 0 ? PI : a * 0; }, "c_arg", COMPLEX { return std::atan2(a.imag(), a.real()); }, true},
    {"conj", "m_re", 1, 1, REAL { return a; }, "c_conj", COMPLEX { return std::conj(a); }},
};
#undef REAL
#undef COMPLEX

const char* const LOOPS[] = {"sum", "prod", "int", "stem", "lim", "iint", "iiint", "oint", "oiint"};
// The ones that also work without a bracket, as in curl F
const std::set<std::string> FREE_WORDS = {"grad", "div", "curl", "det", "laplacian"};
} // namespace

namespace language {

const Builtin& builtinAt(int index) { return BUILTINS[index]; }
int indexOf(const Builtin* b) { return (int)(b - BUILTINS); }

bool isIntegral(const std::string& name) { return name.size() >= 3 && name.compare(name.size() - 3, 3, "int") == 0; }
bool isFreeWord(const std::string& name) { return FREE_WORDS.count(name) != 0; }
bool isVectorWord(const std::string& name) { return std::find(VECTOR_WORDS.begin(), VECTOR_WORDS.end(), name) != VECTOR_WORDS.end(); }
bool isLoop(const std::string& name) {
    return std::find(std::begin(LOOPS), std::end(LOOPS), name) != std::end(LOOPS);
}

const Builtin* findBuiltin(const std::string& name) {
    for (const Builtin& b : BUILTINS)
        if (name == b.name) return &b;
    return nullptr;
}

// zeta is also a letter, as the damping of an oscillator. It is a function only in zeta(2)
bool wordOfFunction(const std::string& name) { return name != "zeta" && findBuiltin(name); }

double twoValues(const char* name, double a, double b) {
    const std::string f = name;
    if ((f == "min" || f == "max") && std::isnan(b)) return b;
    if (f == "min") return std::min(a, b);
    if (f == "max") return std::max(a, b);
    if (f == "mod") return a - b * std::floor(a / b);
    if (f == "log") return std::log(a) / std::log(b);
    if (f == "ellipF") return incomplete(a, b, false);
    if (f == "ellipE") return incomplete(a, b, true);
    if (f == "ellipPi") return completePi(a, b);
    if (f == "legendre") return legendre(a, b);
    if (f == "hermite") return hermite(a, b);
    if (f == "laguerre") return laguerre(a, b);
    if (f == "chebyshev") return chebyshev(a, b);
    if (f.compare(0, 6, "bessel") == 0) return bessel(f[6], a, b);
    if (f != "atan") if (const auto two = builtinOfTwo(f)) return two(a, b);
    return std::atan2(a, b);
}

NodePtr makeCall(const Builtin* b, std::vector<NodePtr> args) {
    auto n = std::make_shared<Node>();
    n->type = Node::Type::Call; n->name = b->name; n->builtin = indexOf(b); n->args = std::move(args);
    return n;
}

} // namespace language

const std::vector<std::string> VECTOR_WORDS = {"dot", "cross", "norm", "unit", "det", "inv", "transpose", "trace", "rank", "rref", "eig", "eigenvalues", "eigenvectors",
    "singular", "pinv", "identity", "solve", "expm", "sqrtm", "logm", "grad", "div", "curl", "laplacian", "jacobian", "hessian", "vector", "lagrange", "extrema", "fit", "laplace", "invlaplace", "fourier", "invfourier", "residue", "assume", "simplify", "series", "steps", "dsolve", "digits"};

std::vector<std::string> functionNames() {
    std::vector<std::string> names(VECTOR_WORDS);
    for (const Builtin& b : BUILTINS) if (wordOfFunction(b.name)) names.push_back(b.name);
    return names;
}

std::string knownWord(const std::string& s, size_t i) {
    std::string best;
    auto test = [&](const std::string& word, const char* next) {
        if (word.size() <= best.size() || s.compare(i, word.size(), word) != 0) return;
        if (next) {   // im(x) is a function, but im x is i times m times x
            size_t after = s.find_first_not_of(' ', i + word.size());
            if (after != std::string::npos && s.compare(after, 5, "\\left") == 0) after += 5;     // not normalized yet
            if (after == std::string::npos ? !isLoop(word) : after == s.size() || !std::strchr(next, s[after])) return;
        }
        best = word;
    };
    // The short ones can also be a product of letters. Nobody multiplies the letters of "fourier"
    static const std::set<std::string> strict = {"re", "im", "arg", "fact", "Si", "Ci", "Ei", "zeta", "harmonic", "polylog", "lambertw"}, powers = {"erf", "erfi", "erfcx"},
        whole = {"grad", "div", "curl", "det", "laplacian", "transpose", "eigenvalues", "eigenvectors", "singular", "identity", "jacobian", "hessian", "vector",
                 "lagrange", "extrema", "laplace", "invlaplace", "fourier", "invfourier", "residue", "simplify", "series", "steps", "dsolve", "digits"};
    for (const Builtin& b : BUILTINS) test(b.name, strict.count(b.name) ? "({" : powers.count(b.name) ? "({^" : nullptr);
    for (const char* loop : LOOPS) test(loop, isIntegral(loop) ? nullptr : "(_");     // an integral can have no limits
    for (const std::string& word : VECTOR_WORDS) test(word, whole.count(word) ? nullptr : "({[");
    for (const char* word : {"integer", "natural", "positive", "negative", "even", "odd"}) test(word, "),");       // of assume(n, integer)
    test("nabla", nullptr);
    test("frac", "{(");
    test("infty", nullptr); test("infinity", nullptr);
    for (const std::string& letter : GREEK_LETTERS) test(letter, nullptr);
    // a sinc(x) is not asin(c x)
    if ((best == "asin" || best == "acos" || best == "atan") && knownWord(s, i + 1).size() >= best.size()) best.clear();
    if (best == "sum" && i >= 2 && s.compare(i - 2, 5, "assum") == 0) best.clear();        // assume, half written
    return best;
}

double (*builtinFunction(const std::string& name))(double) {
    const Builtin* b = findBuiltin(name);
    return b ? b->real : nullptr;
}
double (*builtinOfTwo(const std::string& f))(double, double) {
#define TWO [](double a, double b) -> double
    static const std::map<std::string, double (*)(double, double)> table = {
        {"ellipF", TWO { return incomplete(a, b, false); }}, {"ellipE", TWO { return incomplete(a, b, true); }}, {"ellipPi", completePi},
        {"legendre", legendre}, {"hermite", hermite}, {"laguerre", laguerre}, {"chebyshev", chebyshev},
        {"besselJ", TWO { return bessel('J', a, b); }}, {"besselY", TWO { return bessel('Y', a, b); }},
        {"besselI", TWO { return bessel('I', a, b); }}, {"besselK", TWO { return bessel('K', a, b); }},
        {"zeta", zetaOf}, {"polylog", polylogOf}, {"lambertw", lambertOf}, {"binom", binomialOf}};
#undef TWO
    const auto it = table.find(f);
    return it == table.end() ? nullptr : it->second;
}
