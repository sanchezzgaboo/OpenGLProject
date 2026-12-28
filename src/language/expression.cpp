#include "language/expression.h"
#include "language/units.h"
#include "numeric/matrices.h"
#include "algebra/limit.h"
#include "algebra/sums.h"
#include "algebra/facts.h"
#include "language/tape.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <mutex>
#include <queue>
#include <sstream>

double (*builtinOfTwo(const std::string& name))(double, double);        // below

namespace {

const double PI = 3.14159265358979323846;
const double E = 2.71828182845904523536;
const double NOT_A_NUMBER = std::numeric_limits<double>::quiet_NaN();

using Complex = std::complex<double>;

struct Builtin {
    const char* name;
    const char* glsl;
    int minArgs, maxArgs;
    double (*real)(double);                    // null: see twoValues
    const char* glslComplex = nullptr;         // null: only the processor can do it with complex numbers, or nobody
    Complex (*complex)(const Complex&) = nullptr;
    bool realResult = false;                   // also with a complex value
};

double sign(double a) { return std::isnan(a) ? a : (a > 0) - (a < 0); }

// The sum of 0 changes -0 to 0: without it, sqrt(-4) could be -2j
Complex positiveZero(const Complex& a) { return {a.real() + 0.0, a.imag() + 0.0}; }
Complex root(const Complex& a) { return std::sqrt(positiveZero(a)); }
Complex logarithm(const Complex& a) { return std::log(positiveZero(a)); }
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
bool isIntegral(const std::string& name) { return name.size() >= 3 && name.compare(name.size() - 3, 3, "int") == 0; }
// The ones that also work without a bracket, as in curl F
const std::set<std::string> FREE_WORDS = {"grad", "div", "curl", "det", "laplacian"};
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

NodePtr number(double v) {
    auto n = std::make_shared<Node>();
    n->value = v;
    return n;
}
NodePtr make(Node::Type type, const std::string& name, std::vector<NodePtr> args, char op = 0) {
    auto n = std::make_shared<Node>();
    n->type = type; n->name = name; n->args = std::move(args); n->op = op;
    return n;
}
} // namespace
NodePtr makeNode(Node::Type type, const std::string& name, std::vector<NodePtr> args, char op, double value) {
    auto n = std::make_shared<Node>();
    n->type = type; n->name = name; n->args = std::move(args); n->op = op; n->value = value;
    return n;
}
const std::vector<std::string> VECTOR_WORDS = {"dot", "cross", "norm", "unit", "det", "inv", "transpose", "trace", "rank", "rref", "eig", "eigenvalues", "eigenvectors",
    "singular", "pinv", "identity", "solve", "expm", "sqrtm", "logm", "grad", "div", "curl", "laplacian", "jacobian", "hessian", "vector", "lagrange", "extrema", "fit", "laplace", "invlaplace", "fourier", "invfourier", "residue", "assume", "simplify", "series", "steps", "dsolve", "digits"};
namespace {
NodePtr makeCall(const Builtin* b, std::vector<NodePtr> args) {
    auto n = std::make_shared<Node>();
    n->type = Node::Type::Call; n->name = b->name; n->builtin = (int)(b - BUILTINS); n->args = std::move(args);
    return n;
}
NodePtr binary(char op, NodePtr a, NodePtr b) {
    return make(Node::Type::Binary, "", {std::move(a), std::move(b)}, op);
}

struct Token {
    enum class Type { Number, Name, Symbol, End };
    Type type = Type::End;
    double value = 0;
    std::string text;
};

bool isLetter(char c) { return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z'); }
bool isDigit(char c) { return c >= '0' && c <= '9'; }

void replaceAll(std::string& s, const std::string& from, const std::string& to) {
    for (size_t p = 0; (p = s.find(from, p)) != std::string::npos; p += to.size()) s.replace(p, from.size(), to);
}

// LaTeX to the names and signs that the parser reads
std::string normalize(const std::string& text) {
    static const std::pair<const char*, const char*> table[] = {
        {"\\{", "\x01"}, {"\\}", "\x02"},     // conditions, see Parser::conditions
        {"\\longrightarrow", "\x04"}, {"\\rightarrow", "\x04"}, {"\\to", "\x04"}, {"->", "\x04"},                     // of a limit
        {"\\left|", " abs("}, {"\\right|", ")"}, {"\\left", ""}, {"\\right", ""}, {"\\cdot", "*"}, {"\\times", "\x03"},
        {"\\begin{bmatrix}", "["}, {"\\end{bmatrix}", "]"}, {"\\begin{pmatrix}", "["}, {"\\end{pmatrix}", "]"}, {"\\\\", ";"}, {"&", ","}, {"\\partial", " d"},
        {"\\leq", "<="}, {"\\geq", ">="}, {"\\le", "<="}, {"\\ge", ">="}, {"\\dfrac", " frac"}, {"\\tfrac", " frac"},
        {"\\varphi", "\\phi"}, {"\\varepsilon", "\\epsilon"}, {"\\vartheta", "\\theta"}, {"\\,", " "}, {"\\;", " "}, {"\\", " "},
    };
    std::string s = symbolsToLatex(text);
    for (const std::string name : {"\\operatorname{", "\\mathrm{"})
        for (size_t p = 0; (p = s.find(name, p)) != std::string::npos;) {
            s.replace(p, name.size(), " ");
            if (const size_t end = s.find('}', p); end != std::string::npos) s.erase(end, 1);
        }
    for (const auto& [from, to] : table) replaceAll(s, from, to);
    // The other braces are groups, such as x^{2}. In plain text x^2{0<x<5}, what is inside tells the difference
    std::vector<size_t> open;
    std::vector<bool> condition;
    char before = 0;
    for (size_t i = 0; i < s.size(); i++) {
        const char c = s[i];
        if (c == '{' || c == '(' || c == '\x01') { open.push_back(i); condition.push_back(false); if (c == '{' && (before == '_' || before == '^')) open.back() = std::string::npos; }
        else if ((c == '}' || c == ')' || c == '\x02') && !open.empty()) {
            if (c == '}' && condition.back() && open.back() != std::string::npos && s[open.back()] == '{') { s[open.back()] = '\x01'; s[i] = '\x02'; }
            open.pop_back(); condition.pop_back();
        } else if ((c == '<' || c == '>' || c == ':' || c == '=') && !open.empty()) condition.back() = true;
        if (c != ' ') before = c;
    }
    return s;
}

} // namespace

const std::vector<std::string> GREEK_LETTERS = {"pi", "theta", "alpha", "beta", "gamma", "delta", "epsilon", "lambda",
                                                "mu", "rho", "sigma", "tau", "phi", "omega", "Delta", "Omega", "zeta", "psi", "kappa"};

// Characters that people paste from other programs
std::string symbolsToLatex(std::string s) {
    static const char* const letters[] = {"\xCF\x80", "\xCE\xB8", "\xCE\xB1", "\xCE\xB2", "\xCE\xB3", "\xCE\xB4", "\xCE\xB5", "\xCE\xBB",
                                          "\xCE\xBC", "\xCF\x81", "\xCF\x83", "\xCF\x84", "\xCF\x86", "\xCF\x89", "\xCE\x94", "\xCE\xA9", "\xCE\xB6", "\xCF\x88", "\xCE\xBA"};
    static const std::pair<const char*, const char*> table[] = {
        {"\xC2\xB2", "^2"}, {"\xC2\xB3", "^3"}, {"\xC2\xB7", "*"}, {"\xE2\x8B\x85", "*"}, {"\xC3\x97", "\\times "}, {"\xC3\xB7", "/"},
        {"\xE2\x88\x92", "-"}, {"\xE2\x89\xA4", "<="}, {"\xE2\x89\xA5", ">="}, {"\xE2\x88\x9A", "\\sqrt "}, {"\xE2\x88\x91", "\\sum "},
        {"\xCE\xA3", "\\sum "}, {"\xE2\x88\x8F", "\\prod "}, {"\xE2\x88\xAB", "\\int "}, {"\xE2\x88\x9E", "\\infty "}, {"\xC2\xB5", "\\mu "}, {"\xE2\x84\xA6", "\\Omega "}, {"\xC2\xB0" "C", " degC "}, {"\xC2\xB0" "F", " degF "}, {"\xC2\xB0", " deg "}, {"\xCF\x95", "\\phi "},
        {"\xE2\x88\x87", "\\nabla "}, {"\xE2\x88\x82", "\\partial "}, {"\xE2\x88\xAC", "\\iint "}, {"\xE2\x88\xAD", "\\iiint "}, {"\xE2\x88\xAE", "\\oint "}, {"\xE2\x88\xAF", "\\oiint "}, {"\xE2\x86\x92", "\\to "},
    };
    for (size_t i = 0; i < GREEK_LETTERS.size(); i++) replaceAll(s, letters[i], "\\" + GREEK_LETTERS[i] + " ");
    for (const auto& [from, to] : table) replaceAll(s, from, to);
    return s;
}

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

namespace {

bool isGreek(const std::string& name) { return std::find(GREEK_LETTERS.begin(), GREEK_LETTERS.end(), name) != GREEK_LETTERS.end(); }

std::vector<Token> tokenize(const std::string& input, const MathOptions* options = nullptr) {
    const std::string s = normalize(input);
    std::vector<Token> out;
    size_t i = 0;
    while (i < s.size()) {
        const char c = s[i];
        if (c == ' ' || c == '\t') { i++; continue; }
        Token t;
        if (isDigit(c) || (c == '.' && i + 1 < s.size() && isDigit(s[i + 1]))) {
            const size_t start = i;
            while (i < s.size() && isDigit(s[i])) i++;
            if (i < s.size() && s[i] == '.') { i++; while (i < s.size() && isDigit(s[i])) i++; }
            t.type = Token::Type::Number;
            t.text = s.substr(start, i - start);
            t.value = std::strtod(t.text.c_str(), nullptr);
        } else if (size_t next = i; options && options->units && isLetter(c) && [&] {
            const std::vector<std::string> units = unitsAt(s, i, next);
            if (const size_t after = s.find_first_not_of(' ', next); out.empty() && after != std::string::npos && s[after] == '=') return false;      // V = 12 V
            // The m of 1/2 m v^2 is the one of its line. mm is always a unit, and N m written as Nm only when they are not two letters
            if (const std::string word = knownWord(s, i); word.size() > 1 && word != "mu" && !(units.size() == 1 && units[0] == word)) return false;       // sin is not s in
            if (units.empty() || (options->units == 1 && std::all_of(units.begin(), units.end(), [&](const std::string& u) { return options->letters && options->letters->count(u) != 0; }))) return false;
            if (units.size() > 1 && options->units == 1 && std::any_of(units.begin(), units.end(), [&](const std::string& u) { return options->letters && options->letters->count(u) != 0; })) return false;
            if (options->units == 2 && !out.empty() && out.back().text == "*" && options->letters && options->letters->count(units[0])) return false;
            if (units.size() == 1 && units[0].size() > 1 && options->letters && options->letters->count(units[0])) return false;
            // kg m of m kg/(m^2): together inside of a denominator, as (N m)
            for (const std::string& u : units) { Token one; one.type = Token::Type::Name; one.text = "\"" + u; out.push_back(one); }
            return true;
        }()) {
            i = next;
            continue;
        } else if (isLetter(c)) {
            t.type = Token::Type::Name;
            t.text = knownWord(s, i);
            if (t.text.empty()) t.text = std::string(1, c);
            i += t.text.size();
            // Subscripts: a_1, v_max, x_{12}
            const bool canHave = t.text.size() == 1 || (isGreek(t.text) && t.text != "pi");
            size_t inside = i + 2;
            if (canHave && s.compare(i, 2, "_{") == 0) while (inside < s.size() && (isLetter(s[inside]) || isDigit(s[inside]))) inside++;
            if (inside > i + 2 && inside < s.size() && s[inside] == '}') {
                t.text += "_" + s.substr(i + 2, inside - i - 2);
                i = inside + 1;
            } else if (canHave && i + 1 < s.size() && s[i] == '_' && (isLetter(s[i + 1]) || isDigit(s[i + 1]))) {
                t.text += s[i++];
                const bool digits = isDigit(s[i]);  // a_1x is a_1 times x
                while (i < s.size() && (isDigit(s[i]) || (!digits && isLetter(s[i])))) t.text += s[i++];
            }
        } else if (c == '.' && i + 1 < s.size() && s[i + 1] >= 'x' && s[i + 1] <= 'z') {      // v.x
            t.type = Token::Type::Symbol;
            t.text = s[i++];
        } else if (std::string("+-*/^(),|=<>_{}[]!:;'\x01\x02\x03\x04").find(c) != std::string::npos) {
            t.type = Token::Type::Symbol;
            t.text = std::string(1, c == '{' ? '(' : c == '}' ? ')' : c == '\x01' ? '{' : c == '\x02' ? '}' : c);
            i++;
            if ((c == '<' || c == '>') && i < s.size() && s[i] == '=') { t.text += '='; i++; }
        } else {
            throw ExpressionError("This character cannot be used here");
        }
        out.push_back(t);
    }
    out.push_back({});
    return out;
}

class Parser {
public:
    Parser(std::vector<Token> tokens, const std::set<std::string>& functions, const MathOptions& options)
        : tokens_(std::move(tokens)), functions_(functions), options_(options) {}

    size_t position = 0;
    std::vector<std::string> bound;            // variables of the function and of the sums around
    std::vector<std::string> own;              // only the ones of the function

    bool is(const char* symbol) const {
        return peek().type == Token::Type::Symbol && peek().text == symbol;
    }
    bool accept(const char* symbol) {
        if (!is(symbol)) return false;
        position++;
        return true;
    }
    bool atEnd() const { return peek().type == Token::Type::End; }
    const Token& peek() const { return tokens_[position]; }
    const Token& token(size_t i) const { return tokens_[std::min(i, tokens_.size() - 1)]; }

    NodePtr sum() {
        if (++depth_ > 200) throw ExpressionError("This expression is too long");
        NodePtr left = product();
        while (is("+") || is("-")) {
            const char op = tokens_[position++].text[0];
            left = binary(op, left, product());
        }
        depth_--;
        return left;
    }

    // {0 < x < 5} is 1 where it is true and undefined in the rest, so it hides part of a graph.
    // {x < 0: -x, x < 2: 5, 3} takes the first value whose condition is true, or the last one
    NodePtr conditions() {
        struct Allow { bool& now; const bool before; ~Allow() { now = before; } } allow{infinite_, infinite_};
        infinite_ = true;                          // such as {-infty < t < infty}, all the curve
        if (accept("}")) return number(1);
        const int saved = absDepth_;
        absDepth_ = 0;
        std::vector<std::pair<NodePtr, NodePtr>> cases;
        NodePtr otherwise = number(NOT_A_NUMBER);
        for (bool more = true; more;) {
            NodePtr left = sum(), condition;
            while (const char op = comparison()) {
                const NodePtr right = sum();
                const NodePtr one = make(Node::Type::Compare, "", {left, right}, op);
                condition = condition ? make(Node::Type::Compare, "", {condition, one}, '&') : one;
                left = right;
            }
            if (!condition) {
                if (cases.empty() || is(":")) throw ExpressionError("Write a condition inside { }, such as 0 < x < 5");
                if (is(",")) throw ExpressionError("Only the last value inside { } can have no condition");
                otherwise = left;
                break;
            }
            cases.push_back({condition, accept(":") ? sum() : number(1)});
            more = accept(",");
        }
        absDepth_ = saved;
        if (!accept("}")) throw ExpressionError("A closing } is missing");
        for (size_t i = cases.size(); i-- > 0;) otherwise = make(Node::Type::Choose, "", {cases[i].first, cases[i].second, otherwise});
        return otherwise;
    }

private:
    std::vector<Token> tokens_;
    const std::set<std::string>& functions_;
    const MathOptions& options_;
    int absDepth_ = 0, depth_ = 0, transforms_ = 0;
    struct Odes { std::set<std::string> functions; std::string time; };
    Odes* odes_ = nullptr;                     // inside of dsolve( )
    bool infinite_ = false;                    // infinity can be written here

    // laplace(f(t)), laplace(f), or with the variables: laplace(f(t), t, s). The last one can be any expression.
    // residue(f(z), z, place)
    NodePtr transform(const std::string& name) {
        const std::string help = name == "residue" ? "Write residue(f(z), z = a), with the place a of the pole" : "Write " + name + "(f), or " + name + (name.compare(0, 3, "inv") == 0 ? "(F(s), s, t)" : "(f(t), t, s)") + " with your variables";
        if (!accept("(")) throw ExpressionError(help);
        const int saved = absDepth_;
        absDepth_ = 0;
        transforms_++;
        NodePtr body = sum(), target;
        transforms_--;
        std::string from;
        if (accept(",")) {
            if (peek().type != Token::Type::Name) throw ExpressionError(help);
            from = index();
            if (accept(",") || (name == "residue" && accept("="))) target = sum();
        }
        absDepth_ = saved;
        if (!accept(")")) throw ExpressionError(peek().type == Token::Type::End ? "A closing ) is missing" : help);
        const bool laplace = name.find("laplace") != std::string::npos, back = name[0] == 'i';
        if (from.empty()) {                            // the usual letters
            std::set<std::string> names;
            collectVariables(body, names);
            const std::vector<std::string> usual = name == "residue" ? std::vector<std::string>{"z", "s", "w", "x"} : !back ? std::vector<std::string>{"t", "x", "tau", "u"}
                                                 : laplace ? std::vector<std::string>{"s", "p", "z", "x"} : std::vector<std::string>{"w", "omega", "f", "k", "s", "x"};
            for (const std::string& n : usual) if (from.empty() && names.count(n)) from = n;
            if (from.empty()) from = usual[0];
        }
        if (!target) {
            if (name == "residue") throw ExpressionError(help);
            // One inside another uses the usual letter: invlaplace(laplace(f)) goes through s
            target = make(Node::Type::Variable, own.size() == 1 && !transforms_ ? own[0] : back ? "t" : laplace ? "s" : "w", {});
        }
        if (body->type == Node::Type::Reference) body = make(Node::Type::UserCall, body->name, {make(Node::Type::Variable, from, {})});
        return make(Node::Type::Transform, from, {target, number(0), body}, name == "residue" ? 'R' : laplace ? (back ? 'l' : 'L') : back ? 'f' : 'F');
    }

    // oint_(|z - a| = r) f(z) dz. Null when it is not a circle
    NodePtr aroundCircle(const NodePtr& region, const NodePtr& body, const std::string& z) {
        if (!region || region->type != Node::Type::Compare || region->op != '=') return nullptr;
        for (const int i : {0, 1}) {
            const NodePtr& u = region->args[i];
            if (u->type != Node::Type::Call || u->name != "abs") continue;
            const auto at = [&](double v) { return renamed(u->args[0], {{z, number(v)}}); };
            const NodePtr start = at(0), slope = binary('-', at(1), start);
            const NodePtr center = binary('/', make(Node::Type::Negate, "", {start}), slope), radius = binary('/', region->args[1 - i], makeCall(findBuiltin("abs"), {slope}));
            return make(Node::Type::Transform, z, {center, radius, body}, 'O');
        }
        return nullptr;
    }

    // True when the next token can start a factor, so 2x means 2*x
    bool startsFactor() const {
        const Token& t = peek();
        if (t.type == Token::Type::Number || t.type == Token::Type::Name) return true;
        return is("(") || is("{") || is("[") || (is("|") && absDepth_ == 0);
    }

    NodePtr product() {
        NodePtr left = unary();
        for (;;) {
            if (accept("*")) left = binary('*', left, unary());
            else if (accept("\x03")) left = make(Node::Type::Binary, "x", {left, unary()}, '*');     // of two vectors, see vectors.cpp
            else if (accept("/")) left = binary('/', left, unary());
            else if (startsFactor()) left = binary('*', left, power());
            else return left;
        }
    }

    NodePtr unary() {
        if (++depth_ > 200) throw ExpressionError("This expression is too long");
        NodePtr n;
        if (accept("-")) n = make(Node::Type::Negate, "", {unary()});
        else if (accept("+")) n = unary();
        else n = power();
        depth_--;
        return n;
    }

    NodePtr power() {
        NodePtr base = primary();
        for (;;) {
            if (accept("!")) base = makeCall(findBuiltin("fact"), {base});
            else if (accept("'")) base = make(Node::Type::Operation, "adjoint", {base});           // A' as in MATLAB
            else if (is("_") && tokens_[position + 1].text == "(") {                               // A_{1,2}
                position++;
                std::vector<NodePtr> args = arguments();
                args.insert(args.begin(), base);
                base = make(Node::Type::Operation, "cell", args);
            } else if (is(".") && peek().type == Token::Type::Symbol) {                            // v.x
                position++;
                base = make(Node::Type::Operation, "cell", {base, number(tokens_[position++].text[0] - 'x' + 1)});
            } else break;
        }
        if (accept("^")) return binary('^', base, unary());
        return base;
    }

    NodePtr primary() {
        const Token t = peek();
        if (t.type == Token::Type::Number) {
            position++;
            const NodePtr n = number(t.value);
            if (t.text.size() < 17) return n;
            auto all = std::make_shared<Node>(*n);     // digits(...) also uses the ones that do not fit in 16
            all->name = t.text;
            return all;
        }
        if (accept("(")) {
            const int saved = absDepth_;
            absDepth_ = 0;
            NodePtr n = sum();
            if (is(",")) {                                     // the vector (a, b)
                std::vector<NodePtr> cells{n};
                while (accept(",")) cells.push_back(sum());
                const double rows = (double)cells.size();
                n = makeNode(Node::Type::Matrix, "", cells, 'v', rows);
            }
            absDepth_ = saved;
            if (!accept(")")) throw ExpressionError("A closing ) is missing");
            return n;
        }
        if (accept("[")) {                                     // [1, 2; 3, 4]
            const int saved = absDepth_;
            absDepth_ = 0;
            std::vector<NodePtr> cells;
            size_t rows = 0, cols = 0;
            do {
                size_t count = 0;
                if (rows && is("]")) break;
                do { cells.push_back(sum()); count++; } while (accept(","));
                if (rows++ && count != cols) throw ExpressionError("All the rows of a matrix need the same number of values");
                cols = count;
            } while (accept(";"));
            absDepth_ = saved;
            if (!accept("]")) throw ExpressionError("A closing ] is missing");
            return makeNode(Node::Type::Matrix, "", cells, 0, (double)rows);
        }
        if (accept("{")) return conditions();
        if (accept("|")) {
            absDepth_++;
            NodePtr n = sum();
            if (!accept("|")) throw ExpressionError("A closing | is missing");
            absDepth_--;
            return makeCall(findBuiltin("abs"), {n});
        }
        if (t.type == Token::Type::Name) {
            position++;
            const bool isBound = std::find(bound.begin(), bound.end(), t.text) != bound.end();
            if (odes_ && !isBound) {                   // y'', y'(0), d/dt y and dy/dt
                size_t after = position - 1;
                std::string f, time;
                const int order = ratio(after, f, time);
                if (order) position = after; else if (odes_->functions.count(t.text)) f = t.text;
                if (!f.empty()) {
                    std::string name = f + std::string(order, '\'');
                    while (accept("'")) name += '\'';
                    if (is("(")) return make(Node::Type::UserCall, name, arguments());
                    return make(Node::Type::Variable, name, {});
                }
            }
            if (isLoop(t.text)) return loop(t.text);
            if (!isBound) if (const NodePtr n = derivative()) return n;
            if (t.text == "frac") {
                NodePtr top = group();
                return binary('/', top, group());
            }
            if (t.text == "sqrt" && accept("[")) {     // the root of order n
                NodePtr order = sum();
                if (!accept("]")) throw ExpressionError("A closing ] is missing");
                return nthRoot(order, group());
            }
            if (t.text == "nabla") return nabla();
            if (t.text == "binom" && is("(")) {        // binom(n, k), and \binom{n}{k} of LaTeX
                std::vector<NodePtr> args = arguments();
                if (args.size() == 1 && is("(")) args.push_back(arguments()[0]);
                if (args.size() != 2) throw ExpressionError("binom needs 2 values: binom(n, k) is how many groups of k there are in n things");
                return makeCall(findBuiltin("binom"), args);
            }
            if (t.text == "dsolve" && is("(")) return differentialEquations();
            if (t.text == "assume" && is("(")) throw ExpressionError("assume must be alone in its line, such as assume(n, integer)");
            if ((t.text == "lagrange" || t.text == "extrema" || t.text == "solve" || t.text == "series" || t.text == "steps" || t.text == "fit") && is("(")) return extremes(t.text == "extrema" ? "lagrange" : t.text.c_str());
            if (t.text == "laplace" || t.text == "invlaplace" || t.text == "fourier" || t.text == "invfourier" || t.text == "residue") return transform(t.text);
            if (isVectorWord(t.text)) {
                std::vector<NodePtr> args = is("(") ? arguments() : std::vector<NodePtr>{power()};
                return evaluated(make(Node::Type::Operation, t.text == "eig" ? "eigenvalues" : t.text, args));
            }
            if (wordOfFunction(t.text) || (t.text == "zeta" && is("(") && !isBound && !functions_.count(t.text) && !options_.zetaIsLetter)) return builtinCall(t.text);
            if (t.text == "delta" && !isBound && !functions_.count(t.text) && !options_.deltaIsLetter) {
                if (is("(")) return builtinCall("dirac");
                if (accept("[")) {
                    const NodePtr n = sum();
                    if (!accept("]")) throw ExpressionError("Write only one number in delta[ ]");
                    return makeCall(findBuiltin("kronecker"), {n});
                }
            }
            if (isBound) return make(Node::Type::Variable, t.text, {});
            if (functions_.count(t.text) && is("("))
                return make(Node::Type::UserCall, t.text, arguments());
            if (functions_.count(t.text) && is("'")) {  // f'(x)
                int order = 0;
                while (accept("'")) order++;
                if (!is("(")) throw ExpressionError("Write " + t.text + "'(x)");
                auto n = std::make_shared<Node>();
                n->type = Node::Type::Derivative; n->name = "'"; n->value = order;
                n->args = {make(Node::Type::UserCall, t.text, arguments())};
                return n;
            }
            if (functions_.count(t.text)) return make(Node::Type::Reference, t.text, {});
            if (t.text == "pi") return number(PI);
            if (t.text == "e") return number(E);
            if (t.text == "infty" || t.text == "infinity") {
                if (!infinite_) throw ExpressionError("Infinity can only be an end of an integral or of a sum, or the place of a limit");
                return number(INFINITY);
            }
            if (t.text == "j" || (options_.alsoI && t.text == "i")) return make(Node::Type::Imaginary, "", {});
            return make(Node::Type::Variable, t.text, {});
        }
        if (t.type == Token::Type::End) throw ExpressionError("The expression is not finished");
        if (t.text == ")" || t.text == "]" || t.text == "}" || t.text == ",") throw ExpressionError("Something is missing. Fill the empty space");
        throw ExpressionError("Unexpected \"" + t.text + "\"");
    }

    // dy/dt, d/dt y and their fractions, from the word at i, which goes to the end of it. The order, or 0 when it is another thing
    int ratio(size_t& i, std::string& f, std::string& time) const {
        size_t p = i;
        const auto symbol = [&](const char* s) { if (tokens_[p].type != Token::Type::Symbol || tokens_[p].text != s) return false; p++; return true; };
        const auto name = [&](std::string* to) { if (tokens_[p].type != Token::Type::Name || wordOfFunction(tokens_[p].text)) return false; if (to) *to = tokens_[p].text; p++; return true; };
        const auto d = [&] { if (tokens_[p].type != Token::Type::Name || tokens_[p].text != "d") return false; p++; return true; };
        const auto power = [&](int& n) { if (!symbol("^")) return true; const bool b = symbol("("); if (tokens_[p].type != Token::Type::Number) return false; n = (int)tokens_[p++].value; return !b || symbol(")"); };
        int above = 1, below = 1;
        f.clear();
        const bool fraction = tokens_[p].type == Token::Type::Name && tokens_[p].text == "frac";
        if (fraction) { p++; if (!symbol("(")) return 0; }
        if (!d() || !power(above)) return 0;
        name(&f);
        if (!(fraction ? symbol(")") && symbol("(") : symbol("/")) || !d() || !name(&time) || !power(below) || below != above || above < 1 || above > 8) return 0;
        if (fraction && !symbol(")")) return 0;
        if (f.empty()) { const bool b = symbol("("); if (!name(&f) || (b && !symbol(")"))) return 0; }
        i = p;
        return above;
    }

    // dsolve(y'' + y = sin(t), y(0) = 1, y'(0) = 0). The functions are the letters with a prime, or the ones of dy/dt. They become
    // letters such as y'', and their values are y''(0)
    NodePtr differentialEquations() {
        Odes odes;
        int depth = 0;
        for (size_t i = position; tokens_[i].type != Token::Type::End; i++) {
            const Token& t = tokens_[i];
            if (t.type == Token::Type::Symbol) { if (t.text == "(") depth++; else if (t.text == ")" && --depth == 0) break; continue; }
            if (t.type != Token::Type::Name) continue;
            size_t after = i;
            std::string f, time;
            if (ratio(after, f, time)) { odes.functions.insert(f); odes.time = time; } else if (tokens_[i + 1].type == Token::Type::Symbol && tokens_[i + 1].text == "'" && !wordOfFunction(t.text)) odes.functions.insert(t.text);
        }
        if (odes.functions.empty()) throw ExpressionError("dsolve needs an equation with a derivative, such as dsolve(y'' + y = 0, y(0) = 1, y'(0) = 0)");
        struct Inside { Odes*& now; Odes* before; ~Inside() { now = before; } } inside{odes_, odes_};
        odes_ = &odes;
        NodePtr all = extremes("dsolve");
        std::vector<NodePtr> args = all->args;
        if (odes.time.empty() && own.size() == 1 && !odes.functions.count(own[0])) odes.time = own[0];       // f(x) = dsolve(...)
        std::string names;
        for (const std::string& f : odes.functions) names += (names.empty() ? "" : ",") + f;
        auto n = std::make_shared<Node>();
        n->type = Node::Type::Operation; n->name = "dsolve"; n->args = args;
        // At the end, the names of the functions and of the time
        n->args.push_back(make(Node::Type::Variable, names, {}));
        n->args.push_back(make(Node::Type::Variable, odes.time.empty() ? "?" : odes.time, {}));
        return n;
    }

    // lagrange(f, g = c, h < d)
    // lagrange(f, g = c) and solve(f = g, x)
    NodePtr extremes(const char* name) {
        accept("(");
        const int saved = absDepth_;
        absDepth_ = 0;
        std::vector<NodePtr> args;
        do {
            struct Allow { bool& now; const bool before; ~Allow() { now = before; } } allow{infinite_, infinite_};
            infinite_ = infinite_ || !std::strcmp(name, "series");         // series(f, x = infinity)
            NodePtr left = sum(), all;
            while (const char op = comparison()) {
                const NodePtr right = sum(), one = make(Node::Type::Compare, "", {left, right}, op);
                all = all ? make(Node::Type::Compare, "", {all, one}, '&') : one;
                left = right;
            }
            args.push_back(all ? all : left);
        } while (accept(","));
        absDepth_ = saved;
        if (!accept(")")) throw ExpressionError("A closing ) is missing");
        return make(Node::Type::Operation, name, args);
    }

    // grad(f)(1, 2)
    NodePtr evaluated(const NodePtr& operation) {
        static const std::set<std::string> fields = {"grad", "div", "curl", "laplacian", "jacobian", "hessian"};
        if (!fields.count(operation->name) || !is("(")) return operation;
        std::vector<NodePtr> args = arguments();
        args.insert(args.begin(), operation);
        return make(Node::Type::Operation, "at", args);
    }
    // After the symbol: grad f, div F with a dot, curl F with a cross, and laplacian f with a 2
    NodePtr nabla() {
        std::string name = "grad";
        if (accept("*")) name = "div";
        else if (accept("\x03")) name = "curl";
        else if (accept("^")) {
            const bool braces = accept("(");
            if (peek().type != Token::Type::Number || tokens_[position++].value != 2 || (braces && !accept(")"))) throw ExpressionError("After this symbol only the exponent 2 can be used");
            name = "laplacian";
        }
        const NodePtr f = power();
        // The operation goes first: in \nabla f(1, 2) those are the values of the gradient
        if (f->type == Node::Type::UserCall) {
            std::vector<NodePtr> args = f->args;
            args.insert(args.begin(), make(Node::Type::Operation, name, {make(Node::Type::Reference, f->name, {})}));
            return make(Node::Type::Operation, "at", args);
        }
        return evaluated(make(Node::Type::Operation, name, {f}));
    }

    // An integral over a curve, a surface or a region: int_C F * dr, iint_(x^2 + y^2 < 4) f dA. False when it has limits
    bool overRegion(const std::string& name) const {
        if (!isIntegral(name)) return false;
        if (name != "int") return true;
        if (!is("_")) return false;
        size_t i = position + 1;
        if (tokens_[i].text == "(") {
            bool condition = false;
            int depth = 0;
            for (;; i++) {
                const Token& t = tokens_[i];
                if (t.type == Token::Type::End) return false;
                if (t.type != Token::Type::Symbol) continue;
                if (t.text == "(" || t.text == "{") depth++;
                if (t.text == "<" || t.text == ">" || t.text == "<=" || t.text == ">=") condition = true;
                if ((t.text == ")" || t.text == "}") && --depth == 0) break;
            }
            if (!condition && !(i == position + 3 && tokens_[position + 2].type == Token::Type::Name)) return false;
        } else if (tokens_[i].type != Token::Type::Name) return false;
        // With nothing above. The editor always writes that place
        const auto& next = tokens_[i + 1];
        return next.text != "^" || (tokens_[i + 2].text == "(" && tokens_[i + 3].text == ")");
    }
    NodePtr regionIntegral(const std::string& name) {
        const int saved = absDepth_;
        absDepth_ = 0;
        const std::string help = name == "int" || name == "oint" ? "Write the curve below, and dr, ds or dn at the end" : name == "iiint" ? "Write the region below, and dV at the end" : "Write the surface or the region below, and dS or dA at the end";
        if (!accept("_")) throw ExpressionError(help);
        NodePtr region;
        const bool group = accept("("), set = accept("{");
        if (!group && !set) {
            if (peek().type != Token::Type::Name) throw ExpressionError(help);
            region = make(Node::Type::Variable, tokens_[position++].text, {});       // S (x, y, z) is not a function here
        } else if (group && !set && peek().type == Token::Type::Name && tokens_[position + 1].text == ")") region = make(Node::Type::Variable, tokens_[position++].text, {});
        else {                                         // x^2 + y^2 < 4, z > 0
            for (bool more = true; more;) {
                NodePtr left = sum();
                bool some = false;
                while (const char op = comparison()) {
                    const NodePtr right = sum(), one = make(Node::Type::Compare, "", {left, right}, op);
                    region = region ? make(Node::Type::Compare, "", {region, one}, '&') : one;
                    left = right;
                    some = true;
                }
                if (!some) throw ExpressionError(help);
                more = accept(",");
            }
            if (set && !accept("}")) throw ExpressionError("A closing } is missing");
        }
        if (group && !accept(")")) throw ExpressionError("A closing ) is missing");
        if (accept("^")) { accept("("); if (!accept(")")) throw ExpressionError(help); }
        const size_t start = position, end = differential();
        if (!end) throw ExpressionError(help);
        std::string letter = tokens_[end + 1].text;
        size_t after = end + 2;
        std::string all = letter;
        while (tokens_[after].text == "d" && tokens_[after + 1].type == Token::Type::Name && letter.size() == 1 && letter[0] >= 'x') { all += tokens_[after + 1].text; after += 2; }    // dx dy
        if (all.size() > 1) letter = all.size() == 2 ? "A" : "V";
        const bool complex = (name == "int" || name == "oint") && letter.size() == 1 && !std::strchr("rsnSAV", letter[0]);
        if (letter.size() != 1 || (!complex && !std::strchr("rsnSAV", letter[0]))) throw ExpressionError(help);
        tokens_[end].type = Token::Type::Symbol;       // so the body ends here
        if (end > start && (tokens_[end - 1].text == "*")) { tokens_[end - 1].type = Token::Type::Symbol; tokens_[end - 1].text = ";"; }
        const NodePtr body = position == end ? number(1) : sum();
        if (position != end && !(position == end - 1 && is(";"))) throw ExpressionError("Unexpected \"" + peek().text + "\"");
        position = after;
        absDepth_ = saved;
        if (complex) {
            if (const NodePtr circle = name == "oint" ? aroundCircle(region, body, letter) : nullptr) return circle;
            if (region->type == Node::Type::Compare) throw ExpressionError("Write a circle, such as oint_(|z| = 2) f(z) dz, or the name of a curve C = (x(t), y(t))");
        }
        return make(Node::Type::Operation, name, {region, body}, letter[0]);
    }

    // d/dx of what follows, also d^2/dx^2. It is written as \frac{d}{dx} or as d/dx, and the first word was read.
    // Null when it is another thing
    NodePtr derivative() {
        const size_t start = position;
        const auto giveUp = [&]() -> NodePtr { position = start; return nullptr; };
        const auto name = [&](const char* text) { if (peek().type != Token::Type::Name || (text && peek().text != text)) return false; position++; return true; };
        const auto order = [&](double& n) {
            if (!accept("^")) return true;
            const bool braces = accept("(");
            if (peek().type != Token::Type::Number) return false;
            n = tokens_[position++].value;
            return !braces || accept(")");
        };
        const bool fraction = tokens_[position - 1].text == "frac";
        double n = 1, again = 1;
        if (fraction) { if (!accept("(") || !name("d")) return giveUp(); }
        else if (tokens_[position - 1].text != "d") return nullptr;
        if (!order(n) || (fraction && !accept(")")) || !(fraction ? accept("(") : accept("/")) || !name("d")) return giveUp();
        const std::string variable = peek().text;
        if (!name(nullptr) || wordOfFunction(variable) || isLoop(variable) || variable == "e" || variable == "pi") return giveUp();
        if (!order(again) || again != n || (fraction && !accept(")"))) return giveUp();
        if (n < 1 || n > 10 || n != std::floor(n)) throw ExpressionError("The order of a derivative is a number from 1 to 10");
        if (atEnd()) throw ExpressionError("Write a function after the derivative");
        auto r = std::make_shared<Node>();
        r->type = Node::Type::Derivative; r->name = variable; r->value = n; r->args = {product()};
        return r;
    }

    // The comparison at this position, or 0
    char comparison() {
        for (const auto& [text, op] : {std::pair{"<", '<'}, {">", '>'}, {"<=", 'L'}, {">=", 'G'}, {"=", '='}}) if (accept(text)) return op;
        return 0;
    }

    // { a }
    NodePtr group() {
        if (!accept("(")) throw ExpressionError("The expression is not finished");
        const int saved = absDepth_;
        absDepth_ = 0;
        NodePtr n = sum();
        absDepth_ = saved;
        if (!accept(")")) throw ExpressionError("A closing } is missing");
        return n;
    }

    // An odd root of a real number is real, such as the cube root of -8. Its power of 1/3 is complex.
    static NodePtr nthRoot(const NodePtr& order, const NodePtr& n) {
        const double k = order->type == Node::Type::Number ? order->value : 0;
        if (k == 2) return makeCall(findBuiltin("sqrt"), {n});
        if (k == 3) return makeCall(findBuiltin("cbrt"), {n});
        if (k > 3 && k < 1000 && std::fmod(k, 2) == 1)
            return binary('*', makeCall(findBuiltin("sign"), {n}), binary('^', makeCall(findBuiltin("abs"), {n}), number(1 / k)));
        return binary('^', n, binary('/', number(1), order));
    }

    std::vector<NodePtr> arguments() {
        accept("(");
        const int saved = absDepth_;
        absDepth_ = 0;
        std::vector<NodePtr> args{sum()};
        while (accept(",")) args.push_back(sum());
        absDepth_ = saved;
        if (!accept(")")) throw ExpressionError("A closing ) is missing");
        return args;
    }

    // Name of the index at this position, which can be any letter except the constants
    std::string index() {
        const Token t = peek();
        if (t.type != Token::Type::Name || wordOfFunction(t.text) || isLoop(t.text) || t.text == "e" || t.text == "pi")
            throw ExpressionError("Write a letter for the index, such as n");
        position++;
        return t.text;
    }

    // -N, 10 or (2N + 1)
    NodePtr limit() {
        if (accept("-")) return make(Node::Type::Negate, "", {primary()});
        return primary();
    }

    // int(t=0, 1, body)
    bool listed(size_t i) const {
        return tokens_[i].text == "(" && tokens_[i + 1].type == Token::Type::Name && tokens_[i + 2].type == Token::Type::Symbol && (tokens_[i + 2].text == "=" || tokens_[i + 2].text == ",");
    }

    // Position of the d of "dt" that closes this integral, or 0
    size_t differential() const {
        int depth = 0, integrals = 0;
        for (size_t i = position; tokens_[i].type != Token::Type::End; i++) {
            const Token& t = tokens_[i];
            if (t.type == Token::Type::Symbol && (t.text == "(" || t.text == "{" || t.text == "[")) depth++;
            if (t.type == Token::Type::Symbol && (t.text == ")" || t.text == "}" || t.text == "]") && --depth < 0) return 0;
            if (depth || t.type != Token::Type::Name) continue;
            const bool open = isIntegral(t.text) && !listed(i + 1);
            const bool named = open && tokens_[i + 2].text == "(" && tokens_[i + 3].type == Token::Type::Name && tokens_[i + 4].text == "=";
            if (open && !named) integrals++;
            if (t.text == "d" && tokens_[i + 1].type == Token::Type::Name && integrals-- == 0) return i;
        }
        return 0;
    }

    // lim_(x->0) f    lim_(x->0^+) f    lim_(x->0-) f    lim(x->0, f)
    NodePtr approach() {
        const std::string help = "Write below where the letter goes, such as x -> 0, x -> 0^+ or x -> infty, and then the function";
        const bool below = accept("_");
        if (!accept("(")) throw ExpressionError(help);
        if (is("(") && tokens_[position + 1].type == Token::Type::Name && tokens_[position + 2].text == ",") {       // lim_((x,y)->(0,0)) f
            const std::string together = "Write several letters as lim_((x, y) -> (0, 0)) and then the function";
            std::vector<NodePtr> parts, places;
            position++;
            do parts.push_back(make(Node::Type::Variable, index(), {})); while (accept(","));
            if (!accept(")") || (!accept("\x04") && !accept("=")) || !is("(")) throw ExpressionError(together);
            places = arguments();
            if (places.size() != parts.size() || parts.size() > 3) throw ExpressionError(together);
            if (!accept(below ? ")" : ",")) throw ExpressionError(together);
            const size_t before = bound.size();
            for (const NodePtr& p : parts) bound.push_back(p->name);
            const NodePtr body = below ? product() : sum();
            bound.resize(before);
            if (!below && !accept(")")) throw ExpressionError("A closing ) is missing");
            const double count = (double)parts.size();
            parts.insert(parts.end(), places.begin(), places.end());
            parts.push_back(body);
            return makeNode(Node::Type::Operation, "limit", parts, 0, count);
        }
        const std::string variable = index();
        if (!accept("\x04") && !accept("=")) throw ExpressionError(help);
        // The side is a sign at the end: 0^+, 0^{+} or 0+
        size_t end = position;
        for (int depth = 0; tokens_[end].type != Token::Type::End; end++) {
            if (tokens_[end].type != Token::Type::Symbol) continue;
            if (tokens_[end].text == "(" || tokens_[end].text == "{") depth++;
            else if ((tokens_[end].text == ")" || tokens_[end].text == "}") && depth-- == 0) break;
            else if (tokens_[end].text == "," && !depth) break;
        }
        const auto symbol = [&](size_t i, const char* s) { return i > position && i < end && tokens_[i].type == Token::Type::Symbol && tokens_[i].text == s; };
        size_t last = end;
        if (symbol(end - 1, ")") && symbol(end - 3, "(") && symbol(end - 4, "^") && (symbol(end - 2, "+") || symbol(end - 2, "-"))) last = end - 4;
        else if (symbol(end - 1, "+") || symbol(end - 1, "-")) last = symbol(end - 2, "^") ? end - 2 : end - 1;
        const char side = last == end ? 'b' : tokens_[symbol(end - 1, ")") ? end - 2 : end - 1].text == "+" ? 'p' : 'm';
        if (last != end) { tokens_[last].type = Token::Type::Symbol; tokens_[last].text = "\x05"; }
        const bool allowed = infinite_;
        const int saved = absDepth_;
        absDepth_ = 0;
        infinite_ = true;
        const NodePtr place = sum();
        infinite_ = false;
        if (position != last) throw ExpressionError(help);
        position = end;
        bound.push_back(variable);
        NodePtr body;
        if (below) {
            if (!accept(")")) throw ExpressionError("A closing ) is missing");
            absDepth_ = saved;
            body = product();
            // lim_(x->infty) sqrt(x^2 + x) - x: the last term also has the letter, so it is inside
            NodePtr all = body;
            size_t whole = position;
            try {
                while (tokens_[position].type == Token::Type::Symbol && (tokens_[position].text == "+" || tokens_[position].text == "-")) {
                    const char op = tokens_[position++].text[0];
                    const NodePtr term = product();
                    all = make(Node::Type::Binary, "", {all, term}, op);
                    std::set<std::string> names;
                    collectVariables(term, names);
                    if (names.count(variable)) { body = all; whole = position; }
                }
            } catch (const ExpressionError&) {}
            position = whole;
        } else {
            if (!accept(",")) throw ExpressionError(help);
            body = sum();
            if (!accept(")")) throw ExpressionError("A closing ) is missing");
        }
        bound.pop_back();
        absDepth_ = saved;
        infinite_ = allowed;
        return make(Node::Type::Transform, variable, {place, number(0), body}, side);
    }

    // sum_(n=1)^N body    sum(n=1, N, body)    int_0^1 body dt    int(t=0, 1, body)
    NodePtr loop(const std::string& name) {
        if (name == "lim") return approach();
        if (overRegion(name)) return regionIntegral(name);
        const char op = name == "sum" ? '+' : name == "prod" ? '*' : name == "int" ? 'S' : 'L';
        const std::string help = op == 'S' ? "Write the limits, and dt at the end" : "Write a letter with its first value below, such as n = 1, and the last value above";
        const int saved = absDepth_;
        const bool allowed = infinite_;
        absDepth_ = 0;
        NodePtr first, last, body;
        const auto upTo = [&](auto parse) { infinite_ = op != 'L'; const NodePtr n = parse(); infinite_ = false; return n; };
        std::string variable;
        auto inside = [&](auto parse) {
            bound.push_back(variable);
            NodePtr n = parse();
            bound.pop_back();
            return n;
        };
        // Without limits, or with both of them empty
        const auto empty = [&] { if (!is("(") || tokens_[position + 1].text != ")") return false; position += 2; return true; };
        bool indefinite = false;
        if (op == 'S' && !is("_") && !is("^") && !listed(position)) indefinite = true;
        else if (op == 'S' && is("_") && tokens_[position + 1].text == "(" && tokens_[position + 2].text == ")") {
            position++; empty();
            if (accept("^") && !empty()) throw ExpressionError("Write both limits, or leave both empty");
            indefinite = true;
        }
        if (!indefinite && accept("(")) {
            variable = index();
            if (!accept("=") && !accept(",")) throw ExpressionError(help);
            first = upTo([&] { return sum(); });
            if (!accept(",")) throw ExpressionError(help);
            last = upTo([&] { return sum(); });
            if (!accept(",")) throw ExpressionError(help);
            body = inside([&] { return sum(); });
            if (!accept(")")) throw ExpressionError("A closing ) is missing");
        } else {
            if (!indefinite && !accept("_")) throw ExpressionError(help);
            const bool named = !indefinite && is("(") && tokens_[position + 1].type == Token::Type::Name &&
                               tokens_[position + 2].type == Token::Type::Symbol && tokens_[position + 2].text == "=";
            if (named) {
                position++;
                variable = index();
                position++;
                first = upTo([&] { return sum(); });
                if (!accept(")")) throw ExpressionError("A closing ) is missing");
            } else if (op == 'S') {
                if (!indefinite) first = upTo([&] { return limit(); });
            } else {
                throw ExpressionError(help);
            }
            if (!indefinite) {
                if (!accept("^")) throw ExpressionError(help);
                if (op == 'S' && is("(") && tokens_[position + 1].text == ")") throw ExpressionError("Write both limits, or leave both empty");
                last = upTo([&] { return limit(); });
            }
            if (!named) {
                const size_t start = position, end = differential();
                if (!end) throw ExpressionError("Write dt at the end, or the letter of your variable");
                tokens_[end].type = Token::Type::Symbol;   // so the body ends here
                position = end + 1;
                variable = index();
                position = start;
                body = inside([&] { return sum(); });
                if (position != end) throw ExpressionError("Unexpected \"" + peek().text + "\"");
                position = end + 2;
            } else {
                absDepth_ = saved;                       // the body has no end, so in |sum_(n=1)^3 n| the last bar closes the first one
                body = inside([&] { return product(); });
            }
        }
        absDepth_ = saved;
        infinite_ = allowed;
        auto n = std::make_shared<Node>();
        if (indefinite) { n->type = Node::Type::Antiderivative; n->name = variable; n->args = {body}; return n; }
        n->type = Node::Type::Loop; n->op = op; n->name = variable; n->args = {first, last, body};
        return n;
    }

    NodePtr builtinCall(std::string name) {
        NodePtr exponent;
        if (accept("^")) {  // sin^2(x), and sin^-1(x) as the inverse
            const bool braces = accept("("), negative = accept("-");
            const Token t = peek();
            if (t.type != Token::Type::Number) throw ExpressionError("Write a number after " + name + "^");
            position++;
            if (braces && !accept(")")) throw ExpressionError("Write only a number after " + name + "^");
            if (negative && t.value == 1 && (name == "sin" || name == "cos" || name == "tan")) name = "a" + name;
            else exponent = number(negative ? -t.value : t.value);
        }
        NodePtr base;                               // log_2(8)
        if (name == "log" && accept("_")) base = primary();
        std::vector<NodePtr> args;
        if (is("(")) {
            args = arguments();
        } else if (startsFactor() || is("-")) {  // sin 2x
            NodePtr n = is("-") ? unary() : power();
            // Like in Desmos, sin 2 pi x and sin 2 * x take everything up to the next function
            auto continues = [&](size_t i) {
                const Token& t = tokens_[i];
                return t.type == Token::Type::Number || (t.type == Token::Type::Name && !wordOfFunction(t.text) && !isLoop(t.text)) ||
                       (t.type == Token::Type::Symbol && t.text == "(");
            };
            for (;;) {
                if (is("*") && continues(position + 1)) position++;
                else if (!continues(position)) break;
                n = binary('*', n, power());
            }
            args = {n};
        } else {
            throw ExpressionError("Write what goes inside " + name + "( )");
        }
        if (base) args.push_back(base);
        const Builtin* b = findBuiltin(name);
        // min(a, b, c) = min(min(a, b), c)
        while (args.size() > 2 && (name == "min" || name == "max")) { args[0] = makeCall(b, {args[0], args[1]}); args.erase(args.begin() + 1); }
        const int count = (int)args.size();
        if (count < b->minArgs || count > b->maxArgs)
            throw ExpressionError(name + " needs " + std::to_string(b->minArgs) + (b->minArgs == 1 ? " value" : " values"));
        const auto among = [&](std::initializer_list<const char*> names) {
            return std::find(names.begin(), names.end(), name) != names.end();
        };
        if (options_.degrees && among({"sin", "cos", "tan", "sec", "csc", "cot"})) args[0] = binary('*', args[0], number(PI / 180));
        NodePtr call = makeCall(b, args);
        if (options_.degrees && among({"asin", "acos", "atan", "arcsin", "arccos", "arctan", "arg"}))
            call = binary('*', call, number(180 / PI));
        return exponent ? binary('^', call, exponent) : call;
    }
};

bool isReserved(const std::string& name) {
    return name == "x" || name == "y" || name == "z" || name == "e" || name == "pi" || name == "j";
}

// Checks the tokens "f ( x , y ) =". Returns the position after "=", or 0.
size_t readHeader(const std::vector<Token>& t, const MathOptions& options, std::string& name, std::vector<std::string>& params) {
    auto symbol = [&](size_t i, const char* s) { return t[i].type == Token::Type::Symbol && t[i].text == s; };
    auto isName = [&](size_t i) { return t[i].type == Token::Type::Name && !wordOfFunction(t[i].text) && !isLoop(t[i].text) && !isVectorWord(t[i].text) && t[i].text != "nabla"; };
    if (!isName(0) || isReserved(t[0].text) || (options.alsoI && t[0].text == "i") || !symbol(1, "(")) return 0;
    size_t i = 2;
    params.clear();
    for (;;) {
        if (!isName(i)) return 0;
        params.push_back(t[i++].text);
        if (symbol(i, ",")) { i++; continue; }
        if (symbol(i, ")") && symbol(i + 1, "=")) { name = t[0].text; return i + 2; }
        return 0;
    }
}

} // namespace

NodePtr callBuiltin(const std::string& name, const NodePtr& argument) { return callBuiltin(name, std::vector<NodePtr>{argument}); }
NodePtr callBuiltin(const std::string& name, const std::vector<NodePtr>& arguments) { return makeCall(findBuiltin(name), arguments); }

bool functionHeader(const std::string& text, std::string& name, std::vector<std::string>& params,
                    const MathOptions& options) {
    try { return readHeader(tokenize(text), options, name, params) != 0; }
    catch (const ExpressionError&) { return false; }
}

// (a, b) or (a, b, c), and a condition after it. False when it is another thing, such as (x + 1)^2
// {0 < u < 2, 0 < v < pi}: written as cases, but each one is about another letter, so all of them are needed
static NodePtr joinedConditions(const NodePtr& n) {
    std::vector<NodePtr> all;
    std::set<std::string> known;
    for (const NodePtr* c = &n; ; c = &(*c)->args[2]) {
        const Node& node = **c;
        if (node.type == Node::Type::Number && std::isnan(node.value)) break;
        if (node.type != Node::Type::Choose || node.args[1]->type != Node::Type::Number || node.args[1]->value != 1) return n;
        std::set<std::string> names;
        collectVariables(node.args[0], names);
        for (const std::string& name : names) if (!known.insert(name).second) return n;
        all.push_back(node.args[0]);
    }
    if (all.size() < 2) return n;
    NodePtr condition = all[0];
    for (size_t i = 1; i < all.size(); i++) condition = makeNode(Node::Type::Compare, "", {condition, all[i]}, '&');
    return makeNode(Node::Type::Choose, "", {condition, number(1), number(NOT_A_NUMBER)});
}

static bool readPoint(Parser& parser, Statement& s) {
    const size_t start = parser.position;
    if (!parser.is("(")) return false;
    int depth = 0;
    bool comma = false;
    size_t end = start;
    for (;; end++) {
        const Token& t = parser.token(end);
        if (t.type == Token::Type::End) return false;
        if (t.type != Token::Type::Symbol) continue;
        if (t.text == "(" || t.text == "{" || t.text == "[") depth++;
        if ((t.text == ")" || t.text == "}" || t.text == "]") && --depth == 0) break;
        if (t.text == "," && depth == 1) comma = true;
    }
    if (!comma || (parser.token(end + 1).type != Token::Type::End && parser.token(end + 1).text != "{")) return false;
    int commas = 0, level = 0;
    for (size_t i = start; i < end; i++) {
        const Token& t = parser.token(i);
        if (t.type != Token::Type::Symbol) continue;
        level += (t.text == "(" || t.text == "{" || t.text == "[") - (t.text == ")" || t.text == "}" || t.text == "]");
        commas += t.text == "," && level == 1;
    }
    if (commas > 2) return false;                                  // a vector that is not drawn
    parser.accept("(");
    s.point = {parser.sum()};
    while (parser.accept(",")) s.point.push_back(parser.sum());
    if (!parser.accept(")")) throw ExpressionError("A closing ) is missing");
    if (s.point.size() > 3) throw ExpressionError("A point has two or three coordinates");
    while (parser.accept("{")) s.point[0] = binary('*', s.point[0], joinedConditions(parser.conditions()));
    s.lhs = s.point[0];
    return true;
}

Statement parseStatement(const std::string& text, const std::set<std::string>& functions, const MathOptions& options) {
    const std::vector<Token> tokens = tokenize(text, &options);
    Statement s;
    Parser parser(tokens, functions, options);
    const std::string imaginary = tokens[0].text;
    if ((imaginary == "j" || (options.alsoI && imaginary == "i")) && tokens.size() > 1 && (tokens[1].text == "=" || tokens[1].text == "(") &&
        text.find('=') != std::string::npos)
        throw ExpressionError(imaginary + " is the imaginary unit. Use another letter");

    if (const size_t start = readHeader(tokens, options, s.defines, s.params)) {
        if (std::set<std::string>(s.params.begin(), s.params.end()).size() != s.params.size())
            throw ExpressionError("The variables of a function must have different names");
        for (const std::string& p : s.params)
            if (p == "e" || p == "pi" || p == "j") throw ExpressionError(p + " is a constant, use another name");
        parser.position = start;
        parser.bound = parser.own = s.params;
        readPoint(parser, s) || (s.lhs = parser.sum());
    } else {
        s.params.clear();
        const bool named = tokens.size() > 3 && tokens[0].type == Token::Type::Name && !isReserved(tokens[0].text) && !wordOfFunction(tokens[0].text) && tokens[1].text == "=";
        if (named) parser.position = 2;
        if (readPoint(parser, s)) {
            if (named) s.defines = tokens[0].text;
            if (!parser.atEnd()) throw ExpressionError("Unexpected \"" + parser.peek().text + "\"");
            return s;
        }
        parser.position = 0;
        s.lhs = parser.sum();
        for (const char* r : {"=", "<=", ">=", "<", ">"})
            if (parser.accept(r)) { s.relation = r; s.rhs = parser.sum(); break; }
        // 1 < x < 3 {0 < y < 2}: the region where the largest of 1 - x and x - 3 is negative
        if (const size_t length = s.relation.size(); length && s.relation[0] != '=') {
            const char way = s.relation[0];
            const auto minus = [&](const NodePtr& a, const NodePtr& b) { return way == '<' ? binary('-', a, b) : binary('-', b, a); };
            NodePtr last = s.rhs, whole, limits;
            bool strict = length == 1;
            for (bool more = true; more;) {
                more = false;
                for (const char* r : {"<=", ">=", "<", ">"}) if (r[0] == way && parser.accept(r)) {
                    if (!whole) whole = minus(s.lhs, s.rhs);
                    NodePtr next = parser.sum();
                    strict = strict && !r[1];
                    // The restrictions of the last one are of all of it
                    while (next->type == Node::Type::Binary && next->op == '*' && next->args[1]->type == Node::Type::Choose) { limits = limits ? binary('*', limits, next->args[1]) : next->args[1]; next = next->args[0]; }
                    whole = makeCall(findBuiltin("max"), {whole, minus(last, next)});
                    last = next;
                    more = true;
                    break;
                }
            }
            if (whole) { s.lhs = limits ? binary('*', whole, limits) : whole; s.rhs = number(0); s.relation = strict ? "<" : "<="; }
        }
        if (s.relation == "=" && s.lhs->type == Node::Type::Variable && !isReserved(s.lhs->name)) {
            s.defines = s.lhs->name;
            s.lhs = s.rhs;
            s.rhs = nullptr;
            s.relation.clear();
        }
    }
    if (!parser.atEnd()) throw ExpressionError("Unexpected \"" + parser.peek().text + "\"");
    return s;
}

bool isEndless(const NodePtr& n) { return n->type == Node::Type::Negate ? isEndless(n->args[0]) : n->type == Node::Type::Number && std::isinf(n->value); }
void collectVariables(const NodePtr& node, std::set<std::string>& variables, const Functions* functions) {
    auto addWithout = [&](const NodePtr& body, const std::vector<std::string>& names) {
        std::set<std::string> inner;
        collectVariables(body, inner, functions);
        for (const std::string& name : names) inner.erase(name);
        variables.insert(inner.begin(), inner.end());
    };
    if (node->type == Node::Type::Variable) variables.insert(node->name);
    if (node->type == Node::Type::Antiderivative) variables.insert(node->name);
    if (node->type == Node::Type::Loop || node->type == Node::Type::Transform) {
        collectVariables(node->args[0], variables, functions);
        collectVariables(node->args[1], variables, functions);
        addWithout(node->args[2], {node->name});
        return;
    }
    if (node->type == Node::Type::UserCall && functions) {
        const auto it = functions->find(node->name);
        if (it != functions->end() && it->second.body) addWithout(it->second.body, it->second.params);
    }
    for (const NodePtr& a : node->args) collectVariables(a, variables, functions);
}

void collectFunctions(const NodePtr& node, std::set<std::string>& functions) {
    if (node->type == Node::Type::UserCall) functions.insert(node->name);
    for (const NodePtr& a : node->args) collectFunctions(a, functions);
}

NodePtr rewrite(const NodePtr& n, const std::function<NodePtr(const NodePtr&)>& change) {
    if (const NodePtr r = change(n)) return r;
    auto copy = std::make_shared<Node>(*n);
    bool same = true;
    for (NodePtr& a : copy->args) { const NodePtr r = rewrite(a, change); same = same && r == a; a = r; }
    return same ? n : copy;
}

NodePtr renamed(const NodePtr& n, const std::map<std::string, NodePtr>& names) {
    if (names.empty()) return n;
    if (n->type == Node::Type::Variable) { const auto it = names.find(n->name); return it == names.end() ? n : it->second; }
    if (n->args.empty()) return n;
    auto copy = std::make_shared<Node>(*n);
    std::map<std::string, NodePtr> inner = names;
    const bool loop = n->type == Node::Type::Loop || n->type == Node::Type::Transform;
    if (loop) {
        inner.erase(n->name);
        // Its index can have the name of something that enters
        std::set<std::string> used;
        for (const auto& [name, value] : inner) collectVariables(value, used);
        if (used.count(n->name)) {
            auto index = std::make_shared<Node>();
            index->type = Node::Type::Variable; index->name = copy->name = n->name + "'";
            inner[n->name] = index;
        }
    }
    for (size_t i = 0; i < copy->args.size(); i++) copy->args[i] = renamed(copy->args[i], loop && i == 2 ? inner : names);
    return copy;
}

namespace {

bool hasVariable(const NodePtr& n, const std::string& name) {
    std::set<std::string> v;
    collectVariables(n, v);
    return v.count(name) != 0;
}

// 3, and also pi/2 or 7.5*10^-8
bool isNumber(const NodePtr& n) {
    if (n->type == Node::Type::Number) return true;
    return (n->type == Node::Type::Negate || n->type == Node::Type::Binary || n->type == Node::Type::Call) && std::all_of(n->args.begin(), n->args.end(), isNumber);
}

} // namespace

NodePtr replaceInConditions(const NodePtr& node, const std::string& name) {
    const NodePtr value = rewrite(node, [&](const NodePtr& n) -> NodePtr {
        const bool restriction = n->type == Node::Type::Choose && n->args[1]->type == Node::Type::Number && n->args[2]->type == Node::Type::Number;
        return restriction && hasVariable(n->args[0], name) ? n->args[1] : nullptr;
    });
    if (hasVariable(value, name)) return node;
    return rewrite(node, [&](const NodePtr& n) -> NodePtr { return n->type == Node::Type::Variable && n->name == name ? value : nullptr; });
}

bool sliderLimits(NodePtr& value, const std::string& name, NodePtr& low, NodePtr& high) {
    if (value->type != Node::Type::Binary || value->op != '*' || !isNumber(value->args[0])) return false;
    const NodePtr& limits = value->args[1];
    if (limits->type != Node::Type::Choose || limits->args[2]->type != Node::Type::Number || !std::isnan(limits->args[2]->value)) return false;
    std::function<bool(const NodePtr&)> read = [&](const NodePtr& c) {
        if (c->type != Node::Type::Compare || c->op == '=') return false;
        if (c->op == '&') return read(c->args[0]) && read(c->args[1]);
        const auto itself = [&](int i) { return c->args[i]->type == Node::Type::Variable && c->args[i]->name == name; };
        if (itself(0) == itself(1)) return false;
        const bool less = c->op == '<' || c->op == 'L';
        const NodePtr& other = c->args[itself(0) ? 1 : 0];
        if (hasVariable(other, name)) return false;
        (less == itself(0) ? high : low) = other;
        return true;
    };
    if (!read(limits->args[0])) { low = high = nullptr; return false; }
    value = value->args[0];
    try { if (const Value v = compute(value, {}, {}); v.im == 0 && std::isfinite(v.re)) { value = makeNode(Node::Type::Number, "", {}, 0, std::fabs(v.re)); if (v.re < 0) value = makeNode(Node::Type::Negate, "", {value}); } } catch (const ExpressionError&) {}
    return true;
}

// ---------------------------------------------------------------- Processor

namespace {

const char* const STEM_ERROR = "stem must be alone in its line";
const char* const LIMITS_ERROR = "The limits must be real numbers";

Complex toComplex(const Value& v) { return {v.re, v.im + 0.0}; }
Value fromComplex(const Complex& c) { return {c.real(), c.imag()}; }
bool isInteger(double v) { return std::fabs(v) < 1e15 && v == std::floor(v); }

// The real number, also when a complex calculation gave a real result
double onlyReal(const Value& v, const std::string& error) {
    if (v.complex && std::fabs(v.im) > 1e-12 * std::fabs(v.re)) throw ExpressionError(error);
    return v.re;
}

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

Value power(const Value& a, const Value& b) {
    if (!a.complex && !b.complex) {
        const double r = std::pow(a.re, b.re);
        if (!std::isnan(r) || std::isnan(a.re) || std::isnan(b.re)) return r;
        const double size = std::pow(-a.re, b.re);      // (-1)^0.5 = j
        const double quarter = std::fmod(b.re, 2) * 2;  // exact for square roots
        if (quarter == std::floor(quarter)) return Value(0, std::fabs(quarter) == 1 ? size * quarter : -size * quarter / 3);
        return Value(size * std::cos(PI * b.re), size * std::sin(PI * b.re));
    }
    if (!b.complex && isInteger(b.re) && std::fabs(b.re) <= 64) {   // exact: i^2 = -1
        Complex r = 1;
        for (int i = 0; i < (int)std::fabs(b.re); i++) r *= toComplex(a);
        return fromComplex(b.re < 0 ? 1.0 / r : r);
    }
    if (a.re == E && a.im == 0) return fromComplex(std::exp(toComplex(b)));
    if (a.re == 0 && a.im == 0) return Value(b.re == 0 && b.im == 0 ? 1 : 0, 0);
    return fromComplex(std::exp(toComplex(b) * logarithm(toComplex(a))));
}

Value arithmetic(char op, const Value& a, const Value& b) {
    const bool complex = a.complex || b.complex;
    switch (op) {
    case '+': return complex ? Value(a.re + b.re, a.im + b.im) : Value(a.re + b.re);
    case '-': return complex ? Value(a.re - b.re, a.im - b.im) : Value(a.re - b.re);
    case '*': return complex ? Value(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re) : Value(a.re * b.re);
    case '/':
        if (!complex) return a.re / b.re;
        if (!b.complex) return {a.re / b.re, a.im / b.re};
        return fromComplex(toComplex(a) / toComplex(b));
    default: return power(a, b);
    }
}

// Text that is equal only for equal expressions
void describe(const NodePtr& n, std::string& out) {
    char value[40];
    std::snprintf(value, sizeof value, "%d%c%.17g", (int)n->type, n->op ? n->op : ' ', n->value);
    out += value + n->name + "(";
    for (const NodePtr& a : n->args) { describe(a, out); out += ','; }
    out += ')';
}

// The description, and the ones of the functions and constants that it uses. locals: names with other values
std::string content(const NodePtr& n, const Values& constants, const Functions& functions, const std::set<std::string>& locals) {
    std::string text;
    describe(n, text);
    std::set<std::string> names, called;
    std::vector<NodePtr> pending{n};
    auto addConstants = [&](const NodePtr& body, const std::set<std::string>& without) {
        std::set<std::string> v;
        collectVariables(body, v);
        for (const std::string& name : v) if (!without.count(name)) names.insert(name);
    };
    addConstants(n, locals);
    while (!pending.empty()) {
        std::set<std::string> used;
        collectFunctions(pending.back(), used);
        pending.pop_back();
        for (const std::string& name : used) {
            const auto f = functions.find(name);
            if (f == functions.end() || !f->second.body || !called.insert(name).second) continue;
            text += ";" + name;
            for (const std::string& p : f->second.params) text += "," + p;
            text += "=";
            describe(f->second.body, text);
            addConstants(f->second.body, {f->second.params.begin(), f->second.params.end()});
            pending.push_back(f->second.body);
        }
    }
    for (const std::string& name : names) {
        const auto it = constants.find(name);
        char value[80] = "";
        if (it != constants.end()) std::snprintf(value, sizeof value, "%.17g %.17g %d", it->second.re, it->second.im, it->second.complex);
        text += ";" + name + "=" + value;
    }
    return text;
}

// Integrals already calculated, and the fast version of what is inside
struct Remembered {
    std::mutex mutex;                          // several threads calculate coefficients
    std::map<std::vector<double>, Value> values;
    std::shared_ptr<const Tape> tape;
    // Integrals inside of others: all of them at the same time. The limits have the names of the ones outside
    struct Nested { std::vector<std::shared_ptr<const Tape>> limits; std::shared_ptr<const Tape> body; size_t dimensions = 0; };
    std::shared_ptr<const Nested> nested;
    // The coefficients of a series: g(t) times a sine, a cosine or e^(ju), whose phase u = w t + p has the index and g does not.
    // g is calculated only once for all of them
    struct Coefficients {
        std::shared_ptr<const Tape> function, phase;
        char wave = 0;                         // s, c or e
        struct Samples { double fastest = 0; bool good = false; struct Panel { double middle, half; size_t first; }; std::vector<Panel> panels; std::vector<std::complex<double>> values; };
        std::map<std::vector<double>, std::shared_ptr<const Samples>> samples;       // by the limits and the other letters
        std::vector<size_t> others;            // positions of these letters in locals
    };
    std::shared_ptr<Coefficients> coefficients;
    bool compiled = false;
};

// Calculates with the processor. The names are replaced by positions first, because
// a Fourier coefficient evaluates the same expression thousands of times.
class Evaluator {
    static bool isInfinite(const NodePtr& n) { return n->type == Node::Type::Negate ? isInfinite(n->args[0]) : n->type == Node::Type::Number && std::isinf(n->value); }
    static void collectWaves(const NodePtr& n, const std::string& name, const Functions& functions, std::vector<NodePtr>& out, int depth) {
        if (out.size() > 20 || depth > 20 || n->type == Node::Type::Loop) return;
        if (n->type == Node::Type::UserCall) {
            const auto f = functions.find(n->name);
            if (f == functions.end() || !f->second.body || f->second.params.size() != n->args.size()) return;
            std::map<std::string, NodePtr> values;
            for (size_t i = 0; i < n->args.size(); i++) values[f->second.params[i]] = n->args[i];
            collectWaves(renamed(f->second.body, values), name, functions, out, depth + 1);
            return;
        }
        if (n->type == Node::Type::Call && (n->name == "sin" || n->name == "cos") && hasVariable(n->args[0], name)) out.push_back(n->args[0]);
        else if (n->type == Node::Type::Call && n->name == "sinc" && hasVariable(n->args[0], name)) out.push_back(binary('*', number(PI), n->args[0]));
        else if (n->type == Node::Type::Call && n->name.compare(0, 6, "bessel") == 0 && hasVariable(n->args[1], name)) out.push_back(n->args[1]);
        else if (((n->type == Node::Type::Binary && n->op == '^') || (n->type == Node::Type::Call && n->name == "exp")) && hasVariable(n->args.back(), name))
            out.push_back(makeCall(findBuiltin("im"), {n->args.back()}));
        for (const NodePtr& a : n->args) collectWaves(a, name, functions, out, depth);
    }

public:
    Evaluator(const Values& constants, const Functions& functions) : constants_(constants), functions_(functions), stack_(1000) {}

    // index: name with a value from outside, or empty
    Value eval(const NodePtr& n, const std::string& index = "", double value = 0) {
        return eval(n, index.empty() ? std::vector<std::string>() : std::vector<std::string>{index}, &value);
    }
    Value eval(const NodePtr& n, const std::vector<std::string>& names, const double* values) {
        std::string all;
        for (const std::string& name : names) all += name + ",";
        Scope& scope = roots_[{n.get(), all}];
        if (!scope.body) {
            scope.names = names;
            scope.size = names.size();
            scope.body = compile(n, scope);
        }
        std::copy(values, values + names.size(), stack_.begin());
        size_ = scope.size;
        return run(*scope.body, stack_.data());
    }

    double limit(const NodePtr& n) {
        return onlyReal(eval(n), LIMITS_ERROR);
    }

private:
    struct Scope;
    struct Step {
        Node::Type type = Node::Type::Number;
        char op = 0;
        int builtin = -1;
        size_t slot = 0;                       // Variable, and the index of a Loop
        Value value;                           // Number
        std::vector<std::unique_ptr<Step>> args;
        Scope* function = nullptr;             // UserCall
        NodePtr node;                          // integral
        std::vector<size_t> locals;            // integral: names that change its value
        std::vector<std::string> names;        // of a sum: the ones around, and its index
        std::shared_ptr<Remembered> known;     // integral
        std::vector<std::unique_ptr<Step>> waves;   // integral: what is inside of its sines, to know how fast they change
    };
    using StepPtr = std::unique_ptr<Step>;
    struct Scope {                             // a function, with the positions of its names
        std::vector<std::string> names;        // the ones visible at this point
        size_t size = 0;
        StepPtr body;
    };

    const Values& constants_;
    const Functions& functions_;
    std::vector<Value> stack_;
    size_t size_ = 0;
    unsigned steps_ = 0;
    struct Solved { std::string name; std::vector<Value> cells, result; };
    Solved solved_[4];                     // the last matrices
    unsigned solvedNext_ = 0;
    bool reported_ = false;                // the progress
    std::map<std::pair<const Node*, std::string>, Scope> roots_;
    std::map<std::string, Scope> compiled_;

    StepPtr compile(const NodePtr& n, Scope& scope) {
        auto s = std::make_unique<Step>();
        s->type = n->type; s->op = n->op; s->builtin = n->builtin; s->value = n->value;
        switch (n->type) {
        case Node::Type::Number: return s;
        case Node::Type::Imaginary: s->type = Node::Type::Number; s->value = {0, 1}; return s;
        case Node::Type::Variable: {
            for (size_t i = scope.names.size(); i-- > 0;)
                if (scope.names[i] == n->name) { s->slot = i; return s; }
            const auto it = constants_.find(n->name);
            s->type = Node::Type::Number;
            s->value = it == constants_.end() ? Value(NOT_A_NUMBER) : it->second;
            return s;
        }
        case Node::Type::Matrix: case Node::Type::Operation: case Node::Type::Reference: throw ExpressionError("A vector or a matrix cannot be used here");
        case Node::Type::Theorem: return compile(n->args[0], scope);
        case Node::Type::Derivative: case Node::Type::Antiderivative: case Node::Type::Transform: throw ExpressionError("A derivative or an integral of another line has an error");
        case Node::Type::Loop:
            if (n->op == 'L') throw ExpressionError(STEM_ERROR);
            s->args.push_back(compile(n->args[0], scope));
            s->args.push_back(compile(n->args[1], scope));
            if (n->op == 'S') remember(n, scope, *s);
            s->slot = scope.names.size();
            if (n->op != 'S') { s->node = n; s->names = scope.names; }
            scope.names.push_back(n->name);
            scope.size = std::max(scope.size, scope.names.size());
            s->args.push_back(compile(n->args[2], scope));
            if (n->op == 'S' && (isInfinite(n->args[0]) || isInfinite(n->args[1]))) {
                std::vector<NodePtr> waves;
                collectWaves(n->args[2], n->name, functions_, waves, 0);
                for (const NodePtr& w : waves) s->waves.push_back(compile(w, scope));
            }
            scope.names.pop_back();
            if (n->args.size() > 3) s->args.push_back(compile(n->args[3], scope));
            return s;
        case Node::Type::UserCall: {
            const auto f = functions_.find(n->name);
            if (f == functions_.end() || !f->second.body || f->second.params.size() != n->args.size()) {
                s->type = Node::Type::Number; s->value = NOT_A_NUMBER;
                return s;
            }
            const auto [it, isNew] = compiled_.try_emplace(n->name);
            s->function = &it->second;
            if (isNew) {
                it->second.names = f->second.params;
                it->second.size = f->second.params.size();
                it->second.body = compile(f->second.body, it->second);
            }
            break;
        }
        case Node::Type::Numeric: s->node = n; break;
        case Node::Type::Binary:
            if (n->op == '^' && n->args[0]->type == Node::Type::Number && n->args[0]->value == E) {
                s->type = Node::Type::Call; s->builtin = (int)(findBuiltin("exp") - BUILTINS);
                s->args.push_back(compile(n->args[1], scope));
                break;
            }
            break;
        default: break;
        }
        if (s->args.empty()) for (const NodePtr& a : n->args) s->args.push_back(compile(a, scope));
        // An operation between constants is done only once
        const bool constant = std::all_of(s->args.begin(), s->args.end(), [](const StepPtr& a) { return a->type == Node::Type::Number; });
        if (constant && s->type != Node::Type::UserCall) {
            s->value = run(*s, stack_.data());
            s->type = Node::Type::Number;
            s->args.clear();
        }
        return s;
    }

    Value run(const Step& s, Value* base) {
        if ((++steps_ & 1023) == 0) Background::spend(1024);
        switch (s.type) {
        case Node::Type::Variable: return base[s.slot];
        case Node::Type::Negate: {
            const Value a = run(*s.args[0], base);
            return a.complex ? Value(-a.re, -a.im) : Value(-a.re);
        }
        case Node::Type::Binary: {
            const Value a = run(*s.args[0], base);
            return arithmetic(s.op, a, run(*s.args[1], base));
        }
        case Node::Type::Call: {
            const Builtin& b = BUILTINS[s.builtin];
            const Value a = run(*s.args[0], base);
            if (s.args.size() == 2) {
                const Value second = run(*s.args[1], base);
                const std::string error = b.name + std::string(" does not accept complex numbers");
                if (std::strcmp(b.name, "log") == 0) {
                    const Complex r = logarithm(toComplex(a)) / logarithm(toComplex(second));
                    return !a.complex && !second.complex && a.re >= 0 && second.re >= 0 ? twoValues(b.name, a.re, second.re) : fromComplex(r);
                }
                return twoValues(b.name, onlyReal(a, error), onlyReal(second, error));
            }
            if (!a.complex) {
                const double r = b.real(a.re);
                if (!std::isnan(r) || std::isnan(a.re) || !b.complex) return r;   // sqrt(-1) continues
            }
            if (!b.complex) return b.real(onlyReal(a, b.name + std::string(" does not accept complex numbers")));
            const Complex r = b.complex(toComplex(a));
            return b.realResult ? Value(r.real()) : fromComplex(r);
        }
        case Node::Type::UserCall: {
            // The names of the function go after the ones of the function that calls it
            const size_t before = size_;
            Value* const inner = base + before;
            if (inner + s.function->size + 1 > stack_.data() + stack_.size()) return NOT_A_NUMBER;
            Value values[8];
            if (s.args.size() > 8) throw ExpressionError("This function has too many variables");
            for (size_t i = 0; i < s.args.size(); i++) values[i] = run(*s.args[i], base);
            std::copy(values, values + s.args.size(), inner);
            size_ = s.function->size;
            const Value v = run(*s.function->body, inner);
            size_ = before;
            return v;
        }
        case Node::Type::Loop: return s.op == 'S' ? integral(s, base) : s.op == 'T' ? talbot(s, base) : s.op == 'R' ? residue(s, base) : std::strchr("bpm", s.op) ? approach(s, base) : sum(s, base);
        case Node::Type::Compare: {
            const Value a = run(*s.args[0], base), b = run(*s.args[1], base);
            if (s.op == '&') return a.re != 0 && b.re != 0;
            if ((a.complex && a.im != 0) || (b.complex && b.im != 0)) return 0;
            switch (s.op) {
            case '<': return a.re < b.re;
            case '>': return a.re > b.re;
            case 'L': return a.re <= b.re;
            case 'G': return a.re >= b.re;
            default: return a.re == b.re;
            }
        }
        case Node::Type::Choose: return run(*s.args[run(*s.args[0], base).re != 0 ? 1 : 2], base);
        case Node::Type::Numeric: return cell(s, base);
        default: return s.value;
        }
    }

    // One number of the result of an operation with a matrix. The next ones usually ask for the same matrix
    Value cell(const Step& s, Value* base) {
        std::vector<Value> cells(s.args.size());
        for (size_t i = 0; i < cells.size(); i++) cells[i] = run(*s.args[i], base);
        const auto same = [](const Value& a, const Value& b) { return std::memcmp(&a.re, &b.re, sizeof a.re) == 0 && std::memcmp(&a.im, &b.im, sizeof a.im) == 0; };
        for (Solved& known : solved_) if (known.name == s.node->name && known.cells.size() == cells.size() && std::equal(cells.begin(), cells.end(), known.cells.begin(), same)) return known.result[(size_t)s.node->value];
        std::istringstream words(s.node->name);
        std::string operation;
        int rows = 1;
        double extra = 0;
        words >> operation >> rows >> extra;
        Background::spend((long)(cells.size() * rows + 100));
        Solved& next = solved_[solvedNext_++ % 4];
        next = {s.node->name, cells, calculate(operation, {rows, (int)cells.size() / rows, cells}, extra).cells};
        return next.result[(size_t)s.node->value];
    }

    double limit(const Step& s, Value* base) {
        return onlyReal(run(s, base), LIMITS_ERROR);
    }

    // A limit without a formula. See limit.h
    Value approach(const Step& s, Value* base) {
        const double place = limit(*s.args[0], base);
        const auto side = [&](double sign) {
            return limitNumber([&](double h) { Background::spend(64); base[s.slot] = std::isinf(place) ? (place > 0 ? h : -h) : place + sign * h; return run(*s.args[2], base); }, std::isinf(place));
        };
        const NumberLimit a = side(s.op == 'm' ? -1 : 1);
        if (a.error > 1e-5) return NOT_A_NUMBER;
        if (s.op != 'b' || std::isinf(place)) return a.value;
        const NumberLimit b = side(-1);
        if (b.error > 1e-5) return NOT_A_NUMBER;
        const double size = std::max(1e-3, std::hypot(a.value.re, a.value.im));
        return a.value.re == b.value.re || std::hypot(a.value.re - b.value.re, a.value.im - b.value.im) < 1e-4 * size ? a.value : NOT_A_NUMBER;
    }
    // One without an end. See sums.h
    Value endless(const Step& s, Value* base, double first, double last) {
        const bool product = s.op == '*';
        const auto from = [&](double start, double step) { const NumberSum r = sumNumber([&](double k) { Background::spend(16); base[s.slot] = start + step * k; return run(*s.args[2], base); }, 0, product); return r.state > 0 && r.error > 1e-5 ? Value(NOT_A_NUMBER) : r.value; };
        if (std::isinf(first) && std::isinf(last)) {
            const Value a = from(0, 1), b = from(-1, -1);
            return arithmetic(s.op, a, b);
        }
        return std::isinf(last) ? from(first, 1) : from(last, -1);
    }

    Value sum(const Step& s, Value* base) {
        const double first = std::floor(limit(*s.args[0], base) + 0.5), last = std::floor(limit(*s.args[1], base) + 0.5);
        if (std::isnan(first) || std::isnan(last)) return NOT_A_NUMBER;
        if ((std::isinf(last) && last > 0 && first < last) || (std::isinf(first) && first < 0 && first < last)) return endless(s, base, first, last);
        if (std::isinf(first) || std::isinf(last)) return s.op == '+' ? 0 : 1;
        if (last - first >= 1e10) throw ExpressionError("This sum has too many terms");
        if (last - first >= 3000) { Value total; if (longSum(s, base, first, last - first + 1, total)) return total; }
        Value total = s.op == '+' ? 0 : 1;
        const bool reports = !reported_ && last - first >= 3000;      // the progress of the sum outside, not of the ones inside
        reported_ = reported_ || reports;
        for (double k = first; k <= last; k++) {
            base[s.slot] = k;
            total = arithmetic(s.op, total, run(*s.args[2], base));
            if (reports && std::fmod(k, 16) == 0) Background::progress((k - first) / (last - first));
        }
        if (reports) reported_ = false;
        return total;
    }

    // Many terms together, in blocks and with all the cores. False when some of them needs the normal way
    bool longSum(const Step& s, Value* base, double first, double count, Value& total) {
        std::vector<std::string> inputs;
        std::vector<double> around;
        std::set<std::string> own;
        collectVariables(s.node->args[2], own);
        for (size_t i = 0; i < s.names.size(); i++) {
            // A name can be repeated, and the last one is the valid one
            if (!own.count(s.names[i]) || s.names[i] == s.node->name || std::find(s.names.begin() + i + 1, s.names.end(), s.names[i]) != s.names.end()) continue;
            if (base[i].complex) return false;
            inputs.push_back(s.names[i]); around.push_back(base[i].re);
        }
        inputs.push_back(s.node->name);
        const std::shared_ptr<const Tape> tape = Tape::build(s.node->args[2], constants_, functions_, inputs);
        if (!tape) return false;
        const bool product = s.op == '*';
        const double blocks = std::ceil(count / Tape::BLOCK);
        const int parts = (int)std::clamp(blocks / 8, 1.0, 1024.0);
        std::vector<Complex> results(parts, product ? 1.0 : 0.0);
        std::atomic<bool> good{true};
        std::atomic<int> finished{0};
        parallelFor(parts, [&](int p) {
            std::vector<double> places(inputs.size() * Tape::BLOCK);
            std::vector<const double*> pointers;
            for (size_t i = 0; i < inputs.size(); i++) {
                pointers.push_back(&places[i * Tape::BLOCK]);
                if (i < around.size()) std::fill_n(&places[i * Tape::BLOCK], Tape::BLOCK, around[i]);
            }
            double* const index = &places[around.size() * Tape::BLOCK];
            double re[Tape::BLOCK], im[Tape::BLOCK] = {};
            const double to = std::floor(blocks * (p + 1) / parts);
            for (double b = std::floor(blocks * p / parts); b < to && good; b++) {
                Background::spend((long)tape->size() * Tape::BLOCK / 16);
                const int n = (int)std::min((double)Tape::BLOCK, count - b * Tape::BLOCK);
                for (int k = 0; k < n; k++) index[k] = first + b * Tape::BLOCK + k;
                if (!tape->run(pointers.data(), n, re, im)) { good = false; return; }
                double a = 0, c = 0;
                if (product) for (int k = 0; k < n; k++) results[p] *= Complex(re[k], im[k]);
                else { for (int k = 0; k < n; k++) { a += re[k]; c += im[k]; } results[p] += Complex(a, c); }
            }
            if (!reported_) Background::progress((double)++finished / parts);
        });
        if (!good) return false;
        Complex all = product ? 1.0 : 0.0;
        for (const Complex& r : results) if (product) all *= r; else all += r;
        total = tape->complex() ? Value(all.real(), all.imag()) : Value(all.real());
        return true;
    }

    std::shared_ptr<const Remembered::Nested> nestedOf(const NodePtr& n, std::vector<std::string> inputs) {
        auto all = std::make_shared<Remembered::Nested>();
        const Node* in = n.get();
        all->dimensions = 1;
        while (in->args[2]->type == Node::Type::Loop && in->args[2]->op == 'S' && in->args[2]->args.size() == 3) {
            in = in->args[2].get();
            if (++all->dimensions > 3 || std::count(inputs.begin(), inputs.end(), in->name)) return nullptr;
            for (const int i : {0, 1}) {
                all->limits.push_back(Tape::build(in->args[i], constants_, functions_, inputs));
                if (!all->limits.back() || all->limits.back()->complex()) return nullptr;
            }
            inputs.push_back(in->name);
        }
        if (all->dimensions < 2) return nullptr;
        all->body = Tape::build(in->args[2], constants_, functions_, inputs);
        return all->body && !all->body->complex() && !all->body->jumps() && !all->body->usesFormulas() ? all : nullptr;
    }

    // Gauss-Legendre in all the directions. Two rules must agree in 11 digits, and if not the adaptive one does it
    bool several(const Step& s, double from, double to, Value* base, Value& result) {
        const Remembered::Nested& nested = *s.known->nested;
        for (const size_t slot : s.locals) if (base[slot].complex) return false;
        const auto rule = [](int n) {
            std::vector<std::pair<double, double>> out(n);         // Newton on the polynomial of Legendre
            for (int i = 0; i < n; i++) {
                double x = std::cos(PI * (i + 0.75) / (n + 0.5)), d = 1;
                for (int step = 0; step < 8; step++) {
                    double p = 1, before = 0;
                    for (int k = 0; k < n; k++) { const double next = ((2 * k + 1) * x * p - k * before) / (k + 1); before = p; p = next; }
                    d = n * (x * p - before) / (x * x - 1);
                    x -= p / d;
                }
                out[i] = {x, 2 / ((1 - x * x) * d * d)};
            }
            return out;
        };
        const size_t known = s.locals.size();
        double size = 0;
        const auto sum = [&](int n, double& total) {
            const auto points = rule(n);
            std::vector<std::vector<double>> columns(known + 1);
            std::vector<double> weights;
            for (const auto& [x, w] : points) { columns[known].push_back(from + (to - from) * (x + 1) / 2); weights.push_back(w * (to - from) / 2); }
            const auto run = [&](const Tape& tape, size_t inputs, std::vector<double>& out) {
                const size_t count = weights.size();
                out.resize(count);
                for (size_t i = 0; i < known; i++) columns[i].assign(count, base[s.locals[i]].re);
                Background::spend((long)(tape.size() * count / 16) + 1);
                for (size_t at = 0; at < count; at += Tape::BLOCK) {
                    std::vector<const double*> places;
                    for (size_t i = 0; i < inputs; i++) places.push_back(columns[i].data() + at);
                    if (!tape.run(places.data(), (int)std::min<size_t>(Tape::BLOCK, count - at), out.data() + at, nullptr)) return false;
                }
                return true;
            };
            std::vector<double> low, high, values;
            for (size_t d = 1; d < nested.dimensions; d++) {
                if (!run(*nested.limits[2 * d - 2], known + d, low) || !run(*nested.limits[2 * d - 1], known + d, high)) return false;
                std::vector<std::vector<double>> next(known + d + 1);
                std::vector<double> newWeights;
                for (size_t k = 0; k < weights.size(); k++) {
                    if (!std::isfinite(low[k]) || !std::isfinite(high[k])) return false;
                    for (const auto& [x, w] : points) {
                        for (size_t i = known; i < known + d; i++) next[i].push_back(columns[i][k]);
                        next[known + d].push_back(low[k] + (high[k] - low[k]) * (x + 1) / 2);
                        newWeights.push_back(weights[k] * w * (high[k] - low[k]) / 2);
                    }
                }
                columns = std::move(next);
                weights = std::move(newWeights);
            }
            if (!run(*nested.body, known + nested.dimensions, values)) return false;
            total = size = 0;
            for (size_t k = 0; k < values.size(); k++) { total += weights[k] * values[k]; size += std::fabs(weights[k] * values[k]); }
            return std::isfinite(total) && size > 0;
        };
        double last = 0, now = 0;
        for (const int n : nested.dimensions == 2 ? std::vector<int>{12, 20, 40, 80} : std::vector<int>{9, 14, 22, 34}) {
            if (!sum(n, now)) return false;
            if (n > 9 && n != 12 && std::fabs(now - last) <= 1e-11 * size) { result = std::fabs(now) < 1e-14 * size ? 0.0 : now; return true; }
            last = now;
        }
        return false;
    }

    // The value of an integral depends on the local names that it uses, which are the key,
    // and on the constants and functions, which are in the description. So it is kept
    // between frames: moving N does not calculate the previous coefficients again.
    void remember(const NodePtr& n, const Scope& scope, Step& s) {
        static std::map<std::string, std::shared_ptr<Remembered>> all;
        static std::mutex mutex;
        std::set<std::string> own, locals;
        collectVariables(n, own);
        for (const std::string& name : own)
            for (size_t i = scope.names.size(); i-- > 0;)
                if (scope.names[i] == name) { s.locals.push_back(i); locals.insert(name); break; }
        std::string text = content(n, constants_, functions_, locals);
        for (const std::string& name : locals) text += ";local " + name;
        {
            std::lock_guard<std::mutex> lock(mutex);
            if (all.size() > 300) all.clear();
            std::shared_ptr<Remembered>& known = all[text];
            if (!known) known = std::make_shared<Remembered>();
            s.known = known;
        }
        std::lock_guard<std::mutex> lock(s.known->mutex);
        if (!s.known->compiled) {
            std::vector<std::string> inputs;
            for (const size_t slot : s.locals) inputs.push_back(scope.names[slot]);
            inputs.push_back(n->name);
            s.known->tape = Tape::build(n->args[2], constants_, functions_, inputs);
            if (!s.known->tape) s.known->nested = nestedOf(n, inputs);
            if (!isInfinite(n->args[0]) && !isInfinite(n->args[1])) s.known->coefficients = coefficientsOf(n, inputs);
            s.known->compiled = true;
        }
    }

    std::shared_ptr<Remembered::Coefficients> coefficientsOf(const NodePtr& n, const std::vector<std::string>& inputs) const {
        if (inputs.size() < 2) return nullptr;
        std::vector<NodePtr> factors;
        const std::function<void(const NodePtr&, bool)> split = [&](const NodePtr& f, bool below) {
            if (f->type == Node::Type::Binary && (f->op == '*' || f->op == '/')) { split(f->args[0], below); split(f->args[1], below != (f->op == '/')); }
            else if (f->type == Node::Type::Negate) { factors.push_back(makeNode(Node::Type::Number, "", {}, 0, -1)); split(f->args[0], below); }
            else factors.push_back(below ? makeNode(Node::Type::Binary, "", {makeNode(Node::Type::Number, "", {}, 0, 1), f}, '/') : f);
        };
        split(n->args[2], false);
        const auto letters = [&](const NodePtr& f) {
            std::set<std::string> all, out;
            collectVariables(f, all);
            for (size_t i = 0; i + 1 < inputs.size(); i++) if (all.count(inputs[i])) out.insert(inputs[i]);
            return out;
        };
        const auto out = std::make_shared<Remembered::Coefficients>();
        std::set<std::string> index;
        NodePtr phase, rest;
        for (const NodePtr& f : factors) {
            NodePtr inside;
            if (!phase && f->type == Node::Type::Call && (f->name == "sin" || f->name == "cos" || f->name == "exp")) inside = f->args[0];
            if (!phase && f->type == Node::Type::Binary && f->op == '^' && f->args[0]->type == Node::Type::Number && f->args[0]->value == E) inside = f->args[1];
            if (inside && !letters(inside).empty() && hasVariable(inside, n->name)) { phase = inside; index = letters(inside); out->wave = f->type == Node::Type::Call ? f->name[0] : 'e'; }
            else rest = rest ? makeNode(Node::Type::Binary, "", {rest, f}, '*') : f;
        }
        if (!phase || !rest) return nullptr;
        const std::set<std::string> fixed = letters(rest);
        for (const std::string& name : fixed) if (index.count(name)) return nullptr;
        for (size_t i = 0; i + 1 < inputs.size(); i++) if (fixed.count(inputs[i])) out->others.push_back(i);
        out->function = Tape::build(rest, constants_, functions_, inputs);
        out->phase = Tape::build(phase, constants_, functions_, inputs);
        return out->function && out->phase ? out : nullptr;
    }

    // Gauss with 16 points in each panel. A panel is divided until its polynomial also goes through the points of its halves,
    // so a corner only needs more points around it. The wave turns 16 radians or less in a panel, where the rule is exact
    bool coefficient(const Step& s, double from, double to, Value* base, Value& out) {
        Remembered::Coefficients& c = *s.known->coefficients;
        const size_t N = 16;
        struct Rule { double x[16], w[16], halves[32][16]; };
        static const Rule rule = [] {
            Rule r;
            const auto legendre = [](double x, double& slope) { double p = 1, q = x; for (int k = 1; k < 16; k++) { const double next = ((2 * k + 1) * x * q - k * p) / (k + 1); p = q; q = next; } slope = 16 * (x * q - p) / (x * x - 1); return q; };
            for (int i = 0; i < 16; i++) {
                double x = -std::cos(PI * (i + 0.75) / 16.5), slope = 1;
                for (int k = 0; k < 20; k++) x -= legendre(x, slope) / slope;
                legendre(x, slope);
                r.x[i] = x; r.w[i] = 2 / ((1 - x * x) * slope * slope);
            }
            for (int i = 0; i < 32; i++) for (int k = 0; k < 16; k++) {
                const double x = 0.5 * r.x[i % 16] + (i < 16 ? -0.5 : 0.5);
                double v = 1;
                for (int m = 0; m < 16; m++) if (m != k) v *= (x - r.x[m]) / (r.x[k] - r.x[m]);
                r.halves[i][k] = v;
            }
            return r;
        }();
        for (const size_t slot : s.locals) if (base[slot].complex) return false;
        const size_t letters = s.locals.size();
        std::vector<double> inputs((letters + 1) * Tape::BLOCK);
        std::vector<const double*> places;
        for (size_t i = 0; i <= letters; i++) {
            if (i < letters) std::fill_n(&inputs[i * Tape::BLOCK], Tape::BLOCK, base[s.locals[i]].re);
            places.push_back(&inputs[i * Tape::BLOCK]);
        }
        double* const where = &inputs[letters * Tape::BLOCK];
        double real[Tape::BLOCK], imag[Tape::BLOCK];
        const auto run_ = [&](const Tape& tape, int n) {
            if (!tape.run(places.data(), n, real, imag)) return false;
            if (!tape.complex()) std::fill_n(imag, n, 0.0);
            for (int i = 0; i < n; i++) if (!std::isfinite(real[i]) || !std::isfinite(imag[i])) return false;
            return true;
        };
        const double middle = 0.5 * (from + to), wide = std::fabs(to - from);
        where[0] = from; where[1] = middle; where[2] = to;
        if (!run_(*c.phase, 3)) return false;
        const double* u = c.wave == 'e' ? imag : real;
        const double* zero = c.wave == 'e' ? real : imag;
        const double turn = u[2] - u[0], center = u[1];
        if (std::fabs(0.5 * (u[0] + u[2]) - center) > 1e-12 * (1 + std::fabs(u[0]) + std::fabs(u[2])) || std::fabs(zero[0]) + std::fabs(zero[1]) + std::fabs(zero[2]) > 0) return false;
        const double speed = turn / (to - from);
        std::vector<double> key{from, to};
        for (const size_t i : c.others) key.push_back(base[s.locals[i]].re);
        std::shared_ptr<const Remembered::Coefficients::Samples> samples;
        {
            std::lock_guard<std::mutex> lock(s.known->mutex);
            if (const auto it = c.samples.find(key); it != c.samples.end()) samples = it->second;
        }
        if (!samples || (samples->good && samples->fastest < std::fabs(speed))) {
            const auto made = std::make_shared<Remembered::Coefficients::Samples>();
            made->fastest = std::max(2 * std::fabs(speed), 64 / wide);
            const int count = (int)std::ceil(made->fastest * wide / 16);
            made->good = count < 4000;
            struct Piece { double middle, half; int depth; };
            std::vector<Piece> waiting;
            if (made->good) for (int i = count; i-- > 0;) waiting.push_back({from + (to - from) * (i + 0.5) / count, 0.5 * (to - from) / count, 0});
            double most = 0;
            while (made->good && !waiting.empty()) {
                const Piece p = waiting.back();
                waiting.pop_back();
                for (size_t k = 0; k < N; k++) { where[k] = p.middle + p.half * rule.x[k]; for (int side = 0; side < 2; side++) where[N * (side + 1) + k] = p.middle + p.half * 0.5 * (rule.x[k] + (side ? 1 : -1)); }
                if (!run_(*c.function, 48)) { made->good = false; break; }
                Background::spend(3 * (long)c.function->size());
                double error = 0;
                for (int k = 0; k < 48; k++) most = std::max(most, std::hypot(real[k], imag[k]));
                for (size_t i = 0; i < 32; i++) {
                    double re = 0, im = 0;
                    for (size_t k = 0; k < N; k++) { re += rule.halves[i][k] * real[k]; im += rule.halves[i][k] * imag[k]; }
                    error = std::max(error, std::hypot(re - real[N + i], im - imag[N + i]));
                }
                if (error > 1e-12 * most && error * std::fabs(p.half) > 1e-15 * most * wide && p.depth < 45) {
                    for (const int side : {1, -1}) waiting.push_back({p.middle + side * 0.5 * p.half, 0.5 * p.half, p.depth + 1});
                    if (made->panels.size() + waiting.size() > 6000) made->good = false;
                    continue;
                }
                made->panels.push_back({p.middle, p.half, made->values.size()});
                for (size_t k = 0; k < N; k++) made->values.push_back(rule.w[k] * p.half * Complex(real[k], imag[k]));
            }
            std::lock_guard<std::mutex> lock(s.known->mutex);
            if (c.samples.size() > 50) c.samples.clear();
            samples = c.samples[key] = made;
        }
        if (!samples->good) return false;
        // e^(jwt) in a panel is the one of its middle by the one of each point, which is the same in all the panels of a size
        Complex cosine = 0, sine = 0;
        double half = 0, co[16], si[16];
        for (const auto& p : samples->panels) {
            if (p.half != half) { half = p.half; for (size_t k = 0; k < N; k++) { co[k] = std::cos(speed * half * rule.x[k]); si[k] = std::sin(speed * half * rule.x[k]); } }
            const Complex* v = &samples->values[p.first];
            double a = 0, b = 0, d = 0, e = 0;
            for (size_t k = 0; k < N; k++) { a += v[k].real() * co[k]; b += v[k].real() * si[k]; d += v[k].imag() * co[k]; e += v[k].imag() * si[k]; }
            const double angle = center + speed * (p.middle - middle), x = std::cos(angle), y = std::sin(angle);
            cosine += Complex(a * x - b * y, d * x - e * y); sine += Complex(a * y + b * x, d * y + e * x);
        }
        Background::spend((long)samples->values.size() / 4);
        const Complex r = c.wave == 's' ? sine : c.wave == 'c' ? cosine : cosine + Complex(0, 1) * sine;
        out = c.wave == 'e' || c.function->complex() ? fromComplex(r) : Value(r.real());
        return true;
    }

    // The body of a T or an R at a complex number
    Complex at(const Step& s, Value* base, Complex z) {
        base[s.slot] = Value(z.real(), z.imag());
        return toComplex(run(*s.args[2], base));
    }

    // c[0]/(s - p) + c[1]/(s - p)^2 + ...
    struct Pole {
        Complex place, c[6];
        Complex at(Complex z) const { Complex r = 0; for (int k = 5; k >= 0; k--) r = (r + c[k]) / (z - place); return r; }
        Complex wave(double t) const { Complex r = 0; double size = 1; for (int k = 0; k < 6; k++) { r += c[k] * size; size *= t / (k + 1); } return r * std::exp(place * t); }
    };
    struct Poles { bool good = false; std::vector<Pole> list; std::vector<Complex> others; };      // others: where there is a root or a logarithm
    // The ones of the transform, from its values over a vertical line. They are remembered, because many t need them
    Poles polesOf(const Step& s, Value* base) {
        struct Known { std::vector<double> key; Poles poles; };
        static std::vector<Known> all;
        static size_t next = 0;
        static std::mutex mutex;
        std::vector<double> key;
        for (const Complex z : {Complex(0.913, 0.217), Complex(0.417, 2.319), Complex(3.217, -0.713)}) { const Complex v = at(s, base, z); key.insert(key.end(), {v.real(), v.imag()}); }
        {
            std::lock_guard<std::mutex> lock(mutex);
            for (const Known& k : all) if (k.key == key) return k.poles;
        }
        std::vector<Complex> places, values, found;
        for (int i = 0; i <= 108; i++) for (const int side : {1, -1}) {
            const Complex z(0.7391, side * std::pow(10.0, -3 + i / 12.0)), v = at(s, base, z);
            if (std::isfinite(std::abs(v))) { places.push_back(z); values.push_back(v); }
        }
        Background::spend(20000);
        Poles poles;
        poles.good = polesFrom(places, values, found);
        // The coefficients are integrals around each place. With the same value in two circles there is nothing else near,
        // and a false pole gives 0. The ones of a double pole appear as two that are very near
        std::vector<char> used(found.size());
        for (size_t i = 0; i < found.size(); i++) {
            if (used[i]) continue;
            Complex center = found[i];
            const double scale = 0.02 * (std::abs(center) + 0.05);
            int count = 1;
            for (size_t k = i + 1; k < found.size(); k++) if (!used[k] && std::abs(found[k] - found[i]) < scale) { used[k] = 1; center = (center * (double)count + found[k]) / (count + 1.0); count++; }
            double usual = 0;
            const auto around = [&](Complex p, double r) {
                Pole out{p, {}};
                usual = 0;
                for (int k = 0; k < 48; k++) { const Complex turn = std::polar(r, 2 * PI * (k + 0.5) / 48); Complex v = at(s, base, p + turn) / 48.0; usual += std::abs(v); for (Complex& c : out.c) { v *= turn; c += v; } }
                return out;
            };
            bool known = false;
            for (double r = 4 * scale; r > scale / 20 && !known; r /= 3) {
                Pole a = around(center, r);
                const Pole b = around(center, r / 2);
                double size = 0, error = 0, weight = 1;
                for (int k = 0; k < 6; k++, weight /= r) { size = std::max(size, std::abs(b.c[k]) * weight); error = std::max(error, std::abs(a.c[k] - b.c[k]) * weight); }
                if (known = size * 2 / r < 1e-9 * usual; known) break;
                if (!(error <= 1e-9 * size)) continue;
                known = true;
                if (std::abs(b.c[0]) > 0 && std::abs(b.c[1]) < 1e-3 * r * std::abs(b.c[0])) a = around(center + b.c[1] / b.c[0], r);        // a simple one is at its center
                double most = 0;
                weight = 1;
                for (int k = 0; k < 6; k++, weight /= r) most = std::max(most, std::abs(a.c[k]) * weight);
                weight = 1;
                for (int k = 0; k < 6; k++, weight /= r) if (std::abs(a.c[k]) * weight < 1e-12 * most) a.c[k] = 0;
                poles.list.push_back(a);
            }
            if (!known) poles.others.push_back(center);
        }
        std::lock_guard<std::mutex> lock(mutex);
        if (all.size() < 32) all.push_back({key, poles}); else all[next++ % 32] = {key, poles};
        return poles;
    }

    // The inverse transform of Laplace. The integral of Bromwich goes around the singularities with the contour of Talbot
    // that Weideman made better: the error is divided by 3.89 with each point. L. N. Trefethen, J. A. C. Weideman and
    // T. Schmelzer, "Talbot quadratures and rational approximations", BIT 46, 2006.
    // The poles of a fast wave, or of something that grows, stay out of the contour and nothing in the result shows it.
    // So these ones are taken out first: c/(s - p) is c e^(pt).
    // With jumps the contour does not work, and the integral over a straight line does. J. Abate and W. Whitt,
    // "Numerical inversion of Laplace transforms of probability distributions", ORSA J. Computing 7, 1995
    Value talbot(const Step& s, Value* base) {
        const Value when = run(*s.args[0], base);
        const double t = when.re;
        if (std::isnan(t) || (when.complex && std::fabs(when.im) > 1e-12)) return NOT_A_NUMBER;
        if (t <= 0) return 0.0;
        const Complex test = at(s, base, Complex(1.3, 0.7) / t), mirror = at(s, base, Complex(1.3, -0.7) / t);
        const bool real = std::abs(std::conj(test) - mirror) <= 1e-12 * std::abs(test);
        const Poles poles = polesOf(s, base);
        std::vector<Pole> out;
        Complex waves = 0;
        const auto far = [&](Complex p) { return std::fabs(p.imag()) * t > 3 || p.real() * t > 0.5; };       // from the inside of the contour
        for (const Pole& p : poles.list) if (far(p.place)) { out.push_back(p); waves += p.wave(t); }
        double size = 0;
        const auto contour = [&](int n) {
            Complex sum = 0;
            size = 0;
            for (int k = 0; k < n; k++) {
                const double angle = (2 * k + 1 - n) * PI / n;
                if (real && angle < 0) continue;
                const double d = std::sin(0.6407 * angle), c = std::cos(0.6407 * angle) / d;
                const Complex z = (double)n * Complex(0.5017 * angle * c - 0.6122, 0.2645 * angle);
                const Complex slope = (double)n * Complex(0.5017 * c - 0.5017 * 0.6407 * angle / (d * d), 0.2645);
                Complex f = at(s, base, z / t);
                for (const Pole& p : out) f -= p.at(z / t);
                const Complex term = std::exp(z) * slope * f;
                sum += term; size += std::abs(term);
            }
            sum /= Complex(0, n * t); size /= n * t;
            return (real ? Complex(2 * sum.real()) : sum) + (real ? Complex(waves.real()) : waves);
        };
        const auto answer = [&](Complex v) { return real ? Value(v.real()) : fromComplex(v); };
        Background::spend(100);
        const Complex v = contour(40), other = contour(28);
        const bool good = poles.good && std::none_of(poles.others.begin(), poles.others.end(), far) && std::abs(v - other) <= 1e-7 * std::abs(v) + 1e-9 * std::min(size, 1.0);
        // Almost 0 is also what a contour gives when it leaves out all of a function, so this one needs the other way
        const bool nothing = std::abs(v) < 1e-6 * size;
        if (good && !nothing) return answer(v);
        // F over a line at the right of everything
        double right = 0;
        for (const Pole& p : poles.list) right = std::max(right, p.place.real());
        const auto line = [&](int terms) {             // e^(A/2)/(2t) (F(A/2t) + 2 sum of (-1)^k re F((A + 2 pi j k)/2t)), and the means of the last sums
            const double A = 18.4;
            const auto f = [&](double k) { return at(s, base, right + Complex(A, 2 * PI * k) / (2 * t)); };
            const auto part = [&](int k) { return real ? Complex(2 * f(k).real()) : f(k) + f(-k); };
            Complex sum = f(0), mean = 0;
            for (int k = 1; k <= terms; k++) sum += (k % 2 ? -1.0 : 1.0) * part(k);
            double weight = 1.0 / 2048;
            for (int k = 0; k <= 11; k++) {
                mean += weight * sum;
                weight *= (11.0 - k) / (k + 1);
                sum += ((terms + k + 1) % 2 ? -1.0 : 1.0) * part(terms + k + 1);
            }
            return std::exp(A / 2 + right * t) / (2 * t) * mean;
        };
        Background::spend(1500);
        const Complex first = line(300), second = line(500);
        if (good && std::abs(second) < 1e-6 * size) return answer(v);
        // The line has six digits. A contour with more points has more, when the line says that nothing was left out of it
        Background::spend(200);
        const Complex wide = contour(80), narrow = contour(60);
        if (std::abs(wide - narrow) <= 1e-8 * std::abs(wide) && std::abs(wide - second) <= 1e-5 * std::abs(second) + 2 * std::abs(first - second)) return answer(wide);
        return std::abs(first - second) <= 1e-3 * (std::abs(second) + 1e-3) ? answer(second) : Value(NOT_A_NUMBER);
    }

    // The integral around a point, with a smaller circle each time until two of them give the same: no other pole is between them.
    // The trapezoidal rule converges as fast as a power here. L. N. Trefethen and J. A. C. Weideman, SIAM Review 56, 2014
    Value residue(const Step& s, Value* base) {
        const Complex center = toComplex(run(*s.args[0], base));
        if (std::isnan(center.real())) return NOT_A_NUMBER;
        const auto circle = [&](double r) {
            Complex sum = 0;
            for (int k = 0; k < 64; k++) { const Complex turn = std::polar(r, 2 * PI * (k + 0.5) / 64); sum += at(s, base, center + turn) * turn; }
            return sum / 64.0;
        };
        Background::spend(500);
        Complex before = circle(1.0);
        for (double r = 0.6; r > 0.004; r *= 0.6) {
            const Complex now = circle(r);
            if (std::abs(now - before) <= 1e-10 * (1 + std::abs(now))) return std::fabs(now.imag()) < 1e-13 * (1 + std::abs(now)) ? Value(now.real()) : fromComplex(now);
            before = now;
        }
        return NOT_A_NUMBER;
    }

    Value integral(const Step& s, Value* base) {
        if (s.args.size() > 3) {                   // the formula, except where it is 0/0
            const Value v = run(*s.args[3], base);
            if (std::isfinite(v.re) && std::isfinite(v.im)) return v;
        }
        const double from = limit(*s.args[0], base), to = limit(*s.args[1], base);
        std::vector<double> key{from, to};
        bool many = false;                         // other coefficients of the same series were calculated
        for (const size_t slot : s.locals) key.insert(key.end(), {base[slot].re, base[slot].im, (double)base[slot].complex});
        {
            std::lock_guard<std::mutex> lock(s.known->mutex);
            const auto it = s.known->values.find(key);
            if (it != s.known->values.end()) return it->second;
            many = s.known->coefficients && s.known->values.size() >= 3 && std::isfinite(from) && std::isfinite(to) && from != to;
        }
        Value v;
        if (!many || !coefficient(s, from, to, base, v)) v = integrate(s, from, to, base);
        std::lock_guard<std::mutex> lock(s.known->mutex);
        if (s.known->values.size() > 20000) s.known->values.clear();
        return s.known->values[key] = v;
    }

    Value integrate(const Step& s, double from, double to, Value* base) {
        if (std::isnan(from) || std::isnan(to)) return NOT_A_NUMBER;
        if (Value v; s.known->nested && std::isfinite(from) && std::isfinite(to) && several(s, from, to, base, v)) return v;
        if (std::isfinite(from) && std::isfinite(to)) return pieces(s, from, to, base, 0);
        if (from == to) return 0.0;
        if (from > to) return arithmetic('-', 0.0, integrate(s, to, from, base));
        // First with a change of variable that brings infinity here. In the end, t f(t) must go to 0
        bool good = false;
        const auto ends = [&](double size) {
            const auto largest = [&](int side, double far) {
                double most = 0;
                for (const double t : {far, 1.3 * far, 1.7 * far}) {
                    base[s.slot] = side * t;
                    const Value v = run(*s.args[2], base);
                    most = std::max(most, std::hypot(v.re, v.im) * t);
                }
                return most;
            };
            for (const int side : {1, -1}) {
                if (std::isfinite(side > 0 ? to : from)) continue;
                const double end = largest(side, 1e12);
                if (end > 1e-5 * size && end > 0.1 * largest(side, 1e6)) return false;
            }
            return true;
        };
        const auto finish = [&](const Value& v) { return ends(std::hypot(v.re, v.im)); };
        const Value direct = pieces(s, from, to, base, 120, &good);
        if (good && finish(direct)) return direct;
        // A wave that decreases slowly, such as sin(t)/t: the integrals of its halves are a sequence that changes its
        // sign, and Wynn's epsilon algorithm finds where it goes. See Weniger, "Nonlinear sequence transformations", 1989
        double speed = 0;
        bool straight = true;
        for (const StepPtr& w : s.waves) {
            double at[3];
            for (int i = 0; i < 3; i++) { base[s.slot] = 1.0 + i; at[i] = run(*w, base).re; }
            const double slope = std::fabs(at[1] - at[0]);
            if (std::isfinite(at[2]) && std::fabs(at[2] - 2 * at[1] + at[0]) < 1e-9 * (1 + slope)) speed += slope;
            else straight = false;
        }
        const bool bent = !straight && s.waves.size() == 1;        // cos(t^2): each half is shorter than the one before it
        if (speed < 1e-6 && !bent) { const Value v = pieces(s, from, to, base, 0, &good); return good && finish(v) ? v : NOT_A_NUMBER; }
        const double middle = std::isfinite(from) ? from : std::isfinite(to) ? to : 0;
        Complex total = 0;
        bool complex = false;
        for (const int side : {1, -1}) {
            if (std::isfinite(side > 0 ? to : from)) continue;
            Complex sum = 0, best = 0;
            std::vector<Complex> table;                // the last diagonal of the algorithm
            double change = INFINITY, size = 0;
            int calm = 0;
            const double h = PI / speed;
            std::vector<double> halves;
            double reached = middle, step = 1;
            const auto phase = [&](double t) { base[s.slot] = t; return run(*s.waves[0], base).re; };
            for (int k = 0; k < 80 && calm < 2; k++) {
                const double a = reached;
                double b = middle + side * (k + 1) * h;
                if (bent) {
                    const double start = phase(a);
                    double low = 0, high = step;
                    for (int i = 0; i < 60 && !(std::fabs(phase(a + side * high) - start) >= PI); i++) { low = high; high *= 2; }
                    for (int i = 0; i < 50; i++) { const double m = 0.5 * (low + high); (std::fabs(phase(a + side * m) - start) >= PI ? high : low) = m; }
                    b = a + side * high;
                    step = high;
                }
                reached = b;
                const Value piece = pieces(s, std::min(a, b), std::max(a, b), base, 0);
                if (!std::isfinite(piece.re) || !std::isfinite(piece.im)) return NOT_A_NUMBER;
                complex = complex || piece.complex;
                halves.push_back(std::hypot(piece.re, piece.im));
                sum += toComplex(piece);
                size = std::max(size, std::abs(sum));
                std::vector<Complex> next{sum};
                for (size_t i = 0; i < table.size(); i++) {
                    const Complex d = next[i] - table[i];
                    if (std::abs(d) < 1e-300) break;
                    next.push_back((i ? table[i - 1] : 0.0) + 1.0 / d);
                }
                if (next.size() < table.size() + 1 && next.size() % 2 == 0) next.pop_back();
                const Complex now = next[(next.size() - 1) / 2 * 2];
                change = std::abs(now - best);
                best = now;
                calm = k > 3 && change <= 1e-11 * (size + 1e-300) ? calm + 1 : 0;
                table = std::move(next);
            }
            // The halves of a wave that does not decrease, such as sin(t), have no integral
            const auto half = halves.begin() + halves.size() / 2;
            const double before = *std::max_element(halves.begin(), half), after = *std::max_element(half, halves.end());
            if (after > 1e-9 * size && after > 0.99 * before) return NOT_A_NUMBER;
            if (!(change <= 1e-7 * size) && size > 0) {
                // sin(t)^2/t^2 has always the same sign. The sums up to 1, 2, 4... whole periods are the sequence
                if (bent) return NOT_A_NUMBER;
                sum = best = 0;
                table.clear();
                change = INFINITY;
                double a = middle;
                for (int k = 0; k < 11 && !(change <= 1e-9 * std::abs(best)); k++) {
                    const double b = middle + side * 2 * h * std::pow(2.0, k);
                    const Value piece = pieces(s, std::min(a, b), std::max(a, b), base, 0);
                    a = b;
                    sum += toComplex(piece);
                    std::vector<Complex> next{sum};
                    for (size_t i = 0; i < table.size(); i++) next.push_back((i ? table[i - 1] : 0.0) + 1.0 / (next[i] - table[i]));
                    const Complex now = next[(next.size() - 1) / 2 * 2];
                    change = std::abs(now - best);
                    best = now;
                    table = std::move(next);
                }
                if (!(change <= 1e-6 * std::abs(best)) || !ends(std::abs(best))) return NOT_A_NUMBER;
            }
            total += best;
        }
        return complex ? Value(total.real(), total.imag()) : Value(total.real());
    }

    // Adaptive Gauss-Kronrod: divides the pieces with the largest error, such as those with a jump.
    // most: number of pieces, or 0. good: the error is small
    Value pieces(const Step& s, double from, double to, Value* base, size_t most, bool* good = nullptr) {
        // u goes from 0 to 1, or from -1 to 1, when a limit is infinite
        const int mode = std::isfinite(from) ? (std::isfinite(to) ? 0 : 1) : std::isfinite(to) ? 2 : 3;
        const double corner = mode == 1 ? from : to;
        if (mode) { from = mode == 3 ? -1 : 0; to = 1; }
        const auto place = [&](double u, double& weight) {
            if (mode == 0) { weight = 1; return u; }
            if (mode == 3) { const double d = (1 - u) * (1 + u); weight = (1 + u * u) / (d * d); return u / d; }
            weight = 1 / ((1 - u) * (1 - u));
            return mode == 1 ? corner + u / (1 - u) : corner - u / (1 - u);
        };
        static const double X[8] = {0.9914553711208126, 0.9491079123427585, 0.8648644233597691, 0.7415311855993944,
                                    0.5860872354676911, 0.4058451513773972, 0.2077849550078985, 0};
        static const double K[8] = {0.0229353220105292, 0.0630920926299786, 0.1047900103222502, 0.1406532597155259,
                                    0.1690047266392679, 0.1903505780647854, 0.2044329400752989, 0.2094821410847278};
        static const double G[4] = {0.1294849661688697, 0.2797053914892767, 0.3818300505051189, 0.4179591836734694};
        struct Part {
            double a, b, error, size; Complex value;
            bool operator<(const Part& other) const { return error < other.error; }
        };
        bool complex = false;
        const Tape* tape = s.known->tape.get();
        for (const size_t slot : s.locals) if (base[slot].complex) tape = nullptr;
        std::vector<double> inputs(tape ? (s.locals.size() + 1) * Tape::BLOCK : 0);
        std::vector<const double*> places;
        if (tape) for (size_t i = 0; i <= s.locals.size(); i++) {
            if (i < s.locals.size()) std::fill_n(&inputs[i * Tape::BLOCK], Tape::BLOCK, base[s.locals[i]].re);
            places.push_back(&inputs[i * Tape::BLOCK]);
        }
        double real[Tape::BLOCK], imag[Tape::BLOCK];
        // Several pieces together, 15 points in each one
        auto calculate = [&](Part* list, int count) {
            double where[Tape::BLOCK], weight[Tape::BLOCK];
            for (int p = 0, i = 0; p < count; p++) {
                const double c = 0.5 * (list[p].a + list[p].b), h = 0.5 * (list[p].b - list[p].a);
                for (int k = 0; k < 15; k++, i++) where[i] = place(k < 8 ? c - h * X[k] : c + h * X[14 - k], weight[i]);
            }
            bool fast = tape != nullptr;
            if (fast) {
                std::copy(where, where + 15 * count, &inputs[s.locals.size() * Tape::BLOCK]);
                fast = tape->run(places.data(), 15 * count, real, imag);
                if (fast) { complex = complex || tape->complex(); Background::spend(count * (long)tape->size() + 1); }
                else tape = nullptr;               // it left its domain, and that needs complex numbers
            }
            for (int p = 0; p < count; p++) {
                Part& part = list[p];
                const double h = 0.5 * (part.b - part.a);
                Complex kronrod = 0, gauss = 0;
                double size = 0;
                for (int k = 0; k < 15; k++) {
                    const int i = k < 8 ? k : 14 - k;
                    Complex v;
                    const double t = where[15 * p + k];
                    if (fast) v = {real[15 * p + k], tape->complex() ? imag[15 * p + k] : 0};
                    if (!fast || (tape->usesFormulas() && !(std::isfinite(v.real()) && std::isfinite(v.imag())))) {
                        base[s.slot] = t;
                        const Value one = run(*s.args[2], base);
                        complex = complex || one.complex;
                        v = toComplex(one);
                    }
                    if (mode) {                        // far away, infinity by 0 is 0
                        v *= weight[15 * p + k];
                        if (std::fabs(t) > 300 && !(std::isfinite(v.real()) && std::isfinite(v.imag()))) v = 0;
                    }
                    kronrod += K[i] * v;
                    if (i % 2) gauss += G[i / 2] * v;
                    size += K[i] * std::abs(v);
                }
                // Difference between both rules, corrected as in QUADPACK because Kronrod is much better
                double error = std::abs(kronrod - gauss);
                if (size > 0) error = std::min(error, size * std::pow(200 * error / size, 1.5));
                part.error = error * std::fabs(h); part.size = std::fabs(size * h); part.value = kronrod * h;
            }
        };
        std::priority_queue<Part> parts;
        Complex total = 0;
        double error = 0, size = 0;
        auto add = [&](const Part& p, double sign) { total += sign * p.value; error += sign * p.error; size += sign * p.size; };
        const int START = 16;
        Part first[START];
        for (int i = 0; i < START; i++) first[i] = {from + (to - from) * i / START, from + (to - from) * (i + 1) / START, 0, 0, 0};
        calculate(first, START);
        for (const Part& p : first) { add(p, 1); parts.push(p); }
        while (error > 1e-9 * size && parts.size() < (most ? most : 600)) {
            const Part p = parts.top();
            const double middle = 0.5 * (p.a + p.b);
            if (middle == p.a || middle == p.b) break;
            parts.pop();
            add(p, -1);
            Part halves[2] = {{p.a, middle, 0, 0, 0}, {middle, p.b, 0, 0, 0}};
            calculate(halves, 2);
            for (const Part& half : halves) { add(half, 1); parts.push(half); }
        }
        if (good) *good = error <= 1e-7 * size && std::isfinite(size);
        // What is left after two halves cancel is rounding: without this, arg(0) would be random
        double re = total.real(), im = total.imag();
        if (std::fabs(re) < 1e-9 * size) re = 0;
        if (std::fabs(im) < 1e-9 * size) im = 0;
        return complex ? Value(re, im) : Value(re);
    }
};

} // namespace

Value compute(const NodePtr& node, const Values& values, const Functions& functions) {
    return Evaluator(values, functions).eval(node);
}

void computeMany(const NodePtr& node, const std::string& name, const double* values, int count, const Values& constants, const Functions& functions, Value* results) {
    Evaluator evaluator(constants, functions);
    for (int i = 0; i < count; i++) results[i] = evaluator.eval(node, name, values[i]);
}

void computeMany(const NodePtr& node, const std::vector<std::string>& names, const double* const* inputs, int count, const Values& constants, const Functions& functions, Value* results) {
    Evaluator evaluator(constants, functions);
    std::vector<double> point(names.size());
    for (int i = 0; i < count; i++) {
        for (size_t k = 0; k < names.size(); k++) point[k] = inputs[k][i];
        results[i] = evaluator.eval(node, names, point.data());
    }
}

std::string contentOf(const NodePtr& node, const Values& constants, const Functions& functions) { return content(node, constants, functions, {}) + (factsNow() ? factsNow()->text : ""); }

double evaluate(const NodePtr& node, const Values& values, const Functions& functions) {
    try {
        const Value v = compute(node, values, functions);
        return onlyReal(v, "");
    } catch (const ExpressionError&) {
        return NOT_A_NUMBER;
    } catch (const TooHeavy&) {
        return NOT_A_NUMBER;
    }
}

// ------------------------------------------------------------ Graphics card

namespace {

class Emitter {
public:
    // Partial: complex only because a real function left its domain, such as sqrt(x) with x < 0
    enum Type { Real, Partial, Full };
    struct Code { std::string text; Type type = Real; double terms = 0; bool complex() const { return type != Real; } };
    struct Local { Type type = Real; bool integer = false; };
    using Locals = std::map<std::string, Local>;

    Emitter(const Values& constants, const Functions& functions, const MathOptions& options)
        : constants_(constants), functions_(functions), options_(options), evaluator_(constants, functions) {}

    std::set<std::string> uniforms;
    std::string prototypes, bodies;
    std::vector<std::vector<float>> tables;
    double reach = 0;
    bool usesReach = false, onlyGraphics = false;

    Code emit(const NodePtr& n, const Locals& locals) {
        Code table;
        if (calculated(n, locals, table)) return table;
        if ((n->type == Node::Type::Binary || n->type == Node::Type::Call) && onlyNumbers(*n)) {       // the processor has more digits
            try { const Value v = compute(n, {}, {}); if (!v.complex && std::isfinite(v.re) && std::fabs(v.re) < 3e38) return {v.re < 0 ? "(" + literal(v.re) + ")" : literal(v.re)}; } catch (const ExpressionError&) {}
        }
        switch (n->type) {
        case Node::Type::Number: return {literal(n->value)};
        case Node::Type::Imaginary: return {"vec2(0.0, 1.0)", Full};
        case Node::Type::Theorem: return emit(n->args[0], locals);
        case Node::Type::Numeric: throw NeedsProcessor("This operation with a matrix cannot be used in an equation in 3D nor in a color");
        case Node::Type::Derivative: case Node::Type::Antiderivative: case Node::Type::Matrix: case Node::Type::Operation: case Node::Type::Reference: throw ExpressionError("A vector or a matrix cannot be used here");
        case Node::Type::Variable: {
            const auto it = locals.find(n->name);
            if (it != locals.end()) return {"v_" + n->name, it->second.type};
            uniforms.insert(n->name);
            const auto constant = constants_.find(n->name);
            return {"u_" + n->name, constant != constants_.end() && constant->second.complex ? Full : Real};
        }
        case Node::Type::Negate: {
            const Code a = emit(n->args[0], locals);
            return {"(-" + a.text + ")", a.type, a.terms};
        }
        case Node::Type::Binary: return arithmetic(*n, locals);
        case Node::Type::Call: return call(*n, locals);
        case Node::Type::UserCall: return userCall(*n, locals);
        case Node::Type::Loop: return loop(*n, locals);
        case Node::Type::Compare: {                      // it is a bool, only used in Choose
            const Code a = emit(n->args[0], locals), b = emit(n->args[1], locals);
            const double terms = a.terms + b.terms;
            if (n->op == '&') return {"(" + a.text + " && " + b.text + ")", Real, terms};
            const char* op = n->op == 'L' ? " <= " : n->op == 'G' ? " >= " : n->op == '=' ? " == " : n->op == '<' ? " < " : " > ";
            const std::string error = "A condition inside { }";
            return {"(" + onlyReal(a, error).text + op + onlyReal(b, error).text + ")", Real, terms};
        }
        case Node::Type::Choose: {
            const Code c = emit(n->args[0], locals), a = emit(n->args[1], locals), b = emit(n->args[2], locals);
            const Type type = std::max(a.type, b.type);
            auto text = [&](const Code& v) { return type == Real ? v.text : asComplex(v); };
            return {"(" + c.text + " ? " + text(a) + " : " + text(b) + ")", type, c.terms + a.terms + b.terms};
        }
        }
        return {"0.0"};
    }

private:
    const Values& constants_;
    const Functions& functions_;
    const MathOptions& options_;
    Evaluator evaluator_;
    std::map<std::string, Code> instances_;              // functions already written, for each type of values
    struct Index { std::string name; double first; int count; };
    std::vector<Index> indices_;                         // sums around with limits that do not depend on x
    int loops_ = 0;

    static bool onlyNumbers(const Node& n) {
        if (n.type != Node::Type::Binary && n.type != Node::Type::Call && n.type != Node::Type::Negate) return n.type == Node::Type::Number;
        return std::all_of(n.args.begin(), n.args.end(), [](const NodePtr& a) { return onlyNumbers(*a); });
    }
    static std::string literal(double value) {
        if (std::isnan(value)) return "m_nan()";
        char text[64];
        // Numbers larger than a GPU float would not compile
        std::snprintf(text, sizeof text, "%.9g", std::min(value, 3e38));
        std::string s = text;
        if (s.find_first_of(".e") == std::string::npos) s += ".0";
        return s;
    }
    static std::string asComplex(const Code& c) { return c.complex() ? c.text : "vec2(" + c.text + ", 0.0)"; }
    static const char* typeName(Type type) { return type != Real ? "vec2" : "float"; }

    static bool integer(const NodePtr& n, const Locals& locals) {
        if (n->type == Node::Type::Number) return isInteger(n->value);
        if (n->type == Node::Type::Variable) { const auto it = locals.find(n->name); return it != locals.end() && it->second.integer; }
        if (n->type == Node::Type::Negate || (n->type == Node::Type::Binary && std::strchr("+-*", n->op)))
            return std::all_of(n->args.begin(), n->args.end(), [&](const NodePtr& a) { return integer(a, locals); });
        return false;
    }

    // True when the value is surely real and not negative, so its root needs no complex numbers
    bool notNegative(const NodePtr& n, const Locals& locals) const {
        auto both = [&] { return notNegative(n->args[0], locals) && notNegative(n->args[1], locals); };
        switch (n->type) {
        case Node::Type::Number: return n->value >= 0;
        case Node::Type::Variable: {
            const auto it = constants_.find(n->name);
            return !locals.count(n->name) && it != constants_.end() && !it->second.complex && it->second.re >= 0;
        }
        case Node::Type::Binary:
            if (n->op == '^') {
                const NodePtr& power = n->args[1];
                if (notNegative(n->args[0], locals)) return true;
                return power->type == Node::Type::Number && isInteger(power->value / 2);
            }
            return n->op != '-' && both();
        case Node::Type::Call: return n->name == "abs";
        default: return false;
        }
    }

    bool hasLoop(const NodePtr& n) const {
        if (n->type == Node::Type::Loop) return true;
        if (n->type == Node::Type::UserCall) {
            const auto f = functions_.find(n->name);
            if (f != functions_.end() && f->second.body && hasLoop(f->second.body)) return true;
        }
        return std::any_of(n->args.begin(), n->args.end(), [&](const NodePtr& a) { return hasLoop(a); });
    }

    // Sums and integrals that only depend on constants, or also on the index of one sum
    bool calculated(const NodePtr& n, const Locals& locals, Code& out) {
        if (n->type == Node::Type::Number || n->type == Node::Type::Variable || !hasLoop(n)) return false;
        std::set<std::string> names;
        collectVariables(n, names);
        std::string local;
        for (const std::string& name : names)
            if (locals.count(name)) { if (!local.empty()) return false; local = name; }
        Index index{"", 0, 1};
        if (!local.empty()) {
            const auto it = std::find_if(indices_.rbegin(), indices_.rend(), [&](const Index& i) { return i.name == local; });
            if (it == indices_.rend() || it->count < 0) return false;
            index = *it;
        }
        std::vector<float> row{(float)index.first, 0};
        std::vector<Value> values(index.count);
        const int groups = index.count < 8 ? 1 : std::min(16, index.count / 4);
        parallelFor(groups, [&](int g) {
            if (groups == 1) { for (int k = 0; k < index.count; k++) values[k] = evaluator_.eval(n, local, index.first + k); return; }
            Evaluator own(constants_, functions_);
            for (int k = g; k < index.count; k += groups) values[k] = own.eval(n, local, index.first + k);
        });
        for (const Value& v : values) {
            if (v.complex && v.im != 0) out.type = Full;
            row.push_back((float)v.re);
            row.push_back((float)v.im);
        }
        out.text = "m_table(" + std::to_string(tables.size()) + ", " + (local.empty() ? "0.0" : "v_" + local) + ")" + (out.complex() ? "" : ".x");
        tables.push_back(row);
        return true;
    }

    Code arithmetic(const Node& n, const Locals& locals) {
        const Code a = emit(n.args[0], locals), b = emit(n.args[1], locals);
        const double terms = a.terms + b.terms;
        const Type type = std::max(a.type, b.type);
        const NodePtr &base = n.args[0], &power = n.args[1];
        if (n.op == '^') {
            if (base->type == Node::Type::Number && base->value == E)
                return {(b.complex() ? "c_exp(" : "exp(") + b.text + ")", type, terms};
            const bool small = power->type == Node::Type::Number && isInteger(power->value) && power->value >= 1 && power->value <= 4;
            if (type == Real && small) return {"m_pow" + std::to_string((int)power->value) + "(" + a.text + ")", Real, terms};
            if (type == Real) {
                const bool real = integer(power, locals) || notNegative(base, locals);
                return {(real ? "m_pow(" : "r_pow(") + a.text + ", " + b.text + ")", real ? Real : Partial, terms};
            }
            if (small && power->value == 2) return {"c_square(" + a.text + ")", type, terms};
            return {"c_pow(" + asComplex(a) + ", " + b.text + ")", type, terms};
        }
        if (n.op == '*' && a.complex() && b.complex()) return {"c_mul(" + a.text + ", " + b.text + ")", type, terms};
        if (n.op == '/' && b.complex()) return {"c_div(" + asComplex(a) + ", " + b.text + ")", type, terms};
        if ((n.op == '+' || n.op == '-') && type != Real) return {"(" + asComplex(a) + " " + n.op + " " + asComplex(b) + ")", type, terms};
        return {"(" + a.text + " " + n.op + " " + b.text + ")", type, terms};
    }

    // For the functions that only accept real numbers
    static Code onlyReal(const Code& a, const std::string& function) {
        if (a.type == Full) throw ExpressionError(function + " does not accept complex numbers");
        return a.type == Real ? a : Code{"c_real(" + a.text + ")", Real, a.terms};
    }

    Code call(const Node& n, const Locals& locals) {
        const Builtin& b = BUILTINS[n.builtin];
        if (!*b.glsl) throw NeedsProcessor(n.name + " cannot be used in an equation in 3D nor in a color");
        const Code first = emit(n.args[0], locals);
        if (n.args.size() == 2) {
            const Code second = emit(n.args[1], locals);
            const double terms = first.terms + second.terms;
            if (n.name == "log" && (first.complex() || second.complex() || !notNegative(n.args[0], locals) || !notNegative(n.args[1], locals)))
                return {"c_div(c_ln(" + asComplex(first) + "), c_ln(" + asComplex(second) + "))", std::max({first.type, second.type, Partial}), terms};
            return {b.glsl + ("(" + onlyReal(first, n.name).text) + ", " + onlyReal(second, n.name).text + ")", Real, terms};
        }
        if (!first.complex()) {
            const bool root = n.name == "sqrt" || n.name == "ln" || n.name == "log";
            const bool arc = n.name == "asin" || n.name == "arcsin" || n.name == "acos" || n.name == "arccos" || !std::strcmp(b.glsl, "m_acosh") || !std::strcmp(b.glsl, "m_atanh");
            if (arc || (root && !notNegative(n.args[0], locals))) return {b.glslComplex + ("(vec2(" + first.text + ", 0.0))"), Partial, first.terms};
        }
        if (!b.glslComplex && b.complex && first.type == Full) throw NeedsProcessor(n.name + " of a complex number cannot be used in an equation in 3D nor in a color");
        if (!b.glslComplex) return {b.glsl + ("(" + onlyReal(first, n.name).text + ")"), Real, first.terms};
        return {(first.complex() ? b.glslComplex : b.glsl) + ("(" + first.text + ")"), b.realResult ? Real : first.type, first.terms};
    }

    void define(const std::string& header, const std::string& body) {
        prototypes += header + ";\n";
        bodies += header + " { " + body + " }\n";
    }

    Code userCall(const Node& n, const Locals& locals) {
        const UserFunction& f = functions_.at(n.name);
        std::string name = "f_" + n.name, values, params, types;
        double terms = 0;
        Locals inner;
        for (size_t i = 0; i < n.args.size(); i++) {
            const Code a = emit(n.args[i], locals);
            terms += a.terms;
            const bool whole = a.type == Real && integer(n.args[i], locals);
            inner[f.params[i]] = {a.type, whole};
            types += whole ? 'i' : "rpc"[a.type];
            values += (i ? ", " : "") + a.text;
            params += (i ? ", " : "") + std::string(typeName(a.type)) + " v_" + f.params[i];
        }
        if (types.find_first_not_of('r') != std::string::npos) name += "_" + types;
        auto instance = instances_.find(name);
        if (instance == instances_.end()) {
            std::vector<Index> outside;
            outside.swap(indices_);                      // the function does not see the sums around the call
            const Code body = emit(f.body, inner);
            outside.swap(indices_);
            define(std::string(typeName(body.type)) + " " + name + "(" + params + ")", "return " + body.text + ";");
            instance = instances_.emplace(name, body).first;
        }
        return {name + "(" + values + ")", instance->second.type, terms + instance->second.terms};
    }

    // An integral such as int_0^x sin(t^2) dt, where only the limits depend on x, is the difference
    // of two values of its antiderivative. The table has it, and its slope, at CELLS + 1 points,
    // and between them the graphics card uses a cubic. False when that is not possible.
    static const int CELLS = 4096;
    bool antiderivative(const Node& n, const Locals& locals) {
        if (reach <= 0 || infinite(n.args[0]) || infinite(n.args[1])) return false;
        std::set<std::string> names;
        collectVariables(n.args[2], names);
        names.erase(n.name);
        for (const std::string& name : names) if (locals.count(name)) return false;
        // Where the limits can be
        std::vector<std::string> inputs;
        for (const auto& [name, local] : locals) { if (local.type != Real) return false; inputs.push_back(name); }
        const std::vector<Interval> visible(inputs.size(), Interval{-reach, reach});
        double low = INFINITY, high = -INFINITY, start = 0;
        for (int i = 0; i < 2; i++) {
            const auto limit = Tape::build(n.args[i], constants_, functions_, inputs);
            if (!limit || limit->complex()) return false;
            const Interval v = limit->run(visible.data());
            low = std::min(low, v.low); high = std::max(high, v.high);
            if (i == 0 && v.high - v.low < 1e-5 * (1 + std::fabs(v.low))) start = 0.5 * (v.low + v.high);
        }
        low = std::max(low, -16 * reach); high = std::min(high, 16 * reach);
        if (!(low < high)) return false;
        const auto tape = Tape::build(n.args[2], constants_, functions_, {n.name});
        if (!tape || tape->complex()) return false;

        // Five points of Gauss-Legendre in each cell, and the ones between cells
        static const double X[5] = {-0.9061798459386640, -0.5384693101056831, 0, 0.5384693101056831, 0.9061798459386640};
        static const double W[5] = {0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665, 0.2369268850561891};
        const double h = (high - low) / CELLS;
        std::vector<double> slope(CELLS + 1), piece(CELLS, NOT_A_NUMBER), middle(CELLS);
        const int GROUP = 32;
        parallelFor(CELLS / GROUP, [&](int g) {
            double t[Tape::BLOCK], v[Tape::BLOCK];
            const double* const input = t;
            auto cells = [&](int from, int count) {
                for (int c = 0; c < count; c++) {
                    t[6 * c] = low + (from + c) * h;
                    for (int k = 0; k < 5; k++) t[6 * c + 1 + k] = low + (from + c + 0.5 + 0.5 * X[k]) * h;
                }
                if (!tape->run(&input, 6 * count, v, nullptr)) return false;
                for (int c = 0; c < count; c++) {
                    double sum = 0;
                    for (int k = 0; k < 5; k++) sum += W[k] * v[6 * c + 1 + k];
                    slope[from + c] = v[6 * c]; middle[from + c] = v[6 * c + 3]; piece[from + c] = 0.5 * h * sum;
                }
                return true;
            };
            if (!cells(g * GROUP, GROUP)) for (int c = 0; c < GROUP; c++) if (!cells(g * GROUP + c, 1)) slope[g * GROUP + c] = NOT_A_NUMBER;
        });
        const double* const end = &high;
        if (!tape->run(&end, 1, &slope[CELLS], nullptr)) slope[CELLS] = NOT_A_NUMBER;

        // Where the cubic is not enough, such as a jump, the piece is calculated again with more care
        std::vector<int> difficult;
        double size = 0;
        for (const double p : piece) if (std::isfinite(p)) size += std::fabs(p);
        for (int c = 0; c < CELLS; c++) {
            const double cubic = 1.5 * piece[c] / h - 0.25 * (slope[c] + slope[c + 1]);
            if (std::isfinite(piece[c]) && std::fabs(cubic - middle[c]) * h * 0.15 > 1e-7 * size) difficult.push_back(c);
        }
        if (difficult.size() > CELLS / 16) return false;
        auto exact = std::make_shared<Node>(n);
        for (const int c : difficult) {
            for (int i = 0; i < 2; i++) {
                auto limit = std::make_shared<Node>();
                limit->value = low + (c + i) * h;
                exact->args[i] = limit;
            }
            const Value v = Evaluator(constants_, functions_).eval(std::make_shared<Node>(*exact));
            if (v.im == 0) piece[c] = v.re;
        }

        std::vector<double> total(CELLS + 1, NOT_A_NUMBER);
        const int from = std::clamp((int)std::floor((start - low) / h + 0.5), 0, CELLS);
        total[from] = 0;
        for (int c = from; c < CELLS && std::isfinite(piece[c]); c++) total[c + 1] = total[c] + piece[c];
        for (int c = from; c > 0 && std::isfinite(piece[c - 1]); c--) total[c - 1] = total[c] - piece[c - 1];
        std::vector<float> row{(float)low, (float)(1 / h)};
        for (int c = 0; c <= CELLS; c++) { row.push_back((float)total[c]); row.push_back((float)slope[c]); }
        tables.push_back(row);
        usesReach = true;
        return true;
    }

    static bool infinite(const NodePtr& n) { return n->type == Node::Type::Negate ? infinite(n->args[0]) : n->type == Node::Type::Number && std::isinf(n->value); }
    // The variable of an integral with infinite limits, and its weight, for u between 0 and 1 or -1 and 1
    static int modeOf(const Node& n) { return (infinite(n.args[1]) ? 1 : 0) + (infinite(n.args[0]) ? 2 : 0); }

    // How the graphics card does an integral that is not in a table: with its formula, or adding 5 points in each of some
    // pieces. It has numbers of 7 digits, so both ways are tried in many places of the graph with that precision, and the
    // fastest one that is good enough is used. When none is, the processor must draw the expression.
    struct Plan { int pieces = 40; bool formula = false; double cost = 0; };
    Plan choose(const Node& n, const Locals& locals) {
        // While a slider moves a little, the choice is the same
        std::string key = contentOf(std::make_shared<Node>(n), {}, functions_) + std::to_string(reach) + (onlyGraphics ? "g" : "");
        for (const auto& [name, local] : locals) key += "," + name + std::to_string(local.type) + std::to_string(local.integer);
        std::set<std::string> letters;
        for (const NodePtr& a : n.args) collectVariables(a, letters, &functions_);
        for (const std::string& l : letters) if (const auto c = constants_.find(l); c != constants_.end() && !locals.count(l))
            key += "," + l + std::to_string(c->second.re < 0) + std::to_string(c->second.re == 0 ? -999 : (int)std::floor(2 * std::log2(std::fabs(c->second.re))));
        static std::map<std::string, std::pair<Plan, std::string>> known;
        static std::mutex mutex;
        {
            std::lock_guard<std::mutex> lock(mutex);
            if (const auto it = known.find(key); it != known.end()) { if (!it->second.second.empty()) throw NeedsProcessor(it->second.second); return it->second.first; }
        }
        std::pair<Plan, std::string> result;
        try { result.first = test(n, locals); } catch (const NeedsProcessor& e) { result.second = e.what(); }
        std::lock_guard<std::mutex> lock(mutex);
        if (known.size() > 500) known.clear();
        known[key] = result;
        if (!result.second.empty()) throw NeedsProcessor(result.second);
        return result.first;
    }

    Plan test(const Node& n, const Locals& locals) {
        Plan plan;
        const NodePtr formula = n.args.size() > 3 ? n.args[3] : nullptr;
        std::set<std::string> names;
        for (const NodePtr& a : n.args) if (&a != &n.args[2]) collectVariables(a, names);
        std::set<std::string> inside;
        collectVariables(n.args[2], inside);
        inside.erase(n.name);
        names.insert(inside.begin(), inside.end());
        std::vector<std::string> inputs;
        std::vector<Index> ranges;
        for (const auto& [name, local] : locals) {
            if (!names.count(name)) continue;
            if (local.type != Real) return plan;
            inputs.push_back(name);
            Index range{"", 0, 0};
            if (local.integer) { range = {name, 1, 30}; for (const Index& i : indices_) if (i.name == name && i.count > 0) range = i; }
            ranges.push_back(range);
        }
        const int mode = modeOf(n), COUNT = 72;
        const double size = reach > 0 ? reach : 16;
        std::vector<std::vector<double>> places(inputs.size(), std::vector<double>(COUNT));
        unsigned int seed = 7;
        const auto random = [&] { seed = seed * 1664525u + 1013904223u; return seed / 4294967296.0; };
        for (int i = 0; i < COUNT; i++) for (size_t k = 0; k < inputs.size(); k++) {
            const double u = 2 * random() - 1;
            if (ranges[k].count > 0) places[k][i] = ranges[k].first + std::floor((0.5 + 0.5 * u) * 0.9999 * ranges[k].count);
            // Everywhere, near 0, and in one axis
            else places[k][i] = i < COUNT / 2 ? size * u : i < COUNT - 12 || i % inputs.size() == k ? (u < 0 ? -1 : 1) * size * std::pow(2.0, -13 * std::fabs(u)) : 0.013 * size;
        }
        std::vector<const double*> pointers;
        for (const auto& p : places) pointers.push_back(p.data());
        const auto low = Tape::build(n.args[0], constants_, functions_, inputs), high = Tape::build(n.args[1], constants_, functions_, inputs);
        inputs.push_back(n.name);
        const auto body = Tape::build(n.args[2], constants_, functions_, inputs);
        inputs.pop_back();
        const auto exact = formula ? Tape::build(formula, constants_, functions_, inputs) : nullptr;
        if (!body || !low || !high || low->complex() || high->complex()) {
            // Another integral is inside, or something that only the processor does
            if (exact || onlyGraphics) { plan.formula = exact != nullptr; return plan; }
            throw NeedsProcessor("This integral cannot be used here");
        }
        auto node = std::make_shared<Node>(n);
        std::vector<Value> right(COUNT);
        std::vector<double> sizes;
        for (int i = 0; i < COUNT; i++) {
            std::vector<double> point;
            for (const double* p : pointers) point.push_back(p[i]);
            right[i] = evaluator_.eval(node, inputs, point.data());
            const double s = std::hypot(right[i].re, right[i].im);
            if (std::isfinite(s)) sizes.push_back(s);
        }
        if (sizes.empty()) return plan;
        std::nth_element(sizes.begin(), sizes.begin() + sizes.size() / 2, sizes.end());
        const double usual = sizes[sizes.size() / 2];
        const auto error = [&](int i, double re, double im) {
            const double s = std::hypot(right[i].re, right[i].im);
            if (!std::isfinite(s) || s > 1e6 * usual + 1e6) return 0.0;
            const double e = std::hypot(re - right[i].re, im - right[i].im) / (s + 0.3 * usual + 1e-30);
            return std::isfinite(e) ? e : 1e9;
        };
        const double ENOUGH = 3e-4;
        double worst = INFINITY;
        std::vector<double> re(COUNT), im(COUNT);
        if (exact) {
            bool domain = true;
            for (int i = 0; i < COUNT; i++) {
                std::vector<const double*> one(pointers);
                for (const double*& p : one) p += i;
                re[i] = im[i] = 0;
                if (!exact->runSingle(one.data(), 1, &re[i], &im[i])) { domain = false; re[i] = NOT_A_NUMBER; }
            }
            double e = 0;
            int undefined = 0;
            for (int i = 0; i < COUNT; i++) { if (std::isfinite(re[i]) && std::isfinite(im[i])) e = std::max(e, error(i, re[i], im[i])); else undefined++; }
            if ((domain || !exact->complex()) && undefined < COUNT / 4) { worst = e; plan.formula = true; plan.cost = exact->cost(); }
        }
        const bool good = plan.formula && worst < ENOUGH;
        std::vector<double> a(COUNT), b(COUNT);
        if (!low->run(pointers.data(), COUNT, a.data(), nullptr) || !high->run(pointers.data(), COUNT, b.data(), nullptr)) return plan;
        for (const int pieces : {2, 4, 10, 40}) {
            const int points = 5 * pieces;
            const double cost = points * (body->cost() + 4);
            if (good && cost > plan.cost) break;
            double e = 0;
            std::vector<double> t(points), weight(points), r(points), j(points);
            std::vector<std::vector<double>> held(inputs.size(), std::vector<double>(points));
            std::vector<const double*> all;
            for (const auto& h : held) all.push_back(h.data());
            all.push_back(t.data());
            for (int i = 0; i < COUNT && e < worst; i++) {
                const double from = mode == 3 ? -1 : mode ? 0 : a[i], to = mode ? 1 : b[i], h = 0.5 * (to - from) / pieces;
                static const double X[5] = {-0.9061798459386640, -0.5384693101056831, 0, 0.5384693101056831, 0.9061798459386640};
                static const double W[5] = {0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665, 0.2369268850561891};
                for (int k = 0; k < points; k++) {
                    const double u = from + h * (2 * (k / 5) + 1 + X[k % 5]), d = mode == 3 ? 1 - u * u : 1 - u;
                    weight[k] = h * W[k % 5] * (mode == 0 ? 1 : mode == 3 ? (1 + u * u) / (d * d) : 1 / (d * d));
                    t[k] = mode == 0 ? u : mode == 3 ? u / d : mode == 1 ? a[i] + u / d : b[i] - u / d;
                }
                for (size_t k = 0; k < held.size(); k++) std::fill(held[k].begin(), held[k].end(), places[k][i]);
                std::fill(j.begin(), j.end(), 0.0);
                if (!body->runSingle(all.data(), points, r.data(), j.data())) { e = 1e9; break; }
                double x = 0, y = 0;
                for (int k = 0; k < points; k++) { const double p = weight[k] * r[k], q = weight[k] * j[k]; x += std::isfinite(p) ? p : 0; y += std::isfinite(q) ? q : 0; }
                e = std::max(e, error(i, x, y));
            }
            if (e < (good ? ENOUGH : worst)) { worst = e; plan = {pieces, false, cost}; if (e < ENOUGH) break; }
        }
        if (worst >= ENOUGH && !onlyGraphics) throw NeedsProcessor("This integral cannot be calculated by the graphics card");
        return plan;
    }

    Code loop(const Node& n, const Locals& locals) {
        if (n.op == 'L') throw ExpressionError(STEM_ERROR);
        if (std::strchr("bpm", n.op) || (n.op != 'S' && (infinite(n.args[0]) || infinite(n.args[1])))) throw NeedsProcessor("A limit or a sum without an end cannot be calculated by the graphics card when it has no formula");
        if (n.op == 'T' || n.op == 'R') throw NeedsProcessor("An inverse transform without a formula cannot be calculated by the graphics card");
        Code first = infinite(n.args[0]) ? Code{"0.0"} : emit(n.args[0], locals), last = infinite(n.args[1]) ? Code{"0.0"} : emit(n.args[1], locals);
        if (first.type == Full || last.type == Full) throw ExpressionError(LIMITS_ERROR);
        first = onlyReal(first, n.name);
        last = onlyReal(last, n.name);

        // Number of terms, when it does not depend on x
        Index index{n.name, 0, -1};
        std::set<std::string> names;
        collectVariables(n.args[0], names);
        collectVariables(n.args[1], names);
        const bool known = std::none_of(names.begin(), names.end(), [&](const std::string& s) { return locals.count(s) != 0; });
        double count = n.op == 'S' ? 200 : options_.maxTerms;
        if (known && n.op != 'S') {
            index.first = std::floor(evaluator_.limit(n.args[0]) + 0.5);
            count = std::max(0.0, std::floor(evaluator_.limit(n.args[1]) + 0.5) - index.first + 1);
            if (count > options_.maxTerms) {
                char text[160];
                std::snprintf(text, sizeof text, "This sum has %.0f terms and the maximum here is %d. You can change it in Settings", count, options_.maxTerms);
                throw TooManyTerms(text);
            }
            if (std::isnan(count)) count = 0;
            index.count = (int)count;
        }
        const int primitive = n.op == 'S' && antiderivative(n, locals) ? (int)tables.size() - 1 : -1;
        const Plan plan = n.op == 'S' && primitive < 0 ? choose(n, locals) : Plan();
        if (n.op == 'S') count = plan.formula ? 1 + plan.cost / 40 : 5 * plan.pieces;
        const Code formula = plan.formula ? emit(n.args[3], locals) : Code();
        Locals inner = locals;
        inner[n.name] = {Real, n.op != 'S'};
        indices_.push_back(index);
        const Code body = emit(n.args[2], inner);
        indices_.pop_back();

        const std::string name = "s_" + std::to_string(loops_++), type = typeName(body.type), variable = "v_" + n.name;
        std::string params = "float first, float last", values = first.text + ", " + last.text;
        for (const auto& [local, information] : locals) {
            if (local == n.name) continue;
            params += std::string(", ") + typeName(information.type) + " v_" + local;
            values += ", v_" + local;
        }
        std::string code;
        if (primitive >= 0) {
            const std::string row = std::to_string(primitive), difference = "b - a";
            code = "float a = m_primitive(" + row + ", first), b = m_primitive(" + row + ", last);\n    if (!m_bad(a) && !m_bad(b)) return " +
                   (body.complex() ? "vec2(b - a, 0.0)" : difference) + ";\n    ";
            count = 2;
        }
        const int mode = n.op == 'S' ? modeOf(n) : 0;
        if (plan.formula && (!formula.complex() || body.type == Full)) {     // and where it is 0/0, the sum
            const bool wide = body.complex();
            code = type + " known = " + (wide ? asComplex(formula) : formula.text) + ";\n    if (" + (wide ? "!m_bad(known.x) && !m_bad(known.y)" : "!m_bad(known)") + ") return known;\n    ";
        }
        code += type + " total = " + type + (n.op == '*' ? (body.complex() ? "(1.0, 0.0)" : "(1.0)") : "(0.0)") + ";\n";
        if (n.op == 'S') {
            const std::string pieces = std::to_string(plan.pieces), from = mode == 0 ? "first" : mode == 3 ? "-1.0" : "0.0";
            code += "    float h = 0.5 * (" + (mode ? "1.0 - " + ("(" + from + ")") : std::string("last - first")) + ") / " + pieces + ".0;\n"
                    "    for (int k = 0; k < " + pieces + "; k++) for (int j = 0; j < 5; j++) {\n";
            if (!mode) code += "        float " + variable + " = first + h * (float(2 * k + 1) + G_X[j]);\n"
                               "        total += G_W[j] * " + body.text + ";\n    }\n    return total * h;";
            else code += "        float u = " + from + " + h * (float(2 * k + 1) + G_X[j]), d = " + (mode == 3 ? "1.0 - u * u" : "1.0 - u") + ";\n"
                         "        float " + variable + " = " + (mode == 1 ? "first + u / d" : mode == 2 ? "last - u / d" : "u / d") + ";\n"
                         "        " + type + " part = G_W[j] * " + (mode == 3 ? "(1.0 + u * u)" : "1.0") + " / (d * d) * " + body.text + ";\n"
                         "        if (" + (body.complex() ? "!m_bad(part.x) && !m_bad(part.y)" : "!m_bad(part)") + ") total += part;\n    }\n    return total * h;";
        } else {
            code += "    first = m_round(first);\n    float count = m_round(last) - first + 1.0;\n"
                    "    if (!(count <= " + literal(options_.maxTerms) + ")) return " + type + "(m_nan());\n"
                    "    for (int k = 0; float(k) < count; k++) {\n"
                    "        float " + variable + " = first + float(k);\n        " +
                    (n.op == '+' ? "total += " + body.text : body.complex() ? "total = c_mul(total, " + body.text + ")" : "total *= " + body.text) +
                    ";\n    }\n    return total;";
        }
        define(type + " " + name + "(" + params + ")", code);
        return {name + "(" + values + ")", body.type, first.terms + last.terms + count * std::max(1.0, body.terms)};
    }
};

} // namespace

ShaderCode toGLSL(const NodePtr& node, const Values& constants, const Functions& functions,
                  const MathOptions& options, const std::string& projection, double reach, bool onlyGraphics) {
    Emitter emitter(constants, functions, options);
    emitter.reach = reach;
    emitter.onlyGraphics = onlyGraphics;
    Emitter::Code code = emitter.emit(node, {{"x", {}}, {"y", {}}, {"z", {}}});
    ShaderCode out;
    out.complex = code.type == Emitter::Full;
    if (code.type == Emitter::Partial) code.text = "c_real(" + code.text + ")";
    if (out.complex) {
        if (projection.empty()) throw ExpressionError("Both sides must be real. Use abs( ), arg( ), re( ) or im( )");
        code.text = findBuiltin(projection)->glslComplex + ("(" + code.text + ")");
    }
    for (const std::string& name : emitter.uniforms) {
        const auto it = constants.find(name);
        out.source += std::string("uniform ") + (it != constants.end() && it->second.complex ? "vec2" : "float") + " u_" + name + ";\n";
    }
    out.source += emitter.prototypes + emitter.bodies +
                  "float F(float v_x, float v_y, float v_z) { return " + code.text + "; }\n";
    out.uniforms = emitter.uniforms;
    out.tables = emitter.tables;
    out.terms = code.terms;
    out.usesReach = emitter.usesReach;
    return out;
}

// GLSL leaves the result undefined outside the domain of these functions.
static const char* const GLSL_LIBRARY = R"(
float m_nan() { return uintBitsToFloat(0x7fc00000u); }
bool m_isnan(float a) { return (floatBitsToUint(a) & 0x7fffffffu) > 0x7f800000u; }
bool m_bad(float a) { return (floatBitsToUint(a) & 0x7f800000u) == 0x7f800000u; }
float m_pow1(float a) { return a; }
float m_pow2(float a) { return a * a; }
float m_pow3(float a) { return a * a * a; }
float m_pow4(float a) { return (a * a) * (a * a); }
float m_pow(float a, float b) {
    if (b == 0.0) return 1.0;
    if (a > 0.0) return pow(a, b);
    if (a == 0.0) return b > 0.0 ? 0.0 : m_nan();
    if (b != floor(b)) return m_nan();
    float r = pow(-a, b);
    return mod(b, 2.0) == 0.0 ? r : -r;
}
float m_sqrt(float a) { return a < 0.0 ? m_nan() : sqrt(a); }
float m_cbrt(float a) { return sign(a) * pow(abs(a), 1.0 / 3.0); }
float m_ln(float a) { return a <= 0.0 ? m_nan() : log(a); }
float m_log(float a) { return m_ln(a) / 2.302585093; }
float m_log(float a, float b) { return m_ln(a) / m_ln(b); }
float m_asin(float a) { return abs(a) > 1.0 ? m_nan() : asin(a); }
float m_acos(float a) { return abs(a) > 1.0 ? m_nan() : acos(a); }
float m_atan(float a) { return atan(a); }
float m_atan(float a, float b) { return atan(a, b); }
// Some cards divide with a small error, and then 6/3 is less than 2
float m_mod(float a, float b) { float r = mod(a, b); return abs(r - b) <= 3e-7 * max(abs(a), abs(b)) ? 0.0 : r; }
float m_tanh(float a) { return tanh(clamp(a, -20.0, 20.0)); }
float m_asinh(float a) { float b = abs(a); return sign(a) * (b < 0.1 ? b * (1.0 - b * b * (1.0 / 6.0 - b * b * 0.075)) : log(b + sqrt(b * b + 1.0))); }
float m_acosh(float a) { return a < 1.0 ? m_nan() : log(a + sqrt(a * a - 1.0)); }
float m_atanh(float a) { return abs(a) >= 1.0 ? m_nan() : abs(a) < 0.1 ? a * (1.0 + a * a * (1.0 / 3.0 + a * a * 0.2)) : 0.5 * log((1.0 + a) / (1.0 - a)); }
float m_sec(float a) { return 1.0 / cos(a); }
float m_csc(float a) { return 1.0 / sin(a); }
float m_cot(float a) { return cos(a) / sin(a); }
float m_round(float a) { return floor(a + 0.5); }
float m_fact(float a) {                     // Stirling, after moving to larger numbers
    if (a < -30.0 || (a < 0.0 && a == floor(a))) return m_nan();
    float x = a + 1.0, p = 1.0;
    for (int i = 0; i < 40 && x < 7.0; i++) { p *= x; x += 1.0; }
    float r = exp((x - 0.5) * log(x) - x + 0.918938533 + 1.0 / (12.0 * x) - 1.0 / (360.0 * x * x * x)) / p;
    return a == floor(a) && r < 1e6 ? m_round(r) : r;
}
float m_binom(float n, float k) {
    if (k != floor(k)) return m_fact(n) / (m_fact(k) * m_fact(n - k));
    if (k < 0.0) return 0.0;
    float r = 1.0;
    if (n == floor(n) && n >= 0.0) { if (k > n) return 0.0; k = min(k, n - k); }
    for (float i = 1.0; i <= min(k, 400.0); i++) r *= (n - k + i) / i;
    return r;
}

// Complex numbers are vec2(real part, imaginary part)
float m_re(float a) { return a; }
float m_im(float a) { return 0.0; }
float m_arg(float a) { return a < 0.0 ? 3.141592654 : 0.0; }
float c_re(vec2 a) { return a.x; }
float c_im(vec2 a) { return a.y; }
float c_arg(vec2 a) { return a.y == 0.0 ? (a.x < 0.0 ? 3.141592654 : 0.0) : atan(a.y, a.x); }
// The value where it is real: what a curve such as sqrt(x) can show
float c_real(vec2 a) { return abs(a.y) <= 1e-5 * abs(a.x) ? a.x : m_nan(); }
vec2 c_conj(vec2 a) { return vec2(a.x, -a.y); }
vec2 c_mul(vec2 a, vec2 b) { return vec2(a.x * b.x - a.y * b.y, a.x * b.y + a.y * b.x); }
vec2 c_div(vec2 a, vec2 b) {
    float k = 1.0 / max(abs(b.x), abs(b.y));                  // the square of a large number would not fit
    a *= k; b *= k;
    return vec2(dot(a, b), a.y * b.x - a.x * b.y) / dot(b, b);
}
vec2 c_exp(vec2 a) { return exp(a.x) * vec2(cos(a.y), sin(a.y)); }
vec2 c_square(vec2 a) { return vec2(a.x * a.x - a.y * a.y, 2.0 * a.x * a.y); }
vec2 c_ln(vec2 a) { return a == vec2(0.0) ? vec2(m_nan(), 0.0) : vec2(log(length(a)), c_arg(a)); }
vec2 c_log(vec2 a) { return c_ln(a) / 2.302585093; }
vec2 c_sqrt(vec2 a) {
    if (a.y == 0.0) return a.x >= 0.0 ? vec2(sqrt(a.x), 0.0) : vec2(0.0, sqrt(-a.x));
    float s = sqrt(0.5 * (length(a) + abs(a.x)));
    if (s == 0.0) return vec2(0.0);
    return a.x >= 0.0 ? vec2(s, 0.5 * a.y / s) : vec2(0.5 * abs(a.y) / s, a.y < 0.0 ? -s : s);
}
vec2 c_pow(vec2 a, vec2 b) { return a == vec2(0.0) ? vec2(b == vec2(0.0) ? 1.0 : 0.0, 0.0) : c_exp(c_mul(b, c_ln(a))); }
vec2 r_pow(float a, float b) {              // of real numbers, also when the result is complex
    if (a >= 0.0 || b == floor(b)) return vec2(m_pow(a, b), 0.0);
    return pow(-a, b) * vec2(cos(3.141592654 * b), sin(3.141592654 * b));
}
vec2 c_pow(vec2 a, float b) { return a.y == 0.0 ? r_pow(a.x, b) : c_pow(a, vec2(b, 0.0)); }
vec2 c_sinh(vec2 a) { return vec2(sinh(a.x) * cos(a.y), cosh(a.x) * sin(a.y)); }
vec2 c_cosh(vec2 a) { return vec2(cosh(a.x) * cos(a.y), sinh(a.x) * sin(a.y)); }
vec2 c_tanh(vec2 a) { a.x = clamp(a.x, -20.0, 20.0); return c_div(c_sinh(a), c_cosh(a)); }
vec2 c_sin(vec2 a) { return vec2(sin(a.x) * cosh(a.y), cos(a.x) * sinh(a.y)); }
vec2 c_cos(vec2 a) { return vec2(cos(a.x) * cosh(a.y), -sin(a.x) * sinh(a.y)); }
vec2 c_tan(vec2 a) { a.y = clamp(a.y, -20.0, 20.0); return c_div(c_sin(a), c_cos(a)); }
vec2 c_sec(vec2 a) { a.y = clamp(a.y, -80.0, 80.0); return c_div(vec2(1.0, 0.0), c_cos(a)); }
vec2 c_csc(vec2 a) { a.y = clamp(a.y, -80.0, 80.0); return c_div(vec2(1.0, 0.0), c_sin(a)); }
vec2 c_cot(vec2 a) { a.y = clamp(a.y, -20.0, 20.0); return c_div(c_cos(a), c_sin(a)); }
vec2 c_asin(vec2 a) {
    if (a.y == 0.0 && abs(a.x) <= 1.0) return vec2(asin(a.x), 0.0);
    float side = a.y > 0.0 || (a.y == 0.0 && a.x < 0.0) ? -1.0 : 1.0;    // so the sum has no cancellation
    a *= side;
    vec2 r = c_ln(vec2(-a.y, a.x) + c_sqrt(vec2(1.0, 0.0) - c_square(a)));
    return side * vec2(r.y, -r.x);
}
vec2 c_acos(vec2 a) { return a.y == 0.0 && abs(a.x) <= 1.0 ? vec2(acos(a.x), 0.0) : vec2(1.570796327, 0.0) - c_asin(a); }
vec2 c_atan(vec2 a);
vec2 c_asinh(vec2 a) { vec2 r = c_asin(vec2(-a.y, a.x)); return vec2(r.y, -r.x); }
vec2 c_acosh(vec2 a) { return c_ln(a + c_mul(c_sqrt(a - vec2(1.0, 0.0)), c_sqrt(a + vec2(1.0, 0.0)))); }
vec2 c_atanh(vec2 a) { vec2 r = c_atan(vec2(-a.y, a.x)); return vec2(r.y, -r.x); }
vec2 c_atan(vec2 a) {
    vec2 r = c_ln(vec2(1.0 + a.y, -a.x)) - c_ln(vec2(1.0 - a.y, a.x));
    return 0.5 * vec2(-r.y, r.x);
}

// Values that do not depend on x, y or z, such as Fourier coefficients: the processor
// calculates them once. Each row has the first index and then one value for each index.
uniform sampler2D u_tables;
vec2 m_table(int row, float n) {
    float first = texelFetch(u_tables, ivec2(0, row), 0).x;
    return texelFetch(u_tables, ivec2(1 + int(m_round(n - first)), row), 0).xy;
}

// Antiderivative of a function: each row has its start and the cells for each unit, and
// then its value and its slope between cells
float m_primitive(int row, float x) {
    vec2 head = texelFetch(u_tables, ivec2(0, row), 0).xy;
    float u = (x - head.x) * head.y;
    if (!(u >= 0.0 && u <= 4096.0)) return m_nan();
    int i = min(int(u), 4095);
    vec2 a = texelFetch(u_tables, ivec2(1 + i, row), 0).xy, b = texelFetch(u_tables, ivec2(2 + i, row), 0).xy;
    u -= float(i);
    return a.x + u * u * (3.0 - 2.0 * u) * (b.x - a.x) + u * (1.0 - u) * ((1.0 - u) * a.y - u * b.y) / head.y;
}

// Elliptic integrals: the same methods as in the processor, until 7 digits
float m_carlsonF(vec3 v) {
    if (min(v.x, min(v.y, v.z)) < 0.0) return m_nan();
    for (int i = 0; i < 6; i++) { vec3 s = sqrt(v); v = 0.25 * (v + dot(s, s.yzx)); }
    float a = (v.x + v.y + v.z) / 3.0;
    vec3 d = 1.0 - v / a;
    float e2 = d.x * d.y - d.z * d.z, e3 = d.x * d.y * d.z;
    return (1.0 - e2 / 10.0 + e3 / 14.0 + e2 * e2 / 24.0) / sqrt(a);
}
float m_carlsonC(float e) {                 // R_C(1, 1 + e)
    if (abs(e) < 0.01) return 1.0 - e / 3.0 + e * e / 5.0 - e * e * e / 7.0;
    float d = sqrt(abs(e));
    return e > 0.0 ? atan(d) / d : log((1.0 + d) / sqrt(1.0 + e)) / d;
}
float m_carlsonJ(vec3 v, float p) {
    if (min(v.x, min(v.y, v.z)) < 0.0 || p <= 0.0) return m_nan();
    float scale = 1.0, sum = 0.0;
    for (int i = 0; i < 6; i++) {
        vec3 s = sqrt(v), q = sqrt(p) + s;
        float d = q.x * q.y * q.z, l = dot(s, s.yzx);
        vec3 e = p - v;
        sum += scale / d * m_carlsonC(e.x / d * e.y / d * e.z);
        v = 0.25 * (v + l); p = 0.25 * (p + l); scale *= 0.25;
    }
    float a = (v.x + v.y + v.z + 2.0 * p) / 5.0, P = 1.0 - p / a;
    vec3 d = 1.0 - v / a;
    float e2 = dot(d, d.yzx) - 3.0 * P * P, e3 = d.x * d.y * d.z + 2.0 * e2 * P + 4.0 * P * P * P;
    return scale / (a * sqrt(a)) * (1.0 - 3.0 * e2 / 14.0 + e3 / 6.0 + 9.0 * e2 * e2 / 88.0) + 6.0 * sum;
}
vec2 m_complete(float k) {                  // K and E, with the arithmetic-geometric mean
    if (abs(k) > 1.0) return vec2(m_nan());
    if (abs(k) == 1.0) return vec2(m_nan(), 1.0);
    float a = 1.0, b = sqrt((1.0 - k) * (1.0 + k)), power = 0.5, sum = 0.5 * k * k;
    for (int i = 0; i < 5; i++) {
        float c = 0.5 * (a - b), next = 0.5 * (a + b);
        b = sqrt(a * b); a = next; power *= 2.0; sum += power * c * c;
    }
    float K = 1.570796327 / a;
    return vec2(K, K * (1.0 - sum));
}
float m_ellipK(float k) { return m_complete(k).x; }
float m_ellipE(float k) { return m_complete(k).y; }
float m_ellipPi(float n, float k) {
    if (n >= 1.0 || abs(k) >= 1.0) return m_nan();
    return m_complete(k).x + n / 3.0 * m_carlsonJ(vec3(0.0, (1.0 - k) * (1.0 + k), 1.0), 1.0 - n);
}
float m_ellipF(float phi, float k) {
    float turns = floor(phi / 3.141592654 + 0.5), s = sin(phi), c = cos(phi);
    if (mod(turns, 2.0) != 0.0) s = -s;
    float r = s * m_carlsonF(vec3(c * c, (1.0 - k * s) * (1.0 + k * s), 1.0));
    return turns == 0.0 ? r : r + 2.0 * turns * m_complete(k).x;
}
float m_lambertw(float k, float x) {
    float s = 2.718281828 * x + 1.0;
    if (s < 0.0 || (k < 0.0 && x >= 0.0)) return m_nan();
    float w = k < 0.0 ? (x > -0.25 ? log(-x) - log(-log(-x)) : -1.0 - sqrt(2.0 * s)) : x < 0.0 ? -1.0 + sqrt(2.0 * s) : x < 3.0 ? log(1.0 + x) * 0.8 : log(x) - log(log(x));
    for (int i = 0; i < 5; i++) { float e = exp(w), f = w * e - x, d = e * (w + 1.0); if (abs(d) < 1e-6) break; w -= f / (d - (w + 2.0) * f / (2.0 * w + 2.0)); }
    return w;
}
float m_lambertw(float x) { return m_lambertw(0.0, x); }
float m_ellipE(float phi, float k) {
    float turns = floor(phi / 3.141592654 + 0.5), s = sin(phi), c = cos(phi);
    if (mod(turns, 2.0) != 0.0) s = -s;
    vec3 v = vec3(c * c, (1.0 - k * s) * (1.0 + k * s), 1.0);
    float r = s * m_carlsonF(v) - k * k * s * s * s / 3.0 * m_carlsonJ(v, 1.0);
    return turns == 0.0 ? r : r + 2.0 * turns * m_complete(k).y;
}
float m_legendre(float n, float x) {        // the polynomials use the recurrence that gives each one from the two before it
    float a = 1.0, b = x;
    if (n < 0.0 || n != floor(n)) return m_nan();
    if (n == 0.0) return 1.0;
    for (float k = 1.0; k < n; k++) { float c = ((2.0 * k + 1.0) * x * b - k * a) / (k + 1.0); a = b; b = c; }
    return b;
}
float m_hermite(float n, float x) {
    float a = 1.0, b = 2.0 * x;
    if (n < 0.0 || n != floor(n)) return m_nan();
    if (n == 0.0) return 1.0;
    for (float k = 1.0; k < n; k++) { float c = 2.0 * x * b - 2.0 * k * a; a = b; b = c; }
    return b;
}
float m_laguerre(float n, float x) {
    float a = 1.0, b = 1.0 - x;
    if (n < 0.0 || n != floor(n)) return m_nan();
    if (n == 0.0) return 1.0;
    for (float k = 1.0; k < n; k++) { float c = ((2.0 * k + 1.0 - x) * b - k * a) / (k + 1.0); a = b; b = c; }
    return b;
}
float m_chebyshev(float n, float x) {
    float a = 1.0, b = x;
    if (n < 0.0 || n != floor(n)) return m_nan();
    if (n == 0.0) return 1.0;
    for (float k = 1.0; k < n; k++) { float c = 2.0 * x * b - a; a = b; b = c; }
    return b;
}
float m_sinc(float a) { a *= 3.141592654; return abs(a) < 1e-3 ? 1.0 - a * a / 6.0 : sin(a) / a; }
float m_rect(float a) { return abs(a) < 0.5 ? 1.0 : 0.0; }
float m_dirac(float a) { return 0.0; }
float m_kronecker(float a) { return abs(a) < 1e-6 ? 1.0 : 0.0; }
float m_step(float a) { return a > 0.0 ? 1.0 : 0.0; }
float m_erf(float a) {                      // Numerical Recipes, error below 1.2e-7
    float t = 1.0 / (1.0 + 0.5 * abs(a));
    float r = 1.0 - t * exp(-a * a - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 +
              t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))));
    return a >= 0.0 ? r : -r;
}

float m_erfcx(float a) {
    float t = 1.0 / (1.0 + 0.5 * abs(a));
    float r = t * exp(-1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 +
              t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))));
    return a >= 0.0 ? r : 2.0 * exp(a * a) - r;
}
float m_erfi(float a) {
    if (abs(a) > 9.0) return m_nan();
    float term = a, sum = a;
    for (int k = 1; k < 260; k++) { term *= a * a / float(k); sum += term / float(2 * k + 1); if (abs(term) < 1e-7 * abs(sum)) break; }
    return sum * 1.128379167;
}
vec2 m_SiCi(float a) {                      // the same methods as in the processor
    float t = abs(a);
    vec2 r;
    if (t > 2.0) {
        vec2 b = vec2(1.0, t), c = vec2(1e15, 0.0), d = vec2(b.x, -b.y) / dot(b, b), h = d;
        for (int i = 1; i < 60; i++) {
            float k = -float(i * i);
            b.x += 2.0;
            vec2 q = k * d + b; d = vec2(q.x, -q.y) / dot(q, q);
            c = b + k * vec2(c.x, -c.y) / dot(c, c);
            vec2 s = vec2(c.x * d.x - c.y * d.y, c.x * d.y + c.y * d.x);
            h = vec2(h.x * s.x - h.y * s.y, h.x * s.y + h.y * s.x);
            if (abs(s.x - 1.0) + abs(s.y) < 3e-7) break;
        }
        vec2 e = vec2(cos(t), -sin(t));
        r = vec2(1.570796327 + h.x * e.y + h.y * e.x, -(h.x * e.x - h.y * e.y));
    } else {
        float term = t;
        r = vec2(t, t > 0.0 ? log(t) + 0.577215665 : m_nan());
        for (int k = 2; k < 14; k++) { term *= t / float(k); float s = (k / 2) % 2 == 1 ? -term / float(k) : term / float(k); if (k % 2 == 1) r.x += s; else r.y += s; }
    }
    return vec2(a < 0.0 ? -r.x : r.x, r.y);
}
float m_Si(float a) { return m_SiCi(a).x; }
float m_Ci(float a) { return a < 0.0 ? m_nan() : m_SiCi(a).y; }
float m_Ei(float x) {
    if (x == 0.0) return m_nan();
    if (x < -1.0) {
        float b = 1.0 - x, c = 1e15, d = 1.0 / b, h = d;
        for (int i = 1; i < 60; i++) { float a = -float(i * i); b += 2.0; d = 1.0 / (a * d + b); c = b + a / c; h *= c * d; if (abs(c * d - 1.0) < 3e-7) break; }
        return -h * exp(x);
    }
    if (x > 85.0) return m_nan();
    float sum = 0.0, term = 1.0;
    if (x < 18.0) { for (int k = 1; k < 80; k++) { term *= x / float(k); sum += term / float(k); if (abs(term) < 1e-7 * abs(sum)) break; } return 0.577215665 + log(abs(x)) + sum; }
    sum = 1.0;
    for (int k = 1; k < 18; k++) { term *= float(k) / x; sum += term; }
    return exp(x) / x * sum;
}

// Points and weights of Gauss-Legendre for the integrals
const float G_X[5] = float[5](-0.906179846, -0.538469310, 0.0, 0.538469310, 0.906179846);
const float G_W[5] = float[5](0.236926885, 0.478628670, 0.568888889, 0.478628670, 0.236926885);
)";

// Only the functions that the code uses, because the driver takes time to read them
std::string glslLibrary(const std::string& code) {
    struct Piece { std::string name, text; bool used = false; };
    static const std::vector<Piece> library = [] {
        std::vector<Piece> pieces;
        std::string text = GLSL_LIBRARY;
        for (size_t start = 0; start < text.size();) {
            size_t end = text.find('\n', start);
            end = end == std::string::npos ? text.size() : end + 1;
            const std::string line = text.substr(start, end - start);
            start = end;
            const bool begins = isLetter(line[0]);       // the rest of a function has spaces or a brace
            if (!begins) { if (!pieces.empty()) pieces.back().text += line; continue; }
            size_t last = line.find_first_of("([;=");    // the name is before it
            if (line.compare(0, 5, "const") == 0) last = line.find('[');
            const size_t first = line.find_last_of(' ', last) + 1;
            pieces.push_back({line.substr(first, last - first), line});
        }
        return pieces;
    }();
    std::vector<Piece> pieces = library;
    std::vector<std::string> pending{code + " m_bad m_isnan m_nan"};
    while (!pending.empty()) {
        const std::string text = pending.back();
        pending.pop_back();
        std::set<std::string> words;
        for (size_t i = 0; i < text.size();) {
            size_t j = i;
            while (j < text.size() && (isLetter(text[j]) || isDigit(text[j]) || text[j] == '_')) j++;
            if (j > i) words.insert(text.substr(i, j - i));
            i = std::max(j, i + 1);
        }
        for (Piece& p : pieces) if (!p.used && words.count(p.name)) { p.used = true; pending.push_back(p.text); }
    }
    std::string out;
    for (const Piece& p : pieces) if (p.used) out += p.text;
    return out;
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
