#ifndef INTEGRALS_H
#define INTEGRALS_H

#include "algebra/steps.h"

#include <functional>
#include <unordered_map>

// The integrals, for the files of this folder. The rest of the program uses symbolic.h.
//
// The methods are the ones that a person would use, in the order of A. Rich et al., "Rule-based integration", 2018 (Rubi): tables,
// rational functions, products with e^x, sin and cos, square roots, substitutions and parts. What is left goes to a version of the
// parallel Risch algorithm (M. Bronstein, "Poor Man's Integrator"): the answer is a sum of candidates with unknown coefficients. The
// candidates come from the derivatives of the function, as in S. Iravanian et al., "Symbolic-numeric integration", 2022, and here the
// coefficients are solved exactly, with the integers modulo a prime. Every answer is checked with numbers before it is given.
//
//   polynomials.cpp        polynomials with fractions, and the numbers modulo a prime
//   integrals.cpp          integrals without limits
//   integrals_limits.cpp   the ones that only have an answer with limits, and the limits
namespace integrals {

// ------------------------------------------------------------------ Polynomials, in polynomials.cpp

using Poly = std::vector<Rational>;                    // from the constant to the highest power
void trim(Poly& p);
Poly multiply(const Poly& a, const Poly& b);
Poly divide(Poly a, const Poly& b, Poly* rest);
Poly derivative(const Poly& p);
Poly monic(Poly p);
Poly divisor(Poly a, Poly b);                          // the greatest one of both
std::vector<Poly> factors(Poly p);

// ------------------------------------------------------------------ Waves and exponentials

Ex asExponentials(Ex e, const std::function<bool(Ex)>& which);
Ex withoutExponentials(Ex e);
Ex singleWaves(Ex e);
void sides(Ex e, Ex& real, Ex& imaginary);
inline bool endless(Ex e) { return e == infinity() || e == negative(infinity()); }

// ------------------------------------------------------------------ Numbers to check an answer

Values place(Ex e, int which, const std::string& x, double range, const Values& known);     // the same ones for the same expression
inline bool finite(const Value& v) { return std::isfinite(v.re) && std::isfinite(v.im); }
inline double distance(const Value& a, const Value& b) { return std::hypot(a.re - b.re, a.im - b.im) / (1e-6 + std::max(std::hypot(a.re, a.im), std::hypot(b.re, b.im))); }

class Integrator {
public:
    explicit Integrator(const Values& known) : known_(known) {}
    Ex find(Ex f, const std::string& x) {
        x_ = x; X_ = symbol(x);
        return tidy(integrate(f));
    }
    // An integral with limits. Null when it was not found
    Ex between(Ex f, const std::string& x, Ex first, Ex last);
    // What must be positive for the last answer, if it has letters without a value
    const std::vector<Ex>& needed() const { return needed_; }
    bool correct(Ex F, Ex f, const std::string& x);
    bool jumps(Ex F, Ex f, const std::string& x);
    std::vector<IntegralPiece> pieces;                 // of the last one with limits

private:
    std::string x_;
    Ex X_ = nullptr;
    const Values& known_;
    int depth_ = 0, names_ = 0;
    std::unordered_map<Ex, Ex> done_;
    std::vector<Ex> needed_;

    using Method = Ex (Integrator::*)(Ex);

    bool in(Ex e) const { return has(e, x_); }
    Ex d(Ex e) const { return differentiate(e, x_); }
    bool zero(Ex e) const;                             // also when it is written in another way
    bool linear(Ex u, Ex& a, Ex& b) const {            // a x + b
        a = expand(d(u));
        if (in(a) || a->is(0) || !signOf(a)) return false;
        b = expand(substitute(u, X_, num(0)));
        return true;
    }
    bool quadratic(Ex u, Ex& a, Ex& b, Ex& c) const {
        const Ex slope = expand(d(u)), second = expand(d(slope));
        if (in(second) || second->is(0)) return false;
        a = over(second, num(2)); b = expand(substitute(slope, X_, num(0))); c = expand(substitute(u, X_, num(0)));
        return true;
    }
    bool coefficients(Ex e, std::vector<Ex>& out) const;    // of a polynomial of x
    static bool rational(const std::vector<Ex>& c, Poly& out) {
        out.clear();
        for (Ex e : c) { if (!e->isNumber()) return false; out.push_back(e->number); }
        trim(out);
        return true;
    }
    Ex polynomial(const std::vector<Ex>& c) const { std::vector<Ex> t; for (size_t i = 0; i < c.size(); i++) t.push_back(times(c[i], power(X_, num((int64_t)i)))); return add(t); }
    Ex polynomial(const Poly& p) const { std::vector<Ex> t; for (size_t i = 0; i < p.size(); i++) t.push_back(times(num(p[i]), power(X_, num((int64_t)i)))); return add(t); }

    Ex tidy(Ex e) const;
    Ex integrate(Ex f);
    Ex sum(Ex f);
    Ex table(Ex f);
    Ex fraction(Ex f);
    Ex overQuadratic(Ex p, Ex q, Ex a, Ex b, Ex c, int n);
    Ex wave(Ex f);
    Ex trigonometric(Ex f);
    Ex exponentials(Ex f);
    Ex squareRoot(Ex f);
    Ex substitution(Ex f);
    Ex parts(Ex f);
    Ex search(Ex f);
    bool fixed(Ex e) const;
    Ex signed_(Ex e) const;
    Ex absolute(Ex e) const;
    bool needs(Ex e);
    Ex wholeTerm(Ex R, Ex E);
    Ex halfTerm(Ex R, Ex E);
    Ex whole(Ex f, bool half);
    bool growth(Ex f, int side, struct Growth& g);
    Ex atInfinity(Ex F, int side);
    bool oneWave(Ex e, Ex& c, Ex& A, Ex& w, Ex& phase) const;
    bool inWave(Ex e, Ex w, Ex phase, std::vector<Ex>& even, std::vector<Ex>& odd, bool multiples) const;
    int64_t halves(Ex first, Ex last, Ex w, Ex phase, bool odd) const;
    Ex elliptic(Ex f, Ex first, Ex last);
    Ex ellipticIndefinite(Ex f) { return elliptic(f, nullptr, nullptr); }
    Ex besselIntegral(Ex f, Ex first, Ex last);
    Ex improper(Ex f, Ex first, Ex last);
    Ex special(Ex f, Ex first, Ex last);
    Ex other(Ex f, const std::function<Ex(Ex)>& change) { const Ex g = change(f); return g && g != f ? integrate(g) : nullptr; }
    Ex inner(Ex g, const std::string& u) {             // an integral with another variable
        const std::string x = x_; const Ex X = X_;
        x_ = u; X_ = symbol(u);
        Ex r = nullptr;
        try { r = integrate(g); } catch (...) { x_ = x; X_ = X; throw; }
        x_ = x; X_ = X;
        return r;
    }
    std::string newName() { return "u'" + std::to_string(names_++); }
};

// How a function grows: c x^p e^(e x), or a wave of that size
struct Growth { double e = 0, p = 0, logs = 0; Ex c = nullptr; bool wave = false; };

} // namespace integrals

#endif // INTEGRALS_H
