#ifndef SUMS_PARTS_H
#define SUMS_PARTS_H

#include "algebra/limit.h"
#include "algebra/sums.h"

#include <algorithm>
#include <cmath>

// What the files of the sums share. The rest of the program uses sums.h:
//   sums.cpp            whether a sum converges, and which method gives its formula
//   sums_finite.cpp     Gosper and Zeilberger: sums with a last term
//   sums_endless.cpp    sums without an end: fractions, waves, hypergeometric series and powers
//   sums_numbers.cpp    zeta, harmonic, polylog and lambertw, and a sum with numbers
std::vector<std::vector<Rational>> rationalFactors(const std::vector<Rational>& p);       // in symbolic.cpp
std::vector<std::pair<std::vector<Rational>, int>> factorsOf(std::vector<Rational> p);
Ex wavesOf(Ex e);

namespace summing {

const Ex NONE = nullptr;
inline bool endless(Ex e) { return e == infinity() || e == negative(infinity()); }
inline bool whole(Ex e, int64_t* v = nullptr) { if (!e->isNumber() || !e->number.integer()) return false; if (v) *v = e->number.n; return true; }
inline Ex simpler(Ex e) {
    if (sizeOf(e) > 600) return e;
    Ex best = e;
    for (const Ex other : {expand(e), together(expand(e))}) if (sizeOf(other) < sizeOf(best)) best = other;
    return best;
}
inline std::vector<Ex> factorsOf(Ex e) { return e->form == Form::Product ? e->args : std::vector<Ex>{e}; }
inline std::vector<Ex> termsOf(Ex e) { return e->form == Form::Sum ? e->args : std::vector<Ex>{e}; }

// With other values for the letters each time. Unknown letters can be negative
inline double valueOf(Ex e, int which = 0) {
    std::set<std::string> names;
    const NodePtr n = toNode(e);
    collectVariables(n, names);
    Values v;
    double u = 0.83 + 0.41 * which;
    for (const std::string& name : names) {
        const auto it = valuesNow().find(name);
        v[name] = it != valuesNow().end() ? it->second : Value(which % 2 ? -u : u);
        u = std::fmod(u * 1.61 + 0.23, 3.1) + 0.1;
    }
    try { const Value r = compute(n, v, {}); return std::fabs(r.im) > 1e-9 * (1 + std::fabs(r.re)) ? NAN : r.re; } catch (const ExpressionError&) { return NAN; }
}
inline bool zero(Ex e) {
    if (e->is(0)) return true;
    if (e->isNumber() || e->form == Form::Symbol) return false;
    if (expand(e)->is(0)) return true;
    int good = 0;
    for (int i = 0; i < 8 && good < 4; i++) {
        double most = 0;
        const double v = valueOf(e, i);
        if (!std::isfinite(v)) { if (e->unit) { const NodePtr n = toNode(e); std::set<std::string> names; collectVariables(n, names); if (names.empty()) { const Value c = compute(n, {}, {}); return std::hypot(c.re, c.im) < 1e-12; } } continue; }
        for (Ex t : termsOf(e)) { const double a = valueOf(t, i); if (std::isfinite(a)) most = std::max(most, std::fabs(a)); }
        if (std::fabs(v) > 1e-11 * most) return false;
        good++;
    }
    return good >= 3;
}
// 1 or -1 for all the values that the letters can have, or 0
inline int signAlways(Ex e) {
    if (e->isNumber()) return (e->number.n > 0) - (e->number.n < 0);
    std::set<std::string> names;
    collectVariables(toNode(e), names);
    bool known = true;
    for (const std::string& n : names) known = known && valuesNow().count(n);
    if (known) return signOf(e);
    int s = 0;
    for (int i = 0; i < 16; i++) { const double v = valueOf(e, i); if (!std::isfinite(v)) continue; const int now = v > 1e-12 ? 1 : v < -1e-12 ? -1 : 0; if (!now || (s && s != now)) return 0; s = now; }
    return s;
}

// ------------------------------------------------------------------ Polynomials of n, whose coefficients can have letters

using Poly = std::vector<Ex>;
inline void trim(Poly& p) { while (!p.empty() && zero(p.back())) p.pop_back(); }
inline Poly times(const Poly& a, const Poly& b) {
    if (a.empty() || b.empty()) return {};
    std::vector<std::vector<Ex>> t(a.size() + b.size() - 1);
    for (size_t i = 0; i < a.size(); i++) for (size_t k = 0; k < b.size(); k++) t[i + k].push_back(::times(a[i], b[k]));
    Poly r;
    for (auto& x : t) r.push_back(simpler(add(x)));
    return r;
}
inline Poly plus(Poly a, const Poly& b, Ex c = num(1)) {
    if (a.size() < b.size()) a.resize(b.size(), num(0));
    for (size_t i = 0; i < b.size(); i++) a[i] = simpler(::plus(a[i], ::times(c, b[i])));
    trim(a);
    return a;
}
inline Ex at(const Poly& p, Ex x) { std::vector<Ex> t; for (size_t i = 0; i < p.size(); i++) t.push_back(::times(p[i], power(x, num((int64_t)i)))); return add(t); }
inline Poly shifted(const Poly& p, Ex by) {                   // p(n + by)
    Poly r;
    for (size_t i = p.size(); i-- > 0;) { r = times(r, {by, num(1)}); if (r.empty()) r = {num(0)}; r[0] = ::plus(r[0], p[i]); }
    trim(r);
    return r;
}
inline bool polynomial(Ex e, const std::string& n, Poly& out) {
    out.clear();
    if (!has(e, n)) { out = {e}; return true; }
    const Ex N = symbol(n);
    e = expand(e);
    for (Ex t : termsOf(e)) {
        std::vector<Ex> c;
        int64_t degree = 0;
        for (Ex f : factorsOf(t)) {
            if (!has(f, n)) c.push_back(f);
            else if (f == N) degree++;
            else if (f->form == Form::Power && f->args[0] == N && f->args[1]->isNumber() && f->args[1]->number.integer() && f->args[1]->number.n > 0) degree += f->args[1]->number.n;
            else return false;
        }
        if (degree > 24) return false;
        if (out.size() <= (size_t)degree) out.resize((size_t)degree + 1, num(0));
        out[(size_t)degree] = ::plus(out[(size_t)degree], mul(c));
    }
    trim(out);
    return true;
}
inline bool linear(Ex e, const std::string& n, Ex& a, Ex& b) {
    Poly p;
    if (!polynomial(e, n, p) || p.size() != 2) return false;
    b = p[0]; a = p[1];
    return true;
}
// Roots with their order. Complex ones are only the ones of a real polynomial of order 2
struct Root { Ex p; int order; Ex half = nullptr, side = nullptr; int kind = 0; };    // kind 1: half + side, 2: half + j side
inline bool rootsOf(const Poly& p, int order, std::vector<Root>& out) {
    const auto offer = [&](Root r) { for (Root& o : out) if (zero(minus(o.p, r.p))) { o.order += r.order; return; } out.push_back(r); };
    if (p.size() < 2) return true;
    if (p.size() == 2) { offer({simpler(negative(over(p[0], p[1]))), order}); return true; }
    const bool rational = std::all_of(p.begin(), p.end(), [](Ex c) { return c->isNumber(); });
    if (rational && p.size() > 2) {
        std::vector<Rational> q;
        for (Ex c : p) q.push_back(c->number);
        const auto parts = rationalFactors(q);
        if (parts.size() > 1) {
            for (const auto& f : parts) { Poly g; for (const Rational& c : f) g.push_back(num(c)); if (!rootsOf(g, order, out)) return false; }
            return true;
        }
    }
    if (p.size() == 3) {
        const Ex half = simpler(over(negative(p[1]), ::times(num(2), p[2]))), d = simpler(minus(::times(half, half), over(p[0], p[2])));
        if (zero(d)) { offer({half, 2 * order}); return true; }
        const int s = signAlways(d);
        if (!s) return false;
        const Ex side = root(s > 0 ? d : simpler(negative(d)));
        for (const int k : {1, -1}) { const Ex h = ::times(num(k), side); offer({::plus(half, s > 0 ? h : ::times(unitJ(), h)), order, half, h, s > 0 ? 1 : 2}); }
        return true;
    }
    return false;
}

// ------------------------------------------------------------------ One term: c z^n P(n) (n + up)... / (n + down)..., with factorials

struct Hyper {
    Ex c = num(1), z = num(1);
    Poly p{num(1)};
    std::vector<Ex> up, down;                          // the ratio of two terms has (n + up)/(n + down)
    std::vector<Root> poles;                           // the denominator that was written
    Ex wave = nullptr;                                 // sin or cos of a line of n
    bool factorials = false;
};

// also (b - n)!, which only has sense until n = b: finite sums use it
inline bool hyperOf(Ex t, const std::string& n, Hyper& h, bool turned = false) {
    for (Ex f : factorsOf(t)) {
        if (!has(f, n)) { h.c = ::times(h.c, f); continue; }
        Poly p;
        if (f->isCall("sin") || f->isCall("cos")) { Ex a, b; if (h.wave || !linear(f->args[0], n, a, b)) return false; h.wave = f; continue; }
        Ex base = f, exponent = num(1);
        if (f->form == Form::Power) { base = f->args[0]; exponent = f->args[1]; }
        if (!has(base, n)) {                           // z^(a n + b)
            Ex a, b;
            if (!linear(exponent, n, a, b)) return false;
            h.z = ::times(h.z, power(base, a)); h.c = ::times(h.c, power(base, b));
            continue;
        }
        int64_t k;
        if (!whole(exponent, &k) || std::abs(k) > 8) return false;
        if (base->isCall("fact")) {
            Ex a, b;
            int64_t many;
            if (!linear(base->args[0], n, a, b) || !whole(a, &many) || many == 0 || std::abs(many) > 6 || (many < 0 && !turned)) return false;
            if (many < 0) {                            // (b - n - 1)!/(b - n)! = -1/(n - b)
                for (int64_t r = 0; r < std::abs(k); r++) for (int64_t i = 0; i < -many; i++) {
                    h.z = ::times(h.z, power(num(many), num(k > 0 ? -1 : 1)));
                    (k > 0 ? h.down : h.up).push_back(over(minus(b, num(i)), num(many)));
                }
                h.factorials = true;
                continue;
            }
            // (a n + b + 1)...(a n + b + a) = a^a (n + (b + 1)/a)...
            for (int64_t r = 0; r < std::abs(k); r++) {
                h.z = ::times(h.z, power(num(many), num(k > 0 ? many : -many)));
                for (int64_t i = 1; i <= many; i++) (k > 0 ? h.up : h.down).push_back(over(::plus(b, num(i)), num(many)));
            }
            h.factorials = true;
            continue;
        }
        if (!polynomial(base, n, p)) return false;
        if (k > 0) { for (int64_t i = 0; i < k; i++) h.p = times(h.p, p); continue; }
        std::vector<Root> roots;
        if (!rootsOf(p, (int)-k, roots)) return false;
        h.c = ::times(h.c, power(p.back(), num(k)));
        for (const Root& r : roots) {
            bool found = false;
            for (Root& o : h.poles) if (zero(minus(o.p, r.p))) { o.order += r.order; found = true; }
            if (!found) h.poles.push_back(r);
        }
    }
    h.c = simpler(h.c); h.z = simpler(h.z);
    return true;
}
// The value of the term for one index
inline Ex valueAt(Ex t, const std::string& n, Ex k) { return simpler(substitute(t, symbol(n), k)); }

// ------------------------------------------------------------------ The methods. Null when they do not know the answer

Ex gosper(const Hyper& h, const std::string& n);       // T with T(n + 1) - T(n) = t(n), over t(n)
Ex zeilberger(Ex term, const std::string& k, const std::string& n, Ex first, Ex last);
Ex withFactorials(Ex e);
Ex withBinomials(Ex e);
struct Fraction { Ex c; Root root; int k; };           // c/(n - root)^k
bool split(const Hyper& h, const std::string& n, Poly& entire, std::vector<Fraction>& out);
Ex withoutAbsolutes(Ex e);
Ex infiniteSum(Ex term, const std::string& n, int64_t n0);
Ex doubleSum(Ex term, const std::string& n);           // from -infinity to infinity

} // namespace summing

#endif // SUMS_PARTS_H
