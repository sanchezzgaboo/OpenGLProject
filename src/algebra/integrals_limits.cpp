// Integrals that only have an answer with limits, such as int_0^infty e^(-x^2) dx, and the ones with limits in general. See integrals.h
#include "algebra/integrals.h"
#include "algebra/facts.h"
#include "algebra/impulses.h"
#include "algebra/transforms.h"
#include "base/background.h"

#ifdef _MSC_VER
#include <intrin.h>
#endif
#include <algorithm>
#include <cmath>
#include <complex>
#include <mutex>
#include <numeric>
#include <tuple>

namespace integrals {

// sin and cos of these arguments, sinh and cosh as powers of e
Ex asExponentials(Ex e, const std::function<bool(Ex)>& which) {
    if (e->form == Form::Power && e->args[1]->isNumber() && e->args[1]->number.n < 0) return e;
    e = rebuild(e, [&](Ex a) { return asExponentials(a, which); });
    if (e->form != Form::Call || e->args.size() != 1 || !which(e)) return e;
    const Ex u = e->args[0];
    const bool wave = e->name == "sin" || e->name == "cos";
    if (!wave && e->name != "sinh" && e->name != "cosh") return e;
    const Ex p = wave ? times(unitJ(), u) : u, a = exponential(expand(p)), b = exponential(expand(negative(p)));
    if (e->name == "cos" || e->name == "cosh") return over(plus(a, b), num(2));
    return over(minus(a, b), e->name == "sin" ? times(num(2), unitJ()) : num(2));
}

// e = real + j imaginary, when all the letters are real
void sides(Ex e, Ex& real, Ex& imaginary) {
    std::vector<Ex> a, b;
    const Ex open = expand(e);
    for (Ex t : open->form == Form::Sum ? open->args : std::vector<Ex>{open}) {
        if (!t->unit) { a.push_back(t); continue; }
        const Ex p = over(t, unitJ());
        if (p->unit) throw AlgebraError("complex");
        b.push_back(p);
    }
    real = add(a); imaginary = add(b);
}

// The sign is known when all the letters have a value
bool Integrator::fixed(Ex e) const {
    std::set<std::string> names;
    collectVariables(toNode(e), names);
    return std::all_of(names.begin(), names.end(), [&](const std::string& n) { return known_.count(n) > 0; }) || provenSign(e);
}
Ex Integrator::signed_(Ex e) const {
    if (e->is(0)) return e;
    if (!fixed(e)) return call("sign", {e});
    return num(signOf(e));
}
Ex Integrator::absolute(Ex e) const {                  // |e|, and only e when it is positive
    std::vector<Ex> out;
    for (Ex f : e->form == Form::Product ? e->args : std::vector<Ex>{e}) {
        const int s = fixed(f) ? signOf(f) : 0;
        out.push_back(s > 0 ? f : s < 0 ? negative(f) : call("abs", {f}));
    }
    return mul(out);
}
// The integral exists only when e > 0. When some letter has no value, this is part of the answer
bool Integrator::needs(Ex e) {
    if (e->unit) return false;
    if (signOf(e) <= 0) return false;
    if (!fixed(e) && std::find(needed_.begin(), needed_.end(), e) == needed_.end()) needed_.push_back(e);
    return true;
}

// From -infinity to infinity: R(x) e^E, where E is a polynomial. See A. Erdelyi, "Tables of Integral Transforms", 1954
Ex Integrator::wholeTerm(Ex R, Ex E) {
    const Ex pi = constantPi(), j = unitJ();
    std::vector<Ex> c;
    Ex a, b, e0;
    if (in(E) && quadratic(E, a, b, e0)) {             // Gaussian: the moments around its center, which can be complex
        Ex real, other;
        if (!coefficients(R, c)) return nullptr;
        sides(a, real, other);
        a = negative(a);
        if (!needs(negative(real))) return nullptr;
        const Ex center = over(b, times(num(2), a)), spread = over(num(1), times(num(2), a));
        std::vector<Ex> terms;
        for (size_t n = 0; n < c.size(); n++) {
            Rational ways = 1;
            for (size_t k = 0; 2 * k <= n; k++) {      // n! / ((2k)! (n - 2k)!) (2k - 1)!!
                terms.push_back(mul({c[n], num(ways), power(spread, num((int64_t)k)), power(center, num((int64_t)(n - 2 * k)))}));
                ways = ways * Rational((int64_t)((n - 2 * k) * (n - 2 * k > 0 ? n - 2 * k - 1 : 0)), (int64_t)(2 * (k + 1)));
            }
        }
        return mul({root(over(pi, a)), exponential(expand(plus(e0, over(times(b, b), times(num(4), a))))), expand(add(terms))});
    }
    // e^(j w x)
    Ex slope = in(E) ? expand(d(E)) : num(0), real, w;
    if (in(slope)) return nullptr;
    sides(slope, real, w);
    if (!real->is(0)) return nullptr;
    const Ex outside = exponential(expand(substitute(E, X_, num(0)))), W = absolute(w), s = signed_(w);
    // The answer for w > 0 is F(w), and for w < 0 its conjugate
    auto both = [&](Ex F) {
        Ex x, y;
        F = expand(withoutExponentials(F));
        sides(F, x, y);
        return times(outside, plus(x, mul({j, s, y})));
    };
    std::vector<Ex> quadratics, others;
    int64_t n = 0;
    for (Ex f : R->form == Form::Product ? R->args : std::vector<Ex>{R}) {
        if (f == X_) n++;
        else if (f->form == Form::Power && f->args[0] == X_ && f->args[1]->isNumber() && f->args[1]->number.integer()) n += f->args[1]->number.n;
        else if (!f->is(1)) (f->form == Form::Power && f->args[1]->isNumber() && quadratic(f->args[0], a, b, e0) ? quadratics : others).push_back(f);
    }
    if (quadratics.empty() && others.empty()) {
        if (n >= 0 || n < -8) return nullptr;
        others.push_back(power(X_, num(n)));
        n = 0;
    }
    if (others.size() == 1 && quadratics.empty() && n == 0) {
        const Ex f = others[0];
        if (f->form == Form::Power && f->args[1]->isNumber() && f->args[1]->number.integer() && f->args[1]->number.n < 0 && linear(f->args[0], a, b)) {
            // Finite part of e^(jwx)/x^m. The sum of these pieces has no pole, as in sin(x)/x
            const int64_t m = -f->args[1]->number.n;
            Ex r = mul({pi, j, s, power(times(j, w), num(m - 1)), exponential(expand(negative(over(mul({j, w, b}), a)))), power(a, num(-m))});
            for (int64_t i = 2; i < m; i++) r = over(r, num(i));
            return times(outside, r);
        }
        if (f->form == Form::Power && f->args[0]->isCall("cosh") && linear(f->args[0]->args[0], a, b) && b->is(0)) {
            const Ex A = absolute(a), u = over(times(pi, w), times(num(2), A));
            if (f->args[1]->is(-1)) return mul({outside, over(pi, A), power(call("cosh", {u}), num(-1))});
            if (f->args[1]->is(-2)) return w->is(0) ? over(times(num(2), outside), A) : mul({outside, over(times(pi, w), times(a, a)), power(call("sinh", {u}), num(-1))});
        }
        return nullptr;
    }
    if (!others.empty() || n < 0) return nullptr;
    if (quadratics.size() == 2) {                      // 1/(Q1 Q2) = (a1/Q1 - a2/Q2)/(a1 c2 - a2 c1)
        Ex a2, b2, c2;
        const Ex p = quadratics[0], q = quadratics[1];
        if (!p->args[1]->is(-1) || !q->args[1]->is(-1) || !quadratic(p->args[0], a, b, e0) || !quadratic(q->args[0], a2, b2, c2) || !b->is(0) || !b2->is(0)) return nullptr;
        const Ex x = wholeTerm(times(power(X_, num(n)), p), E), y = wholeTerm(times(power(X_, num(n)), q), E);
        return x && y ? over(minus(times(a, x), times(a2, y)), expand(minus(times(a, c2), times(a2, e0)))) : nullptr;
    }
    const Ex Q = quadratics[0];
    quadratic(Q->args[0], a, b, e0);
    const Ex under = expand(minus(over(e0, a), over(times(b, b), mul({num(4), a, a}))));     // Q = a ((x - m)^2 + under)
    if (a->unit || under->unit || !needs(under)) return nullptr;
    const Ex g = root(under), m = over(b, times(num(-2), a));
    const Rational p = Q->args[1]->number;
    if (p.integer()) {                                 // residues, on the side where e^(jwx) decreases
        const int64_t order = -p.n;
        if (order < 1 || order > 6 || n > 2 * order - (w->is(0) ? 2 : 1)) return nullptr;
        const Ex z = symbol("z'"), top = plus(m, times(j, g)), low = minus(m, times(j, g));
        Ex h = mul({exponential(mul({j, W, z})), power(z, num(n)), power(minus(z, low), num(-order))});
        for (int64_t i = 1; i < order; i++) h = over(differentiate(h, "z'"), num(i));
        h = substitute(h, minus(z, low), times(num(2), times(j, g)));
        return both(mul({num(2), pi, j, power(a, num(-order)), expand(substitute(h, z, top))}));
    }
    if (n == 0 && !w->is(0)) {                         // potential of a line and field of a wire
        const Ex u = times(g, W), turn = exponential(mul({j, w, m}));
        if (p == Rational(-1, 2)) return mul({outside, num(2), power(a, num({-1, 2})), call("besselK", {num(0), u}), turn});
        if (p == Rational(-3, 2)) return mul({outside, num(2), power(a, num({-3, 2})), W, power(g, num(-1)), call("besselK", {num(1), u}), turn});
    }
    return nullptr;
}

// 1/(a + j w) = (a - j w)/(a^2 + w^2)
Ex realBelow(Ex e) {
    if (!e->unit) return e;
    if (e->form == Form::Power && e->args[1]->isNumber() && e->args[1]->number.integer() && e->args[1]->number.n < 0 && e->args[0]->form == Form::Sum) {
        Ex x, y;
        sides(e->args[0], x, y);
        return times(power(minus(x, times(unitJ(), y)), num(-e->args[1]->number)), power(expand(plus(times(x, x), times(y, y))), e->args[1]));
    }
    return rebuild(e, realBelow);
}

// A sum of R(x) e^E
Ex Integrator::whole(Ex f, bool half) {
    const Ex e = expand(realBelow(asExponentials(f, [&](Ex c) { return in(c); })));
    std::vector<Ex> out;
    for (Ex t : e->form == Form::Sum ? e->args : std::vector<Ex>{e}) {
        std::vector<Ex> constant, rest;
        Ex exponent = num(0);
        for (Ex g : t->form == Form::Product ? t->args : std::vector<Ex>{t}) {
            if (!in(g)) constant.push_back(g);
            else if (g->form == Form::Power && !in(g->args[0])) exponent = plus(exponent, times(ln(g->args[0]), g->args[1]));
            else rest.push_back(g);
        }
        const Ex r = half ? halfTerm(mul(rest), expand(exponent)) : wholeTerm(mul(rest), expand(exponent));
        if (!r) return nullptr;
        out.push_back(times(mul(constant), r));
    }
    Ex r = add(out);
    if (r->unit) {
        r = expand(withoutExponentials(r));
        if (!f->unit) { Ex x, y; sides(r, x, y); r = x; }
    }
    return r;
}

// From 0 to infinity: R(x) e^E
Ex Integrator::halfTerm(Ex R, Ex E) {
    Ex a, b, c;
    const Ex e0 = exponential(expand(substitute(E, X_, num(0))));
    Rational n = 0;
    std::vector<Ex> others;
    for (Ex f : R->form == Form::Product ? R->args : std::vector<Ex>{R}) {
        if (f == X_) n = n + Rational(1);
        else if (f->form == Form::Power && f->args[0] == X_ && f->args[1]->isNumber()) n = n + f->args[1]->number;
        else if (!f->is(1)) others.push_back(f);
    }
    if (in(E) && quadratic(E, a, b, c)) {              // x e^(-a x^2) J0(b x)
        const Ex s = negative(a);
        if (others.size() != 1 || !others[0]->isCall("besselJ") || !others[0]->args[0]->is(0) || !b->is(0) || !(n == Rational(1)) || !linear(others[0]->args[1], a, b) || !b->is(0) || !needs(s)) return nullptr;
        return mul({e0, over(num(1), times(num(2), s)), exponential(negative(over(times(a, a), times(num(4), s))))});
    }
    Ex slope = in(E) ? expand(d(E)) : num(0), real, w;
    if (in(slope)) return nullptr;
    sides(slope, real, w);
    const Ex s = negative(slope);
    if (others.empty()) {                              // Laplace transform of x^n
        if (n.value() <= -1 || !needs(negative(real))) return nullptr;
        if (slope->unit && !n.integer()) return nullptr;
        Ex top = nullptr;
        if (n.integer()) top = n.n <= 20 ? call("fact", {num(n)}) : nullptr;
        else if (n.d == 2) { top = root(constantPi()); for (Rational k(1, 2); k.value() < n.value() + 0.75; k = k + Rational(1)) top = times(top, num(k)); if (n == Rational(-1, 2)) top = root(constantPi()); }
        else top = call("fact", {num(n)});
        if (!top) return nullptr;
        if (slope->unit) {                             // 1/(a + jw) = (a - jw)/(a^2 + w^2)
            const Ex size = expand(plus(times(real, real), times(w, w)));
            return mul({e0, top, power(expand(plus(negative(real), times(unitJ(), w))), num(n + Rational(1))), power(size, num(-n - Rational(1)))});
        }
        return mul({e0, top, power(s, num(-n - Rational(1)))});
    }
    if (others.size() != 1 || slope->unit) return nullptr;
    const Ex f = others[0];
    if (f->isCall("besselJ") && f->args[0]->isNumber() && f->args[0]->number.integer() && f->args[0]->number.n >= 0 && f->args[0]->number.n < 9 && linear(f->args[1], a, b) && b->is(0)) {
        const int64_t m = f->args[0]->number.n;
        const Ex size = root(expand(plus(times(s, s), times(a, a))));
        if (slope->is(0)) return n == Rational(0) ? over(m % 2 ? signed_(a) : num(1), absolute(a)) : n == Rational(-1) && m ? over(m % 2 ? signed_(a) : num(1), num(m)) : nullptr;
        if (!needs(s)) return nullptr;
        const Ex q = over(minus(size, s), a);
        if (n == Rational(0)) return mul({e0, power(q, num(m)), power(size, num(-1))});
        if (n == Rational(-1) && m) return mul({e0, power(q, num(m)), num({1, m})});
        if (n == Rational(1) && m == 0) return mul({e0, s, power(size, num(-3))});
        return nullptr;
    }
    // x^3/(e^x - 1), from the law of Stefan and Boltzmann
    if (f->form == Form::Power && f->args[1]->is(-1) && f->args[0]->form == Form::Sum && f->args[0]->args.size() == 2 && !in(E) && n.integer() && n.n % 2 == 1 && n.n > 0 && n.n < 8) {
        Ex one = nullptr, grows = nullptr;
        for (Ex t : f->args[0]->args) (in(t) ? grows : one) = t;
        if (!one || !grows) return nullptr;
        Ex side = num(1);
        if (grows->form == Form::Product && grows->args[0]->is(-1)) { grows = negative(grows); one = negative(one); side = num(-1); }
        if (grows->form != Form::Power || in(grows->args[0]) || !(one->is(1) || one->is(-1)) || !linear(times(ln(grows->args[0]), grows->args[1]), a, b) || !b->is(0) || !needs(a)) return nullptr;
        static const Rational ZETA[] = {{1, 6}, {1, 90}, {1, 945}, {1, 9450}};       // zeta(2k) / pi^(2k)
        Ex r = mul({num(ZETA[n.n / 2]), power(constantPi(), num(n + Rational(1))), call("fact", {num(n)}), power(a, num(-n - Rational(1)))});
        if (one->is(1)) r = times(r, num(Rational(1) - Rational(1, 1ll << n.n)));
        return mul({side, e0, r});
    }
    return nullptr;
}

bool Integrator::growth(Ex f, int side, Growth& g) {
    const Ex zero_ = num(0);
    if (!in(f)) { g.c = f; return true; }
    if (f == X_) { g.p = 1; g.c = num(side); return true; }
    auto same = [](const Growth& a, const Growth& b) { return std::fabs(a.e - b.e) < 1e-9 && std::fabs(a.p - b.p) < 1e-9 && a.logs == b.logs; };
    switch (f->form) {
    case Form::Sum: {
        std::vector<Growth> all;
        for (Ex t : f->args) { Growth a; if (!growth(t, side, a)) return false; all.push_back(a); }
        g = all[0];
        for (const Growth& a : all) if (std::tuple(a.e, a.p, a.logs) > std::tuple(g.e, g.p, g.logs)) g = a;
        std::vector<Ex> c;
        g.wave = false;
        for (const Growth& a : all) if (same(a, g)) { c.push_back(a.c); g.wave = g.wave || a.wave; }
        g.c = expand(add(c));
        return !g.c->is(0) || (g.e == 0 && g.p == 0 && g.logs == 0);
    }
    case Form::Product: {
        g.c = num(1);
        for (Ex t : f->args) { Growth a; if (!growth(t, side, a)) return false; g.e += a.e; g.p += a.p; g.logs += a.logs; g.wave = g.wave || a.wave; g.c = times(g.c, a.c); }
        return true;
    }
    case Form::Power: {
        const Ex p = f->args[1];
        if (!in(p) && p->isNumber()) {
            Growth a;
            if (!growth(f->args[0], side, a) || (a.wave && p->number.n < 0)) return false;
            const double n = p->number.value();
            g = a; g.e *= n; g.p *= n; g.logs *= n;
            g.c = a.wave ? a.c : power(a.c, p);
            return true;
        }
        if (in(f->args[0])) return false;
        Ex real, other;
        sides(times(ln(f->args[0]), p), real, other);
        Growth a, b;
        if (!growth(real, side, a) || !growth(other, side, b)) return false;
        g.wave = b.p > 0;
        if (a.p > 0) { if (!needs(a.c) && !needs(negative(a.c))) return false; g.e = signOf(a.c) * std::pow(1000, a.p); g.c = num(1); return true; }
        g.c = a.p < 0 ? num(1) : exponential(a.c);
        return true;
    }
    case Form::Call: {
        Growth a;
        const std::string& n = f->name;
        if (f->args.size() != 1 || !growth(f->args[0], side, a) || a.e != 0) return false;
        if (n == "sin" || n == "cos") { if (a.p > 0) { g.wave = true; g.c = num(1); return true; } if (a.wave) return false; g.c = call(n, {a.p < 0 ? zero_ : a.c}); return true; }
        if (a.wave) return false;
        if (n == "abs") { g = a; g.c = call("abs", {a.c}); return true; }
        if (n == "ln") { if (a.p != 0) { g.logs = 1; g.c = num(a.p > 0 ? 1 : -1); } else g.c = ln(a.c); return true; }
        if (a.p <= 0 && a.logs == 0) { g.c = call(n, {a.p < 0 ? zero_ : a.c}); return true; }
        const int s = signOf(a.c);
        if (!s) return false;
        if (n == "erf" || n == "tanh" || n == "sign") { g.c = num(s); return true; }
        if (n == "atan" || n == "Si") { g.c = times(num({s, 2}), constantPi()); return true; }
        g.c = num(1);
        if (n == "Ci") { g.p = -1; return true; }
        if (n == "Ei" || n == "cosh" || n == "sinh") { g.e = (n == "Ei" ? s : 1) * std::pow(1000, a.p); if (n == "sinh") g.c = num(s); return true; }
        return false;
    }
    default: return false;
    }
}

// Value of an antiderivative at infinity, or null
Ex Integrator::atInfinity(Ex F, int side) {
    F = expand(F);
    std::vector<Ex> out, left;
    double logs = 0;
    for (Ex t : F->form == Form::Sum ? F->args : std::vector<Ex>{F}) {
        Growth g;
        if (growth(t, side, g)) {
            if (g.e < 0 || (g.e == 0 && (g.p < 0 || (g.p == 0 && g.logs < 0)))) continue;
            if (g.e == 0 && g.p == 0 && g.logs == 0 && !g.wave) { out.push_back(g.c); continue; }
        }
        left.push_back(t);
    }
    if (left.empty()) return add(out);
    // ln|x + 1| - ln|x + 2|
    bool onlyLogs = true;
    std::vector<Ex> slopes;
    for (Ex t : left) {
        Ex c = num(1), u = nullptr;
        for (Ex a : t->form == Form::Product ? t->args : std::vector<Ex>{t}) { if (!in(a)) c = times(c, a); else if (a->isCall("ln") && !u) u = a->args[0]; else onlyLogs = false; }
        Growth g;
        if (!u || !onlyLogs || !growth(u, side, g) || g.e != 0 || g.logs != 0 || g.wave) { onlyLogs = false; break; }
        logs += g.p;
        slopes.push_back(times(c, num(Rational(std::llround(g.p * 2), 2))));
        out.push_back(times(c, ln(call("abs", {g.c}))));
    }
    if (onlyLogs) return expand(add(slopes))->is(0) ? add(out) : nullptr;
    const Ex joined = together(add(left));
    Growth g;
    if (left.size() < 2 || !growth(joined, side, g) || g.e > 0 || g.wave || (g.e == 0 && g.p > 0)) return nullptr;
    if (g.e == 0 && g.p == 0) out.push_back(g.c);
    return add(out);
}

// c + P cos(w x) + Q sin(w x) = c + A cos(w x + phase)
bool Integrator::oneWave(Ex e, Ex& c, Ex& A, Ex& w, Ex& phase) const {
    std::vector<Ex> constants, P, Q;
    Ex own = nullptr, amplitude = nullptr;
    w = nullptr;
    int count = 0;
    for (Ex t : e->form == Form::Sum ? e->args : std::vector<Ex>{e}) {
        if (!in(t)) { constants.push_back(t); continue; }
        std::vector<Ex> k;
        Ex wave_ = nullptr, a, b;
        for (Ex f : t->form == Form::Product ? t->args : std::vector<Ex>{t}) { if (!in(f)) k.push_back(f); else if (!wave_ && (f->isCall("sin") || f->isCall("cos"))) wave_ = f; else return false; }
        if (!wave_ || !linear(wave_->args[0], a, b)) return false;
        const bool turned = w && a != w;
        if (turned && a != negative(w)) return false;
        if (!w) w = a;
        if (turned) b = negative(b);
        const Ex size = mul(k), C = call("cos", {b}), S = call("sin", {b});
        const bool sine = wave_->isCall("sin");
        const Ex sign = turned && sine ? num(-1) : num(1);
        P.push_back(mul({sign, size, sine ? S : C})); Q.push_back(mul({sign, size, sine ? C : negative(S)}));
        amplitude = times(sign, size);
        own = sine ? minus(b, over(constantPi(), num(2))) : b;
        count++;
    }
    if (!w) return false;
    c = add(constants);
    if (count == 1) { A = amplitude; phase = own; return true; }
    const Ex p = singleWaves(add(P)), q = singleWaves(add(Q));
    if (p->unit || q->unit) return false;
    if (q->is(0)) { A = p; phase = num(0); return true; }
    if (p->is(0)) { A = q; phase = over(constantPi(), num(-2)); return true; }
    A = root(singleWaves(plus(times(p, p), times(q, q))));
    phase = negative(call("atan", {q, p}));
    return true;
}

// The numerator with v = w x + phase: even[i] cos(v)^i, and odd[i] sin(v) cos(v)^i
bool Integrator::inWave(Ex e, Ex w, Ex phase, std::vector<Ex>& even, std::vector<Ex>& odd, bool multiples) const {
    e = singleWaves(e);
    auto put = [](std::vector<Ex>& to, size_t i, Ex v) { while (to.size() <= i) to.push_back(num(0)); to[i] = plus(to[i], v); };
    for (Ex t : e->form == Form::Sum ? e->args : std::vector<Ex>{e}) {
        std::vector<Ex> k;
        Ex wave_ = nullptr, a, b;
        for (Ex f : t->form == Form::Product ? t->args : std::vector<Ex>{t}) { if (!in(f)) k.push_back(f); else if (!wave_ && (f->isCall("sin") || f->isCall("cos"))) wave_ = f; else return false; }
        if (!wave_) { put(even, 0, mul(k)); continue; }
        if (!linear(wave_->args[0], a, b)) return false;
        const Ex times_ = expand(over(a, w));
        if (!times_->isNumber() || !times_->number.integer() || std::abs(times_->number.n) > 12) return false;
        const int64_t m = times_->number.n, n = std::abs(m);
        const Ex rest = expand(minus(b, times(num(m), phase))), C = call("cos", {rest}), S = call("sin", {rest});
        const bool sine = wave_->isCall("sin");
        const Ex size = mul(k), p = times(size, sine ? S : C), q = mul({num(m < 0 ? -1 : 1), size, sine ? C : negative(S)});   // p cos(nv) + q sin(nv)
        if (multiples) { put(even, (size_t)n, p); put(odd, (size_t)n, q); continue; }
        // cos(nv) = T_n(cos v) and sin(nv) = sin v U_(n-1)(cos v)
        std::vector<int64_t> T0{1}, T1{0, 1}, U0{0}, U1{1};
        auto next = [](const std::vector<int64_t>& one, const std::vector<int64_t>& before) { std::vector<int64_t> r(one.size() + 1); for (size_t i = 0; i < one.size(); i++) r[i + 1] = 2 * one[i]; for (size_t i = 0; i < before.size() && i < r.size(); i++) r[i] -= before[i]; return r; };
        for (int64_t i = 0; i < n; i++) { auto a_ = next(T1, T0); T0 = T1; T1 = a_; auto b_ = next(U1, U0); U0 = U1; U1 = b_; }
        for (size_t i = 0; i < T0.size(); i++) if (T0[i]) put(even, i, times(num(T0[i]), p));
        for (size_t i = 0; i < U0.size(); i++) if (U0[i]) put(odd, i, times(num(U0[i]), q));
    }
    for (std::vector<Ex>* v : {&even, &odd}) { for (Ex& c : *v) c = expand(c); while (!v->empty() && v->back()->is(0)) v->pop_back(); }
    return true;
}

// Halves of a turn between the limits, when they start in one: from v = k pi to v = (k + n) pi. 0 if not.
// odd: the integral of the odd part is 0 only in whole turns
int64_t Integrator::halves(Ex first, Ex last, Ex w, Ex phase, bool odd) const {
    if (!first) return 0;
    const Ex turns = expand(over(times(w, minus(last, first)), constantPi()));
    if (!turns->isNumber() || !turns->number.integer() || turns->number.n == 0) return 0;
    if (turns->number.n % 2 == 0) return turns->number.n;
    const Ex start = expand(over(plus(times(w, first), phase), constantPi()));
    return !odd && start->isNumber() && start->number.integer() ? turns->number.n : 0;
}

// P(cos v) (a + b cos v)^(n/2), as the field of a ring: the powers are reduced until the elliptic integrals of the first
// and second kind. See P. Byrd and M. Friedman, "Handbook of Elliptic Integrals", 1971, formulas 291
Ex Integrator::elliptic(Ex f, Ex first, Ex last) {
    if (f->form == Form::Sum) {
        std::vector<Ex> t;
        for (Ex a : f->args) { const Ex r = elliptic(a, first, last); if (!r) return nullptr; t.push_back(r); }
        return add(t);
    }
    Ex base = nullptr;
    Rational q;
    std::vector<Ex> rest;
    for (Ex g : f->form == Form::Product ? f->args : std::vector<Ex>{f}) {
        if (g->form == Form::Power && in(g) && g->args[1]->isNumber() && g->args[1]->number.d == 2 && !base) { base = g->args[0]; q = g->args[1]->number; }
        else rest.push_back(g);
    }
    if (!base || std::abs(q.n) > 9 || base->unit) return nullptr;
    Ex a, b, w, phase;
    if (!oneWave(singleWaves(base), a, b, w, phase)) return nullptr;
    a = singleWaves(a);
    std::vector<Ex> even, odd;
    if (!inWave(mul(rest), w, phase, even, odd, false) || even.size() > 9) return nullptr;
    const int64_t n = halves(first, last, w, phase, !odd.empty());
    if (!n && first) return nullptr;
    if (!n && !odd.empty()) return nullptr;
    if (!n && signOf(b) < 0) {                         // the same wave, half a turn later
        b = negative(b); phase = expand(plus(phase, constantPi()));
        for (size_t i = 1; i < even.size(); i += 2) even[i] = negative(even[i]);
    }
    if (even.empty()) return num(0);
    // |b| = 2 p q when a = p^2 + q^2 + ..., so a + |b| = (p + q)^2 + ...
    const Ex B = n ? absolute(b) : b;
    Ex high = expand(plus(a, B)), low = expand(minus(a, B));
    auto rootOf = [&](Ex t) {
        std::vector<Ex> r;
        for (Ex g : t->form == Form::Product ? t->args : std::vector<Ex>{t})
            r.push_back(g->form == Form::Power && g->args[1]->isNumber() && g->args[1]->number.integer() && g->args[1]->number.n % 2 == 0 ? power(absolute(g->args[0]), num(g->args[1]->number.n / 2)) : root(g));
        return mul(r);
    };
    std::vector<Ex> pieces = expand(a)->form == Form::Sum ? expand(a)->args : std::vector<Ex>{};
    bool found = false;
    Ex p0 = nullptr, q0 = nullptr;
    for (size_t i = 0; i < pieces.size() && !found; i++) for (size_t k = i + 1; k < pieces.size() && !found; k++) {
        if (!expand(minus(mul({num(4), pieces[i], pieces[k]}), times(B, B)))->is(0)) continue;
        std::vector<Ex> others;
        for (size_t m = 0; m < pieces.size(); m++) if (m != i && m != k) others.push_back(pieces[m]);
        p0 = rootOf(pieces[i]); q0 = rootOf(pieces[k]);
        const Ex more = add(others);
        high = plus(power(plus(p0, q0), num(2)), more); low = plus(power(minus(p0, q0), num(2)), more);
        found = true;
    }
    // c^2 - d^2 = (c - d)(c + d), which are also in the powers of a + |b| and a - |b|
    auto factored = [&](Ex e) {
        e = expand(e);
        if (!found || e->form != Form::Sum || e->args.size() != 2) return e;
        const Ex c = power(p0, num(2)), d2 = power(q0, num(2));
        for (const int i : {0, 1}) if (expand(plus(times(e->args[1 - i], d2), times(e->args[i], c)))->is(0)) return mul({num(-1), over(e->args[i], d2), minus(p0, q0), plus(p0, q0)});
        return e;
    };
    const Ex both = times(high, low), k = over(rootOf(times(num(2), B)), rootOf(high)), v = plus(times(w, X_), phase);
    const Ex K = n ? call("ellipK", {k}) : call("ellipF", {over(v, num(2)), k}), E = n ? call("ellipE", {k}) : call("ellipE", {over(v, num(2)), k});
    // Powers of cos v as powers of D = a + b cos v: cos v = (D - a)/b
    const size_t top = even.size() - 1;
    std::vector<Ex> byPower(top + 1, num(0));
    for (size_t i = 0; i <= top; i++) {
        Rational ways = 1;
        for (size_t m = 0; m <= i; m++) {
            byPower[m] = plus(byPower[m], mul({even[i], num(ways), power(negative(a), num((int64_t)(i - m))), power(b, num(-(int64_t)i))}));
            ways = ways * Rational((int64_t)(i - m), (int64_t)(m + 1));
        }
    }
    // J_q as x K + y E + z
    struct Three { Ex x, y, z; };
    std::map<int64_t, Three> J;                        // by 2q
    const Ex rootHigh = rootOf(high);
    J[1] = {num(0), times(num(2), rootHigh), num(0)};
    J[-1] = {over(num(2), rootHigh), num(0), num(0)};
    auto border = [&](int64_t twice) { return n ? num(0) : mul({b, call("sin", {v}), power(plus(a, times(b, call("cos", {v}))), num({twice, 2}))}); };
    auto mix = [&](Three p, Ex s, Three r, Ex t) { return Three{plus(times(p.x, s), times(r.x, t)), plus(times(p.y, s), times(r.y, t)), plus(times(p.z, s), times(r.z, t))}; };
    for (int64_t t = 1; t < q.n + 2 * (int64_t)top; t += 2) {   // (1 + q) J_(q+1) = a (1 + 2q) J_q - q (a^2 - b^2) J_(q-1) + b sin v D^q
        Three r = mix(J[t], over(times(a, num(1 + t)), num({2 + t, 2})), J[t - 2], over(times(num({-t, 2}), both), num({2 + t, 2})));
        r.z = plus(r.z, over(border(t), num({2 + t, 2})));
        J[t + 2] = r;
    }
    for (int64_t t = -1; t > q.n; t -= 2) {
        const Ex under = times(num({t, 2}), both);
        Three r = mix(J[t], over(times(a, num(1 + t)), under), J[t + 2], negative(over(num({2 + t, 2}), under)));
        r.z = plus(r.z, over(border(t), under));
        J[t - 2] = r;
    }
    Ex x = num(0), y = num(0), z = num(0);
    for (size_t m = 0; m <= top; m++) {
        const Ex c = factored(byPower[m]);
        const Three& j = J.at(q.n + 2 * (int64_t)m);
        x = plus(x, times(c, j.x)); y = plus(y, times(c, j.y)); z = plus(z, times(c, j.z));
    }
    const Ex r = add({times(x, K), times(y, E), z});
    return over(times(num(n ? n : 1), r), w);
}

// e^(A cos v) cos(m v) in whole turns, with A real (I_m) or imaginary (J_m)
Ex Integrator::besselIntegral(Ex f, Ex first, Ex last) {
    Ex a_, b_;
    const Ex e = singleWaves(asExponentials(f, [&](Ex c) { return in(c) && !linear(c->args[0], a_, b_); }));
    std::vector<Ex> out;
    for (Ex t : e->form == Form::Sum ? e->args : std::vector<Ex>{e}) {
        Ex exponent = num(0);
        std::vector<Ex> rest;
        for (Ex g : t->form == Form::Product ? t->args : std::vector<Ex>{t}) {
            if (g->form == Form::Power && in(g) && !in(g->args[0])) exponent = plus(exponent, times(ln(g->args[0]), g->args[1])); else rest.push_back(g);
        }
        Ex c, A, w, phase, real, z;
        // e^(jnx) next to it is another wave
        Ex slope = num(0), open = singleWaves(exponent);
        std::vector<Ex> waves;
        for (Ex p : open->form == Form::Sum ? open->args : std::vector<Ex>{open}) { const Ex k = in(p) ? expand(d(p)) : nullptr; if (k && !in(k)) slope = plus(slope, k); else waves.push_back(p); }
        open = add(waves);
        if (!in(open)) return nullptr;
        if (!slope->is(0)) { const Ex u = times(over(slope, unitJ()), X_); if (u->unit) return nullptr; rest.push_back(plus(call("cos", {u}), times(unitJ(), call("sin", {u})))); }
        // Real and imaginary sides separately, because the wave needs real sizes
        sides(open, real, z);
        const bool imaginary = in(z);
        if (imaginary && in(real)) return nullptr;
        if (!oneWave(imaginary ? z : real, c, A, w, phase)) return nullptr;
        const Ex outside = exponential(imaginary ? plus(real, times(unitJ(), c)) : plus(c, times(unitJ(), z)));
        std::vector<Ex> even, odd;
        if (!inWave(mul(rest), w, phase, even, odd, true)) return nullptr;
        while (!odd.empty() && odd.back()->is(0)) odd.pop_back();
        const int64_t n = halves(first, last, w, phase, !odd.empty());
        if (!n) return nullptr;
        std::vector<Ex> sum_;
        for (size_t m = 0; m < even.size(); m++) sum_.push_back(mul({even[m], imaginary ? power(unitJ(), num((int64_t)m)) : num(1), call(imaginary ? "besselJ" : "besselI", {num((int64_t)m), A})}));
        out.push_back(mul({outside, num(n), constantPi(), power(w, num(-1)), add(sum_)}));
    }
    Ex r = add(out);
    if (r->unit) { r = expand(r); if (!f->unit) { Ex x, y; sides(r, x, y); r = x; } }
    return r;
}

// ------------------------------------------------------------------ Limits

// With an infinite limit
Ex Integrator::improper(Ex f, Ex first, Ex last) {
    if (first == infinity() || last == negative(infinity())) { const Ex r = improper(f, last, first); return r ? negative(r) : nullptr; }
    Ex r = nullptr;
    try {
        if (endless(first) && endless(last)) {
            r = whole(f, false);
            if (!r) {                                  // two halves
                const Ex a = improper(f, num(0), last), b = a ? improper(f, first, num(0)) : nullptr;
                return b ? plus(a, b) : nullptr;
            }
        } else if (endless(first)) return improper(substitute(f, X_, negative(X_)), negative(last), infinity());
        else {
            const Ex g = first->is(0) ? f : substitute(f, X_, plus(X_, first));
            r = whole(g, true);
            if (!r && first->is(0) && zero(minus(f, substitute(f, X_, negative(X_))))) { r = whole(f, false); if (r) r = over(r, num(2)); }
        }
    } catch (const AlgebraError&) {}
    if (r) return r;
    needed_.clear();
    const Ex F = tidy(integrate(f));
    if (!F) return nullptr;
    const Ex b = atInfinity(F, 1), a = !b ? nullptr : endless(first) ? atInfinity(F, -1) : substitute(F, X_, first);
    return a ? minus(b, a) : nullptr;
}

// When there is no antiderivative with known functions
Ex Integrator::special(Ex f, Ex first, Ex last) {
    for (const auto method : {&Integrator::elliptic, &Integrator::besselIntegral}) {
        try { if (const Ex r = (this->*method)(f, first, last)) return r; } catch (const AlgebraError&) {}
        if (!first->is(0) || !zero(minus(f, substitute(f, X_, negative(X_))))) continue;
        try { if (const Ex r = (this->*method)(f, negative(last), last)) return over(r, num(2)); } catch (const AlgebraError&) {}
    }
    return nullptr;
}

// sqrt(x^2 + 4 x^4) is |x| sqrt(1 + 4 x^2), as in the area of a paraboloid
static Ex outOfRoots(Ex e, Ex x) {
    if (e->form == Form::Power && e->args[0]->form == Form::Sum && e->args[1]->isNumber() && e->args[1]->number.d == 2) {
        int64_t least = 1000;
        for (Ex t : e->args[0]->args) {
            int64_t power_ = 0;
            for (Ex a : t->form == Form::Product ? t->args : std::vector<Ex>{t}) {
                if (a == x) power_ = 1;
                else if (a->form == Form::Power && a->args[0] == x && a->args[1]->isNumber() && a->args[1]->number.d == 1) power_ = a->args[1]->number.n;
            }
            least = std::min(least, power_);
        }
        if (least >= 2) {
            const int64_t half = least / 2;
            std::vector<Ex> rest;
            for (Ex t : e->args[0]->args) rest.push_back(over(t, power(x, num(2 * half))));
            return times(power(call("abs", {x}), num(Rational(half) * e->args[1]->number * Rational(2))), power(add(rest), e->args[1]));
        }
    }
    return rebuild(e, [&](Ex a) { return outOfRoots(a, x); });
}

Ex Integrator::between(Ex f, const std::string& x, Ex first, Ex last) {
    x_ = x; X_ = symbol(x);
    f = outOfRoots(f, X_);
    needed_.clear();
    pieces.clear();
    // Places where a jump or a corner divides the integral, when the limits are known
    std::set<std::string> names;
    for (Ex e : {first, last}) collectVariables(toNode(e), names);
    Values base;                                       // of all the letters
    {
        std::set<std::string> all = names;
        collectVariables(toNode(f), all);
        double v = 1.37;
        for (const std::string& n : all) {
            const auto it = known_.find(n);
            base[n] = it != known_.end() ? it->second : Value(v);
            v = std::fmod(v * 1.618 + 0.3, 2) + 0.4;
        }
        if (hasFacts()) { std::set<std::string> free; for (const std::string& n : all) if (n != x && !known_.count(n)) free.insert(n); obey(base, free); }
        if (std::all_of(names.begin(), names.end(), [&](const std::string& n) { return known_.count(n) > 0; })) names.clear();
    }
    std::vector<Ex> cuts{first};
    std::vector<Ex> corners;
    std::function<void(Ex)> look = [&](Ex e) {
        if ((e->isCall("sign") || e->isCall("abs") || e->isCall("floor") || e->isCall("ceil") || e->isCall("round") || e->isCall("mod") || e->isCall("min") || e->isCall("max") || e->isCall("step") || e->isCall("rect") || e->form == Form::Choose) && in(e)) corners.push_back(e);
        for (Ex a : e->args) look(a);
    };
    look(f);
    if (names.empty() && !corners.empty()) {
        const double from = compute(toNode(first), base, {}).re, to = compute(toNode(last), base, {}).re;
        if (!(from < to)) return nullptr;
        std::vector<std::pair<double, Ex>> places;
        auto add_ = [&](Ex p) { if (has(p, x_)) return; if (!fixed(p)) throw AlgebraError("corner"); const double q = compute(toNode(p), base, {}).re; if (q > from + 1e-12 && q < to - 1e-12) places.push_back({q, p}); };
        std::function<void(Ex)> roots = [&](Ex u) {    // where u = 0
            Ex a, b, c;
            if (!in(u)) return;
            Ex absolute_ = nullptr;                    // |x| - 1 is 0 where x - 1 or -x - 1 are 0
            std::function<void(Ex)> find = [&](Ex e) { if (e->isCall("abs") && in(e)) absolute_ = e; for (Ex g : e->args) find(g); };
            find(u);
            if (absolute_) { const Ex v = absolute_->args[0]; roots(v); if (u != absolute_) for (Ex w : {v, negative(v)}) roots(expand(substitute(u, absolute_, w))); return; }
            if (linear(u, a, b)) { add_(negative(over(b, a))); return; }
            if (quadratic(u, a, b, c)) {
                const Ex disc = expand(minus(times(b, b), mul({num(4), a, c})));
                if (signOf(disc) > 0) for (const int s : {-1, 1}) add_(over(minus(times(num(s), root(disc)), b), times(num(2), a)));
                return;
            }
            if (u->form == Form::Product) { for (Ex g : u->args) if (g->form != Form::Power || g->args[1]->number.n > 0) roots(g); return; }
            if ((u->isCall("sin") || u->isCall("cos")) && linear(u->args[0], a, b)) {
                const double slope = compute(toNode(a), base, {}).re, shift = compute(toNode(b), base, {}).re, pi = 3.14159265358979323846, half = u->isCall("cos") ? 0.5 : 0;
                double low = (slope * from + shift) / pi - half, high = (slope * to + shift) / pi - half;
                if (low > high) std::swap(low, high);
                if (!(high - low < 60)) throw AlgebraError("corner");
                for (double k = std::ceil(low); k <= high; k++) add_(over(minus(times(plus(num((int64_t)k), num(half > 0 ? Rational(1, 2) : Rational(0))), constantPi()), b), a));
                return;
            }
            throw AlgebraError("corner");
        };
        auto steps = [&](Ex u, Rational shift) {       // where u + shift is an integer
            Ex a, b;
            if (!in(u)) return;
            if (!linear(u, a, b)) throw AlgebraError("corner");
            if (endless(first) || endless(last)) throw AlgebraError("corner");
            double low = compute(toNode(substitute(u, X_, first)), base, {}).re + shift.value(), high = compute(toNode(substitute(u, X_, last)), base, {}).re + shift.value();
            if (low > high) std::swap(low, high);
            if (!(high - low < 60)) throw AlgebraError("corner");
            for (double k = std::ceil(low); k <= high; k++) add_(over(minus(num(Rational((int64_t)k) - shift), b), a));
        };
        std::function<void(Ex)> conditions = [&](Ex c) {
            if (c->form != Form::Compare) return;
            if (c->op == '&') { conditions(c->args[0]); conditions(c->args[1]); } else roots(expand(minus(c->args[0], c->args[1])));
        };
        for (Ex e : corners) {
            if (e->form == Form::Choose) conditions(e->args[0]);
            else if (e->name == "floor" || e->name == "ceil") steps(e->args[0], 0);
            else if (e->name == "step") roots(e->args[0]);
            else if (e->name == "rect") for (const int s : {-1, 1}) roots(expand(plus(e->args[0], num({s, 2}))));
            else if (e->name == "round") steps(e->args[0], {1, 2});
            else if (e->name == "mod") { if (in(e->args[1])) return nullptr; steps(over(e->args[0], e->args[1]), 0); }
            else if (e->name == "min" || e->name == "max") roots(expand(minus(e->args[0], e->args[1])));
            else roots(e->args[0]);
        }
        std::sort(places.begin(), places.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        double before = from;
        for (const auto& [q, p] : places) if (q > before + 1e-9) {
            // Their order is an assumption, when they depend on the sliders
            if (!endless(cuts.back())) signOf(minus(p, cuts.back()));
            if (!endless(last)) signOf(minus(last, p));
            cuts.push_back(p); before = q;
        }
    }
    cuts.push_back(last);
    std::vector<Ex> total;
    for (size_t i = 0; i + 1 < cuts.size(); i++) {
        Ex g = f;
        if (cuts.size() > 2 || (names.empty() && !corners.empty())) {      // inside of each part there are no jumps
            const double left = compute(toNode(cuts[i]), base, {}).re, right = compute(toNode(cuts[i + 1]), base, {}).re;
            Values at = base;
            at[x_] = std::isinf(left) ? (std::isinf(right) ? 0.1 : right - 1) : std::isinf(right) ? left + 1 : 0.5 * (left + right);
            std::function<Ex(Ex)> flat = [&](Ex e) -> Ex {
                if (e->form == Form::Choose) return compute(callBuiltin("abs", toNode(e->args[0])), at, {}).re != 0 ? flat(e->args[1]) : flat(e->args[2]);
                const Ex r = rebuild(e, flat);
                if (r->form != Form::Call || !in(r)) return r;
                auto value = [&](Ex u) { return compute(toNode(u), at, {}).re; };
                const std::string& n = r->name;
                if (n == "sign") return num(value(r->args[0]) > 0 ? 1 : -1);
                if (n == "step") return num(value(r->args[0]) > 0);
                if (n == "rect") return num(std::fabs(value(r->args[0])) < 0.5);
                if (n == "abs") return value(r->args[0]) > 0 ? r->args[0] : negative(r->args[0]);
                if (n == "floor" || n == "ceil" || n == "round") return num((int64_t)std::llround(value(r)));
                if (n == "mod") return minus(r->args[0], times(num((int64_t)std::floor(value(over(r->args[0], r->args[1])))), r->args[1]));
                if (n == "min" || n == "max") return (value(r->args[0]) < value(r->args[1])) == (n == "min") ? r->args[0] : r->args[1];
                return r;
            };
            g = flat(f);
        }
        if (g->form == Form::Undefined) return nullptr;
        const auto found = [&](Ex value) { total.push_back(value); pieces.push_back({cuts[i], cuts[i + 1], g, value}); };
        if (g->is(0)) { found(g); continue; }
        if (endless(cuts[i]) || endless(cuts[i + 1])) {
            const std::vector<Ex> before = needed_;
            const Ex r = improper(g, cuts[i], cuts[i + 1]);
            if (!r) return nullptr;
            for (Ex e : before) if (std::find(needed_.begin(), needed_.end(), e) == needed_.end()) needed_.push_back(e);
            found(r);
            continue;
        }
        // In whole turns, the elliptic and Bessel integrals are shorter than with an antiderivative
        if (const Ex r = special(g, cuts[i], cuts[i + 1])) { found(r); continue; }
        Ex F = tidy(integrate(g));
        if (!F && g->unit) F = tidy(integrate(expand(withoutExponentials(g))));
        if (!F) return nullptr;
        auto at = [&](Ex p) -> Ex {
            try { return substitute(F, X_, p); } catch (const AlgebraError&) { if (!p->is(0)) throw; }
            std::vector<Ex> rest;                      // x^a ln(x)^k is 0 at 0
            const Ex open = expand(F);
            for (Ex t : open->form == Form::Sum ? open->args : std::vector<Ex>{open}) {
                bool power_ = false, others = false;
                for (Ex a : t->form == Form::Product ? t->args : std::vector<Ex>{t}) {
                    const Ex b = a->form == Form::Power ? a->args[0] : a;
                    if (b == X_ && (a == b || (a->args[1]->isNumber() && a->args[1]->number.n > 0))) power_ = true;
                    else if (in(a) && !(b->isCall("ln") && (a == b || (a->args[1]->isNumber() && a->args[1]->number.n > 0)) && (b->args[0] == X_ || b->args[0] == call("abs", {X_})))) others = true;
                }
                if (!power_ || others) rest.push_back(t);
            }
            return substitute(add(rest), X_, p);
        };
        found(minus(at(cuts[i + 1]), at(cuts[i])));
    }
    const Ex r = add(total), open = expand(r);
    const Ex best = sizeOf(open) <= sizeOf(r) ? open : r;
    // The antiderivative can jump between the limits, so the answer is compared with the numerical one
    const NodePtr numerical = toNode(loopOf('S', x, first, last, f)), exact = toNode(best);
    const Ex every = add({best, first, last, f});
    int good = 0;
    for (int i = 0; i < 14 && good < 5; i++) {
        Values v = place(every, i, x_, 1, known_);
        if (std::any_of(needed_.begin(), needed_.end(), [&](Ex e) { return !(compute(toNode(e), v, {}).re > 0); })) continue;
        const Value p = compute(numerical, v, {}), q = compute(exact, v, {});
        if (!finite(p) || std::hypot(p.re, p.im) > 1e7) continue;
        if (!f->unit && std::fabs(p.im) > 1e-9) continue;
        if (!finite(q) || (distance(p, q) > 1e-5 && std::hypot(p.re - q.re, p.im - q.im) > 1e-8)) return nullptr;
        good++;
        if (v.empty() || (v.size() == 1 && v.count(x_))) return best;
    }
    return good >= 2 ? best : nullptr;
}

} // namespace integrals

Ex integralInPieces(Ex f, const std::string& x, Ex first, Ex last, const Values& known, std::vector<IntegralPiece>& pieces) {
    integrals::Integrator integrator(known);
    Ex r = nullptr;
    try { r = integrator.between(f, x, first, last); } catch (const AlgebraError&) {} catch (const ExpressionError&) {}
    pieces = integrator.pieces;
    return r;
}
