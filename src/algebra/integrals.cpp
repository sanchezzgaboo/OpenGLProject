// Integrals without limits. Integrator::integrate tries the methods in order. See integrals.h
#include "algebra/integrals.h"
#include "algebra/modular.h"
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

// Values for the names, the same ones for the same expression
Values place(Ex e, int which, const std::string& x, double range, const Values& known) {
    std::set<std::string> names;
    collectVariables(toNode(e), names);
    Values v;
    for (const std::string& n : names) {
        const uint64_t h = std::hash<std::string>()(n) * 31 + (uint64_t)which * 2654435761ull;
        const double u = (double)((h * 0x9E3779B97F4A7C15ull) >> 40) / 16777216.0;
        const auto it = known.find(n);
        if (n == x) v[n] = range * (2 * u - 1);
        else if (it == known.end()) v[n] = 0.35 + 1.9 * u;
        else v[n] = std::fabs(it->second.re) < 1e-9 ? 0.02 * (u - 0.5) : it->second.re * (1 + 0.04 * (u - 0.5));      // near, so the signs are the same
    }
    if (hasFacts()) { std::set<std::string> free; for (const std::string& n : names) if (n != x && !known.count(n)) free.insert(n); obey(v, free); }
    return v;
}

bool Integrator::zero(Ex e) const {
    if (e->is(0)) return true;
    if (e->isNumber()) return false;
    const NodePtr n = toNode(e);
    for (int i = 0; i < 6; i++) {
        try {
            const Value v = compute(n, place(e, i + 100, x_, 2, known_), {});
            if (finite(v)) return std::hypot(v.re, v.im) < 1e-9;
        } catch (const ExpressionError&) {}
    }
    return false;
}

// -cos(x) sign(sin x) has the derivative |sin x| everywhere except at the jumps, so it is not an antiderivative
bool Integrator::jumps(Ex F, Ex f, const std::string& x) {
    std::function<bool(Ex)> steps = [&](Ex e) { return ((e->isCall("sign") || e->isCall("floor") || e->isCall("ceil") || e->isCall("round") || e->isCall("mod") || e->form == Form::Choose) && has(e, x)) || std::any_of(e->args.begin(), e->args.end(), steps); };
    if (!steps(F)) return false;
    Values v = place(plus(F, times(f, symbol(x))), 3, x, 1, known_);
    const NodePtr a = toNode(F), b = toNode(f);
    const double h = 0.0137;
    double before = std::nan(""), slope = 0;
    for (double t = -8; t < 8; t += h) {
        v[x] = t;
        const double now = compute(a, v, {}).re, s = std::fabs(compute(b, v, {}).re);
        if (std::isfinite(before) && std::isfinite(now) && std::fabs(now - before) > 3 * h * (std::max(s, slope) + 0.5)) return true;
        before = now; slope = s;
    }
    return false;
}

// The derivative of F must be f. Where f is not real, any of its values is accepted
bool Integrator::correct(Ex F, Ex f, const std::string& x) {
    if (!F) return false;
    const Ex slope = differentiate(F, x);
    if (slope == f) return true;
    const Ex both = plus(slope, times(f, symbol(x)));  // to have all the names
    const NodePtr a = toNode(slope), b = toNode(f), whole = toNode(F);
    int good = 0, bad = 0, tried = 0;
    for (int i = 0; i < 40 && good < 7; i++) {
        const double range = i < 12 ? 1 : i < 26 ? 4 : 30;
        const Values v = place(both, i, x, range, known_);
        try {
            const Value q = compute(b, v, {}), p = compute(a, v, {});
            if (!finite(q) || std::hypot(q.re, q.im) > 1e8) continue;
            if (std::fabs(q.im) > 1e-9 * std::fabs(q.re) && !f->unit) continue;
            tried++;
            const Value w = compute(whole, v, {});
            if (!finite(p) || !finite(w) || distance(p, q) > 1e-6 || (!f->unit && std::fabs(w.im) > 1e-9 * (1 + std::fabs(w.re)))) { if (++bad > 1) return false; } else good++;
        } catch (const ExpressionError&) { return false; }
    }
    return good >= 2 && good > 3 * bad;
}

bool Integrator::coefficients(Ex e, std::vector<Ex>& out) const {
    e = expand(e);
    out.clear();
    for (Ex t : e->form == Form::Sum ? e->args : std::vector<Ex>{e}) {
        Ex c = num(1);
        int64_t n = 0;
        for (Ex f : t->form == Form::Product ? t->args : std::vector<Ex>{t}) {
            if (!in(f)) c = times(c, f);
            else if (f == X_) n++;
            else if (f->form == Form::Power && f->args[0] == X_ && f->args[1]->isNumber() && f->args[1]->number.integer() && f->args[1]->number.n > 0) n += f->args[1]->number.n;
            else return false;
        }
        if (n > 40) return false;
        while ((int64_t)out.size() <= n) out.push_back(num(0));
        out[n] = plus(out[n], c);
    }
    while (!out.empty() && out.back()->is(0)) out.pop_back();
    return true;
}

// u^(3/2) = u sqrt(u), to join it with other terms
Ex openRoots(Ex e) {
    if (e->form == Form::Power && e->args[0]->form == Form::Sum && e->args[1]->isNumber() && e->args[1]->number.d == 2 && e->args[1]->number.n > 2)
        return times(expand(power(e->args[0], num((e->args[1]->number.n - 1) / 2))), root(e->args[0]));
    return rebuild(e, openRoots);
}

// Without the constants that were added, and with the shortest of the two ways to write it
Ex Integrator::tidy(Ex e) const {
    if (!e) return e;
    auto shorter = [&](Ex t) {                         // ln|2x + 2| is ln|x + 1| and a constant
        std::vector<Ex> f = t->form == Form::Product ? t->args : std::vector<Ex>{t};
        int kernels = 0;
        for (Ex a : f) kernels += in(a);
        if (kernels != 1) return t;
        for (Ex& a : f) {
            if (!a->isCall("ln") || !in(a)) continue;
            std::vector<Ex> inside;
            const Ex u = a->args[0];
            for (Ex g : u->form == Form::Product ? u->args : std::vector<Ex>{u}) {
                if (!in(g)) continue;
                const Ex b = g->form == Form::Power && g->args[1]->isNumber() ? g->args[0] : g;
                if (!b->isCall("abs") || b->args[0]->form != Form::Sum) { inside.push_back(g); continue; }
                Ex s = times(b->args[0], X_);          // a product takes out the common number
                std::vector<Ex> rest;
                for (Ex h : s->form == Form::Product ? s->args : std::vector<Ex>{s}) if (!h->isNumber() && h != X_) rest.push_back(h);
                if (rest.size() != 1 || rest[0]->form != Form::Sum) { inside.push_back(g); continue; }
                const Ex v = call("abs", {rest[0]});
                inside.push_back(b == g ? v : power(v, g->args[1]));
            }
            a = ln(mul(inside));
        }
        return mul(f);
    };
    auto clean = [&](Ex s) {
        if (s->form != Form::Sum) return shorter(s);
        std::vector<Ex> t;
        for (Ex a : s->args) if (in(a)) t.push_back(shorter(a));
        return add(t);
    };
    e = clean(e);
    Ex best = e;
    for (Ex other : {clean(expand(e)), clean(expand(openRoots(e)))}) if (sizeOf(other) < sizeOf(best)) best = other;
    // A common factor, such as e^x (x - 1)
    if (best->form == Form::Sum) {
        std::vector<Ex> common;
        const Ex first = best->args[0];
        for (Ex f : first->form == Form::Product ? first->args : std::vector<Ex>{first}) {
            if (f->isNumber()) continue;
            if (in(f) && ((f->form != Form::Power && f->form != Form::Call) || (f->form == Form::Power && f->args[1]->isNumber()))) continue;
            if (std::all_of(best->args.begin(), best->args.end(), [&](Ex t) { return t == f || (t->form == Form::Product && std::find(t->args.begin(), t->args.end(), f) != t->args.end()); })) common.push_back(f);
        }
        if (!common.empty()) {
            const Ex outside = mul(common);
            std::vector<Ex> t;
            for (Ex a : best->args) t.push_back(over(a, outside));
            Ex rest = add(t);
            const Ex joined = times(outside, rest);
            if (sizeOf(joined) < sizeOf(best)) best = joined;
        }
    }
    return best;
}

Ex Integrator::integrate(Ex f) {
    if (!in(f)) return times(f, X_);
    if (f == X_) return over(power(X_, num(2)), num(2));
    if (f->form == Form::Undefined) return f;
    if (const auto it = done_.find(f); it != done_.end()) return it->second;
    if (depth_ > 9) return nullptr;
    Background::spend(500);
    done_[f] = nullptr;                                // while it is being calculated, so it does not turn around
    struct Deeper { int& d; explicit Deeper(int& x) : d(x) { d++; } ~Deeper() { d--; } } deeper(depth_);
    if (f->form == Form::Sum) return done_[f] = sum(f);
    if (f->form == Form::Choose) {
        const Ex a = f->args[2]->form == Form::Undefined ? integrate(f->args[1]) : nullptr;
        return done_[f] = a ? choose(f->args[0], a, f->args[2]) : nullptr;
    }
    if (f->form == Form::Product) {                    // constants go out
        std::vector<Ex> constant, rest;
        for (Ex a : f->args) (in(a) ? rest : constant).push_back(a);
        if (!constant.empty()) { const Ex r = integrate(mul(rest)); return done_[f] = r ? times(mul(constant), r) : nullptr; }
    }
    if (f->form == Form::Loop && f->op == '+' && !has(f->args[0], x_) && !has(f->args[1], x_)) {
        const Ex r = integrate(f->args[2]);
        return done_[f] = r ? loopOf('+', f->name, f->args[0], f->args[1], r) : nullptr;
    }
    static const Method METHODS[] = {&Integrator::table, &Integrator::fraction, &Integrator::wave, &Integrator::trigonometric, &Integrator::squareRoot,
                                     &Integrator::substitution, &Integrator::parts, &Integrator::ellipticIndefinite, &Integrator::exponentials, &Integrator::search};
    bool inverse = false;                              // arctan(x) x: parts are better than a substitution
    for (Ex a : f->form == Form::Product ? f->args : std::vector<Ex>{f}) {
        const Ex b = a->form == Form::Power ? a->args[0] : a;
        inverse = inverse || ((b->isCall("atan") || b->isCall("asin") || b->isCall("acos") || b->isCall("erf")) && !(a->form == Form::Power && !a->args[1]->isNumber()));
    }
    std::vector<Method> methods(std::begin(METHODS), std::end(METHODS));
    if (inverse) std::swap(methods[5], methods[6]);
    for (const Method m : methods) {
        Ex r = nullptr;
        try { r = (this->*m)(f); } catch (const AlgebraError&) { r = nullptr; }
        catch (const ExpressionError&) { r = nullptr; }
        if (r && correct(r, f, x_)) return done_[f] = r;
    }
    const Ex open = expand(f);
    if (open != f && open->form == Form::Sum) return done_[f] = sum(open);
    return nullptr;
}

Ex Integrator::sum(Ex f) {
    std::vector<Ex> done, left;
    for (Ex t : f->args) { const Ex r = integrate(t); if (r) done.push_back(r); else left.push_back(t); }
    if (left.empty()) return add(done);
    if (left.size() == 1) return nullptr;
    // Together they can have an answer that they do not have alone, such as e^x/x + e^x ln x
    const Ex rest = add(left);
    Ex r = nullptr;
    for (const Method m : {&Integrator::fraction, &Integrator::trigonometric, &Integrator::substitution, &Integrator::search}) {
        try { r = (this->*m)(rest); } catch (const AlgebraError&) { r = nullptr; } catch (const ExpressionError&) { r = nullptr; }
        if (r && correct(r, rest, x_)) break;
        r = nullptr;
    }
    if (!r) return nullptr;
    done.push_back(r);
    return add(done);
}

Ex Integrator::table(Ex f) {
    Ex a, b;
    if (f->form == Form::Power) {
        const Ex u = f->args[0], p = f->args[1];
        if (!in(p) && linear(u, a, b)) {
            if (p->is(-1)) return over(ln(call("abs", {u})), a);
            const Ex n = plus(p, num(1));
            if (!signOf(n)) return nullptr;            // x^n with n = -1
            return over(power(u, n), times(n, a));
        }
        if (!in(u) && linear(p, a, b)) return over(f, times(ln(u), a));
        if (u->form == Form::Call && u->args.size() == 1 && linear(u->args[0], a, b) && p->isNumber()) {
            const Ex v = u->args[0], s = call("sin", {v}), c = call("cos", {v});
            if (u->name == "cos" && p->is(-1)) return over(ln(call("abs", {over(plus(num(1), s), c)})), a);
            if (u->name == "sin" && p->is(-1)) return over(ln(call("abs", {call("tan", {over(v, num(2))})})), a);
            if (u->name == "tan" && p->number.integer() && p->number.n > 1 && p->number.n < 20)
                return minus(over(power(u, num(p->number - Rational(1))), times(num(p->number - Rational(1)), a)), integrate(power(u, num(p->number - Rational(2)))));
            if ((u->name == "cos" || u->name == "sin") && p->number.integer() && p->number.n < -2 && p->number.n > -20) {
                const int64_t n = -p->number.n;
                const Ex lower = integrate(power(u, num(2 - n))), part = mul({num({u->name == "cos" ? 1 : -1, n - 1}), power(a, num(-1)), call(u->name == "cos" ? "sin" : "cos", {v}), power(u, num(1 - n))});
                return lower ? plus(part, times(num({n - 2, n - 1}), lower)) : nullptr;
            }
            if (u->name == "cos" && p->is(-2)) return over(call("tan", {v}), a);
            if (u->name == "sin" && p->is(-2)) return over(negative(over(c, s)), a);
            if (u->name == "cosh" && p->is(-2)) return over(call("tanh", {v}), a);
            if (u->name == "tanh" && p->is(2)) return minus(X_, over(call("tanh", {v}), a));
        }
        if (u == constantE()) {                        // e^(-x^2) gives erf
            Ex c;
            if (quadratic(p, a, b, c)) {
                const int s = signOf(a);
                if (!s) return nullptr;
                const Ex k = root(s < 0 ? negative(a) : a), shift = over(b, times(num(2), k));
                const Ex rest = s < 0 ? plus(c, power(shift, num(2))) : minus(c, power(shift, num(2)));
                return mul({root(constantPi()), over(exponential(expand(rest)), times(num(2), k)), call(s < 0 ? "erf" : "erfi", {expand(s < 0 ? minus(times(k, X_), shift) : plus(times(k, X_), shift))})});
            }
        }
        return nullptr;
    }
    if (f->form == Form::Call && f->args.size() == 1 && linear(f->args[0], a, b)) {
        const Ex u = f->args[0], one = num(1), square = power(u, num(2));
        const std::string& n = f->name;
        Ex r = nullptr;
        if (n == "sin") r = negative(call("cos", {u}));
        else if (n == "cos") r = call("sin", {u});
        else if (n == "tan") r = negative(ln(call("abs", {call("cos", {u})})));
        else if (n == "sinh") r = call("cosh", {u});
        else if (n == "cosh") r = call("sinh", {u});
        else if (n == "tanh") r = ln(call("cosh", {u}));
        else if (n == "ln") r = minus(times(u, f), u);
        else if (n == "asin") r = plus(times(u, f), root(minus(one, square)));
        else if (n == "acos") r = minus(times(u, f), root(minus(one, square)));
        else if (n == "atan") r = minus(times(u, f), over(ln(plus(one, square)), num(2)));
        else if (n == "abs") r = over(times(u, f), num(2));
        else if (n == "sign") r = call("abs", {u});
        else if (n == "floor") r = minus(times(u, f), over(times(f, plus(f, one)), num(2)));
        else if (n == "ceil") r = minus(times(u, f), over(times(f, minus(f, one)), num(2)));
        else if (n == "round") r = minus(times(u, f), over(power(f, num(2)), num(2)));
        else if (n == "erf") r = plus(times(u, f), over(exponential(negative(square)), root(constantPi())));
        else if (n == "cbrt") r = mul({num({3, 4}), u, f});
        else if (n == "Si") r = plus(times(u, f), call("cos", {u}));
        else if (n == "Ci") r = minus(times(u, f), call("sin", {u}));
        else if (n == "Ei") r = minus(times(u, f), exponential(u));
        return r ? over(r, a) : nullptr;
    }
    if (f->isCall("ln") && f->args[0]->isCall("abs") && linear(f->args[0]->args[0], a, b)) return over(minus(times(f->args[0]->args[0], f), f->args[0]->args[0]), a);
    // x^(n+1) J_n(a x)
    if (f->isCall("besselJ") && f->args[0]->is(1) && linear(f->args[1], a, b)) return over(call("besselJ", {num(0), f->args[1]}), negative(a));
    if (f->form == Form::Product && f->args.size() == 2) for (int k = 0; k < 2; k++) {
        const Ex g = f->args[k], h = f->args[1 - k];
        if (g->form != Form::Call || g->name.compare(0, 6, "bessel") != 0 || !g->args[0]->isNumber() || h != power(X_, num(g->args[0]->number + Rational(1))) || !linear(g->args[1], a, b) || !b->is(0)) continue;
        const Ex r = mul({h, call(g->name, {plus(g->args[0], num(1)), g->args[1]}), power(a, num(-1))});
        return g->name == "besselK" ? negative(r) : r;
    }
    // sin(u)/u, cos(u)/u and e^u/u with u = a x + b
    if (f->form == Form::Product && f->args.size() == 2) for (int k = 0; k < 2; k++) {
        const Ex g = f->args[k], h = f->args[1 - k];
        Ex p, q;
        if (g->form != Form::Power || !g->args[1]->is(-1) || !linear(g->args[0], a, b)) continue;
        const Ex zero_ = negative(over(b, a));         // place of the pole
        if (h->form == Form::Power && h->args[0] == constantE() && linear(h->args[1], p, q))
            return mul({power(a, num(-1)), exponential(expand(substitute(h->args[1], X_, zero_))), call("Ei", {expand(times(p, minus(X_, zero_)))})});
        if ((h->isCall("sin") || h->isCall("cos")) && linear(h->args[0], p, q)) {
            const Ex phase = expand(substitute(h->args[0], X_, zero_)), u = expand(times(p, minus(X_, zero_)));
            const Ex S = call("Si", {u}), C = call("Ci", {call("abs", {u})}), s = call("sin", {phase}), c = call("cos", {phase});
            return over(h->isCall("sin") ? plus(times(c, S), times(s, C)) : minus(times(c, C), times(s, S)), a);
        }
    }
    return nullptr;
}

// ------------------------------------------------------------------ P(x) / Q(x)

// (p x + q) / (a x^2 + b x + c)^n
Ex Integrator::overQuadratic(Ex p, Ex q, Ex a, Ex b, Ex c, int n) {
    const Ex Q = polynomial(std::vector<Ex>{c, b, a}), slope = expand(plus(mul({num(2), a, X_}), b));
    const Ex disc = expand(minus(mul({num(4), a, c}), times(b, b)));       // 4ac - b^2
    const Ex half = over(p, times(num(2), a)), rest = expand(minus(q, times(half, b)));
    Ex r = num(0);
    if (!p->is(0)) r = n == 1 ? times(half, ln(signOf(disc) > 0 && signOf(a) > 0 ? Q : call("abs", {Q}))) : times(half, over(power(Q, num(1 - n)), num(1 - n)));
    if (zero(rest)) return r;
    if (zero(disc)) {                                  // a (x + h)^2
        const Ex h = expand(over(b, times(num(2), a)));
        return plus(r, mul({rest, power(a, num(-n)), power(plus(X_, h), num(1 - 2 * n)), num({1, 1 - 2 * n})}));
    }
    if (n > 1) {
        const Ex lower = overQuadratic(num(0), num(1), a, b, c, n - 1);
        if (!lower) return nullptr;
        const Ex k = times(num(n - 1), disc);
        return plus(r, times(rest, plus(over(times(slope, power(Q, num(1 - n))), k), times(over(times(num(2 * (2 * n - 3)), a), k), lower))));
    }
    const int s = signOf(disc);
    // Any of the two signs of the root is valid here: a instead of |a|
    auto bare = [](Ex k) { std::function<Ex(Ex)> go = [&](Ex e) { return e->isCall("abs") ? e->args[0] : e->form == Form::Product ? rebuild(e, go) : e; }; return go(k); };
    if (s > 0) { const Ex k = bare(root(disc)); return plus(r, mul({rest, num(2), power(k, num(-1)), call("atan", {expand(over(slope, k))})})); }
    if (s < 0) { const Ex k = bare(root(negative(disc))); return plus(r, mul({rest, power(k, num(-1)), ln(call("abs", {over(expand(minus(slope, k)), expand(plus(slope, k)))}))})); }
    return nullptr;
}

Ex Integrator::fraction(Ex f) {
    // Numerator and denominator, as products of polynomials
    struct Side { Ex top; std::vector<std::pair<Ex, int>> bottom; };
    std::function<bool(Ex, Side&)> split = [&](Ex e, Side& out) -> bool {
        out = {num(1), {}};
        if (!in(e)) { out.top = e; return true; }
        if (e == X_) { out.top = e; return true; }
        if (e->form == Form::Power && e->args[1]->isNumber() && e->args[1]->number.integer()) {
            Side base;
            const int64_t n = e->args[1]->number.n;
            if (std::abs(n) > 12 || !split(e->args[0], base)) return false;
            if (n > 0) { out.top = power(base.top, num(n)); for (auto [q, k] : base.bottom) out.bottom.push_back({q, k * (int)n}); }
            else { for (auto [q, k] : base.bottom) out.top = times(out.top, power(q, num(-n * k))); out.bottom.push_back({base.top, (int)-n}); }
            return true;
        }
        if (e->form == Form::Product) {
            for (Ex a : e->args) { Side s; if (!split(a, s)) return false; out.top = times(out.top, s.top); out.bottom.insert(out.bottom.end(), s.bottom.begin(), s.bottom.end()); }
            return true;
        }
        if (e->form == Form::Sum) {
            std::vector<Side> sides(e->args.size());
            std::map<unsigned, std::pair<Ex, int>> common;
            for (size_t i = 0; i < sides.size(); i++) {
                if (!split(e->args[i], sides[i])) return false;
                std::map<unsigned, std::pair<Ex, int>> own;
                for (auto [q, k] : sides[i].bottom) { auto& o = own[q->id]; o.first = q; o.second += k; }
                sides[i].bottom.clear();
                for (auto& [id, q] : own) { sides[i].bottom.push_back(q); auto& c = common[id]; c.first = q.first; c.second = std::max(c.second, q.second); }
            }
            std::vector<Ex> tops;
            for (Side& s : sides) {
                Ex t = s.top;
                for (auto& [id, q] : common) { int k = q.second; for (auto [p, m] : s.bottom) if (p == q.first) k -= m; t = times(t, power(q.first, num(k))); }
                tops.push_back(t);
            }
            out.top = add(tops);
            for (auto& [id, q] : common) out.bottom.push_back(q);
            return true;
        }
        return false;
    };
    Side side;
    if (!split(f, side)) return nullptr;
    std::vector<Ex> top;
    if (!coefficients(side.top, top)) return nullptr;
    if (top.empty()) return num(0);
    std::vector<Ex> out;
    auto addPolynomial = [&](const std::vector<Ex>& p) { for (size_t i = 0; i < p.size(); i++) out.push_back(mul({p[i], num({1, (int64_t)i + 1}), power(X_, num((int64_t)i + 1))})); };

    std::vector<Ex> all;
    Ex product = num(1);
    for (auto [q, k] : side.bottom) product = times(product, power(q, num(k)));
    if (!coefficients(product, all)) return nullptr;
    Poly P, Q;
    if (rational(top, P) && rational(all, Q)) {
        if (Q.empty()) return nullptr;
        if (Q.size() > 1) { const Poly g = divisor(P, Q); if (g.size() > 1) { P = divide(P, g, nullptr); Q = divide(Q, g, nullptr); } }
        Poly rest;
        const Poly whole = divide(P, Q, &rest);
        for (size_t i = 0; i < whole.size(); i++) out.push_back(times(num(whole[i] / Rational((int64_t)i + 1)), power(X_, num((int64_t)i + 1))));
        if (rest.empty()) return add(out);
        for (Rational& c : rest) c = c / Q.back();
        Q = monic(Q);
        // Factors with their repetitions
        std::vector<std::pair<Poly, int>> pieces;
        Poly simple = divide(Q, divisor(Q, derivative(Q)), nullptr);
        for (const Poly& p : factors(simple)) {
            int n = 0;
            Poly left = Q, r;
            for (;;) { const Poly q = divide(left, p, &r); if (!r.empty() || left.size() < p.size()) break; left = q; n++; }
            pieces.push_back({p, n});
        }
        // Partial fractions: a system of linear equations
        const int N = (int)Q.size() - 1;
        std::vector<std::vector<Rational>> m(N, std::vector<Rational>(N + 1));
        int column = 0;
        for (const auto& [p, n] : pieces) for (int k = 1; k <= n; k++) {
            Poly other = Q;
            for (int i = 0; i < k; i++) other = divide(other, p, nullptr);
            for (size_t j = 0; j + 1 < p.size(); j++, column++) for (size_t i = 0; i < other.size(); i++) m[i + j][column] = other[i];
        }
        for (size_t i = 0; i < rest.size(); i++) m[i][N] = rest[i];
        for (int i = 0; i < N; i++) {
            int pivot = i;
            while (pivot < N && m[pivot][i] == 0) pivot++;
            if (pivot == N) return nullptr;
            std::swap(m[i], m[pivot]);
            for (int k = 0; k < N; k++) {
                if (k == i || m[k][i] == 0) continue;
                const Rational c = m[k][i] / m[i][i];
                for (int j = i; j <= N; j++) m[k][j] = m[k][j] - c * m[i][j];
            }
        }
        column = 0;
        for (const auto& [p, n] : pieces) for (int k = 1; k <= n; k++) {
            Poly t;
            for (size_t j = 0; j + 1 < p.size(); j++, column++) t.push_back(m[column][N] / m[column][column]);
            trim(t);
            if (t.empty()) continue;
            const Ex q = polynomial(p);
            Ex r = nullptr;
            if (p.size() == 2) r = k == 1 ? times(num(t[0]), ln(call("abs", {q}))) : times(num(t[0] / Rational(1 - k)), power(q, num(1 - k)));
            else if (p.size() == 3) r = overQuadratic(num(t.size() > 1 ? t[1] : Rational(0)), num(t[0]), num(p[2]), num(p[1]), num(p[0]), k);
            else if (k == 1 && p.size() == 5 && p[1] == 0 && p[3] == 0) {
                t.resize(4);
                const Ex A = num(p[2]), B = num(p[0]), disc = num(p[2] * p[2] - Rational(4) * p[0]);
                Ex odd = num(0), even = nullptr;
                if (t[1] != 0 || t[3] != 0) {          // x R(x^2), with u = x^2
                    const std::string u = newName();
                    const Ex U = symbol(u), g = over(plus(num(t[1]), times(num(t[3]), U)), add({power(U, num(2)), times(A, U), B}));
                    odd = inner(over(g, num(2)), u);
                    if (!odd) return nullptr;
                    odd = substitute(odd, U, power(X_, num(2)));
                }
                if (t[0] == 0 && t[2] == 0) even = num(0);
                else if (disc->number.n >= 0) {        // (x^2 - r)(x^2 - s)
                    const Ex k2 = root(disc), r1 = over(minus(k2, A), num(2)), r2 = over(negative(plus(k2, A)), num(2));
                    auto one = [&](Ex r, Ex s) {
                        const Ex c = over(plus(num(t[0]), times(num(t[2]), r)), minus(r, s));
                        const Ex g = overQuadratic(num(0), num(1), num(1), num(0), negative(expand(r)), 1);
                        return g ? times(expand(c), g) : nullptr;
                    };
                    const Ex a = one(r1, r2), b = one(r2, r1);
                    if (a && b) even = plus(a, b);
                } else {                               // (x^2 + w x + s)(x^2 - w x + s)
                    const Ex s = root(B), w = root(expand(minus(times(num(2), s), A)));
                    const Ex q0 = over(num(t[0]), times(num(2), s)), p0 = over(minus(times(num(2), q0), num(t[2])), times(num(2), w));
                    const Ex a = overQuadratic(expand(p0), q0, num(1), w, s, 1), b = overQuadratic(expand(negative(p0)), q0, num(1), negative(w), s, 1);
                    if (a && b) even = plus(a, b);
                }
                if (!even) return nullptr;
                r = plus(odd, even);
            } else if (k == 1 && std::all_of(p.begin() + 1, p.end() - 1, [](Rational c) { return c == 0; })) {
                // x^n + c with x = c^(1/n) u
                const int64_t degree = (int64_t)p.size() - 1;
                const bool less = p[0].n < 0;
                if (degree > 6) return nullptr;
                const Ex c = power(num(less ? -p[0] : p[0]), num({1, degree}));
                if (c->isNumber()) return nullptr;
                const std::string u = newName();
                const Ex U = symbol(u);
                std::vector<Ex> parts;
                for (size_t i = 0; i < t.size(); i++) {
                    if (t[i] == 0) continue;
                    const Ex g = inner(over(power(U, num((int64_t)i)), plus(power(U, num(degree)), num(less ? -1 : 1))), u);
                    if (!g) return nullptr;
                    parts.push_back(mul({num(t[i]), power(c, num((int64_t)i + 1 - degree)), g}));
                }
                r = substitute(add(parts), U, over(X_, c));
            }
            if (!r) return nullptr;
            out.push_back(r);
        }
        return add(out);
    }

    // With letters: one factor of degree 1 or 2, or several different ones of degree 1
    std::vector<std::pair<std::vector<Ex>, int>> pieces;
    Ex constant = num(1);
    for (auto [q, k] : side.bottom) {
        std::vector<Ex> c;
        if (!coefficients(q, c) || c.empty() || c.size() > 3) return nullptr;
        if (c.size() == 1) { constant = times(constant, power(c[0], num(-k))); continue; }
        if (c.size() == 3 && c[0]->is(0) && !c[1]->is(0)) {      // x (a x + b)
            pieces.push_back({{num(0), num(1)}, k}); pieces.push_back({{c[1], c[2]}, k});
        } else pieces.push_back({c, k});
    }
    if (pieces.empty()) { addPolynomial(top); return times(constant, add(out)); }
    if (pieces.size() == 1) {
        const std::vector<Ex> c = pieces[0].first;
        const int n = pieces[0].second;
        if (c.size() == 2) {                           // u = a x + b
            const Ex a = c[1], b = c[0], u = polynomial(c);
            const std::string name = newName();
            const Ex U = symbol(name);
            std::vector<Ex> parts;
            const Ex open = expand(over(substitute(polynomial(top), X_, over(minus(U, b), a)), power(U, num(n))));
            const Ex r = inner(open, name);
            return r ? mul({constant, power(a, num(-1)), substitute(r, U, u)}) : nullptr;
        }
        const Ex a = c[2], b = c[1], e = c[0];
        if (n > 4) return nullptr;
        for (int k = n; k >= 1; k--) {                 // division by the quadratic
            std::vector<Ex> q;
            while (top.size() > 2) {
                const Ex h = over(top.back(), a);
                const size_t i = top.size() - 3;
                if (q.size() < i + 1) q.resize(i + 1, num(0));
                q[i] = expand(plus(q[i], h));
                top[i] = expand(minus(top[i], times(h, e))); top[i + 1] = expand(minus(top[i + 1], times(h, b)));
                top.pop_back();
            }
            top.resize(2, num(0));
            const Ex r = overQuadratic(top[1], top[0], a, b, e, k);
            if (!r) return nullptr;
            out.push_back(r);
            top = q;
            if (top.empty()) break;
        }
        addPolynomial(top);
        return times(constant, add(out));
    }
    size_t degree = 0;
    for (auto& [c, n] : pieces) { if (c.size() != 2 || n != 1) return nullptr; degree++; }
    if (top.size() > degree) return nullptr;
    for (size_t i = 0; i < pieces.size(); i++) {
        const Ex r = negative(over(pieces[i].first[0], pieces[i].first[1]));
        Ex c = over(substitute(polynomial(top), X_, r), pieces[i].first[1]);
        for (size_t k = 0; k < pieces.size(); k++) if (k != i) { const Ex v = expand(substitute(polynomial(pieces[k].first), X_, r)); if (zero(v)) return nullptr; c = over(c, v); }
        out.push_back(times(c, ln(call("abs", {polynomial(pieces[i].first)}))));
    }
    return times(constant, add(out));
}

// ------------------------------------------------------------------ x^n e^(ax) sin(bx)

// Products of sin and cos as sums, with only one in each term
Ex singleWaves(Ex e) {
    e = expand(e);
    for (int step = 0; step < 24; step++) {
        std::vector<Ex> out;
        bool changed = false;
        for (Ex t : e->form == Form::Sum ? e->args : std::vector<Ex>{e}) {
            std::vector<Ex> waves, rest;
            for (Ex f : t->form == Form::Product ? t->args : std::vector<Ex>{t}) {
                const Ex b = f->form == Form::Power && f->args[1]->isNumber() && f->args[1]->number.integer() && f->args[1]->number.n > 0 ? f->args[0] : f;
                if (!b->isCall("sin") && !b->isCall("cos")) { rest.push_back(f); continue; }
                for (int64_t i = 0, n = b == f ? 1 : f->args[1]->number.n; i < n; i++) waves.push_back(b);
            }
            if (waves.size() < 2) { out.push_back(t); continue; }
            changed = true;
            const Ex p = waves[0], q = waves[1], a = p->args[0], b = q->args[0], less = expand(minus(a, b)), more = expand(plus(a, b));
            Ex r;
            if (p->isCall("sin") && q->isCall("sin")) r = minus(call("cos", {less}), call("cos", {more}));
            else if (p->isCall("cos") && q->isCall("cos")) r = plus(call("cos", {less}), call("cos", {more}));
            else r = plus(call("sin", {more}), call("sin", {p->isCall("sin") ? less : negative(less)}));
            for (size_t i = 2; i < waves.size(); i++) rest.push_back(waves[i]);
            rest.push_back(num({1, 2})); rest.push_back(r);
            out.push_back(expand(mul(rest)));
        }
        e = add(out);
        if (!changed) break;
    }
    return e;
}

Ex Integrator::wave(Ex f) {
    // Only these factors, and the arguments are a x + b
    std::function<bool(Ex)> valid = [&](Ex e) -> bool {
        Ex a, b;
        if (!in(e) || e == X_) return true;
        if (e->form == Form::Sum || e->form == Form::Product) return std::all_of(e->args.begin(), e->args.end(), valid);
        if (e->isCall("sin") || e->isCall("cos")) return linear(e->args[0], a, b);
        if (e->form != Form::Power) return false;
        if (!in(e->args[0])) return linear(e->args[1], a, b);
        return e->args[1]->isNumber() && e->args[1]->number.integer() && e->args[1]->number.n > 0 && e->args[1]->number.n <= 16 && valid(e->args[0]);
    };
    if (!valid(f)) return nullptr;
    // sin(x)^3 cos(x) is shorter with a substitution
    if (f->form == Form::Product || f->form == Form::Power) {
        Ex angle = nullptr; int64_t s = 0, c = 0; bool only = true;
        for (Ex g : f->form == Form::Product ? f->args : std::vector<Ex>{f}) {
            const Ex b = g->form == Form::Power ? g->args[0] : g;
            if ((!b->isCall("sin") && !b->isCall("cos")) || (angle && angle != b->args[0])) { only = false; break; }
            angle = b->args[0];
            (b->isCall("sin") ? s : c) += g->form == Form::Power ? g->args[1]->number.n : 1;
        }
        if (only && (s % 2 || c % 2)) return nullptr;  // see trigonometric
    }
    const Ex e = singleWaves(f);
    std::vector<Ex> out;
    for (Ex t : e->form == Form::Sum ? e->args : std::vector<Ex>{e}) {
        Ex constant = num(1), exponent = num(0), waves = nullptr;
        int64_t n = 0;
        for (Ex g : t->form == Form::Product ? t->args : std::vector<Ex>{t}) {
            if (!in(g)) constant = times(constant, g);
            else if (g == X_) n++;
            else if (g->form == Form::Power && g->args[0] == X_) n += g->args[1]->number.n;
            else if (g->form == Form::Power && !in(g->args[0])) exponent = plus(exponent, times(ln(g->args[0]), g->args[1]));
            else if ((g->isCall("sin") || g->isCall("cos")) && !waves) waves = g;
            else return nullptr;
        }
        Ex a = num(0), b = num(0), w = num(0), phase = num(0);
        if (in(exponent) && !linear(exponent, a, b)) return nullptr;
        if (waves && !linear(waves->args[0], w, phase)) return nullptr;
        // The integral of e^(ax) (p cos + q sin) is another one of these, and x^n is reduced by parts
        const Ex E = exponential(exponent), C = waves ? call("cos", {waves->args[0]}) : num(1), S = waves ? call("sin", {waves->args[0]}) : num(0);
        Ex p = waves && waves->isCall("sin") ? num(0) : num(1), q = waves && waves->isCall("sin") ? num(1) : num(0);
        const Ex size = expand(plus(times(a, a), times(w, w)));
        if (size->is(0)) { out.push_back(over(times(constant, power(X_, num(n + 1))), num(n + 1))); continue; }
        std::vector<Ex> parts;
        Ex k = num(1);
        for (int64_t i = n; i >= 0; i--) {
            const Ex p2 = over(expand(minus(times(a, p), times(w, q))), size), q2 = over(expand(plus(times(w, p), times(a, q))), size);
            parts.push_back(mul({k, power(X_, num(i)), plus(times(p2, C), times(q2, S))}));
            k = times(k, num(-i)); p = p2; q = q2;
        }
        out.push_back(mul({constant, E, tidy(add(parts))}));
    }
    return add(out);
}

// ------------------------------------------------------------------ Rational functions of sin, cos and tan

// atan(k tan(u)) jumps at the poles of tan. This one is equal, and continuous:
// see D. Jeffrey, "The evaluation of trigonometric integrals avoiding spurious discontinuities", 1994
Ex continuous(Ex e) {
    return rebuild(e->isCall("atan") ? [&]() -> Ex {
        Ex tangent = nullptr;                          // the argument is c tan(u) + q
        std::function<void(Ex)> look = [&](Ex x) { if (x->isCall("tan")) tangent = x; else for (Ex y : x->args) look(y); };
        look(e->args[0]);
        if (!tangent) return e;
        const Ex T = symbol("T'"), line = substitute(e->args[0], tangent, T), c = expand(differentiate(line, "T'"));
        if (has(c, "T'")) return e;
        const Ex q0 = expand(substitute(line, T, num(0))), u = tangent->args[0];
        const int s = signOf(c);
        if (!s) return e;
        const Ex m = s < 0 ? negative(c) : c, two = times(num(2), u);
        const Ex q = s < 0 ? negative(q0) : q0;
        if (m->is(1) && q->is(0)) return times(num(s), u);
        const Ex inside = over(together(plus(times(expand(minus(m, num(1))), call("sin", {two})), times(q, plus(num(1), call("cos", {two}))))),
                               together(add({expand(plus(m, num(1))), times(expand(minus(num(1), m)), call("cos", {two})), times(q, call("sin", {two}))})));
        return times(num(s), plus(u, call("atan", {inside})));
    }() : e, continuous);
}

Ex Integrator::trigonometric(Ex f) {
    // All the arguments are multiples of one angle
    std::vector<Ex> angles;
    bool valid = true;
    std::function<void(Ex)> look = [&](Ex e) {
        if (!in(e)) return;
        if (e->form == Form::Sum || e->form == Form::Product || (e->form == Form::Power && e->args[1]->isNumber() && e->args[1]->number.integer())) { for (Ex a : e->args) look(a); return; }
        Ex a, b;
        if ((e->isCall("sin") || e->isCall("cos") || e->isCall("tan")) && linear(e->args[0], a, b)) { angles.push_back(e->args[0]); return; }
        valid = false;
    };
    look(f);
    if (!valid || angles.empty()) return nullptr;
    Ex a, b, a0, b0;
    linear(angles[0], a0, b0);
    Ex angle = angles[0];
    for (Ex u : angles) {                              // the smallest one
        linear(u, a, b);
        const Ex r = over(a, a0);
        if (r->isNumber() && std::fabs(r->number.value()) < 1) { a0 = a; angle = u; }
    }
    std::function<Ex(Ex)> multiple = [&](Ex e) -> Ex {     // sin(3u) with sin(u) and cos(u)
        if ((e->isCall("sin") || e->isCall("cos") || e->isCall("tan")) && in(e)) {
            const Ex k = expand(over(e->args[0], angle));
            if (!k->isNumber() || !k->number.integer() || std::abs(k->number.n) > 8) throw AlgebraError("angle");
            const Ex s = call("sin", {angle}), c = call("cos", {angle});
            Ex x = num(1), y = num(0);
            for (int64_t i = 0; i < std::abs(k->number.n); i++) { const Ex x2 = minus(times(x, c), times(y, s)), y2 = plus(times(x, s), times(y, c)); x = expand(x2); y = expand(y2); }
            if (k->number.n < 0) y = negative(y);
            return e->isCall("sin") ? y : e->isCall("cos") ? x : over(y, x);
        }
        return rebuild(e, multiple);
    };
    const Ex g = multiple(f);
    linear(angle, a, b);
    const std::string name = newName();
    const Ex u = symbol(name), s = call("sin", {angle}), c = call("cos", {angle}), one = num(1), square = power(u, num(2));
    const Ex helper = symbol(name + "h");
    // Replaces an even power of helper
    auto even = [&](Ex e, Ex value) { const Ex r = substitute(e, power(helper, num(2)), value); return has(r, helper->name) ? nullptr : r; };
    auto attempt = [&](int which) -> Ex {
        Ex r = nullptr, back = nullptr;
        if (which == 0) { r = substitute(substitute(g, s, u), c, helper); r = even(times(r, power(helper, num(-1))), minus(one, square)); back = s; }
        if (which == 1) { r = substitute(substitute(g, c, u), s, helper); r = even(negative(times(r, power(helper, num(-1)))), minus(one, square)); back = c; }
        if (which == 2) { r = substitute(substitute(g, s, times(u, helper)), c, helper); r = even(times(r, power(helper, num(2))), over(one, plus(one, square))); back = call("tan", {angle}); }
        if (which == 3) {
            const Ex q = plus(one, square);
            r = times(substitute(substitute(g, s, over(times(num(2), u), q)), c, over(minus(one, square), q)), over(num(2), q));
            back = call("tan", {over(angle, num(2))});
        }
        if (!r) return nullptr;
        r = inner(r, name);
        return r ? over(continuous(substitute(r, u, back)), a) : nullptr;
    };
    for (int which = 0; which < 4; which++) {
        Ex r = nullptr;
        try { r = attempt(which); } catch (const AlgebraError&) {}
        if (r && correct(r, f, x_)) return r;
    }
    return nullptr;
}

// Rational functions of e^(ax), and also of sinh, cosh and tanh
Ex Integrator::exponentials(Ex f) {
    std::function<Ex(Ex)> change = [&](Ex e) -> Ex {
        if ((e->isCall("sinh") || e->isCall("cosh") || e->isCall("tanh")) && in(e)) {
            const Ex p = exponential(e->args[0]), m = exponential(negative(e->args[0]));
            if (e->isCall("tanh")) { const Ex q = exponential(times(num(2), e->args[0])); return over(minus(q, num(1)), plus(q, num(1))); }
            return over(e->isCall("sinh") ? minus(p, m) : plus(p, m), num(2));
        }
        return rebuild(e, change);
    };
    const Ex g = change(f);
    std::vector<Ex> rates;
    std::function<bool(Ex)> look = [&](Ex e) -> bool {
        if (!in(e)) return true;
        if (e == X_) return false;
        if (e->form == Form::Power && e->args[0] == constantE()) { Ex a, b; if (!linear(e->args[1], a, b)) return false; rates.push_back(a); return true; }
        return (e->form == Form::Sum || e->form == Form::Product || (e->form == Form::Power && e->args[1]->isNumber() && e->args[1]->number.integer())) && std::all_of(e->args.begin(), e->args.end(), look);
    };
    if (!look(g) || rates.empty()) return g != f ? integrate(expand(g)) : nullptr;
    Ex rate = rates[0];
    for (Ex r : rates) if (const Ex k = over(r, rate); k->isNumber() && std::fabs(k->number.value()) < 1) rate = r;
    const std::string name = newName();
    const Ex u = symbol(name), kernel = exponential(times(rate, X_));
    std::function<Ex(Ex)> replace = [&](Ex e) -> Ex {
        if (e->form == Form::Power && e->args[0] == constantE() && in(e)) {
            Ex a, b;
            linear(e->args[1], a, b);
            const Ex k = expand(over(a, rate));
            if (!k->isNumber() || !k->number.integer()) throw AlgebraError("rate");
            return times(power(u, k), exponential(b));
        }
        return rebuild(e, replace);
    };
    const Ex r = inner(over(replace(g), times(rate, u)), name);
    return r ? substitute(r, u, kernel) : nullptr;
}

// ------------------------------------------------------------------ R(x) sqrt(a x^2 + b x + c)

Ex Integrator::squareRoot(Ex f) {
    Ex Q = nullptr;
    std::function<void(Ex)> look = [&](Ex e) {
        Ex a, b, c;
        if (e->form == Form::Power && e->args[1]->isNumber() && e->args[1]->number.d == 2 && in(e->args[0]) && !Q && quadratic(e->args[0], a, b, c)) Q = e->args[0];
        for (Ex x : e->args) look(x);
    };
    look(f);
    if (!Q || f->form == Form::Sum) return nullptr;
    Ex a, b, c;
    quadratic(Q, a, b, c);
    const Ex S = root(Q), slope = expand(d(Q)), disc = expand(minus(times(b, b), mul({num(4), a, c})));
    auto basic = [&]() -> Ex {                         // 1/sqrt(Q)
        const int s = signOf(a);
        if (!s) return nullptr;
        const Ex k = root(s < 0 ? negative(a) : a);
        if (s < 0) return negative(over(call("asin", {over(slope, root(disc))}), k));
        return over(ln(call("abs", {expand(plus(mul({num(2), k, S}), slope))})), k);
    };
    // P(x)/sqrt(Q) = (R sqrt(Q))' + r/sqrt(Q)
    auto reduce = [&](std::vector<Ex> p) -> Ex {
        std::vector<Ex> R;
        while (p.size() > 1) {
            const int64_t n = (int64_t)p.size() - 1;
            const Ex h = over(p.back(), times(num(n), a));
            if ((int64_t)R.size() < n) R.resize(n, num(0));
            R[n - 1] = h;
            // (x^(n-1) sqrt(Q))' sqrt(Q) = (n-1) x^(n-2) Q + x^(n-1) Q'/2
            const Ex part = plus(n > 1 ? mul({num(n - 1), power(X_, num(n - 2)), Q}) : num(0), mul({power(X_, num(n - 1)), slope, num({1, 2})}));
            std::vector<Ex> q;
            if (!coefficients(times(h, part), q)) return nullptr;
            q.resize(p.size(), num(0));
            for (size_t i = 0; i < q.size(); i++) p[i] = expand(minus(p[i], q[i]));
            p.pop_back();
        }
        Ex r = times(polynomial(R), S);
        if (!p.empty() && !zero(p[0])) { const Ex one = basic(); if (!one) return nullptr; r = plus(r, times(p[0], one)); }
        return r;
    };
    // f = P(x) / (x^m sqrt(Q)) or f = P(x) Q^(k/2)
    const Ex g = expand(times(f, S));
    std::vector<Ex> p;
    const Ex simple = substitute(times(f, S), S, power(Q, num({1, 2})));
    if (coefficients(simple, p)) return p.empty() ? nullptr : reduce(p);
    if (f == power(Q, num({-3, 2}))) return negative(over(times(num(2), slope), times(disc, S)));
    if (coefficients(times(g, X_), p) && !p.empty()) {
        const Ex first = p[0];
        p.erase(p.begin());
        const int s = signOf(c);
        if (!s) return nullptr;
        const Ex k = root(s < 0 ? negative(c) : c), t = expand(plus(times(b, X_), times(num(2), c)));
        const Ex pole = s > 0 ? negative(over(ln(call("abs", {over(expand(plus(mul({num(2), k, S}), t)), X_)})), k))
                              : over(call("atan", {over(t, mul({num(2), k, S}))}), k);
        const Ex rest = p.empty() ? num(0) : reduce(p);
        return rest ? plus(times(first, pole), rest) : nullptr;
    }
    return nullptr;
}

// ------------------------------------------------------------------ Substitution

Ex Integrator::substitution(Ex f) {
    std::vector<Ex> candidates;
    std::function<void(Ex)> look = [&](Ex e) {
        if (!in(e) || e == X_) return;
        if (e->form == Form::Call || e->form == Form::Power) {
            candidates.push_back(e);
            for (Ex a : e->args) if (in(a) && a != X_) candidates.push_back(a);
            if (e->form == Form::Power && e->args[1]->isNumber() && e->args[1]->number.d > 1) candidates.push_back(power(e->args[0], num({1, e->args[1]->number.d})));
        }
        for (Ex a : e->args) look(a);
    };
    look(f);
    std::vector<Ex> powers;                            // x^2 of x f(x^2)
    for (int64_t n = 2; n <= 4; n++) powers.push_back(power(X_, num(n)));
    candidates.insert(candidates.end(), powers.begin(), powers.end());
    std::sort(candidates.begin(), candidates.end(), [](Ex a, Ex b) { const size_t x = sizeOf(a), y = sizeOf(b); return x != y ? x > y : a->id < b->id; });
    candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());
    for (Ex u : candidates) {
        if (u == f && !(u->form == Form::Power && u->args[1]->isNumber())) { if (depth_ > 4) continue; }
        try {
            const Ex slope = d(u);
            if (slope->is(0) || slope->form == Form::Loop) continue;
            const std::string name = newName();
            const Ex U = symbol(name);
            auto attempt = [&](Ex e) -> Ex {
                Ex g = e;
                if (u->form == Form::Power && u->args[0] == constantE()) {      // e^(e^x - x) = e^u / u when u = e^x
                    std::vector<Ex> found;
                    std::function<void(Ex)> exponents = [&](Ex n) { if (n->form == Form::Power && n->args[0] == constantE()) found.push_back(n); for (Ex a : n->args) exponents(a); };
                    exponents(e);
                    for (Ex n : found) {
                        Ex rest = num(0), out = num(1);
                        for (Ex t : n->args[1]->form == Form::Sum ? n->args[1]->args : std::vector<Ex>{n->args[1]}) {
                            const Ex k = over(t, u->args[1]);
                            if (k->isNumber()) out = times(out, power(U, k)); else rest = plus(rest, t);
                        }
                        if (!out->is(1)) g = substitute(g, n, times(out, exponential(rest)));
                    }
                }
                g = substitute(g, u, U);
                if (u->form == Form::Sum) {            // x^2 = u - 1 when u = x^2 + 1
                    std::vector<Ex> c;
                    if (in(g) && coefficients(u, c)) {
                        int count = 0; size_t n = 0;
                        for (size_t i = 1; i < c.size(); i++) if (!c[i]->is(0)) { count++; n = i; }
                        if (count == 1) g = substitute(g, power(X_, num((int64_t)n)), over(minus(U, c[0]), c[n]));
                    }
                }
                if (u->isCall("tan")) g = substitute(g, power(call("cos", {u->args[0]}), num(-2)), plus(num(1), power(U, num(2))));
                if (!in(g)) return g;
                // x as a function of u
                Ex a, b, x = nullptr;
                if (linear(u, a, b)) x = nullptr;      // it does not help
                else if (u->form == Form::Power && u->args[1]->isNumber() && u->args[1]->number.n == 1 && u->args[1]->number.d > 1 && linear(u->args[0], a, b)) x = over(minus(power(U, num(u->args[1]->number.d)), b), a);
                else if (u->isCall("cbrt") && linear(u->args[0], a, b)) x = over(minus(power(U, num(3)), b), a);
                else if (u->isCall("ln") && linear(u->args[0], a, b)) x = over(minus(exponential(U), b), a);
                else if ((u->isCall("asin") || u->isCall("atan") || u->isCall("acos")) && linear(u->args[0], a, b) && f->form != Form::Call) x = over(minus(call(u->name.substr(1), {U}), b), a);
                if (!x) return nullptr;
                g = substitute(g, X_, x);
                // sqrt(1 - sin(u)^2) = cos(u), because u is between -pi/2 and pi/2
                if (u->isCall("asin")) g = substitute(g, minus(num(1), power(call("sin", {U}), num(2))), power(call("cos", {U}), num(2)));
                if (u->isCall("acos")) g = substitute(g, minus(num(1), power(call("cos", {U}), num(2))), power(call("sin", {U}), num(2)));
                if (u->isCall("atan")) g = substitute(g, plus(num(1), power(call("tan", {U}), num(2))), power(call("cos", {U}), num(-2)));
                for (const char* w : {"sin", "cos"}) g = substitute(g, call("abs", {call(w, {U})}), call(w, {U}));
                return g;
            };
            Ex g = attempt(over(f, slope));
            if (!g || has(g, x_)) continue;
            if (sizeOf(g) > 3 * sizeOf(f) + 30) continue;
            const Ex r = inner(g, name);
            if (!r) continue;
            const Ex back = substitute(r, U, u);
            if (correct(back, f, x_)) return back;
        } catch (const AlgebraError&) {} catch (const ExpressionError&) {}
    }
    return nullptr;
}

// ------------------------------------------------------------------ Parts

Ex Integrator::parts(Ex f) {
    if (depth_ > 6) return nullptr;
    const std::vector<Ex> all = f->form == Form::Product ? f->args : std::vector<Ex>{f};
    auto rank = [&](Ex e) {                            // what becomes simpler with a derivative
        const Ex b = e->form == Form::Power && e->args[1]->isNumber() && e->args[1]->number.integer() && e->args[1]->number.n > 0 ? e->args[0] : e;
        if (b->form == Form::Call && (b->name == "ln" || b->name == "asin" || b->name == "acos" || b->name == "atan" || b->name == "erf" || b->name == "Si" || b->name == "Ci" || b->name == "Ei" || b->name == "erfi")) return 0;
        if (b == X_) return 1;
        return 9;
    };
    std::vector<Ex> order;
    for (Ex e : all) if (rank(e) < 9) order.push_back(e);
    std::stable_sort(order.begin(), order.end(), [&](Ex a, Ex b) { return rank(a) < rank(b); });
    for (Ex e : all) {                                 // sin(x)/x^2
        if (e->form != Form::Power || e->args[0] != X_ || !e->args[1]->isNumber() || !e->args[1]->number.integer() || e->args[1]->number.n > -2 || all.size() != 2) continue;
        const Ex v = e == all[0] ? all[1] : all[0], G = integrate(e), r = integrate(expand(times(G, d(v))));
        if (r) return minus(times(G, v), r);
    }
    for (Ex u : order) {
        std::vector<Ex> rest;
        bool removed = false;
        for (Ex e : all) if (e != u || removed) rest.push_back(e); else removed = true;
        // x^2 e^(-x^2) is x times x e^(-x^2)
        std::vector<std::pair<Ex, Ex>> ways{{u, mul(rest)}};
        if (u->form == Form::Power && u->args[0] == X_) ways.push_back({power(X_, minus(u->args[1], num(1))), times(X_, mul(rest))});
        for (const auto& [v, g] : ways) {
            const Ex G = integrate(g);
            if (!G) continue;
            const Ex left = expand(times(G, d(v)));
            if (sizeOf(left) > 200) continue;
            const Ex r = integrate(left);
            if (r) return minus(times(G, v), r);
        }
    }
    return nullptr;
}

// ------------------------------------------------------------------ Search with unknown coefficients

Ex Integrator::search(Ex f) {
    if (depth_ > 5) return nullptr;
    // Other letters or constants are not part of the coefficients
    std::set<std::string> names;
    collectVariables(toNode(f), names);
    names.erase(x_);
    if (!names.empty() || f->unit) return nullptr;
    std::vector<Ex> found, next;
    std::set<unsigned> seen;
    auto put = [&](Ex e) {
        const Ex open = expand(e);
        for (Ex t : open->form == Form::Sum ? open->args : std::vector<Ex>{open}) {
            std::vector<Ex> own;
            for (Ex a : t->form == Form::Product ? t->args : std::vector<Ex>{t}) if (!a->isNumber()) own.push_back(a);
            const Ex c = mul(own);
            if (!in(c) || !seen.insert(c->id).second || sizeOf(c) > 60 || found.size() > 90) continue;
            found.push_back(c); next.push_back(c);
        }
    };
    put(f);
    put(times(f, X_));
    std::function<void(Ex)> kernels = [&](Ex e) {
        if (!in(e)) return;
        if (e->form == Form::Call || (e->form == Form::Power && e->args[1]->isNumber() && e->args[1]->number.n < 0)) {
            const Ex b = e->form == Form::Power ? e->args[0] : e;
            put(ln(call("abs", {b}))); put(b);
            if (e->form == Form::Call && in(e->args[0]) && e->args[0] != X_) put(ln(call("abs", {e->args[0]})));
        }
        for (Ex a : e->args) kernels(a);
    };
    kernels(f);
    for (int step = 0; step < 2; step++) {
        const std::vector<Ex> now = next;
        next.clear();
        for (Ex t : now) {
            Background::spend(300);
            put(d(t));
            const std::vector<Ex> all = t->form == Form::Product ? t->args : std::vector<Ex>{t};
            for (size_t i = 0; i < all.size(); i++) {  // one factor is integrated and the others stay
                Ex r = nullptr;
                try { r = all[i] == X_ ? over(power(X_, num(2)), num(2)) : table(all[i]); } catch (const AlgebraError&) {}
                std::vector<Ex> rest = all;
                rest[i] = r ? r : times(all[i], X_);
                put(mul(rest));
                rest[i] = num(1);
                if (rest.size() > 1) put(mul(rest));
            }
        }
    }
    // One equation for each random place
    const size_t N = found.size();
    std::vector<Ex> slopes;
    for (Ex c : found) slopes.push_back(d(c));
    std::vector<std::vector<uint64_t>> m;
    int failures = 0;
    for (uint64_t seed = 1; m.size() < N + 6; seed++) {
        Background::spend((long)N * 20);
        try {
            Sampler sampler(seed);
            std::vector<uint64_t> row;
            for (Ex s : slopes) row.push_back(sampler.value(s));
            row.push_back(sampler.value(f));
            m.push_back(row);
        } catch (const NoValue&) { if (++failures > 400) return nullptr; }
    }
    std::vector<int> pivots;
    size_t row = 0;
    for (size_t c = 0; c < N && row < m.size(); c++) {
        size_t p = row;
        while (p < m.size() && m[p][c] == 0) p++;
        if (p == m.size()) continue;
        std::swap(m[p], m[row]);
        const uint64_t inverse = mInverse(m[row][c]);
        for (size_t k = c; k <= N; k++) m[row][k] = mMul(m[row][k], inverse);
        for (size_t i = 0; i < m.size(); i++) {
            const uint64_t q = m[i][c];
            if (i == row || q == 0) continue;
            for (size_t k = c; k <= N; k++) m[i][k] = mSub(m[i][k], mMul(q, m[row][k]));
        }
        Background::spend((long)N * 10);
        pivots.push_back((int)c); row++;
    }
    for (size_t i = row; i < m.size(); i++) if (m[i][N] != 0) return nullptr;      // no combination gives f
    std::vector<Ex> out;
    for (size_t i = 0; i < pivots.size(); i++) {
        Rational c;
        if (m[i][N] == 0) continue;
        if (!reconstruct(m[i][N], c)) return nullptr;
        out.push_back(times(num(c), found[pivots[i]]));
    }
    return out.empty() ? nullptr : add(out);
}

} // namespace integrals
