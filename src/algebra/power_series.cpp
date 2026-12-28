// Series around a point, with operations of polynomials, and until where they converge. See power_series.h
#include "algebra/power_series.h"
#include "base/background.h"
#include "algebra/facts.h"
#include "algebra/limit.h"
#include "algebra/solve.h"

#include <algorithm>
#include <cmath>
#include <functional>

using List = std::vector<Ex>;
using C = std::complex<double>;

namespace {

const double PI = 3.14159265358979323846;

struct NeedRoot { int64_t d; };                        // the powers are fractions with this denominator
struct NeedMore { int count; };                        // some terms cancelled

Ex shorter(Ex e) {
    if (e->isNumber() || sizeOf(e) < 3) return e;
    Ex best = e;
    for (int i = 0; i < 2; i++) try { const Ex o = i ? together(expand(e)) : expand(e); if (sizeOf(o) < sizeOf(best)) best = o; } catch (const AlgebraError&) {}
    return best;
}

class Expansion {
public:
    // root: x = a + s^root, or s^-root around infinity. order: the powers of s that are kept
    Expansion(const std::string& x, Ex at, int root, int order) : x_(x), X_(symbol(x)), at_(at), root_(root), order_(order), far_(isEndless(at)) {
        L_ = far_ ? negative(ln(X_)) : ln(minus(X_, at));
    }

    // c[i] s^(v + i), and the ones after them are not known
    struct S {
        int v = 0;
        List c;
        int end() const { return v + (int)c.size(); }
        Ex at(int p) const { return p < v ? num(0) : c[p - v]; }
    };

    S go(Ex e) {
        if (const auto it = known_.find(e); it != known_.end()) return it->second;
        if (++steps_ % 16 == 0) Background::spend(4096);
        const S r = trimmed(find(e));
        return known_[e] = r;
    }
    bool logs = false;

private:
    const std::string x_;
    const Ex X_, at_;
    const int root_, order_;
    const bool far_;
    Ex L_ = nullptr;
    int steps_ = 0;
    std::map<Ex, S> known_;

    [[noreturn]] static void none(const std::string& why) { throw ExpressionError(why); }

    static bool zero(Ex e) {
        if (e->isNumber() || e->form == Form::Symbol || e->form == Form::Constant) return e->is(0);
        try { if (expand(e)->is(0)) return true; } catch (const AlgebraError&) {}
        const NodePtr n = toNode(e);
        std::set<std::string> names;
        collectVariables(n, names);
        int good = 0;
        for (int i = 0; i < 9 && good < 4; i++) {
            Values v;
            std::set<std::string> free;
            for (const std::string& name : names) {
                const uint64_t h = (std::hash<std::string>()(name) * 31 + (uint64_t)(i + 1) * 2654435761ull) * 0x9E3779B97F4A7C15ull;
                v[name] = 0.3 + 2.4 * (double)(h >> 40) / 16777216.0; free.insert(name);
            }
            obey(v, free);
            try {
                const Value r = compute(n, v, {});
                if (!std::isfinite(r.re) || !std::isfinite(r.im)) continue;
                double size = 1e-12;
                for (Ex t : e->form == Form::Sum ? e->args : List{e}) { const Value a = compute(toNode(t), v, {}); if (std::isfinite(a.re)) size = std::max(size, std::hypot(a.re, a.im)); }
                if (std::hypot(r.re, r.im) > 1e-11 * size) return false;
                good++;
            } catch (const ExpressionError&) {}
        }
        return good > 2;
    }
    S trimmed(S a) const {
        size_t k = 0;
        while (k < a.c.size() && zero(a.c[k])) k++;
        a.c.erase(a.c.begin(), a.c.begin() + k);
        a.v += (int)k;
        return a;
    }
    S constant(Ex e) const { S s; s.c.assign(std::max(order_, 1), num(0)); s.c[0] = e; return s; }
    static S scaled(Ex k, S a) { for (Ex& c : a.c) c = shorter(times(k, c)); return a; }
    static S plus_(const S& a, const S& b) {
        S r;
        r.v = std::min(a.v, b.v);
        const int end = std::min(a.end(), b.end());
        for (int p = r.v; p < end; p++) r.c.push_back(shorter(plus(p < a.v ? num(0) : a.c[p - a.v], p < b.v ? num(0) : b.c[p - b.v])));
        if (end < r.v) r.v = end;
        return r;
    }
    S mul_(const S& a, const S& b) const {
        S r;
        r.v = a.v + b.v;
        const int count = (int)std::min(a.c.size(), b.c.size());
        for (int k = 0; k < count && r.v + k < order_ + 1; k++) {
            List t;
            for (int i = 0; i <= k; i++) if (!a.c[i]->is(0) && !b.c[k - i]->is(0)) t.push_back(times(a.c[i], b.c[k - i]));
            r.c.push_back(shorter(add(t)));
        }
        return r;
    }
    static void first(const S& a) { if (a.c.empty()) throw NeedMore{std::max(4, a.v)}; }
    S raised(const S& a, Ex p) const {                 // a^p, where p has no x
        if (p->isNumber() && p->number.integer() && p->number.n > 0 && a.c.empty()) { S r = a; r.v = (int)(a.v * p->number.n); return r; }
        first(a);
        S r;
        if (a.v) {
            if (!p->isNumber()) none("The exponent of a power that is 0 or infinite at this point needs a value");
            const Rational v = Rational(a.v) * p->number;
            if (!v.integer()) throw NeedRoot{p->number.d};
            r.v = (int)v.n;
        }
        const Ex c0 = a.c[0], start = power(c0, p);
        if ((c0->isNumber() && c0->number.n < 0 && !(p->isNumber() && p->number.integer()))) none("The function is not real at one side of this point");
        r.c.push_back(shorter(start));
        for (int k = 1; k < (int)a.c.size(); k++) {
            List t;
            for (int j = 1; j <= k; j++) if (!a.c[j]->is(0) && !r.c[k - j]->is(0)) t.push_back(mul({minus(times(p, num(j)), num(k - j)), a.c[j], r.c[k - j]}));
            r.c.push_back(shorter(over(add(t), times(num(k), c0))));
        }
        return r;
    }
    // a[0] and the rest. When a is not finite, the function has no series there
    Ex start(S& a, const std::string& f) const {
        if (a.v < 0) none(f + " of something infinite has no series of powers at this point");
        while (a.v > 0) { a.c.insert(a.c.begin(), num(0)); a.v--; }
        if (a.c.empty()) throw NeedMore{4};
        return a.c[0];
    }
    S exponentialOf(S a) const {
        const Ex a0 = start(a, "An exponential");
        S r;
        r.c.push_back(exponential(a0));
        for (int k = 1; k < (int)a.c.size(); k++) {
            List t;
            for (int j = 1; j <= k; j++) if (!a.c[j]->is(0)) t.push_back(mul({num({j, k}), a.c[j], r.c[k - j]}));
            r.c.push_back(shorter(add(t)));
        }
        return r;
    }
    S logarithmOf(const S& a) {                        // ln(c s^v (1 + u)) = ln(c) + v ln(s) + ln(1 + u)
        first(a);
        S r;
        if (a.c[0]->isNumber() && a.c[0]->number.n < 0) none("The logarithm is not real at one side of this point");
        Ex c0 = ln(a.c[0]);
        if (a.v) { c0 = plus(c0, times(num({a.v, root_}), L_)); logs = true; }
        r.c.push_back(c0);
        for (int k = 1; k < (int)a.c.size(); k++) {
            List t{over(a.c[k], a.c[0])};
            for (int j = 1; j < k; j++) if (!r.c[j]->is(0)) t.push_back(mul({num({-j, k}), r.c[j], over(a.c[k - j], a.c[0])}));
            r.c.push_back(shorter(add(t)));
        }
        return r;
    }
    std::pair<S, S> waves(S a, bool hyperbolic) const {      // sine and cosine
        const Ex a0 = start(a, "A wave");
        S s, c;
        s.c.push_back(call(hyperbolic ? "sinh" : "sin", {a0})); c.c.push_back(call(hyperbolic ? "cosh" : "cos", {a0}));
        for (int k = 1; k < (int)a.c.size(); k++) {
            List t, u;
            for (int j = 1; j <= k; j++) if (!a.c[j]->is(0)) { t.push_back(mul({num({j, k}), a.c[j], c.c[k - j]})); u.push_back(mul({num({hyperbolic ? j : -j, k}), a.c[j], s.c[k - j]})); }
            s.c.push_back(shorter(add(t))); c.c.push_back(shorter(add(u)));
        }
        return {s, c};
    }
    static S slope(const S& a) {
        S r;
        r.v = a.v - 1;
        for (size_t i = 0; i < a.c.size(); i++) r.c.push_back(times(num(a.v + (int)i), a.c[i]));
        return r;
    }
    S integral(const S& a, Ex start) {                 // with this value at the point
        S r;
        r.v = std::min(a.v + 1, 0);
        for (int p = r.v; p <= a.end(); p++) {
            const Ex c = p == a.end() ? nullptr : p - 1 < a.v ? num(0) : p - 1 < a.end() ? a.c[p - 1 - a.v] : nullptr;
            if (!c && p > 0) break;
            if (p == 0) {
                if (c && !zero(c)) { logs = true; r.c.push_back(plus(start, mul({c, num({1, root_}), L_}))); } else r.c.push_back(start);
            } else r.c.push_back(over(c, num(p)));
        }
        return r;
    }
    // f(u) where f has all its derivatives at u0
    S composed(const std::string& f, const List& before, S u) {
        const Ex u0 = start(u, f);
        const std::string t = "t'";
        List all = before;
        all.push_back(symbol(t));
        Ex d = call(f, all);
        const int count = (int)u.c.size();
        List k;
        for (int i = 0; i < count; i++) {
            Ex value = nullptr;
            try { value = substitute(d, symbol(t), u0); if (value->form == Form::Undefined) value = nullptr; else { const Value v = valueOf(value, [&] { Values at; std::set<std::string> names; collectVariables(toNode(value), names); for (const std::string& n : names) at[n] = 1.3; return at; }()); if (!std::isfinite(v.re)) value = nullptr; } }
            catch (const AlgebraError&) {} catch (const ExpressionError&) {}
            if (!value && i < 9) try { const Limit l = limitOf(d, t, u0, Side::Both); if (l.value && !isEndless(l.value)) value = l.value; } catch (const AlgebraError&) {} catch (const ExpressionError&) {}
            if (!value) none(f + " has no series that the program knows at this point");
            k.push_back(shorter(over(value, call("fact", {num(i)}))));
            if (i + 1 < count) { d = shorter(differentiate(d, t)); if (sizeOf(d) > 3000) throw AlgebraError("long derivative"); }
        }
        u.c[0] = num(0);
        S r = constant(k.back());
        r.c.resize(count, num(0));
        for (int i = count - 2; i >= 0; i--) { r = mul_(r, u); r.c.resize(count, num(0)); r.c[0] = plus(r.c[0], k[i]); }
        return r;
    }

    S find(Ex e) {
        if (!has(e, x_)) return constant(e);
        switch (e->form) {
        case Form::Symbol: {                           // a + s^root, or s^-root
            S s;
            if (far_) { s.v = -root_; s.c.assign(std::max(1, order_ + root_), num(0)); s.c[0] = at_->form == Form::Constant ? num(1) : num(-1); return s; }
            s = constant(at_);
            s.c.resize(std::max(order_, root_ + 1), num(0));
            s.c[root_] = num(1);
            return s;
        }
        case Form::Sum: { S r = go(e->args[0]); for (size_t i = 1; i < e->args.size(); i++) r = plus_(r, go(e->args[i])); return r; }
        case Form::Product: { S r = go(e->args[0]); for (size_t i = 1; i < e->args.size(); i++) r = e->args[i]->isNumber() ? scaled(e->args[i], r) : e->args[i - 1]->isNumber() && i == 1 ? scaled(e->args[0], go(e->args[1])) : mul_(r, go(e->args[i])); return r; }
        case Form::Power: {
            const Ex b = e->args[0], p = e->args[1];
            if (!has(p, x_)) return raised(go(b), p);
            if (!has(b, x_)) return exponentialOf(go(times(p, ln(b))));
            return exponentialOf(mul_(go(p), trimmed(logarithmOf(go(b)))));
        }
        case Form::Call: return called(e);
        case Form::Loop:
            if (e->op == 'S' && !has(e->args[2], x_) && !has(e->args[0], x_)) {        // int_a^x f(t) dt
                S b = go(e->args[1]);
                const Ex b0 = start(b, "The end of this integral");
                const Ex first = b0 == e->args[0] ? num(0) : loopOf('S', e->name, e->args[0], b0, e->args[2]);
                return integral(mul_(go(substitute(e->args[2], symbol(e->name), e->args[1])), slope(b)), first);
            }
            none("A sum or an integral that uses " + x_ + " inside has no series here");
        case Form::Choose: none("A function with conditions has no series here. Write only the part that has this point");
        default: none("This has no series at this point");
        }
    }
    S called(Ex e) {
        const std::string& f = e->name;
        const Ex inner = e->args.back();
        for (size_t i = 0; i + 1 < e->args.size(); i++) if (has(e->args[i], x_)) none("The order of " + f + " cannot depend on " + x_);
        S u = go(inner);
        const Ex one = num(1);
        const auto root = [&](const S& a, Rational p) { return raised(trimmed(a), num(p)); };
        const auto square = [&](const S& a) { return mul_(a, a); };
        const auto inverse = [&](S du, const char* name, Ex u0) { return integral(du, call(name, {u0})); };
        if (e->args.size() == 1) {
            if (f == "sin") return waves(u, false).first;
            if (f == "cos") return waves(u, false).second;
            if (f == "tan") { const auto [s, c] = waves(u, false); return mul_(s, root(c, -1)); }
            if (f == "sinh") return waves(u, true).first;
            if (f == "cosh") return waves(u, true).second;
            if (f == "tanh") { if (u.v < 0) none("tanh changes at once at this point"); const auto [s, c] = waves(u, true); return mul_(s, root(c, -1)); }
            if (f == "ln") return logarithmOf(u);
            if (f == "atan" && u.v < 0) {              // arctan(u) = pi/2 - arctan(1/u)
                const S v = raised(u, num(-1));
                const Ex c = u.c[0];
                const int s = signOf(c);
                if (!s || (!far_ && u.v % 2)) none("arctan jumps at this point");
                return plus_(constant(times(num({s, 2}), constantPi())), scaled(num(-1), trimmed(integral(mul_(slope(v), root(plus_(constant(one), square(v)), -1)), num(0)))));
            }
            if (f == "atan" || f == "asin" || f == "acos" || f == "asinh" || f == "acosh" || f == "atanh") {
                const Ex u0 = start(u, f);
                const S du = slope(u), u2 = square(u), I = constant(one);
                if (f == "atan") return inverse(mul_(du, root(plus_(I, u2), -1)), "atan", u0);
                if (f == "atanh") return u0->is(1) || u0->is(-1) ? scaled(num({1, 2}), plus_(go(ln(plus(one, inner))), scaled(num(-1), go(ln(minus(one, inner)))))) : inverse(mul_(du, root(plus_(I, scaled(num(-1), u2)), -1)), "atanh", u0);
                if (f == "asinh") return inverse(mul_(du, root(plus_(I, u2), {-1, 2})), "asinh", u0);
                if (f == "acosh") return inverse(mul_(du, mul_(root(plus_(u, constant(num(-1))), {-1, 2}), root(plus_(u, I), {-1, 2}))), "acosh", u0);
                const S d = mul_(du, root(plus_(I, scaled(num(-1), u2)), {-1, 2}));
                return f == "asin" ? inverse(d, "asin", u0) : inverse(scaled(num(-1), d), "acos", u0);
            }
            if (f == "erf" || f == "erfi") { const Ex u0 = start(u, f); return integral(scaled(over(num(2), root_of_pi()), mul_(slope(u), exponentialOf(scaled(num(f == "erf" ? -1 : 1), square(u))))), call(f, {u0})); }
            if (f == "Si" || f == "Ci" || f == "Ei") {
                const Ex u0 = start(u, f);
                const bool zero_ = zero(u0);
                if (f == "Si") return integral(mul_(slope(u), mul_(trimmed(waves(u, false).first), root(u, -1))), zero_ ? num(0) : call(f, {u0}));
                const S w = f == "Ci" ? waves(u, false).second : exponentialOf(u);
                if (!zero_) return integral(mul_(slope(u), mul_(w, root(u, -1))), call(f, {u0}));
                return plus_(logarithmOf(trimmed(u)), integral(mul_(slope(u), mul_(trimmed(plus_(w, constant(num(-1)))), root(u, -1))), constantGamma()));
            }
            if (f == "abs" || f == "sign" || f == "step") {
                first(u);
                if (u.c[0]->unit) none(f + " of a complex number has no series");
                if ((u.v % (2 * root_) && !far_) || (u.v > 0 && f != "abs")) none(f + " changes at once at this point, so it has no series there");
                const int s = signOf(u.c[0]);
                if (!s) none("The sign of a letter is needed. Write for example assume(a > 0)");
                return f == "abs" ? scaled(num(s), u) : constant(num(f == "sign" ? s : s > 0));
            }
            if (f == "floor" || f == "ceil" || f == "round") {
                const Ex u0 = start(u, f);
                const double v = valueOf(u0, valuesNow()).re, q = f == "round" ? v - 0.5 : v;
                if (!std::isfinite(v) || std::fabs(q - std::round(q)) < 1e-9) none(f + " jumps at this point, so it has no series there");
                return constant(num((int64_t)(f == "floor" ? std::floor(v) : f == "ceil" ? std::ceil(v) : std::round(v))));
            }
            if (f == "re" || f == "im" || f == "conj" || f == "arg") none(f + " has no series of powers");
        }
        if (u.v < 0) none(f + " of something infinite has no series of powers at this point");
        if ((f == "ellipK" || (f == "ellipE" && e->args.size() == 1)) && u.v > 0) {        // pi/2 (1 + (1/2)^2 k^2 + (1 3/(2 4))^2 k^4 + ...)
            S r = constant(over(constantPi(), num(2))), power_ = constant(one);
            const S k2 = square(u);
            Rational c = 1;
            for (int n = 1; 2 * n * u.v < (int)u.c.size() + u.v; n++) {
                c = c * Rational(2 * n - 1, 2 * n) * Rational(2 * n - 1, 2 * n);
                power_ = mul_(power_, k2);
                r = plus_(r, scaled(times(over(constantPi(), num(2)), num(f == "ellipK" ? c : c / Rational(1 - 2 * n))), power_));
            }
            return r;
        }
        return composed(f, List(e->args.begin(), e->args.end() - 1), u);
    }
    static Ex root_of_pi() { return power(constantPi(), num({1, 2})); }
};

// ------------------------------------------------------------------ Until where it converges

class Edge {
public:
    Edge(Ex f, const std::string& x, C a) : f_(toNode(f)), x_(x), a_(a), whole_(f) {}
    // The nearest place that breaks it, infinity when there is none, and NaN when it is not known
    double radius(C& edge) {
        std::vector<C> places;
        try { collect(whole_, places); } catch (const AlgebraError&) { return NAN; } catch (const ExpressionError&) { return NAN; }
        std::sort(places.begin(), places.end(), [&](C p, C q) { return std::abs(p - a_) < std::abs(q - a_); });
        std::vector<C> few;
        for (const C p : places) if (std::abs(p - a_) > 1e-7 * (1 + std::abs(a_)) && std::none_of(few.begin(), few.end(), [&](C q) { return std::abs(p - q) < 1e-7 * (1 + std::abs(p)); })) few.push_back(p);
        try {
            for (size_t i = 0; i < few.size() && i < 24; i++) {
                const double r = std::abs(few[i] - a_);
                double near = r;
                for (const C q : few) if (q != few[i]) near = std::min(near, std::abs(q - few[i]));
                if (smooth(few[i], 0.23 * near)) continue;                     // such as 0 in sin(x)/x
                if (!smooth(a_, 0.985 * r)) return NAN;
                edge = few[i];
                return r;
            }
            const double most = few.empty() ? 0 : std::abs(few.back() - a_);
            for (const double r : {1.0, 3.1}) if (!smooth(a_, std::max(r, 1.3 * most))) return NAN;
            return unknown_ ? NAN : INFINITY;
        } catch (const ExpressionError&) { return NAN; }
    }

private:
    const NodePtr f_;
    const std::string x_;
    const C a_;
    const Ex whole_;
    bool unknown_ = false;                             // a zero that could not be found

    C value(const NodePtr& n, C z) const {
        Values v = valuesNow();
        v[x_] = z.imag() == 0 ? Value(z.real()) : Value(z.real(), z.imag());
        const Value r = compute(n, v, {});
        return {r.re, r.im};
    }
    // The integral of Cauchy: without anything inside of the circle, the ones of f (z - p)^k are 0. A pole at the center does not count
    bool smooth(C p, double r) const {
        const int M = p == a_ ? 2048 : 256;
        Background::spend(M * 40);
        std::vector<C> g(M), at(M);
        double most = 0;
        for (int i = 0; i < M; i++) {
            at[i] = std::polar(1.0, 2 * PI * (i + 0.5) / M);
            g[i] = value(f_, p + r * at[i]);
            if (!std::isfinite(g[i].real()) || !std::isfinite(g[i].imag())) return false;
            most = std::max(most, std::abs(g[i]));
        }
        if (most == 0) return true;
        for (int k = 1; k < 9; k++) {
            C sum = 0;
            for (int i = 0; i < M; i++) sum += g[i] * std::pow(at[i], k + (p == a_ ? 40 : 0));
            if (std::abs(sum) / M > 1e-7 * most) return false;
        }
        // A jump of a branch can hide from some of them, but not from two neighbours
        double step = 0, usual = 0;
        for (int i = 0; i < M; i++) { const double d = std::abs(g[i] - g[(i + 1) % M]); step = std::max(step, d); usual += d / M; }
        return p == a_ || step < 30 * usual + 1e-9 * most;
    }

    // Where u(x) = c, in the complex plane
    void zeros(Ex u, C c, std::vector<C>& out) {
        if (!has(u, x_)) return;
        List k;
        if (polynomialIn(u, x_, k)) {
            std::vector<C> n;
            for (Ex e : k) { const Value v = valueOf(e, valuesNow()); if (!std::isfinite(v.re)) { unknown_ = true; return; } n.push_back({v.re, v.im}); }
            n[0] -= c;
            for (const C r : polynomialRoots(n)) out.push_back(r);
            return;
        }
        // Newton from places around the point
        const NodePtr n = toNode(u), d = toNode(differentiate(u, x_));
        Background::spend(100000);
        for (const double r : {0.3, 0.9, 1.7, 2.9, 4.4, 7.0, 11.0}) for (int i = 0; i < 16; i++) {
            C z = a_ + std::polar(r, 2 * PI * (i + 0.37) / 16);
            bool good = false;
            for (int step = 0; step < 40; step++) {
                C f, g;
                try { f = value(n, z) - c; g = value(d, z); } catch (const ExpressionError&) { break; }
                if (!std::isfinite(std::abs(f)) || !std::isfinite(std::abs(g)) || std::abs(g) == 0) break;
                const C move = f / g;
                z -= std::abs(move) > 2 ? move * (2 / std::abs(move)) : move;
                if (std::abs(z - a_) > 60) break;
                if (std::abs(move) < 1e-13 * (1 + std::abs(z))) { good = true; break; }
            }
            if (good) { if (std::fabs(z.imag()) < 1e-11 * (1 + std::abs(z))) z = z.real(); if (std::fabs(z.real()) < 1e-11 * (1 + std::abs(z))) z = {0, z.imag()}; out.push_back(z); }
        }
    }
    void collect(Ex e, std::vector<C>& out) {
        if (!has(e, x_)) return;
        for (Ex a : e->args) collect(a, out);
        if (e->form == Form::Power) {
            const Ex b = e->args[0], p = e->args[1];
            if (has(b, x_) && !(p->isNumber() && p->number.integer() && p->number.n > 0)) zeros(b, 0, out);
            return;
        }
        if (e->form == Form::Loop || e->form == Form::Choose) { unknown_ = true; return; }
        if (e->form != Form::Call) return;
        const std::string& f = e->name;
        const Ex u = e->args.back();
        const auto at = [&](std::initializer_list<C> list) { for (const C c : list) zeros(u, c, out); };
        if (f == "ln" || f == "abs" || f == "sign" || f == "step" || f == "Ci" || f == "Ei" || f == "besselY" || f == "besselK" || f == "cbrt") at({0});
        else if (f == "tan") { for (int k = -4; k < 4; k++) at({PI * (k + 0.5)}); }
        else if (f == "tanh") { for (int k = -4; k < 4; k++) at({C(0, PI * (k + 0.5))}); }
        else if (f == "asin" || f == "acos" || f == "atanh" || f == "acosh" || f == "ellipK" || f == "ellipE") at({1, -1});
        else if (f == "atan" || f == "asinh") at({C(0, 1), C(0, -1)});
        else if (f == "lambertw") at({-std::exp(-1.0)});
        else if (f == "zeta" || f == "polylog") at({1});
        else if (f == "fact" || f == "harmonic") at({-1, -2, -3, -4});
        else if (f != "sin" && f != "cos" && f != "sinh" && f != "cosh" && f != "erf" && f != "erfi" && f != "erfcx" && f != "Si" && f != "besselJ" && f != "besselI" && f != "legendre" && f != "hermite" && f != "laguerre" && f != "chebyshev") unknown_ = true;
    }
};

} // namespace

PowerSeries powerSeries(Ex f, const std::string& x, Ex at, int last) {
    PowerSeries r;
    r.far = isEndless(at);
    r.base = r.far ? symbol(x) : minus(symbol(x), at);
    int root = 1, more = 6;
    for (int tries = 0;; tries++) {
        if (tries > 12 || root > 12) throw ExpressionError("This function has no series of powers at this point that the program can find");
        try {
            const int order = last * root + more;
            Expansion e(x, at, root, order);
            const Expansion::S s = e.go(f);
            if (s.end() <= last * root + (more < 40 ? 1 : 0)) throw NeedMore{last * root + 2 - s.end()};
            r.terms.clear();
            for (int p = s.v; p < s.end(); p++) {
                const Ex c = s.c[p - s.v];
                if (c->is(0)) continue;
                if (p <= last * root) r.terms.push_back({Rational(p, root), c});
                else { r.next = {Rational(p, root), c}; break; }
            }
            r.logs = e.logs && std::any_of(r.terms.begin(), r.terms.end(), [&](const auto& t) { return has(t.c, x); });
            break;
        } catch (const NeedRoot& n) { root = (int)std::lcm((int64_t)root, n.d); }
        catch (const NeedMore& n) { more += std::max(n.count, 4); if (more > 90) { if (r.terms.empty() && !r.next.c) throw ExpressionError("Too many terms cancel at this point"); break; } }
    }
    if (!r.next.c) {                                   // is it all of the function
        List t;
        const Ex X = symbol(x);
        for (const auto& [p, c] : r.terms) t.push_back(times(c, power(r.base, num(r.far ? -p : p))));
        try { r.whole = expand(minus(f, add(t)))->is(0) || together(expand(minus(f, add(t))))->is(0); } catch (const AlgebraError&) {}
    }
    std::set<std::string> names;
    collectVariables(toNode(f), names);
    collectVariables(toNode(at), names);
    names.erase(x);
    if (r.whole && std::all_of(r.terms.begin(), r.terms.end(), [](const auto& t) { return t.power.n >= 0; })) r.radius = INFINITY;
    else if (!r.far && !r.logs && root == 1 && std::all_of(names.begin(), names.end(), [](const std::string& n) { return valuesNow().count(n) > 0; })) {
        const Value a = valueOf(at, valuesNow());
        if (std::isfinite(a.re)) {
            r.radius = Edge(f, x, {a.re, a.im}).radius(r.edge);
            if (!std::isnan(r.radius)) for (const std::string& n : names) onlyNow(n);
        }
    }
    return r;
}
