// Limits of one letter: the algorithm of Gruntz, and with numbers when it cannot do it. See limit.h
#include "algebra/limit.h"
#include "base/background.h"
#include "algebra/facts.h"

#include <algorithm>
#include <cmath>
#include <cstring>

namespace {

struct Unknown {};                                     // this method cannot do it
struct Waves { double low, high; };                    // it keeps going between these two values

const double SAME = 1e-9;

// One piece of a series: c w^p, and v is the value of p
struct Piece { Ex c, p; double v; };
struct Series {
    std::vector<Piece> t;                              // from the largest one near w = 0
    double order = INFINITY;                           // the ones after this power are not known
    double first() const { return t.empty() ? order : t[0].v; }
};

class Limits {
public:
    explicit Limits(const std::string& x) : x_(x), X_(symbol(x)) {}

    // When x goes to infinity. It can be infinity()
    Ex far(Ex e) {
        if (!has(e, x_)) return settled(e);
        if (e == X_) return infinity();
        Use use(*this);
        e = prepare(e);
        for (int i = 0; i < 24; i++) {
            if (!has(e, x_)) return settled(e);
            if (e == X_) return infinity();
            const Piece p = lead(e);
            if (p.v > SAME) return num(0);
            if (p.v < -SAME) { const int s = sign(p.c); if (s == 2) throw Unknown(); return s > 0 ? infinity() : negative(infinity()); }
            e = p.c;
        }
        throw Unknown();
    }
    int sign(Ex c) {                                   // of its values near infinity
        Use use(*this);
        c = prepare(c);
        for (int i = 0; i < 24; i++) {
            if (!has(c, x_)) return signOfValue(c);
            if (c == X_) return 1;
            c = lead(c).c;
        }
        return 2;
    }

private:
    const std::string x_;
    const Ex X_;
    int depth_ = 0, steps_ = 0, names_ = 0;
    Values known_ = valuesNow();
    std::vector<std::pair<Ex, Ex>> angles_;            // the large part of a wave, and the name of its angle
    std::unordered_map<Ex, Ex> prepared_, limits_;

    struct Use {
        Limits& l;
        explicit Use(Limits& a) : l(a) { if (++l.depth_ > 40) { l.depth_--; throw Unknown(); } }
        ~Use() { l.depth_--; }
    };
    void step(size_t size = 1) { steps_ += (int)size; if (steps_ > 60000) throw Unknown(); if ((steps_ & 63) == 0) Background::spend(256); }

    // ------------------------------------------------------ Numbers

    // Names without a value have other ones each time
    double number(Ex e, int which, double* size = nullptr) const {
        std::set<std::string> names;
        const NodePtr n = toNode(e);
        collectVariables(n, names);
        Values v;
        for (const std::string& name : names) {
            if (const auto it = known_.find(name); it != known_.end() && it->second.im == 0) { v[name] = it->second.re * (which % 3 == 0 ? 1 : 1 + 0.013 * (which % 7 - 3)); continue; }
            const uint64_t h = (std::hash<std::string>()(name) * 31 + (uint64_t)which * 2654435761ull) * 0x9E3779B97F4A7C15ull;
            const double u = (double)(h >> 40) / 16777216.0;
            v[name] = name.compare(0, 6, "angle'") == 0 ? 6.283185307179586 * 40 * (u - 0.5) : name.compare(0, 5, "part'") == 0 ? u : name == x_ ? 2.5 + 9 * u : (h & 1024 ? 1 : -1) * (0.3 + 2.4 * u);
        }
        if (hasFacts()) { std::set<std::string> free; for (const std::string& n : names) if (!known_.count(n)) free.insert(n); obey(v, free); }
        try {
            const Value r = compute(n, v, {});
            if (std::fabs(r.im) > 1e-9 * (1 + std::fabs(r.re))) return NAN;
            if (size) {
                *size = std::fabs(r.re);
                if (e->form == Form::Sum) for (Ex t : e->args) { const Value a = compute(toNode(t), v, {}); if (std::isfinite(a.re)) *size = std::max(*size, std::hypot(a.re, a.im)); }
            }
            return r.re;
        } catch (const ExpressionError&) { return NAN; }
    }
    bool zero(Ex e) const {
        if (e->is(0)) return true;
        if (e->isNumber() || e->form == Form::Symbol || e->form == Form::Constant || e->unit) return false;
        if (expand(e)->is(0)) return true;
        int good = 0;
        for (int i = 0; i < 14 && good < 4; i++) {
            double size = 0;
            const double v = number(e, i + 1, &size);
            if (!std::isfinite(v)) continue;
            if (std::fabs(v) > 1e-11 * size || size == 0) return size == 0 && v == 0;
            good++;
        }
        return good >= 3;
    }
    static bool waving(Ex e) {
        if (e->form == Form::Symbol) return e->name.compare(0, 6, "angle'") == 0 || e->name.compare(0, 5, "part'") == 0;
        return std::any_of(e->args.begin(), e->args.end(), waving);
    }
    // Of something that does not change any more
    int signOfValue(Ex c) const {
        if (c == infinity()) return 1;
        if (c == negative(infinity())) return -1;
        if (zero(c)) return 0;
        bool free = false;
        if (!waving(c)) {
            std::set<std::string> names;
            collectVariables(toNode(c), names);
            for (const std::string& n : names) free = free || !known_.count(n);
            if (!free) {
                const int s = signOf(c);
                return s ? s : names.empty() ? 2 : throw AlgebraError("a slider makes it 0");
            }
        }
        int s = 0;
        double most = 0;
        std::vector<double> all;
        for (int i = 0; i < 60; i++) { const double v = number(c, i * 3); if (std::isnan(v)) continue; all.push_back(v); most = std::max(most, std::fabs(v)); }
        if (all.size() < 5) return 2;
        for (const double v : all) {
            if (std::fabs(v) < 1e-2 * most && waving(c)) return 2;                   // it touches 0
            const int now = v > 0 ? 1 : v < 0 ? -1 : 0;
            if (!now || (s && now != s)) return 2;
            s = now;
        }
        return s;
    }
    // The answer, without the angles. If they matter, there is no limit
    Ex settled(Ex e) const {
        if (!waving(e)) return e;
        double low = INFINITY, high = -INFINITY;
        for (int i = 0; i < 4000; i++) { const double v = number(e, i * 3); if (std::isfinite(v)) { low = std::min(low, v); high = std::max(high, v); } }
        if (!(low <= high)) throw Unknown();
        if (high - low > 1e-9 * (1 + std::fabs(high))) throw Waves{low, high};
        const std::function<Ex(Ex)> still = [&](Ex a) -> Ex { return a->form == Form::Symbol && waving(a) ? num(0) : rebuild(a, still); };
        return still(e);
    }

    // ------------------------------------------------------ Other ways to write it

    Ex limitOfPart(Ex u) {
        if (const auto it = limits_.find(u); it != limits_.end()) return it->second;
        return limits_[u] = far(u);
    }
    static bool endless(Ex e) { return e == infinity() || e == negative(infinity()); }
    // floor(u) near infinity
    Ex floorOf(Ex u) {
        Ex l = nullptr;
        try { l = limitOfPart(u); } catch (const Waves&) { throw Unknown(); }
        if (endless(l)) return minus(u, symbol("part'" + std::to_string(++names_)));
        const double v = number(l, 0);
        if (!std::isfinite(v)) throw Unknown();
        const double whole = std::round(v);
        if (std::fabs(v - whole) > 1e-9) return num((int64_t)std::floor(v));
        const int s = sign(minus(u, num((int64_t)whole)));
        if (s == 2) throw Unknown();
        return num((int64_t)whole - (s < 0));
    }

    Ex prepare(Ex e) {
        if (!has(e, x_)) return e;
        if (const auto it = prepared_.find(e); it != prepared_.end()) return it->second;
        step();
        return prepared_[e] = prepareNew(e);
    }
    Ex prepareNew(Ex e) {
        const Ex one = num(1), two = num(2), pi = constantPi();
        if (e->form == Form::Loop) {
            if (e->op != 'S' || has(e->args[2], x_)) throw Unknown();
            return loopOf('S', e->name, prepare(e->args[0]), prepare(e->args[1]), e->args[2]);
        }
        if (e->form == Form::Compare) throw Unknown();
        if (e->form == Form::Choose) {
            const std::function<bool(Ex)> holds = [&](Ex c) -> bool {
                if (c->form != Form::Compare) throw Unknown();
                if (c->op == '&') return holds(c->args[0]) && holds(c->args[1]);
                const int s = sign(minus(c->args[0], c->args[1]));
                if (s == 2) throw Unknown();
                return c->op == '<' ? s < 0 : c->op == '>' ? s > 0 : c->op == 'L' ? s <= 0 : c->op == 'G' ? s >= 0 : s == 0;
            };
            return prepare(e->args[holds(e->args[0]) ? 1 : 2]);
        }
        const Ex r = rebuild(e, [&](Ex a) { return prepare(a); });
        if (!has(r, x_)) return r;
        if (r->form == Form::Power && has(r->args[1], x_) && r->args[0] != constantE()) {
            if (sign(r->args[0]) != 1) throw Unknown();
            return prepare(exponential(times(r->args[1], ln(r->args[0]))));
        }
        if (r->form != Form::Call) return r;
        const std::string& f = r->name;
        const Ex u = r->args[0], v = r->args.size() > 1 ? r->args[1] : nullptr;
        if (f == "sin" || f == "cos") return r;
        if (f == "ln") {
            if (u->form == Form::Power && u->args[0] == constantE() && !u->unit) return u->args[1];
            if (u->isCall("abs")) { const int s = sign(u->args[0]); if (s == 2 || s == 0) throw Unknown(); return prepare(ln(times(num(s), u->args[0]))); }
            return r;
        }
        if (f == "tan") return over(call("sin", {u}), call("cos", {u}));
        if (f == "sinh" || f == "cosh" || f == "tanh") {
            const Ex a = exponential(u), b = exponential(negative(u));
            return f == "sinh" ? over(minus(a, b), two) : f == "cosh" ? over(plus(a, b), two) : over(minus(a, b), plus(a, b));
        }
        if (f == "asinh") { const int s = sign(u); if (s == 2) throw Unknown(); const Ex w = times(num(s), u); return times(num(s), prepare(ln(plus(w, root(plus(times(w, w), one)))))); }
        if (f == "acosh") return prepare(ln(plus(u, root(minus(times(u, u), one)))));
        if (f == "atanh") return times(num({1, 2}), prepare(ln(over(plus(one, u), minus(one, u)))));
        if (f == "atan" && v) {                        // of a point: the angle, from -pi to pi
            const int s = sign(v), t = sign(u);
            if (s == 2 || t == 2 || !s) throw Unknown();
            const Ex a = prepare(call("atan", {over(u, v)}));
            return s > 0 ? a : plus(a, times(num(t < 0 ? -1 : 1), pi));
        }
        if (f == "abs" || f == "sign" || f == "step") {
            const int s = sign(u);
            if (s == 2) { if (f != "abs") throw Unknown(); return root(times(u, u))->form == Form::Call ? r : r; }
            return f == "abs" ? times(num(s), u) : f == "sign" ? num(s) : num({s + 1, 2});
        }
        if (f == "rect") { const int s = sign(minus(num({1, 2}), call("abs", {u}))); if (s == 2) throw Unknown(); return num({s + 1, 2}); }
        if (f == "dirac" || f == "kronecker") return num(0);
        if (f == "floor") return floorOf(u);
        if (f == "ceil") return negative(floorOf(negative(u)));
        if (f == "round") return floorOf(plus(u, num({1, 2})));
        if (f == "mod") return minus(u, times(v, floorOf(over(u, v))));
        if (f == "min" || f == "max") { const int s = sign(minus(u, v)); if (s == 2) throw Unknown(); return (s < 0) == (f == "min") ? u : v; }
        if (f == "cbrt") { const int s = sign(u); if (s == 2 || s == 0) throw Unknown(); return times(num(s), power(times(num(s), u), num({1, 3}))); }
        if (f == "conj" || f == "re" || f == "im" || f == "arg") throw Unknown();
        Ex w = v ? v : u;                              // where the function is
        Ex l = nullptr;
        try { l = limitOfPart(w); } catch (const Waves&) { return r; }
        const bool up = l == infinity(), away = up || l == negative(infinity());
        const auto terms = [&](std::initializer_list<Rational> c, Ex z, int first, int jump) {       // c0 z^first + c1 z^(first + jump)...
            std::vector<Ex> t;
            int p = first;
            for (const Rational& k : c) { t.push_back(times(num(k), power(z, num(p)))); p += jump; }
            return add(t);
        };
        const Ex side = num(up ? 1 : -1), z = times(side, w);
        if (f == "atan" && away) return minus(times(side, over(pi, two)), call("atan", {power(u, num(-1))}));
        if ((f == "asin" || f == "acos") && !away) {
            // Near 1 and -1 they are a square root
            const bool top = zero(minus(l, one)), low = zero(plus(l, one));
            if (top || low) {
                const Ex q = times(two, call("asin", {root(over(minus(one, top ? u : negative(u)), two))}));
                return f == "acos" ? (top ? q : minus(pi, q)) : top ? minus(over(pi, two), q) : minus(q, over(pi, two));
            }
            return r;
        }
        if (f == "erfcx" && up) return times(power(pi, num({-1, 2})), terms({1, Rational(-1, 2), Rational(3, 4), Rational(-15, 8), Rational(105, 16)}, u, -1, -2));
        if (f == "erfcx" && away) return minus(times(two, exponential(times(u, u))), prepare(call("erfcx", {z})));
        if (f == "erf" && away) return times(side, minus(one, times(exponential(negative(times(u, u))), prepare(call("erfcx", {z})))));
        if (f == "erfi" && away) return times(side, mul({power(pi, num({-1, 2})), exponential(times(u, u)), terms({1, Rational(1, 2), Rational(3, 4), Rational(15, 8), Rational(105, 16)}, z, -1, -2)}));
        if ((f == "Si" || f == "Ci") && away) {
            if (f == "Ci" && !up) throw Unknown();
            const Ex a = terms({1, -2, 24, -720}, z, -1, -2), b = terms({1, -6, 120, -5040}, z, -2, -2), c = call("cos", {z}), s = call("sin", {z});
            return f == "Si" ? times(side, minus(over(pi, two), plus(times(a, c), times(b, s)))) : minus(times(a, s), times(b, c));
        }
        if (f == "Ei") {
            if (away) return times(exponential(u), terms({1, 1, 2, 6, 24, 120}, u, -1, -1));
            if (zero(l)) { const int s = sign(u); if (s == 2 || !s) throw Unknown(); return add({constantGamma(), ln(times(num(s), u)), u, over(power(u, two), num(4)), over(power(u, num(3)), num(18)), over(power(u, num(4)), num(96)), over(power(u, num(5)), num(600))}); }
        }
        if (f == "Ci" && zero(l)) return add({constantGamma(), ln(u), over(power(u, two), num(-4)), over(power(u, num(4)), num(96)), over(power(u, num(6)), num(-4320))});
        if (f == "fact") {
            if (up) return exponential(add({times(plus(u, num({1, 2})), ln(u)), negative(u), over(ln(times(two, pi)), two), terms({Rational(1, 12), Rational(-1, 360), Rational(1, 1260), Rational(-1, 1680)}, u, -1, -2)}));
            if (away) throw Unknown();
            const double at = number(l, 0);
            if (std::isfinite(at) && at < -0.5 && std::fabs(at - std::round(at)) < 1e-9 && at > -40) {        // it has a pole there
                const int m = -(int)std::llround(at);
                std::vector<Ex> below;
                for (int i = 1; i <= m; i++) below.push_back(plus(u, num(i)));
                return over(call("fact", {plus(u, num(m))}), mul(below));
            }
            return r;
        }
        if (f == "harmonic") {
            if (up) return add({ln(u), constantGamma(), over(num({1, 2}), u), terms({Rational(-1, 12), Rational(1, 120), Rational(-1, 252), Rational(1, 240)}, u, -2, -2)});
            if (away) throw Unknown();
            const double at = number(l, 0);
            if (std::isfinite(at) && at < -0.5 && std::fabs(at - std::round(at)) < 1e-9 && at > -40) {
                std::vector<Ex> t{call("harmonic", {plus(u, num(-(int)std::llround(at)))})};
                for (int i = 1; i <= -(int)std::llround(at); i++) t.push_back(negative(power(plus(u, num(i)), num(-1))));
                return add(t);
            }
            return r;
        }
        if (f == "zeta") {
            if (v && !has(u, x_) && up) {              // zeta(s, a) for a large a
                const Ex s = u, a = v;
                return add({over(power(a, minus(one, s)), minus(s, one)), over(power(a, negative(s)), two), mul({over(s, num(12)), power(a, minus(num(-1), s))}),
                            mul({num({-1, 720}), s, plus(s, one), plus(s, two), power(a, minus(num(-3), s))})});
            }
            if (!v && up) return add({one, power(two, negative(u)), power(num(3), negative(u)), power(num(4), negative(u))});
            if (!v && zero(minus(l, one))) return plus(power(minus(u, one), num(-1)), minus(constantGamma(), times(num({-728158454836767, 10000000000000000}), minus(u, one))));
            return r;
        }
        if (away && f.compare(0, 6, "bessel") == 0 && !has(u, x_)) {
            if (!up) throw Unknown();
            const Ex m = times(num(4), times(u, u)), q = over(minus(m, one), num(8)), q2 = over(times(minus(m, one), minus(m, num(9))), num(128));
            const Ex phase = minus(w, times(pi, plus(over(u, two), num({1, 4})))), size = root(over(two, times(pi, w)));
            if (f == "besselJ") return times(size, minus(call("cos", {phase}), times(over(q, w), call("sin", {phase}))));
            if (f == "besselY") return times(size, plus(call("sin", {phase}), times(over(q, w), call("cos", {phase}))));
            if (f == "besselK") return mul({root(over(pi, times(two, w))), exponential(negative(w)), add({one, over(q, w), over(q2, times(w, w))})});
            return mul({power(mul({two, pi, w}), num({-1, 2})), exponential(w), add({one, negative(over(q, w)), over(q2, times(w, w))})});
        }
        if (away) throw Unknown();
        return r;
    }

    // ------------------------------------------------------ The part that changes most

    int compareSpeed(Ex a, Ex b) {                     // -1 when a changes less than b
        const auto logarithm = [&](Ex e) { return e->form == Form::Power && e->args[0] == constantE() ? e->args[1] : ln(e); };
        const Ex r = limitOfPart(over(logarithm(a), logarithm(b)));
        return r->is(0) ? -1 : endless(r) ? 1 : 0;
    }
    std::vector<Ex> fastest(std::vector<Ex> a, const std::vector<Ex>& b) {
        if (a.empty()) return b;
        if (b.empty()) return a;
        for (Ex e : a) if (std::find(b.begin(), b.end(), e) != b.end()) { for (Ex f : b) if (std::find(a.begin(), a.end(), f) == a.end()) a.push_back(f); return a; }
        const int c = compareSpeed(a[0], b[0]);
        if (c < 0) return b;
        if (c > 0) return a;
        for (Ex f : b) if (std::find(a.begin(), a.end(), f) == a.end()) a.push_back(f);
        return a;
    }
    std::vector<Ex> fast(Ex e) {
        if (!has(e, x_)) return {};
        step();
        if (e == X_) return {e};
        std::vector<Ex> out;
        if (e->form == Form::Power && e->args[0] == constantE()) {
            const std::vector<Ex> inside = fast(e->args[1]);
            if (endless(limitOfPart(withoutWaves(e->args[1])))) return fastest({e}, inside);
            return inside;
        }
        for (Ex a : e->args) out = fastest(out, fast(a));
        return out;
    }
    // To know only how large it is: e^(x + sin x) is as e^x
    Ex withoutWaves(Ex e) {
        if (e->form != Form::Sum) return e;
        std::vector<Ex> t;
        for (Ex a : e->args) if (!(a->isCall("sin") || a->isCall("cos"))) t.push_back(a);
        return t.empty() ? e : add(t);
    }

    Piece lead(Ex e) {
        Use use(*this);
        std::vector<Ex> all = fast(e);
        if (all.empty()) return {e, num(0), 0};
        if (std::find(all.begin(), all.end(), X_) != all.end()) {          // x is the fastest: now it is e^x, and x^2 is e^(2x)
            e = raise(e);
            all.clear();
            const std::function<void(Ex)> look = [&](Ex a) {
                if (!has(a, x_)) return;
                step();
                if (a->form == Form::Power && a->args[0] == constantE() && std::find(all.begin(), all.end(), a) == all.end()) {
                    const Ex c = limitOfPart(over(withoutWaves(a->args[1]), X_));
                    if (!c->is(0) && !endless(c)) all.push_back(a);
                }
                for (Ex b : a->args) look(b);
            };
            look(e);
            if (all.empty()) return {e, num(0), 0};
        }
        // The shortest one is 1/w or w
        const Ex g = *std::min_element(all.begin(), all.end(), [](Ex a, Ex b) { return sizeOf(a) < sizeOf(b); });
        const Ex own = g->args[1];
        const bool grows = limitOfPart(withoutWaves(own)) == infinity();
        const std::string w = "w'" + std::to_string(++names_);
        const Ex W = symbol(w);
        std::unordered_map<Ex, Ex> done;
        const std::function<Ex(Ex)> write = [&](Ex a) -> Ex {
            if (!has(a, x_)) return a;
            if (const auto it = done.find(a); it != done.end()) return it->second;
            step();
            if (std::find(all.begin(), all.end(), a) != all.end()) {
                Ex c = num(1), rest = num(1);
                if (a != g) {
                    c = limitOfPart(over(a->args[1], own));
                    if (endless(c) || c->is(0)) throw Unknown();
                    rest = exponential(write(expand(minus(a->args[1], times(c, own)))));
                }
                return done[a] = times(rest, power(W, grows ? negative(c) : c));
            }
            return done[a] = rebuild(a, write);
        };
        const Ex written = write(e), logarithm = grows ? negative(own) : own;
        for (int n = 3; n <= 24; n *= 2) {
            Series s = Writer{*this, w, W, logarithm, n}.series(written);
            if (!s.t.empty()) return s.t[0];
            if (s.order == INFINITY) return {num(0), num(0), 0};
        }
        throw Unknown();
    }
    Ex raise(Ex a) {
        if (a == X_) return exponential(X_);
        if (!has(a, x_)) return a;
        if (a->isCall("ln")) { const Ex u = raise(a->args[0]); return u->form == Form::Power && u->args[0] == constantE() ? u->args[1] : ln(u); }
        return rebuild(a, [&](Ex b) { return raise(b); });
    }

    // The angle of a wave that never stops
    Ex angle(Ex large) {
        for (const auto& [known, name] : angles_) {
            const Ex r = expand(over(large, known));
            if (r->isNumber()) return times(r, name);
        }
        const Ex name = symbol("angle'" + std::to_string(++names_));
        angles_.push_back({large, name});
        return name;
    }

    // ------------------------------------------------------ Series

    struct Writer {
        Limits& l;
        const std::string w;
        const Ex W, logarithm;                         // ln w
        const int count;                               // terms of each series

        Series make(Ex c, Ex p, double v) const { Series s; if (!l.zero(c)) s.t.push_back({c, p, v}); return s; }
        Series tidy(std::vector<Piece> all, double order) const {
            l.step(all.size());
            std::stable_sort(all.begin(), all.end(), [](const Piece& a, const Piece& b) { return a.v < b.v; });
            Series out;
            out.order = order;
            for (size_t i = 0; i < all.size();) {
                size_t k = i;
                std::vector<Ex> c;
                for (; k < all.size() && all[k].v - all[i].v < SAME; k++) c.push_back(all[k].c);
                if (all[i].v < order - SAME) {
                    Ex sum = c.size() == 1 ? c[0] : add(c);
                    if (c.size() > 1 && sizeOf(sum) < 400) { const Ex flat = expand(sum); if (sizeOf(flat) <= sizeOf(sum)) sum = flat; }
                    if (!l.zero(sum)) out.t.push_back({sum, all[i].p, all[i].v});
                }
                i = k;
            }
            if ((int)out.t.size() > 40) { out.order = std::min(out.order, out.t[40].v); out.t.resize(40); }
            return out;
        }
        Series sum(const Series& a, const Series& b) const {
            std::vector<Piece> all = a.t;
            all.insert(all.end(), b.t.begin(), b.t.end());
            return tidy(all, std::min(a.order, b.order));
        }
        Series product(const Series& a, const Series& b) const {
            if ((a.t.empty() && a.order == INFINITY) || (b.t.empty() && b.order == INFINITY)) return {};
            const double order = std::min(a.order + b.first(), b.order + a.first());
            std::vector<Piece> all;
            for (const Piece& x : a.t) for (const Piece& y : b.t) if (x.v + y.v < order) all.push_back({times(x.c, y.c), plus(x.p, y.p), x.v + y.v});
            return tidy(all, order);
        }
        Series scaled(const Series& a, Ex c, Ex p, double v) const {
            Series out = a;
            for (Piece& x : out.t) { x.c = times(c, x.c); x.p = plus(p, x.p); x.v += v; }
            out.order += v;
            return out;
        }
        // c0 + c1 u + c2 u^2..., where u goes to 0
        Series composed(const std::vector<Ex>& c, const Series& u, bool finished = false) const {
            Series out = make(c[0], num(0), 0), p = make(num(1), num(0), 0);
            for (size_t k = 1; k < c.size(); k++) {
                p = product(p, u);
                if (p.t.empty() && p.order == INFINITY) return out;
                if (!c[k]->is(0)) out = sum(out, scaled(p, c[k], num(0), 0));
            }
            if (!finished) { Series rest; rest.order = (double)c.size() * std::max(u.first(), 1e-6); out = sum(out, rest); }
            else if (u.order != INFINITY) { Series rest; rest.order = u.order; out = sum(out, rest); }
            return out;
        }
        // The first term, and the others over it
        Series split(const Series& s, Piece& one) const {
            if (s.t.empty()) { if (s.order == INFINITY) throw AlgebraError("division by 0"); throw Unknown(); }
            one = s.t[0];
            if (waving(one.c) && l.signOfValue(one.c) == 2) throw Unknown();         // the wave can make it 0
            Series rest = s;
            rest.t.erase(rest.t.begin());
            return scaled(rest, power(one.c, num(-1)), negative(one.p), -one.v);
        }
        Series powered(const Series& s, Ex p) const {
            const double n = l.number(p, 0);
            if (!std::isfinite(n)) throw Unknown();
            if (s.t.empty() && s.order == INFINITY) { if (n > 0) return {}; throw AlgebraError("division by 0"); }
            const bool whole = p->isNumber() && p->number.integer();
            if (whole && n > 0 && n <= 6) { Series r = s; for (int i = 1; i < (int)n; i++) r = product(r, s); return r; }
            Piece one;
            const Series u = split(s, one);
            if (!whole) {
                const int sign = l.sign(one.c);
                if (sign == -1 && !(p->isNumber() && p->number.d % 2)) throw AlgebraError("not real");
                if (sign != 1 && !one.c->isNumber()) throw Unknown();
            }
            std::vector<Ex> c{num(1)};
            for (int k = 1; k <= count; k++) c.push_back(times(c.back(), over(minus(p, num(k - 1)), num(k))));
            return scaled(composed(c, u), power(one.c, p), times(one.p, p), one.v * n);
        }
        // Without its constant part, which goes to c0. Throws when it goes to infinity
        Series small(Series s, Ex& c0) const {
            c0 = num(0);
            if (s.first() < -SAME) throw Unknown();
            if (!s.t.empty() && std::fabs(s.t[0].v) <= SAME) { c0 = s.t[0].c; s.t.erase(s.t.begin()); }
            else if (s.order <= SAME) throw Unknown();
            return s;
        }

        Series series(Ex e) const {
            l.step();
            if (!has(e, w)) return make(e, num(0), 0);
            if (e == W) return make(num(1), num(1), 1);
            switch (e->form) {
            case Form::Sum: {
                std::vector<Piece> all;
                double order = INFINITY;
                for (Ex a : e->args) { const Series s = series(a); all.insert(all.end(), s.t.begin(), s.t.end()); order = std::min(order, s.order); }
                return tidy(all, order);
            }
            case Form::Product: {
                std::vector<Ex> still;
                Series r = make(num(1), num(0), 0);
                for (Ex a : e->args) if (has(a, w)) r = product(r, series(a)); else still.push_back(a);
                return still.empty() ? r : scaled(r, mul(still), num(0), 0);
            }
            case Form::Power: {
                if (!has(e->args[1], w)) return powered(series(e->args[0]), e->args[1]);
                if (e->args[0] != constantE()) return series(exponential(times(e->args[1], ln(e->args[0]))));
                Ex c0;
                const Series u = small(series(e->args[1]), c0);
                std::vector<Ex> c{num(1)};
                for (int k = 1; k <= count; k++) c.push_back(over(c.back(), num(k)));
                return scaled(composed(c, u), exponential(c0), num(0), 0);
            }
            case Form::Loop: return taylor(e);
            case Form::Call: break;
            default: throw Unknown();
            }
            const std::string& f = e->name;
            if (f == "ln") {
                const Series s = series(e->args[0]);
                Piece one;
                const Series u = split(s, one);
                if (l.sign(one.c) != 1) { if (l.sign(one.c) == -1) throw AlgebraError("not real"); throw Unknown(); }
                std::vector<Ex> c{plus(ln(one.c), times(one.p, logarithm))};
                for (int k = 1; k <= count; k++) c.push_back(num({k % 2 ? 1 : -1, k}));
                return composed(c, u);
            }
            if (f == "sin" || f == "cos") {
                Series s = series(e->args[0]);
                std::vector<Ex> large;
                while (!s.t.empty() && s.t[0].v < -SAME) { large.push_back(times(s.t[0].c, power(W, s.t[0].p))); s.t.erase(s.t.begin()); }
                Ex c0 = num(0);
                if (!s.t.empty() && std::fabs(s.t[0].v) <= SAME) { c0 = s.t[0].c; s.t.erase(s.t.begin()); }
                else if (s.order <= SAME) throw Unknown();
                if (!large.empty()) {
                    std::vector<Ex> sum_;                                      // each one with its own angle, so sin(x + 1/x) and sin(x) have the same one
                    for (Ex a : large) sum_.push_back(l.angle(a));
                    c0 = plus(add(sum_), c0);
                }
                const Ex S = call("sin", {c0}), C = call("cos", {c0});
                const Ex turn[] = {f == "sin" ? S : C, f == "sin" ? C : negative(S), f == "sin" ? negative(S) : negative(C), f == "sin" ? negative(C) : S};
                std::vector<Ex> c;
                Rational factorial = 1;
                for (int k = 0; k <= std::min(count, 18); k++) { if (k) factorial = factorial * Rational(k); c.push_back(over(turn[k % 4], num(factorial))); }
                return composed(c, s);
            }
            return taylor(e);
        }
        // Any function near a normal point, with its derivatives. Only one of its values can change
        Series taylor(Ex e) const {
            int which = -1;
            for (size_t i = 0; i < e->args.size(); i++) if (has(e->args[i], w)) { if (which >= 0) throw Unknown(); which = (int)i; }
            Ex c0;
            const Series u = small(series(e->args[which]), c0);
            const std::string h = "h'" + std::to_string(++l.names_);
            const Ex H = symbol(h);
            const auto with = [&](Ex v) { std::vector<Ex> a = e->args; a[which] = v; return e->form == Form::Loop ? loopOf(e->op, e->name, a[0], a[1], a[2]) : call(e->name, a); };
            Ex at = with(c0);
            if (e->form == Form::Loop && zero(minus(c0, e->args[1 - which]))) at = num(0);
            const Ex near_ = with(plus(c0, H));
            Ex slope;
            try { slope = differentiate(near_, h); } catch (const ExpressionError&) { throw Unknown(); }
            std::vector<Ex> c{at};
            const std::function<bool(Ex)> self = [&](Ex a) { return (a->form == Form::Call && a->name == e->name && has(a, h)) || (a->form == Form::Loop && has(a, h)) || std::any_of(a->args.begin(), a->args.end(), self); };
            if (!self(slope)) {                        // the derivative is simpler, so its series is integrated
                const Series d = Writer{l, h, H, logarithm, count}.series(slope);
                if (!d.t.empty() && (d.t[0].v < -SAME)) throw Unknown();
                std::vector<Ex> k((size_t)count + 1, num(0));
                k[0] = at;
                for (const Piece& p : d.t) { const int n = (int)std::lround(p.v); if (std::fabs(p.v - n) > SAME) throw Unknown(); if (n + 1 <= count) k[(size_t)n + 1] = over(p.c, num(n + 1)); }
                if (d.order < count) k.resize((size_t)std::max(1.0, std::ceil(d.order) + 1));
                c = k;
            } else {
                Ex d = slope;
                Rational factorial = 1;
                for (int k = 1; k <= std::min(count, 7); k++) {
                    factorial = factorial * Rational(k);
                    c.push_back(over(substitute(d, H, num(0)), num(factorial)));
                    if (k < std::min(count, 7)) d = differentiate(d, h);
                    if (sizeOf(d) > 4000) break;
                }
            }
            return composed(c, u);
        }
        bool zero(Ex e) const { return l.zero(e); }
    };
};

std::string short_(double v) {
    char text[40];
    std::snprintf(text, sizeof text, "%.5g", std::fabs(v) < 1e-12 ? 0 : v);
    return text;
}

// With one side
Limit fromSide(Ex f, const std::string& x, Ex place, Side side) {
    Limit out;
    const std::string far_ = x + "'";                  // it goes to infinity
    const Ex X = symbol(far_);
    const bool up = place == infinity(), down = place == negative(infinity());
    const Ex other = up ? X : down ? negative(X) : side == Side::Left ? minus(place, power(X, num(-1))) : plus(place, power(X, num(-1)));
    for (const bool sliders : {false, true}) {
        try {
            Ex g = substitute(f, symbol(x), other);
            if (sliders) {                             // the value of a slider is a special one, such as a = 0 in sin(a x)/x
                std::set<std::string> names;
                collectVariables(toNode(g), names);
                for (const std::string& n : names) if (const auto it = valuesNow().find(n); it != valuesNow().end() && it->second.im == 0) {
                    onlyNow(n);
                    g = substitute(g, symbol(n), num(Rational(std::llround(it->second.re * 1e6), 1000000)));
                }
            }
            out.value = Limits(far_).far(g);
            return out;
        }
        catch (const Waves& w) { out.none = true; out.why = "It keeps going between " + short_(w.low) + " and " + short_(w.high) + ", so it has no limit"; return out; }
        catch (const Unknown&) { return out; }
        catch (const ExpressionError&) { return out; }
        catch (const AlgebraError& e) {
            if (std::strcmp(e.what(), "not real") == 0) { out.none = true; out.why = "It has no real values there"; return out; }
            if (std::strcmp(e.what(), "a slider makes it 0") != 0) return out;
        }
    }
    return out;
}

} // namespace

Ex constantGamma() { return namedConstant("gamma"); }

std::string plainText(Ex e) {
    if (e == infinity()) return "infinity";
    if (e == negative(infinity())) return "-infinity";
    try { const Value v = compute(toNode(e), valuesNow(), {}); if (std::isfinite(v.re) && v.im == 0) return short_(v.re); } catch (const ExpressionError&) {}
    return "another value";
}

Limit limitOf(Ex f, const std::string& x, Ex place, Side side) {
    if (place == infinity() || place == negative(infinity())) return fromSide(f, x, place, Side::Right);
    if (!has(f, x)) { Limit out; out.value = f; return out; }
    if (side != Side::Both) return fromSide(f, x, place, side);
    const Limit left = fromSide(f, x, place, Side::Left), right = fromSide(f, x, place, Side::Right);
    if (left.none || right.none) {
        Limit out = left.none ? left : right;
        out.left = left.value; out.right = right.value;
        if (left.none != right.none) { const Limit& good = left.none ? right : left; if (!good.value) { out.none = false; return out; } out.why = std::string(left.none ? "From the left" : "From the right") + " it has no limit. From the other side it goes to " + plainText(good.value); }
        return out;
    }
    if (!left.value || !right.value) return {};
    if (left.value == right.value) return left;
    bool same = false;
    if (left.value != infinity() && right.value != infinity() && left.value != negative(infinity()) && right.value != negative(infinity())) {
        const Ex d = minus(left.value, right.value);
        same = expand(d)->is(0);
        if (!same) {
            std::set<std::string> names;
            const NodePtr n = toNode(d), one = toNode(right.value);
            collectVariables(n, names);
            int good = 0, equal = 0;
            for (int i = 0; i < 8; i++) {
                Values v = valuesNow();
                double u = 0.71 + 0.37 * i;
                for (const std::string& name : names) if (!v.count(name)) { v[name] = i % 2 ? u : -u; u = std::fmod(u * 1.7 + 0.2, 3) + 0.1; }
                try { const Value a = compute(n, v, {}), b = compute(one, v, {}); if (!std::isfinite(a.re) || !std::isfinite(b.re)) continue; good++; equal += std::hypot(a.re, a.im) <= 1e-9 * (1 + std::hypot(b.re, b.im)); } catch (const ExpressionError&) {}
            }
            same = good && equal == good;
        }
    }
    if (same) return sizeOf(left.value) < sizeOf(right.value) ? left : right;
    Limit out;
    out.none = true;
    out.left = left.value; out.right = right.value;
    out.why = "From the left it goes to " + plainText(left.value) + " and from the right to " + plainText(right.value) + ", so it has no limit";
    return out;
}

int signFar(Ex f, const std::string& x) {
    try { return Limits(x).sign(f); }
    catch (const Unknown&) {} catch (const Waves&) {} catch (const AlgebraError&) {} catch (const ExpressionError&) {}
    return 2;
}

// ------------------------------------------------------------------ With numbers

NumberLimit limitNumber(const std::function<Value(double)>& f, bool far) {
    NumberLimit best;
    // Distances that are half of the one before. With very small ones, the parts that cancel lose their digits
    std::vector<Value> s;
    for (int k = 0; k < 40; k++) {
        const double h = 0.37 * std::ldexp(1.0, -k);
        Value v = std::nan("");
        try { v = f(far ? 1 / h : h); } catch (const ExpressionError&) {}
        if (!std::isfinite(v.re) || !std::isfinite(v.im)) { if (s.size() >= 8 || k > 30) break; s.clear(); continue; }
        s.push_back(v);
    }
    if (s.size() < 6) return best;
    // Where the steps stop getting smaller and grow, the digits are already lost: cos(h) = 1 for a very small h
    double least = INFINITY;
    for (size_t i = 1; i < s.size(); i++) {
        const double d = std::hypot(s[i].re - s[i - 1].re, s[i].im - s[i - 1].im);
        if (i > 5 && d > 3 * least && least < 1e-2 * std::hypot(s[i].re, s[i].im) + 1e-300) { s.resize(i); break; }
        if (d > 0) least = std::min(least, d);
    }
    if (s.size() < 5) return best;
    const auto size = [](const Value& v) { return std::hypot(v.re, v.im); };
    const auto less = [](const Value& a, const Value& b) { return Value(a.re - b.re, a.im - b.im); };
    const auto offer = [&](const Value& v, double error) { error /= std::max(size(v), 1e-3); if (std::isfinite(v.re) && error < best.error) { best.value = v; best.error = error; } };
    // It grows without end: each step adds the same or more
    int grows = 0;
    const size_t n = s.size();
    for (size_t i = n / 3 + 1; i + 1 < n; i++) { const double a = size(less(s[i], s[i - 1])), b = size(less(s[i + 1], s[i])); if (a > 0 && b > 0.97 * a && (s[i + 1].re - s[i].re) * (s[i].re - s[i - 1].re) > 0) grows++; }
    if (grows >= (int)(n - n / 3 - 2) * 9 / 10 && size(s[n - 1]) > 1.5 * size(s[n / 3])) { best.value = s[n - 1].re > 0 ? INFINITY : -INFINITY; best.error = 0; return best; }
    for (size_t i = 1; i < n; i++) offer(s[i], size(less(s[i], s[i - 1])));
    // Richardson, for powers of the distance. The error is what the last step changed, and the noise of the digits
    for (const double first : {1.0, 0.5}) {
        std::vector<Value> t = s;
        for (int j = 1; j < 9 && t.size() > 2; j++) {
            const double q = std::pow(2, first * j);
            std::vector<Value> next;
            for (size_t i = 1; i < t.size(); i++) next.push_back(Value((q * t[i].re - t[i - 1].re) / (q - 1), (q * t[i].im - t[i - 1].im) / (q - 1)));
            for (size_t i = 1; i < next.size(); i++) offer(next[i], std::max(size(less(next[i], next[i - 1])), size(less(next[i], t[i + 1]))));
            t = next;
        }
    }
    // Wynn, for other ones
    std::vector<Value> a(n + 1, Value(0, 0)), b = s;
    for (int j = 1; j < 12 && b.size() > 2; j++) {
        std::vector<Value> next;
        bool good = true;
        for (size_t i = 0; i + 1 < b.size() && good; i++) {
            const Value d = less(b[i + 1], b[i]);
            const double m = d.re * d.re + d.im * d.im;
            if (!(m > 1e-300)) { good = false; break; }
            next.push_back(Value(a[i + 1].re + d.re / m, a[i + 1].im - d.im / m));
        }
        if (!good) break;
        a = b; b = next;
        if (j % 2 == 0) for (size_t i = 1; i < b.size(); i++) offer(b[i], 2 * size(less(b[i], b[i - 1])));
    }
    if (!(best.value.im != 0) || std::fabs(best.value.im) < 1e-12 * std::fabs(best.value.re)) best.value = best.value.re;
    if (std::fabs(best.value.re) < 1e-11 && best.error < 1e-6) best.value.re = 0;
    return best;
}
