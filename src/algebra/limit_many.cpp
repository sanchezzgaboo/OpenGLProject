// Limits of several variables. A limit must be the same along every path, so two paths with different results show that there is
// none. When all of them agree the answer is looked for in another way: with polynomials, by the degrees of the top and of the
// bottom near the point; and always with numbers, around smaller and smaller circles.
#include "base/background.h"
#include "numeric/digits.h"
#include "algebra/facts.h"
#include "algebra/limit.h"
#include "algebra/solve.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <numeric>

using List = std::vector<Ex>;

namespace {

List termsIn(Ex e) { return e->form == Form::Sum ? e->args : List{e}; }
List factorsIn(Ex e) { return e->form == Form::Product ? e->args : List{e}; }
bool endless(Ex e) { return e == infinity() || e == negative(infinity()); }

class Many {
public:
    Many(Ex f, const std::vector<std::string>& names, const List& places) : names_(names), places_(places) {
        g_ = f;                                        // with the point at the origin
        for (size_t i = 0; i < names.size(); i++) if (!places[i]->is(0)) g_ = substitute(g_, symbol(names[i]), plus(symbol(names[i]), places[i]));
    }

    ManyLimit go() {
        paths();
        if (out_.none) return out_;
        if (!value_) { out_.why = "The program could not find the limit along the paths"; return out_; }
        if (endless(value_)) { if (circles(num(0), true)) out_.value = value_; else out_.why = "It grows along some paths, but not around all of the point"; return out_; }
        if (continuous()) { out_.value = value_; out_.proof = "The function has no jump at the point, so the limit is its value"; out_.proven = true; return out_; }
        if (degrees()) { out_.value = value_; out_.proven = true; return out_; }
        if (!circles(value_, false)) {
            out_.why = "Along " + std::to_string(count_) + " paths it goes to " + plainText(value_) + ", but nearer to the point there are other places where it does not. It probably has no limit";
            return out_;
        }
        out_.value = value_;
        out_.proof = "It was the same along " + std::to_string(count_) + " paths, and around circles that are 10 times smaller each time. This is not a proof";
        return out_;
    }

private:
    const std::vector<std::string> names_;
    const List places_;
    Ex g_ = nullptr, value_ = nullptr;
    ManyLimit out_;
    int count_ = 0;

    // ------------------------------------------------------ Paths

    void path(const List& to, const std::string& label) {        // to: functions of s', which goes to 0 from the right
        if (out_.none) return;
        const std::string s = "s'";
        Ex f = g_;
        try {
            for (size_t i = 0; i < names_.size(); i++) f = substitute(f, symbol(names_[i] + "'0"), to[i]);
            const Limit l = limitOf(f, s, num(0), Side::Right);
            if (l.none && !l.value) { say(label, nullptr); out_.none = true; out_.why = "Along " + label + " it has no limit"; return; }
            if (!l.value) return;
            const Ex v = l.value;
            if (has(v, "m'")) {                        // it depends on the slope
                out_.paths.push_back({label, substitute(v, symbol("m'"), symbol("m"))});
                Ex first = nullptr;
                for (const int64_t m : {0, 1, 2, -1}) {
                    Ex a = nullptr;
                    try { a = substitute(v, symbol("m'"), num(m)); } catch (const AlgebraError&) { continue; }
                    if (a->form == Form::Undefined) continue;
                    if (!first) first = a; else if (!same(a, first)) { out_.none = true; out_.why = "The value depends on the slope of the line, so it depends on the way to arrive"; return; }
                }
                return;
            }
            count_++;
            if (!value_) { value_ = v; say(label, v); return; }
            if (same(v, value_)) return;
            say(label, v);
            out_.none = true;
            out_.why = "It depends on the way to arrive";
        } catch (const AlgebraError&) {} catch (const ExpressionError&) {}
    }
    void say(const std::string& label, Ex v) { out_.paths.push_back({label, v}); }
    static bool same(Ex a, Ex b) {
        if (a == b) return true;
        if (endless(a) || endless(b)) return false;
        const Ex d = minus(a, b);
        if (d->is(0)) return true;
        std::set<std::string> names;
        const NodePtr n = toNode(d), one = toNode(a);
        collectVariables(n, names);
        for (int i = 0; i < 3; i++) {
            Values v = valuesNow();
            double u = 0.71 + 0.37 * i;
            std::set<std::string> free;
            for (const std::string& name : names) if (!v.count(name)) { v[name] = u; free.insert(name); u = std::fmod(u * 1.7 + 0.2, 3) + 0.1; }
            if (hasFacts()) obey(v, free);
            try { const Value x = compute(n, v, {}), y = compute(one, v, {}); if (std::hypot(x.re, x.im) > 1e-9 * (1 + std::fabs(y.re))) return false; } catch (const ExpressionError&) { return false; }
        }
        return true;
    }
    std::string at(size_t i, const std::string& e) const {       // the path is written with the letters of the function
        const std::string x = names_[i];
        return places_[i]->is(0) ? x + " = " + e : x + " = " + plainText(places_[i]) + (e == "0" ? "" : " + " + e);
    }
    std::string moved(size_t i) const { return places_[i]->is(0) ? names_[i] : "(" + names_[i] + " - " + plainText(places_[i]) + ")"; }

    void paths() {
        const Ex s = symbol("s'"), m = symbol("m'"), zero = num(0);
        // Other letters for the variables, so substituting x and then y does not mix them
        for (const std::string& n : names_) g_ = substitute(g_, symbol(n), symbol(n + "'0"));
        const size_t N = names_.size();
        for (size_t i = 0; i < N; i++) for (const int side : {1, -1}) {
            List to(N, zero);
            to[i] = times(num(side), s);
            std::string label;
            for (size_t k = 0; k < N; k++) if (k != i) label += (label.empty() ? "" : ", ") + at(k, "0");
            path(to, label + (side > 0 ? "" : ", from the left"));
        }
        if (N == 2) {
            const std::string X = moved(0), Y = moved(1);
            path({s, times(m, s)}, at(1, "m " + X));
            for (const int64_t k : {1, -1}) path({s, times(num(k), s)}, at(1, (k < 0 ? "-" : "") + X));
            struct Curve { int a, b; };
            for (const Curve c : {Curve{1, 2}, {2, 1}, {1, 3}, {3, 1}, {2, 3}, {3, 2}, {1, 4}, {4, 1}}) {
                if (out_.none) return;
                const auto power_ = [](const std::string& x, int n) { return n == 1 ? x : x + "^" + std::to_string(n); };
                const std::string label = c.a == 1 ? at(1, "m " + power_(X, c.b)) : c.b == 1 ? at(0, "m " + power_(Y, c.a)) : power_(Y, c.a) + " = m " + power_(X, c.b);
                if (c.b == 1) path({times(m, power(s, num(c.a))), s}, label); else path({power(s, num(c.a)), times(m, power(s, num(c.b)))}, label);
                const std::string one = c.a == 1 ? at(1, power_(X, c.b)) : c.b == 1 ? at(0, power_(Y, c.a)) : power_(Y, c.a) + " = " + power_(X, c.b);
                path({power(s, num(c.a)), power(s, num(c.b))}, one);
            }
            return;
        }
        // In space
        const auto join = [&](const std::vector<std::string>& e) { std::string r; for (size_t i = 0; i < N; i++) r += (i ? ", " : "") + at(i, e[i]); return r; };
        for (size_t i = 0; i < N; i++) for (size_t k = i + 1; k < N; k++) for (const int64_t c : {1, -1}) {
            List to(N, zero);
            std::vector<std::string> e(N, "0");
            to[i] = s; to[k] = times(num(c), s); e[i] = "s"; e[k] = c < 0 ? "-s" : "s";
            path(to, join(e));
        }
        path(List(N, s), join(std::vector<std::string>(N, "s")));
        for (size_t i = 0; i < N; i++) for (const int64_t p : {2, 3}) {
            List to(N, s), other(N, power(s, num(p)));
            std::vector<std::string> e(N, "s"), o(N, "s^" + std::to_string(p));
            to[i] = power(s, num(p)); e[i] = o[0]; other[i] = s; o[i] = "s";
            path(to, join(e)); path(other, join(o));
        }
    }

    // ------------------------------------------------------ Is it true along the others

    // Nothing in it divides by 0, or takes the logarithm or a root of 0, at the point
    bool continuous() const {
        const std::function<bool(Ex)> good = [&](Ex e) -> bool {
            if (std::none_of(names_.begin(), names_.end(), [&](const std::string& n) { return has(e, n + "'0"); })) return true;
            if (!std::all_of(e->args.begin(), e->args.end(), good)) return false;
            const auto here = [&](Ex a) { for (const std::string& n : names_) a = substitute(a, symbol(n + "'0"), num(0)); return a; };
            if (e->form == Form::Symbol || e->form == Form::Sum || e->form == Form::Product) return true;
            if (e->form == Form::Power) {
                const Ex b = here(e->args[0]), p = e->args[1];
                if (p->isNumber()) return p->number.integer() && p->number.n > 0 ? true : p->number.n > 0 ? signOf(b) > 0 : p->number.integer() ? signOf(b) != 0 : signOf(b) > 0;
                return signOf(b) > 0;
            }
            if (e->form == Form::Call) {
                static const std::set<std::string> everywhere = {"sin", "cos", "sinh", "cosh", "tanh", "atan", "asinh", "erf", "abs"};
                if (e->args.size() == 1 && everywhere.count(e->name)) return true;
                if (e->isCall("ln")) return signOf(here(e->args[0])) > 0;
            }
            return false;
        };
        try { return good(g_); } catch (const AlgebraError&) { return false; }
    }

    struct Monomial { std::vector<int> power; Ex c; };
    bool polynomial(Ex e, std::vector<Monomial>& out) const {
        for (Ex t : termsIn(expand(e))) {
            Monomial m{std::vector<int>(names_.size(), 0), num(1)};
            List c;
            for (Ex f : factorsIn(t)) {
                bool own = false;
                for (size_t i = 0; i < names_.size(); i++) {
                    const std::string n = names_[i] + "'0";
                    if (!has(f, n)) continue;
                    own = true;
                    if (f == symbol(n)) m.power[i]++;
                    else if (f->form == Form::Power && f->args[0] == symbol(n) && f->args[1]->isNumber() && f->args[1]->number.integer() && f->args[1]->number.n > 0) m.power[i] += (int)f->args[1]->number.n;
                    else return false;
                }
                if (!own) c.push_back(f);
            }
            m.c = mul(c);
            if (!m.c->is(0)) out.push_back(m);
        }
        return true;
    }
    // (top)/(bottom), where the lowest part of the bottom is 0 only at the point, and the top has a higher degree
    bool degrees() {
        if (names_.size() != 2) return false;
        const Ex q = together(minus(g_, value_));
        List top, bottom;
        for (Ex f : factorsIn(q)) if (f->form == Form::Power && f->args[1]->isNumber() && f->args[1]->number.n < 0) bottom.push_back(power(f, num(-1))); else top.push_back(f);
        std::vector<Monomial> p, d;
        if (!polynomial(mul(top), p) || !polynomial(mul(bottom), d) || d.empty()) return false;
        if (p.empty()) return true;
        for (const auto& [a, b] : {std::pair<int, int>{1, 1}, {1, 2}, {2, 1}, {1, 3}, {3, 1}, {2, 3}, {3, 2}, {1, 4}, {4, 1}}) {
            const auto weight = [&](const Monomial& m) { return m.power[0] * a + m.power[1] * b; };
            const auto lowest = [&](const std::vector<Monomial>& all) { int w = 1000; for (const Monomial& m : all) w = std::min(w, weight(m)); return w; };
            const int above = lowest(p), below = lowest(d);
            if (above <= below) continue;
            // The lowest part of the bottom, at x = 1, x = -1 and x = 0
            bool only = true;
            for (const int x : {1, -1, 0}) {
                std::vector<std::complex<double>> c;
                bool numbers = true;
                for (const Monomial& m : d) if (weight(m) == below) {
                    double v = 0;
                    try { v = compute(toNode(m.c), valuesNow(), {}).re; } catch (const ExpressionError&) { numbers = false; }
                    if ((int)c.size() <= m.power[1]) c.resize((size_t)m.power[1] + 1);
                    c[(size_t)m.power[1]] += v * (m.power[0] ? std::pow((double)x, m.power[0]) : 1);
                }
                if (!numbers) return false;
                while (!c.empty() && std::abs(c.back()) == 0) c.pop_back();
                if (c.empty()) { only = false; break; }
                if (x == 0) { if (c.size() > 1 && std::any_of(c.begin(), c.end() - 1, [](std::complex<double> v) { return std::abs(v) > 0; })) only = false; continue; }      // y^n alone
                if (c.size() == 1) continue;
                for (const std::complex<double>& r : polynomialRoots(c)) if (std::fabs(r.imag()) < 1e-7 * (1 + std::abs(r))) only = false;
            }
            if (!only) continue;
            const std::string how = a == 1 && b == 1 ? "" : ", if " + names_[0] + " counts as " + std::to_string(a) + " and " + names_[1] + " as " + std::to_string(b);
            out_.proof = "Near the point the top of the difference with the limit has degree " + std::to_string(above) + " and the bottom has degree " + std::to_string(below) + how + ". The bottom is 0 only at the point, so the fraction goes to 0";
            return true;
        }
        return false;
    }

    // The farthest value around the point becomes smaller. grows: the smallest one becomes larger
    bool circles(Ex value, bool grows) const {
        Values v = valuesNow();
        std::set<std::string> names;
        const NodePtr f = toNode(g_);
        collectVariables(f, names); collectVariables(toNode(value), names);
        std::set<std::string> free;
        double u = 0.83;
        for (const std::string& n : names) if (!v.count(n)) { v[n] = u; free.insert(n); u = std::fmod(u * 1.7 + 0.2, 3) + 0.1; }
        if (hasFacts()) obey(v, free);
        double L = 0;
        try { L = compute(toNode(value), v, {}).re; } catch (const ExpressionError&) { return false; }
        const size_t N = names_.size();
        double before = 0, first = 0;
        for (int step = 0; step < 4; step++) {
            const double r = std::pow(10.0, -1 - step);
            double worst = grows ? INFINITY : 0;
            int count = 0;
            const auto look = [&](const std::vector<double>& to) {
                for (size_t i = 0; i < N; i++) v[names_[i] + "'0"] = to[i];
                try {
                    const Value w = compute(f, v, {});
                    if (!std::isfinite(w.re) || std::fabs(w.im) > 1e-12 * (1 + std::fabs(w.re))) return 0.0;
                    count++;
                    double e = grows ? std::fabs(w.re) : std::fabs(w.re - L);
                    // 1 - cos(x y) loses all of its digits very near, so what is far from the limit is calculated again with more
                    if (grows ? e < worst : e > worst && e > 1e-10) try { const double exact = digitsOf(f, 12, v, {}).value; e = grows ? std::fabs(exact) : std::fabs(exact - L); } catch (const ExpressionError&) {}
                    worst = grows ? std::min(worst, e) : std::max(worst, e);
                    return e;
                } catch (const ExpressionError&) { return 0.0; }
            };
            if (N == 2) {
                const auto turn = [&](double a) { return look({r * std::cos(a), r * std::sin(a)}); };
                std::vector<double> e(361);
                for (int i = 0; i <= 360; i++) { Background::spend(2); e[(size_t)i] = turn((i + 0.137) * 3.14159265358979 / 180); }
                // Curves that touch an axis are at very small angles
                for (int q = 0; q < 4; q++) for (int i = 0; i < 60; i++) for (const int s : {1, -1}) turn(q * 1.5707963267949 + s * std::pow(10.0, -0.15 * i - 1));
                if (!grows) for (int i = 1; i < 360; i++) if (e[(size_t)i] > e[(size_t)i - 1] && e[(size_t)i] >= e[(size_t)i + 1] && e[(size_t)i] > 0.2 * worst) {       // the top of each hill
                    double low = (i - 1 + 0.137) * 3.14159265358979 / 180, high = (i + 1 + 0.137) * 3.14159265358979 / 180;
                    for (int k = 0; k < 40; k++) { const double a = low + 0.382 * (high - low), b = low + 0.618 * (high - low); if (turn(a) > turn(b)) high = b; else low = a; }
                }
            } else for (int i = 0; i < 1500; i++) {        // points of a sphere, from the golden angle
                const double z = 1 - (2 * i + 1) / 1500.0, a = i * 2.399963229728653, s = std::sqrt(1 - z * z);
                std::vector<double> to{r * s * std::cos(a), r * s * std::sin(a), r * z};
                to.resize(N, 0);
                look(to);
            }
            if (count < 20) return false;
            if (step && (grows ? !(worst > 1.05 * before) : !(worst < 0.93 * before || worst < 1e-9))) return false;
            before = worst;
            if (!step) first = worst;
        }
        return grows ? before > 2 * first : before < 0.75 * first || before < 1e-9;
    }
};

} // namespace

ManyLimit limitOfMany(Ex f, const std::vector<std::string>& names, const std::vector<Ex>& places) { return Many(f, names, places).go(); }
