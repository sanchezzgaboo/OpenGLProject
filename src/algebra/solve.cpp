// Equations and inequalities with one letter, first with formulas and then with numbers, and systems of them. See solve.h
#include "algebra/solve.h"
#include "algebra/facts.h"
#include "base/background.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <numeric>

std::vector<std::pair<std::vector<Rational>, int>> factorsOf(std::vector<Rational> p);       // in symbolic.cpp
Ex wavesOf(Ex e);

namespace {

using List = std::vector<Ex>;
using C = std::complex<double>;

List termsOf(Ex e) { return e->form == Form::Sum ? e->args : List{e}; }
List partsOfProduct(Ex e) { return e->form == Form::Product ? e->args : List{e}; }
bool finite(const Value& v) { return std::isfinite(v.re) && std::isfinite(v.im); }
bool hasAny(Ex e, const std::vector<std::string>& names) { return std::any_of(names.begin(), names.end(), [&](const std::string& n) { return has(e, n); }); }
Ex number(double v) {                                  // only to write it
    return num(Rational(std::llround(v * 1e9), 1000000000));
}
std::set<std::string> namesOf(Ex e) { std::set<std::string> v; collectVariables(toNode(e), v); return v; }

// The shortest way to write it
Ex shorter(Ex e) {
    Ex best = e;
    for (int i = 0; i < 2; i++) try { const Ex o = i ? together(expand(e)) : expand(e); if (sizeOf(o) < sizeOf(best)) best = o; } catch (const AlgebraError&) {}
    return best;
}

// Values for its letters: the ones of the sliders and near them, and random ones for the others
Values place(const std::set<std::string>& names, int which, const std::string& whole) {
    Values v;
    for (const std::string& n : names) {
        const uint64_t h = (std::hash<std::string>()(n) * 31 + (uint64_t)which * 2654435761ull) * 0x9E3779B97F4A7C15ull;
        const double u = (double)(h >> 40) / 16777216.0;
        const auto it = valuesNow().find(n);
        if (n == whole) v[n] = (double)((int)(h >> 33) % 5 - 2);
        else if (it != valuesNow().end()) v[n] = which == 0 ? it->second : Value(it->second.re == 0 ? 0 : it->second.re * (1 + 0.02 * (u - 0.5)));
        else v[n] = (which % 2 ? 1 : which % 4 ? -1 : 1) * (0.3 + 2.1 * u);
    }
    if (hasFacts()) { std::set<std::string> free; for (const std::string& n : names) if (!valuesNow().count(n) && n != whole) free.insert(n); obey(v, free); }      // assume(a > 0)
    return v;
}
bool known(const std::set<std::string>& names) { return std::all_of(names.begin(), names.end(), [](const std::string& n) { return valuesNow().count(n) > 0; }); }

// How large it can be with these letters before its terms cancel. A sine is as large as 1
double scaleOf(Ex e, const Values& v) {
    if (e->form == Form::Sum) { double s = 0; for (Ex t : e->args) s = std::max(s, scaleOf(t, v)); return s; }
    if (e->form == Form::Product) { double s = 1; for (Ex t : e->args) s *= scaleOf(t, v); return s; }
    if (e->form == Form::Power && e->args[1]->isNumber() && e->args[1]->number.n > 0) return std::pow(scaleOf(e->args[0], v), e->args[1]->number.value());
    if (e->isCall("sin") || e->isCall("cos")) return 1;
    const Value a = valueOf(e, v);
    return finite(a) ? std::hypot(a.re, a.im) : 0;
}
// Its value, and that size, to know if it is 0
Value measured(Ex e, const Values& v, double& size) { size = scaleOf(e, v); return valueOf(e, v); }
// For all the values of its letters. The letters of the sliders are also letters here
bool isNothing(Ex e) {
    if (e->is(0)) return true;
    if (e->isNumber() || e->form == Form::Symbol || e->form == Form::Constant) return false;
    try { if (expand(e)->is(0)) return true; } catch (const AlgebraError&) {}
    const auto names = namesOf(e);
    int good = 0;
    for (int i = 1; i < 14 && good < 5; i++) {
        double size;
        const Value v = measured(e, place(names, i, ""), size);
        if (!finite(v)) continue;
        if (std::hypot(v.re, v.im) > 1e-10 * std::max(size, 1e-300)) return false;
        good++;
    }
    return good >= 3;
}
// With the values of the sliders: a x = 3 has no answer with a = 0
bool isNothingNow(Ex e) {
    if (isNothing(e)) return true;
    if (e->isNumber()) return false;
    return !e->unit && known(namesOf(e)) && !namesOf(e).empty() && signOf(e) == 0;
}

// Without its denominators: they cannot make it 0
Ex numerator(Ex e) {
    if (e->form == Form::Sum) e = together(e);
    List out;
    for (Ex f : partsOfProduct(e)) if (!(f->form == Form::Power && f->args[1]->isNumber() && f->args[1]->number.n < 0)) out.push_back(f);
    const Ex r = mul(out);
    if (r == e || r->form != Form::Sum) return r;
    return numerator(r);
}

struct TooMany {};

class Finder {
public:
    Finder(const std::string& x, const std::string& whole, int depth = 0) : x_(x), X_(symbol(x)), whole_(whole), depth_(depth) {}
    bool lost = false;                                 // there can be others
    bool always = false;
    bool onlyReal = false;                             // some method does not give the complex ones
    bool periodic = false;                             // the letter whole_ is in some answer
    std::vector<Value> numbers;                        // answers of a polynomial without a formula
    std::vector<std::string> notes;

    List roots(Ex f) {
        List out;
        if (++depth_ > 14 || sizeOf(f) > 1500) { lost = true; depth_--; return out; }
        Background::spend(4096);
        const size_t before = numbers.size();
        try { out = go(f); } catch (const AlgebraError&) { lost = true; numbers.resize(before); }
        depth_--;
        List unique;
        for (Ex r : out) if (std::find(unique.begin(), unique.end(), r) == unique.end()) unique.push_back(r);
        return unique;
    }

private:
    const std::string x_;
    const Ex X_;
    const std::string whole_;
    int depth_ = 0;

    bool in(Ex e) const { return has(e, x_); }
    static void append(List& a, const List& b) { a.insert(a.end(), b.begin(), b.end()); }
    Ex anyWhole() { periodic = true; return symbol(whole_); }

    // The same with another unknown, for the methods that change it
    List others(Ex f, const std::string& u) {
        Finder s(u, whole_, depth_);
        const List r = s.roots(f);
        if (s.always) { lost = true; return {}; }
        lost = lost || s.lost || !s.numbers.empty(); onlyReal = onlyReal || s.onlyReal; periodic = periodic || s.periodic;
        notes.insert(notes.end(), s.notes.begin(), s.notes.end());
        return r;
    }

    List go(Ex f) {
        f = numerator(f);
        if (!in(f)) { always = always || isNothingNow(f); return {}; }
        List out;
        if (f->form == Form::Product) {
            for (Ex p : f->args) if (in(p)) append(out, roots(p));
            return out;
        }
        if (f->form == Form::Choose) { lost = true; return {}; }
        List c;
        if (polynomialIn(f, x_, c)) return polynomial(c);
        // Only one term has x
        List rest;
        Ex one = nullptr;
        for (Ex t : termsOf(f)) if (!in(t)) rest.push_back(t); else if (one) { one = nullptr; rest.clear(); break; } else one = t;
        if (one) return undo(one, negative(add(rest)));
        for (List (Finder::*method)(Ex, bool&) : {&Finder::repeated, &Finder::logarithms, &Finder::waves, &Finder::exponentials, &Finder::absolute, &Finder::radicals, &Finder::lambert}) {
            bool done = false;
            const bool saved = lost;
            try { out = (this->*method)(f, done); } catch (const AlgebraError&) { done = false; lost = saved; }
            if (done) return out;
        }
        lost = true;
        return {};
    }

    // ------------------------------------------------------ Polynomials

    List polynomial(List c) {
        while (!c.empty() && isNothingNow(c.back())) c.pop_back();
        if (c.empty()) { always = true; return {}; }
        List out;
        while (c.size() > 1 && c[0]->is(0)) { if (out.empty()) out.push_back(num(0)); c.erase(c.begin()); }
        const int n = (int)c.size() - 1;
        if (n == 0) return out;
        if (n == 1) { out.push_back(shorter(negative(over(c[0], c[1])))); return out; }
        const bool rational = std::all_of(c.begin(), c.end(), [](Ex e) { return e->isNumber(); });
        if (rational) {
            std::vector<Rational> p;
            for (Ex e : c) p.push_back(e->number);
            try { for (const auto& [f, order] : factorsOf(p)) { List q; for (const Rational& r : f) q.push_back(num(r)); append(out, irreducible(q)); } return out; }
            catch (const AlgebraError&) {}
            withNumbers(c);
            return out;
        }
        append(out, irreducible(c));
        return out;
    }
    void withNumbers(const List& c) {
        std::vector<C> v;
        for (Ex e : c) { const Value a = known(namesOf(e)) ? valueOf(e, valuesNow()) : Value(std::nan("")); if (!finite(a)) { lost = true; return; } v.push_back({a.re, a.im}); for (const std::string& n : namesOf(e)) onlyNow(n); }
        for (const C& z : polynomialRoots(v)) numbers.push_back(std::fabs(z.imag()) < 1e-11 * (1 + std::abs(z)) ? Value(z.real()) : Value(z.real(), z.imag()));
    }

    List quadratic(Ex a, Ex b, Ex c) {
        const Ex d = expand(minus(times(b, b), mul({num(4), a, c})));
        Ex s = squareRoot(d);
        if (!s) s = root(shorter(d));
        const Ex below = times(num(2), a);
        const auto one = [&](int sign) { const Ex top = plus(negative(b), times(num(sign), s)); return d->isNumber() && a->isNumber() && b->isNumber() ? expand(over(top, below)) : shorter(over(top, below)); };
        if (d->is(0)) return {one(1)};
        return {one(-1), one(1)};
    }

    // x^n = c
    List powerRoots(int n, Ex c) {
        if (c->is(0)) return {num(0)};
        const auto turn = [&](Rational turns) { const Ex angle = times(num(turns), constantPi()); return plus(call("cos", {angle}), times(unitJ(), call("sin", {angle}))); };
        List out;
        if (c->unit) {
            Rational a = 0, b = 0;
            if (n % 2 || !complexNumber(c, a, b)) { Ex r = nullptr; if (n == 2) r = complexSquareRoot(c); if (!r) { lost = true; return {}; } return {negative(r), r}; }
            const Ex r = complexSquareRoot(c);
            if (!r) { lost = true; return {}; }
            if (n == 2) return {negative(r), r};
            append(out, powerRoots(n / 2, r)); append(out, powerRoots(n / 2, negative(r)));
            return out;
        }
        const int s = signOf(c);
        const Ex size = s < 0 ? power(negative(c), num({1, n})) : power(c, num({1, n}));
        if (n % 2) { const Ex real = s < 0 ? negative(size) : size; for (int k = 0; k < n; k++) out.push_back(k ? expand(times(real, turn({2 * k, n}))) : real); }
        else if (s < 0) for (int k = 0; k < n; k++) out.push_back(expand(times(size, turn({2 * k + 1, n}))));
        else for (int k = 0; k < n; k++) out.push_back(k == 0 ? size : 2 * k == n ? negative(size) : expand(times(size, turn({2 * k, n}))));
        if (n == 2) std::swap(out[0], out[1]);
        return out;
    }
    static bool complexNumber(Ex c, Rational& a, Rational& b) {
        c = expand(c);
        for (Ex t : termsOf(c)) { if (t->isNumber()) { a = t->number; continue; } const Ex k = over(t, unitJ()); if (!k->isNumber()) return false; b = k->number; }
        return true;
    }
    static Ex complexSquareRoot(Ex c) {
        Rational a = 0, b = 0;
        if (!complexNumber(c, a, b)) {                 // with roots inside: a + j b
            c = expand(c);
            List real, other;
            for (Ex t : termsOf(c)) if (t->unit) other.push_back(over(t, unitJ())); else real.push_back(t);
            const Ex x = add(real), y = add(other);
            if (y->unit || !known(namesOf(c))) return nullptr;
            const Ex r = squareRootOrRoot(expand(plus(times(x, x), times(y, y))));
            return plus(root(expand(over(plus(r, x), num(2)))), mul({num(signOf(y)), unitJ(), root(expand(over(minus(r, x), num(2))))}));
        }
        const Ex r = root(num(a * a + b * b));
        return plus(squareRootOrRoot(expand(over(plus(r, num(a)), num(2)))), mul({num(b.n < 0 ? -1 : 1), unitJ(), squareRootOrRoot(expand(over(minus(r, num(a)), num(2))))}));
    }
    static Ex squareRootOrRoot(Ex e) { const Ex s = squareRoot(e); return s ? s : root(e); }

    // c has no rational factors, or it has letters
    List irreducible(List c) {
        const int n = (int)c.size() - 1;
        const auto at = [&](Ex x) { List t; for (size_t i = 0; i < c.size(); i++) t.push_back(times(c[i], power(x, num((int64_t)i)))); return add(t); };
        if (n == 1) return {shorter(negative(over(c[0], c[1])))};
        if (n == 2) return quadratic(c[2], c[1], c[0]);
        int common = 0;
        for (int i = 1; i <= n; i++) if (!c[i]->is(0)) common = std::gcd(common, i);
        List out;
        if (common == n) return powerRoots(n, shorter(negative(over(c[0], c[n]))));
        if (common > 1) {                              // x^4 - 5x^2 + 1 with u = x^2
            List q;
            for (int i = 0; i <= n; i += common) q.push_back(c[i]);
            for (Ex u : polynomial(q)) append(out, powerRoots(common, u));
            return out;
        }
        const bool rational = std::all_of(c.begin(), c.end(), [](Ex e) { return e->isNumber(); });
        // x^4 + 2x^3 - x^2 - 2x + 3 is a polynomial of (x + 1/2)^2
        const Ex shift = over(c[n - 1], times(num(n), c[n]));
        if (!shift->is(0) && n > 3) {
            List d;
            const std::string u = "u'";
            Finder inner(u, whole_, depth_ + 1);
            Ex moved = nullptr;
            { List t; for (int i = 0; i <= n; i++) t.push_back(times(c[i], expand(power(minus(symbol(u), shift), num(i))))); moved = expand(add(t)); }
            if (polynomialIn(moved, u, d)) {
                int step = 0;
                for (int i = 1; i <= n; i++) if (!isNothing(d[i])) step = std::gcd(step, i); else d[i] = num(0);
                if (step > 1) { for (Ex r : inner.irreducible(d)) out.push_back(expand(minus(r, shift))); lost = lost || inner.lost; return out; }
            }
        }
        // The same coefficients in both directions: u = x + 1/x
        if (n % 2 == 0 && n >= 4) {
            bool same = true;
            for (int i = 0; i <= n; i++) same = same && isNothing(minus(c[i], c[n - i]));
            if (same) {
                const std::string u = "u'";
                const Ex U = symbol(u);
                List waves{num(2), U};                 // x^k + x^-k
                for (int k = 2; k <= n / 2; k++) waves.push_back(expand(minus(times(U, waves[k - 1]), waves[k - 2])));
                List t{c[n / 2]};
                for (int k = 1; k <= n / 2; k++) t.push_back(times(c[n / 2 + k], waves[k]));
                const bool saved = lost;
                lost = false;
                for (Ex r : others(add(t), u)) append(out, quadratic(num(1), negative(r), num(1)));
                if (!lost) { lost = saved; return out; }
                out.clear(); lost = saved;
            }
        }
        if (!rational) {
            // x^2 (a + b) + ...: the factors of the constant are the first candidates
            List tries;
            const Ex last = c[0]->form == Form::Sum ? c[0] : over(c[0], num(1));
            List pieces;
            for (Ex p : partsOfProduct(last)) { pieces.push_back(p); if (p->form == Form::Power) pieces.push_back(p->args[0]); }
            for (size_t set = 1; set < (size_t)1 << std::min<size_t>(pieces.size(), 5); set++) {
                List f;
                for (size_t i = 0; i < pieces.size() && i < 5; i++) if (set >> i & 1) f.push_back(pieces[i]);
                const Ex p = mul(f);
                for (Ex q : {p, negative(p), over(p, c[n]), negative(over(p, c[n]))}) tries.push_back(q);
            }
            tries.push_back(num(1)); tries.push_back(num(-1));
            for (Ex r : tries) if (isNothing(at(r))) {
                List q(n);                             // without that factor
                q[n - 1] = c[n];
                for (int i = n - 1; i > 0; i--) q[i - 1] = shorter(plus(c[i], times(r, q[i])));
                out.push_back(shorter(r));
                append(out, polynomial(q));
                return out;
            }
            withNumbers(c);
            return {};
        }
        if (n == 3) return cubic(c);
        if (n == 4) if (const List r = quartic(c); !r.empty()) return r;
        withNumbers(c);
        if (n >= 5) note("From degree 5 there is no formula for every polynomial (theorem of Abel and Ruffini)");
        return {};
    }
    void note(const std::string& text) { if (std::find(notes.begin(), notes.end(), text) == notes.end()) notes.push_back(text); }

    // Cardano, or with cosines when the three are real
    List cubic(const List& c) {
        const Ex shift = over(c[2], times(num(3), c[3])), a = over(c[2], c[3]), b = over(c[1], c[3]), d = over(c[0], c[3]);
        const Ex p = expand(minus(b, over(times(a, a), num(3)))), q = expand(add({over(mul({num(2), a, a, a}), num(27)), negative(over(times(a, b), num(3))), d}));
        const Ex inside = expand(plus(over(times(q, q), num(4)), over(mul({p, p, p}), num(27))));
        List out;
        if (signOf(inside) < 0) {
            const Ex size = times(num(2), root(over(negative(p), num(3)))), angle = over(call("acos", {times(over(mul({num(3), q}), times(num(2), p)), root(over(num(-3), p)))}), num(3));
            for (int k = 0; k < 3; k++) out.push_back(minus(times(size, call("cos", {k ? minus(angle, times(num({2 * k, 3}), constantPi())) : angle})), shift));
            return out;
        }
        const Ex s = root(inside);
        const auto cube = [](Ex e) { return call("cbrt", {expand(e)}); };
        const Ex u = cube(plus(over(q, num(-2)), s)), v = cube(minus(over(q, num(-2)), s)), half = over(plus(u, v), num(2)), other = mul({root(num(3)), num({1, 2}), minus(u, v), unitJ()});
        return {minus(plus(u, v), shift), add({negative(half), other, negative(shift)}), add({negative(half), negative(other), negative(shift)})};
    }

    // Ferrari, when it only needs square roots
    List quartic(const List& c) {
        const Ex shift = over(c[3], times(num(4), c[4]));
        List t, d;
        for (int i = 0; i <= 4; i++) t.push_back(times(over(c[i], c[4]), expand(power(minus(X_, shift), num(i)))));
        polynomialIn(add(t), x_, d);
        const Rational p = d[2]->number, q = d[1]->number, r = d[0]->number;
        for (const auto& [f, order] : factorsOf({-(q * q), p * p - Rational(4) * r, Rational(2) * p, 1})) {
            if (f.size() != 2 || f[0].n >= 0) continue;
            const Rational z = -f[0];                  // it is positive
            const Ex w = root(num(z)), half = num((p + z) / Rational(2)), k = over(num(q), times(num(2), w));
            List out;
            for (const int s : {1, -1}) for (Ex x : quadratic(num(1), times(num(s), w), expand(minus(half, times(num(s), k))))) out.push_back(expand(minus(x, shift)));
            return out;
        }
        return {};
    }

    // ------------------------------------------------------ term = c, from the outside to the inside

    List undo(Ex term, Ex c) {
        if (++depth_ > 14) { depth_--; lost = true; return {}; }
        struct Out { int& d; ~Out() { d--; } } leave{depth_};
        if (term == X_) return {shorter(c)};
        if (!in(term)) { lost = true; return {}; }
        const auto same = [&](Ex t, Ex v) { return roots(minus(t, v)); };
        if (term->form == Form::Sum) {
            List rest;
            Ex one = nullptr;
            for (Ex t : term->args) if (!in(t)) rest.push_back(t); else if (one) return same(term, c); else one = t;
            return undo(one, minus(c, add(rest)));
        }
        if (term->form == Form::Product) {
            List rest;
            Ex one = nullptr;
            bool several = false;
            for (Ex f : term->args) if (!in(f)) rest.push_back(f); else if (one) several = true; else one = f;
            if (!several) return undo(one, over(c, mul(rest)));
            if (c->is(0)) { List out; for (Ex f : term->args) if (in(f)) append(out, roots(f)); return out; }
            List out;
            for (List (Finder::*method)(Ex, bool&) : {&Finder::repeated, &Finder::waves, &Finder::exponentials, &Finder::absolute, &Finder::radicals, &Finder::lambert}) {
                bool done = false;
                const bool saved = lost;
                try { out = (this->*method)(minus(term, c), done); } catch (const AlgebraError&) { done = false; lost = saved; }
                if (done) return out;
            }
            lost = true;
            return {};
        }
        if (term->form == Form::Power) {
            const Ex b = term->args[0], p = term->args[1];
            if (!in(p)) {
                if (c->is(0)) return signOf(p) < 0 ? List{} : undo(b, c);
                if (p->isNumber()) {
                    const Rational e = p->number;
                    if (e.n < 0) return undo(power(b, num(-e)), over(num(1), c));
                    if (e.d % 2 == 0 && !c->unit && signOf(c) < 0) return {};            // a square root is not negative
                    const Ex w = e.d == 1 ? c : power(c, num(e.d));
                    if (e.n == 1) return undo(b, w);
                    List out;
                    if (b == X_ || e.n <= 4) { for (Ex r : powerRoots((int)e.n, w)) append(out, undo(b, r)); return out; }
                    onlyReal = true;
                    const int s = signOf(w);
                    if (e.n % 2) return undo(b, s < 0 ? negative(power(negative(w), num({1, e.n}))) : power(w, num({1, e.n})));
                    if (s < 0) return {};
                    for (const int k : {-1, 1}) append(out, undo(b, times(num(k), power(w, num({1, e.n})))));
                    return out;
                }
                onlyReal = true;
                return undo(b, power(c, power(p, num(-1))));
            }
            if (!in(b)) {
                if (c->is(0)) return {};
                onlyReal = true;
                const int s = c->unit ? 1 : signOf(c);
                const Ex l = s < 0 ? plus(ln(negative(c)), times(constantPi(), unitJ())) : ln(shorter(c));
                return undo(p, b == constantE() ? l : over(l, ln(b)));
            }
            if (c->is(0)) return {};
            onlyReal = true;
            return roots(minus(times(p, ln(b)), ln(c)));                                   // x^x = c
        }
        if (term->form == Form::Call && term->args.size() == 1) {
            const Ex u = term->args[0];
            const std::string& f = term->name;
            const Ex pi = constantPi(), two = num(2);
            if (f == "ln") return undo(u, exponential(c));
            if (f == "sin" || f == "cos") {
                onlyReal = true;
                if (!c->unit) if (const int s = signOf(minus(num(1), times(c, c))); s < 0) { note("A sine and a cosine are between -1 and 1"); return {}; }
                const Ex n = times(times(two, pi), anyWhole());
                if (c->is(0)) return undo(u, f == "sin" ? times(pi, anyWhole()) : plus(over(pi, two), times(pi, anyWhole())));
                if (c->is(1) || c->is(-1)) return undo(u, plus(f == "sin" ? times(num({c->number.n, 2}), pi) : c->is(1) ? num(0) : pi, n));
                List out;
                const Ex a = call(f == "sin" ? "asin" : "acos", {c});
                append(out, undo(u, plus(a, n))); append(out, undo(u, plus(f == "sin" ? minus(pi, a) : negative(a), n)));
                return out;
            }
            if (f == "tan") { onlyReal = true; return undo(u, plus(call("atan", {c}), times(pi, anyWhole()))); }
            static const std::map<std::string, std::string> back = {{"asin", "sin"}, {"acos", "cos"}, {"atan", "tan"}, {"sinh", "asinh"}, {"tanh", "atanh"}, {"asinh", "sinh"}, {"acosh", "cosh"}, {"atanh", "tanh"}};
            if (const auto it = back.find(f); it != back.end()) { onlyReal = onlyReal || f == "sinh" || f == "tanh"; return undo(u, call(it->second, {c})); }
            if (f == "cosh") { onlyReal = true; if (c->is(1)) return undo(u, num(0)); if (!c->unit && signOf(minus(c, num(1))) < 0) return {}; const Ex a = call("acosh", {c}); List out = undo(u, negative(a)); append(out, undo(u, a)); return out; }
            if (f == "abs") { onlyReal = true; if (c->is(0)) return undo(u, c); if (!c->unit && signOf(c) < 0) return {}; List out = undo(u, negative(c)); append(out, undo(u, c)); return out; }
            if (f == "cbrt") return undo(u, power(c, num(3)));
            if (f == "lambertw") return undo(u, times(c, exponential(c)));
            if (c->is(0) && (f == "erf" || f == "erfi" || f == "Si")) return undo(u, c);
        }
        lost = true;
        return {};
    }

    // ------------------------------------------------------ Methods. done says that it was the one of this equation

    // e^(2x) - 3e^x + 2 with u = e^x
    List repeated(Ex f, bool& done) {
        List found;
        const std::function<void(Ex)> look = [&](Ex e) {
            if (!in(e) || e == X_) return;
            if (e != f && e->form != Form::Product && std::find(found.begin(), found.end(), e) == found.end()) found.push_back(e);
            for (Ex a : e->args) look(a);
        };
        look(f);
        std::sort(found.begin(), found.end(), [](Ex a, Ex b) { return sizeOf(a) > sizeOf(b); });
        const std::string u = "u" + std::string(depth_, '\'');
        const Ex U = symbol(u);
        if (found.size() > 40) found.resize(40);
        for (Ex part : found) {
            Ex g = nullptr, back = part;
            if (part->form == Form::Power && part->args[1]->isNumber() && part->args[1]->number.d > 1) {      // x - 5 sqrt(x) + 6
                const Ex b = part->args[0];
                int64_t d = 1;
                const std::function<void(Ex)> powers = [&](Ex e) { if (e->form == Form::Power && e->args[0] == b && e->args[1]->isNumber()) d = std::lcm(d, e->args[1]->number.d); for (Ex a : e->args) powers(a); };
                powers(f);
                if (d > 12) continue;
                back = power(b, num({1, d}));
                const std::function<Ex(Ex)> change = [&](Ex e) -> Ex {
                    if (e == b) return power(U, num(d));
                    if (e->form == Form::Power && e->args[0] == b && e->args[1]->isNumber()) return power(U, num(e->args[1]->number * Rational(d)));
                    return rebuild(e, change);
                };
                g = change(f);
            } else g = substitute(f, part, U);
            if (has(g, x_)) { if (part->form != Form::Sum) continue; try { g = substitute(expand(g), expand(part), U); } catch (const AlgebraError&) { continue; } if (has(g, x_)) continue; }
            if (g == U || !has(g, u) || sizeOf(g) >= sizeOf(f)) continue;
            done = true;
            List out;
            for (Ex r : others(g, u)) append(out, undo(back, r));
            return out;
        }
        return {};
    }

    // ln(x) + ln(x - 3) = 1 is ln(x (x - 3)) = 1
    List logarithms(Ex f, bool& done) {
        List factors, rest;
        int count = 0;
        for (Ex t : termsOf(f)) {
            if (!in(t)) { rest.push_back(t); continue; }
            Ex l = nullptr;
            List k;
            for (Ex p : partsOfProduct(t)) if (p->isCall("ln") && !l) l = p; else k.push_back(p);
            const Ex c = mul(k);
            if (!l || !c->isNumber()) return {};
            factors.push_back(power(l->args[0], c));
            count++;
        }
        if (count < 2) return {};
        done = true;
        return roots(minus(mul(factors), exponential(negative(add(rest)))));
    }

    // Sines and cosines of the same angle and its multiples
    List waves(Ex f, bool& done) {
        List angles;
        bool other = false;
        const std::function<void(Ex)> look = [&](Ex e) {
            if (!in(e)) return;
            if (e->isCall("sin") || e->isCall("cos") || e->isCall("tan")) { angles.push_back(expand(e->args[0])); return; }
            if (e == X_ || e->form == Form::Call || (e->form == Form::Power && !(e->args[1]->isNumber() && e->args[1]->number.integer()))) { other = true; return; }
            for (Ex a : e->args) look(a);
        };
        look(f);
        if (angles.empty() || other) return {};
        List slopes;
        Ex first = nullptr;
        int64_t below = 1, common = 0;
        std::vector<Rational> ratios;
        for (Ex a : angles) {
            const Ex s = expand(differentiate(a, x_));
            if (has(s, x_) || s->is(0)) return {};
            if (!first) first = s;
            const Ex r = shorter(over(s, first));
            if (!r->isNumber()) return {};
            ratios.push_back(r->number); below = std::lcm(below, r->number.d);
        }
        for (const Rational& r : ratios) common = std::gcd(common, (r * Rational(below)).n);
        const Ex w = times(first, num({std::abs(common), below}));              // all the angles are k w x + phase
        const std::string sn = "s'", cn = "c'";
        const Ex S = symbol(sn), K = symbol(cn);
        const std::function<Ex(Ex)> change = [&](Ex e) -> Ex {
            if (!in(e)) return e;
            if (e->isCall("tan")) return over(change(call("sin", {e->args[0]})), change(call("cos", {e->args[0]})));
            if (e->isCall("sin") || e->isCall("cos")) {
                const Ex a = expand(e->args[0]), phase = substitute(a, X_, num(0)), ratio = shorter(over(differentiate(a, x_), w));
                const int64_t k = ratio->number.n;
                if (!ratio->number.integer() || std::abs(k) > 12) throw AlgebraError("angles");
                Ex c = num(1), s = num(0);             // (c + j s)^k
                for (int64_t i = 0; i < std::abs(k); i++) { const Ex c1 = expand(minus(times(c, K), times(s, S))); s = expand(plus(times(s, K), times(c, S))); c = c1; }
                if (k < 0) s = negative(s);
                if (phase->is(0)) return e->isCall("sin") ? s : c;
                const Ex cp = call("cos", {phase}), sp = call("sin", {phase});
                return e->isCall("sin") ? plus(times(s, cp), times(c, sp)) : minus(times(c, cp), times(s, sp));
            }
            return rebuild(e, change);
        };
        Ex p = expand(numerator(together(change(f))));
        // s^2 = 1 - c^2, so s only is there once
        const auto reduced = [&](Ex e, const std::string& v, Ex V, Ex W) { List c; if (!polynomialIn(e, v, c)) throw AlgebraError("waves"); List t; for (size_t i = 0; i < c.size(); i++) t.push_back(mul({c[i], expand(power(minus(num(1), times(W, W)), num((int64_t)(i / 2)))), i % 2 ? V : num(1)})); return expand(add(t)); };
        const Ex bySine = reduced(p, sn, S, K), byCosine = reduced(p, cn, K, S);
        // sin(x) (2 cos(x) - 1) = 0
        for (const bool sine : {true, false}) {
            List c;
            if (!polynomialIn(sine ? bySine : byCosine, sine ? sn : cn, c) || c.size() != 2 || !c[0]->is(0) || !has(c[1], sine ? cn : sn)) continue;
            done = onlyReal = true;
            List all = undo(call(sine ? "sin" : "cos", {times(w, X_)}), num(0));
            for (Ex r : others(c[1], sine ? cn : sn)) if (!r->unit) append(all, undo(call(sine ? "cos" : "sin", {times(w, X_)}), r));
            return all;
        }
        const Ex angle = times(w, X_);
        List out;
        onlyReal = true;
        const auto finish = [&](Ex q, const std::string& v, const char* f_) {
            done = true;
            for (Ex r : others(q, v)) if (!r->unit) append(out, undo(call(f_, {angle}), r));
            return out;
        };
        if (!has(byCosine, cn)) return finish(byCosine, sn, "sin");
        if (!has(bySine, sn)) return finish(bySine, cn, "cos");
        // a sin + b cos = 0, and also all the terms of the same degree
        for (Ex q : {bySine, byCosine, p}) {
            const Ex t = symbol("t'"), h = expand(substitute(q, S, times(t, K)));
            List c;
            if (!polynomialIn(h, cn, c)) continue;
            int used = -1, count = 0;
            for (size_t i = 0; i < c.size(); i++) if (!c[i]->is(0)) { used = (int)i; count++; }
            if (count != 1 || used == 0) continue;
            done = true;
            if (used > 0 && isNothing(substitute(substitute(q, K, num(0)), S, num(1)))) append(out, undo(call("cos", {angle}), num(0)));
            for (Ex r : others(c[used], "t'")) if (!r->unit) append(out, undo(call("tan", {angle}), r));
            return out;
        }
        // cos(w x) = c and sin(w x) = s: a product of both, as in (2 sin - 1)(cos - 1), goes through the factors before this place
        List factors;
        for (Ex q : partsOfProduct(bySine)) factors.push_back(q);
        done = true;
        const Ex t = symbol("t'"), one = num(1), square = times(t, t);
        const Ex q = numerator(together(expand(substitute(substitute(bySine, S, over(times(num(2), t), plus(one, square))), K, over(minus(one, square), plus(one, square))))));
        if (isNothing(substitute(substitute(bySine, S, num(0)), K, num(-1)))) append(out, undo(angle, plus(constantPi(), times(times(num(2), constantPi()), anyWhole()))));
        const bool before = lost;
        for (Ex r : others(q, "t'")) if (!r->unit) append(out, undo(angle, plus(times(num(2), call("atan", {r})), times(times(num(2), constantPi()), anyWhole()))));
        if (lost && !before && out.empty()) done = false;
        return out;
    }

    // Everything as powers of only one e^(g x)
    List exponentials(Ex f, bool& done) {
        const std::function<Ex(Ex)> open = [&](Ex e) -> Ex {
            if (!in(e)) return e;
            e = rebuild(e, open);
            if (e->isCall("sinh")) return over(minus(exponential(e->args[0]), exponential(negative(e->args[0]))), num(2));
            if (e->isCall("cosh")) return over(plus(exponential(e->args[0]), exponential(negative(e->args[0]))), num(2));
            if (e->isCall("tanh")) { const Ex a = exponential(e->args[0]), b = exponential(negative(e->args[0])); return over(minus(a, b), plus(a, b)); }
            if (e->form == Form::Power && !in(e->args[0]) && in(e->args[1])) {
                const Ex p = expand(e->args[0] == constantE() ? e->args[1] : times(e->args[1], ln(e->args[0])));
                List out;
                for (Ex t : termsOf(p)) out.push_back(exponential(t));
                List kept, moving;                     // e^(x + 1) = e e^x
                for (Ex t : termsOf(p)) (in(t) ? moving : kept).push_back(t);
                const Ex m = add(moving);
                const Ex own = p->form == Form::Sum ? make(m) : exponential(p);
                return times(exponential(add(kept)), own);
            }
            return e;
        };
        const Ex g = open(f);
        Ex first = nullptr;
        int64_t below = 1, common = 0;
        std::vector<Rational> ratios;
        bool good = true;
        const std::function<void(Ex)> look = [&](Ex e) {
            if (!in(e) || !good) return;
            if (e->form == Form::Power && !in(e->args[0])) {
                const Ex s = expand(over(e->args[1], X_));
                if (in(s)) { good = false; return; }
                if (!first) first = s;
                const Ex r = shorter(over(s, first));
                if (!r->isNumber()) { good = false; return; }
                ratios.push_back(r->number); below = std::lcm(below, r->number.d);
                return;
            }
            for (Ex a : e->args) look(a);
        };
        look(g);
        if (!first || !good) return {};
        for (const Rational& r : ratios) common = std::gcd(common, (r * Rational(below)).n);
        const Ex s = times(first, num({std::abs(common), below}));
        const std::string u = "e" + std::string(depth_, '\'');
        const std::function<Ex(Ex)> change = [&](Ex e) -> Ex {
            if (!in(e)) return e;
            if (e->form == Form::Power && !in(e->args[0])) return power(symbol(u), shorter(over(e->args[1], times(s, X_))));
            return rebuild(e, change);
        };
        const Ex q = numerator(together(expand(change(g))));
        if (in(q)) return {};
        done = true;
        onlyReal = true;
        List out;
        for (Ex r : others(q, u)) if (!r->is(0)) append(out, undo(exponential(times(s, X_)), r));
        return out;
    }
    static Ex make(Ex exponent) { return exponential(exponent); }

    List absolute(Ex f, bool& done) {
        Ex found = nullptr;
        const std::function<void(Ex)> look = [&](Ex e) { if (found) return; for (Ex a : e->args) look(a); if (!found && (e->isCall("abs") || e->isCall("sign")) && in(e)) found = e; };
        look(f);
        if (!found) return {};
        done = true;
        onlyReal = true;
        List out;
        for (const int s : {-1, 1}) append(out, roots(substitute(f, found, found->isCall("abs") ? times(num(s), found->args[0]) : num(s))));
        if (found->isCall("sign")) append(out, roots(found->args[0]));
        return out;
    }

    // sqrt(x + 1) = x - 1: the root alone, and both sides squared
    List radicals(Ex f, bool& done) {
        Ex base = nullptr;
        int64_t d = 0;
        const std::function<void(Ex)> look = [&](Ex e) {
            if (!in(e)) return;
            if (e->isCall("cbrt")) { if (!base) { base = e->args[0]; d = 3; } return; }
            if (e->form == Form::Power && in(e->args[0]) && e->args[1]->isNumber() && e->args[1]->number.d > 1 && (!base || (e->args[0] == base && d % e->args[1]->number.d))) { base = e->args[0]; d = std::lcm(std::max<int64_t>(d, 1), e->args[1]->number.d); }
            for (Ex a : e->args) look(a);
        };
        look(f);
        if (!base || d > 4) return {};
        const std::string u = "r" + std::string(depth_, '\'');
        const Ex U = symbol(u);
        const std::function<Ex(Ex)> change = [&](Ex e) -> Ex {
            if (!in(e)) return e;
            if (e->isCall("cbrt") && e->args[0] == base) return U;
            if (e->form == Form::Power && e->args[0] == base && e->args[1]->isNumber() && e->args[1]->number.d > 1) return power(U, num(e->args[1]->number * Rational(d)));
            return rebuild(e, change);
        };
        List c;
        if (!polynomialIn(numerator(together(change(f))), u, c)) return {};
        List r(d, num(0));                             // U^d is the base
        for (size_t i = 0; i < c.size(); i++) r[i % d] = plus(r[i % d], times(c[i], power(base, num((int64_t)(i / d)))));
        int count = 0, which = 0;
        for (int i = 1; i < d; i++) if (!expand(r[i])->is(0)) { count++; which = i; }
        done = true;
        if (count == 0) return roots(r[0]);
        if (count > 1) { done = false; return {}; }
        // r0 + r1 b^(k/d) = 0
        const int64_t g = std::gcd<int64_t>(which, d), top = which / g, bottom = d / g;
        const Ex left = power(negative(r[0]), num(bottom)), right = times(power(r[which], num(bottom)), power(base, num(top)));
        return roots(expand(minus(left, right)));
    }

    // a x + b + c e^(k x + m) = 0 is W(z) e^W(z) = z
    List lambert(Ex f, bool& done) {
        // x ln(x) = c with x = e^t, and also with ln(a x + b)
        Ex L = nullptr, slope = nullptr, start = nullptr;
        bool logs = false, exps = false;
        const std::function<void(Ex)> look = [&](Ex e) {
            if (!L && e->isCall("ln") && in(e)) { List c; if (polynomialIn(e->args[0], x_, c) && c.size() == 2) { L = e; start = c[0]; slope = c[1]; } }
            if (e == L) logs = true; if (e->form == Form::Power && in(e->args[1])) exps = true; for (Ex a : e->args) look(a);
        };
        look(f);
        if (logs && !exps) {
            const bool plain = slope->is(1) && start->is(0);
            const std::string t = "t" + std::string(depth_, '\'');
            const Ex T = symbol(t);
            const std::function<Ex(Ex)> change = [&](Ex e) -> Ex { if (e == L) return T; if (e == X_) return over(minus(exponential(T), start), slope); if (plain && e->form == Form::Power && e->args[0] == X_ && !in(e->args[1])) return exponential(times(T, e->args[1])); return rebuild(e, change); };
            const Ex g = change(f);
            if (in(g)) return {};
            Finder s(t, whole_, depth_ + 1);
            bool good = false;
            const List r = s.lambert(numerator(g), good);
            if (!good) return {};
            done = true; onlyReal = true;
            List out;
            for (Ex a : r) out.push_back(over(minus(exponential(a), start), slope));
            return out;
        }
        // Two groups: the ones with one e^(k x), and the ones with another
        std::vector<std::pair<Ex, List>> groups;       // k, and the terms without it
        Ex g;
        try { g = expand(f); } catch (const AlgebraError&) { return {}; }
        for (Ex t : termsOf(g)) {
            Ex k = num(0);
            List rest;
            for (Ex p : partsOfProduct(t)) {
                if (p->form == Form::Power && !in(p->args[0]) && in(p->args[1])) {
                    const Ex e = expand(times(p->args[1], ln(p->args[0]))), s = expand(differentiate(e, x_));
                    if (in(s)) return {};
                    k = plus(k, s); rest.push_back(exponential(substitute(e, X_, num(0))));
                } else rest.push_back(p);
            }
            k = shorter(k);
            bool put = false;
            for (auto& [other, list] : groups) if (isNothing(minus(other, k))) { list.push_back(mul(rest)); put = true; break; }
            if (!put) groups.push_back({k, {mul(rest)}});
        }
        if (groups.size() != 2) return {};
        List a, c;
        if (!polynomialIn(add(groups[0].second), x_, a) || !polynomialIn(add(groups[1].second), x_, c)) return {};
        Ex k = minus(groups[1].first, groups[0].first);
        if (a.size() == 1 && c.size() == 1) {          // 2^(x + 1) = 3^x
            done = onlyReal = true;
            const Ex q = shorter(negative(over(a[0], c[0])));
            return signOf(q) < 0 ? List{} : List{shorter(over(ln(q), k))};
        }
        if (a.size() == 1 && c.size() > 1) { std::swap(a, c); k = negative(k); }
        // (x - p)^n = c e^(k x) is x - p = c^(1/n) e^(k x/n)
        if (c.size() != 1 || a.size() < 2) return {};
        std::vector<std::pair<Ex, Ex>> ways;           // a x + b = -c e^(k x)
        if (a.size() == 2) ways.push_back({shorter(over(a[0], a[1])), shorter(over(c[0], a[1]))});
        else {
            const int n = (int)a.size() - 1;
            const Ex p = shorter(over(a[n - 1], times(num(n), a[n])));
            if (!isNothing(minus(add([&] { List t; for (int i = 0; i <= n; i++) t.push_back(times(a[i], power(X_, num(i)))); return t; }()), times(a[n], power(plus(X_, p), num(n)))))) return {};
            const Ex v = shorter(negative(over(c[0], a[n])));
            if (v->unit || (n % 2 == 0 && signOf(v) < 0)) { done = true; return {}; }
            const Ex r = signOf(v) < 0 ? negative(power(negative(v), num({1, n}))) : power(v, num({1, n}));
            ways.push_back({p, negative(r)});
            if (n % 2 == 0) ways.push_back({p, r});
            k = over(k, num(n));
        }
        done = true;
        onlyReal = true;
        List out;
        for (const auto& [b, q] : ways) {              // x + b + q e^(k x) = 0
            const Ex z = shorter(mul({q, k, exponential(negative(times(k, b)))}));
            const auto answer = [&](Ex w) { return shorter(minus(negative(b), over(w, k))); };
            const double v = [&] { const Value a_ = valueOf(z, place(namesOf(z), 0, "")); return a_.im == 0 ? a_.re : NAN; }();
            if (v < -0.36787944117144245 - 1e-12) { signOf(plus(z, exponential(num(-1)))); continue; }
            if (v < 0) { signOf(z); signOf(plus(z, exponential(num(-1)))); }
            out.push_back(answer(call("lambertw", {z})));
            if (v < 0 && v > -0.36787944117144245 + 1e-12) out.push_back(answer(call("lambertw", {num(-1), z})));
        }
        return out;
    }
};

// ------------------------------------------------------------------ With numbers

// Real answers of f(x) = 0, the nearest to the origin first
std::vector<double> search(Ex f, const std::string& x, const Values& values, bool& more) {
    const NodePtr n = toNode(f);
    more = false;
    std::vector<double> at;
    const int WIDE = 3000, NEAR = 4000;
    for (int i = -WIDE; i <= WIDE; i++) at.push_back(std::sinh(16.0 * i / WIDE) * 0.25);     // until a million
    for (int i = -NEAR; i <= NEAR; i++) at.push_back(30.0 * i / NEAR + 0.000713);
    std::sort(at.begin(), at.end());
    const auto values_ = [&](const std::vector<double>& p) {
        std::vector<Value> r(p.size());
        Background::spend(p.size() * 8);
        computeMany(n, x, p.data(), (int)p.size(), values, {}, r.data());
        std::vector<double> out;
        for (const Value& v : r) out.push_back(std::fabs(v.im) <= 1e-12 * std::fabs(v.re) ? v.re : NAN);
        return out;
    };
    const std::vector<double> v = values_(at);
    std::vector<double> found;
    const auto add = [&](double r) { if (std::none_of(found.begin(), found.end(), [&](double o) { return std::fabs(o - r) < 1e-9 * (1 + std::fabs(r)); })) found.push_back(r); };
    for (size_t i = 0; i < at.size() && found.size() < 400; i++) if (v[i] == 0 && !(i && v[i - 1] == 0) && !(i + 1 < at.size() && v[i + 1] == 0)) add(at[i]);
    for (size_t i = 0; i + 1 < at.size() && found.size() < 400; i++) {
        double a = at[i], b = at[i + 1], va = v[i], vb = v[i + 1];
        if (!std::isfinite(va) || !std::isfinite(vb) || va == 0 || vb == 0) continue;
        if ((va < 0) != (vb < 0)) {
            const double size = std::max(std::fabs(va), std::fabs(vb));
            for (int step = 0; step < 12 && b - a > 1e-16 * std::fabs(a); step++) {
                std::vector<double> p;
                for (int k = 0; k <= 32; k++) p.push_back(a + (b - a) * k / 32);
                const std::vector<double> w = values_(p);
                for (int k = 0; k < 32; k++) if (w[k] == 0 || (w[k] < 0) != (w[k + 1] < 0)) { a = p[k]; b = w[k] == 0 ? p[k] : p[k + 1]; va = w[k]; vb = w[k + 1]; break; }
                if (a == b) break;
            }
            if (std::min(std::fabs(va), std::fabs(vb)) < 1e-6 * size + 1e-12) add((a + b) / 2);        // and not a jump or a pole
        } else if (i && std::isfinite(v[i - 1]) && std::fabs(va) < std::fabs(vb) && std::fabs(va) <= std::fabs(v[i - 1]) && (v[i - 1] < 0) == (va < 0)) {
            double low = at[i - 1], high = b;          // it touches 0 without crossing it
            for (int step = 0; step < 14; step++) {
                std::vector<double> p;
                for (int k = 0; k <= 16; k++) p.push_back(low + (high - low) * k / 16);
                const std::vector<double> w = values_(p);
                int best = 8;
                for (int k = 1; k < 16; k++) if (std::fabs(w[k]) < std::fabs(w[best])) best = k;
                low = p[best - 1]; high = p[best + 1]; va = w[best];
            }
            if (std::fabs(va) < 1e-13 * std::max(std::fabs(vb), std::fabs(v[i - 1])) + 1e-15) add((low + high) / 2);
        }
    }
    std::sort(found.begin(), found.end(), [](double a, double b) { return std::fabs(a) < std::fabs(b); });
    if (found.size() > 12) { found.resize(12); more = true; }
    std::sort(found.begin(), found.end());
    return found;
}

// Several equations, with the method of Newton from many places
std::vector<std::vector<double>> searchMany(const List& f, const std::vector<std::string>& names, const Values& values) {
    const size_t n = names.size(), m = f.size();
    std::vector<NodePtr> nodes;
    for (Ex e : f) nodes.push_back(toNode(e));
    std::vector<std::vector<double>> found;
    double u = 0.5;
    const auto random = [&] { u = std::fmod(u * 97.31 + 0.137, 1); return u; };
    const auto at = [&](const std::vector<double>& p, std::vector<double>& out) {
        Values v = values;
        for (size_t i = 0; i < n; i++) v[names[i]] = p[i];
        out.clear();
        for (const NodePtr& e : nodes) out.push_back(evaluate(e, v, {}));
        return std::all_of(out.begin(), out.end(), [](double x) { return std::isfinite(x); });
    };
    for (int start = 0; start < 160 && found.size() < 12; start++) {
        Background::spend(20000);
        std::vector<double> p(n), r, q;
        const double size = start % 3 == 0 ? 1.5 : start % 3 == 1 ? 5 : 20;
        for (double& x : p) x = size * (2 * random() - 1);
        if (!at(p, r)) continue;
        bool good = false;
        for (int step = 0; step < 60; step++) {
            // Least squares, for the systems with more equations than unknowns
            std::vector<double> J(m * n), A(n * n, 0), b(n, 0);
            bool fine = true;
            for (size_t k = 0; k < n; k++) {
                const double h = 1e-6 * (1 + std::fabs(p[k])), x = p[k];
                std::vector<double> hi, lo;
                p[k] = x + h; fine = at(p, hi) && fine; p[k] = x - h; fine = at(p, lo) && fine; p[k] = x;
                if (!fine) break;
                for (size_t i = 0; i < m; i++) J[i * n + k] = (hi[i] - lo[i]) / (2 * h);
            }
            if (!fine) break;
            for (size_t i = 0; i < m; i++) for (size_t a = 0; a < n; a++) { b[a] -= J[i * n + a] * r[i]; for (size_t c = 0; c < n; c++) A[a * n + c] += J[i * n + a] * J[i * n + c]; }
            double trace = 0;
            for (size_t a = 0; a < n; a++) trace = std::max(trace, A[a * n + a]);
            for (size_t a = 0; a < n; a++) A[a * n + a] += 1e-14 * trace;
            for (size_t c = 0; c < n && fine; c++) {   // elimination
                size_t best = c;
                for (size_t a = c + 1; a < n; a++) if (std::fabs(A[a * n + c]) > std::fabs(A[best * n + c])) best = a;
                if (std::fabs(A[best * n + c]) < 1e-300) { fine = false; break; }
                if (best != c) { for (size_t k = 0; k < n; k++) std::swap(A[c * n + k], A[best * n + k]); std::swap(b[c], b[best]); }
                for (size_t a = 0; a < n; a++) if (a != c) { const double t = A[a * n + c] / A[c * n + c]; for (size_t k = c; k < n; k++) A[a * n + k] -= t * A[c * n + k]; b[a] -= t * b[c]; }
            }
            if (!fine) break;
            double change = 0, before = 0;
            for (const double x : r) before += x * x;
            std::vector<double> next = p;
            double part = 1;
            for (int half = 0; half < 12; half++, part /= 2) {
                for (size_t a = 0; a < n; a++) next[a] = p[a] + part * b[a] / A[a * n + a];
                double after = 0;
                if (at(next, q)) { for (const double x : q) after += x * x; if (after <= before || before < 1e-24) break; }
            }
            for (size_t a = 0; a < n; a++) change = std::max(change, std::fabs(next[a] - p[a]) / (1 + std::fabs(p[a])));
            p = next;
            if (!at(p, r)) break;
            if (change < 1e-14) { good = true; break; }
            if (step > 40 && change < 1e-11) { good = true; break; }
        }
        double left = 0;
        for (const double x : r) left = std::max(left, std::fabs(x));
        if (!good || left > 1e-9) continue;
        if (std::none_of(found.begin(), found.end(), [&](const auto& o) { double d = 0; for (size_t k = 0; k < n; k++) d = std::max(d, std::fabs(o[k] - p[k]) / (1 + std::fabs(p[k]))); return d < 1e-7; })) found.push_back(p);
    }
    std::sort(found.begin(), found.end());
    return found;
}

// The answer in the equation, with the letters of the sliders at their values, near them, and random ones
bool fits(const List& zeros, const std::vector<std::string>& unknowns, const List& answer, const std::string& whole) {
    int good = 0, bad = 0;
    std::set<std::string> names;
    for (Ex a : answer) { const auto n = namesOf(a); names.insert(n.begin(), n.end()); }
    for (Ex z : zeros) { const auto n = namesOf(z); names.insert(n.begin(), n.end()); }
    for (const std::string& u : unknowns) names.erase(u);
    std::set<std::string> letters = names;
    letters.erase(whole);
    const bool all = known(letters);
    // An unknown that stays free is its own answer
    for (size_t i = 0; i < unknowns.size(); i++) for (Ex a : answer) if (has(a, unknowns[i])) names.insert(unknowns[i]);
    for (int i = 0; i < 9; i++) {
        Values v = place(names, i, whole);
        Values full = v;
        bool possible = true;
        for (size_t k = 0; k < answer.size() && possible; k++) { const Value a = valueOf(answer[k], v); possible = finite(a); full[unknowns[k]] = std::fabs(a.im) < 1e-14 * std::fabs(a.re) ? Value(a.re) : a; }
        bool fit = possible;
        for (Ex z : zeros) {
            if (!fit) break;
            double size;
            const Value r = measured(z, full, size);
            fit = finite(r) && std::hypot(r.re, r.im) <= 1e-7 * std::max(size, 1e-12);
        }
        if (i == 0 && all && !fit) { for (const std::string& n : letters) if (n != "pi") onlyNow(n); return false; }
        (fit ? good : bad)++;
    }
    if (bad && all) for (const std::string& n : letters) onlyNow(n);
    return good > 0;
}

// ------------------------------------------------------------------ Systems

// Null when both have no factor in common for any value... or too long
Ex resultant(const List& a, const List& b) {
    const int m = (int)a.size() - 1, n = (int)b.size() - 1, size = m + n;
    if (size > 8) throw AlgebraError("too long");
    std::vector<List> M(size, List(size, num(0)));
    for (int i = 0; i < n; i++) for (int k = 0; k <= m; k++) M[i][i + k] = a[m - k];
    for (int i = 0; i < m; i++) for (int k = 0; k <= n; k++) M[n + i][i + k] = b[n - k];
    // The determinant by rows, remembering the ones of each set of columns
    std::vector<Ex> known_((size_t)1 << size, nullptr);
    const std::function<Ex(int, unsigned)> minor = [&](int row, unsigned used) -> Ex {
        if (row == size) return num(1);
        if (known_[used]) return known_[used];
        List t;
        int sign = 1;
        for (int c = 0; c < size; c++) if (!(used >> c & 1)) { if (!M[row][c]->is(0)) t.push_back(mul({num(sign), M[row][c], minor(row + 1, used | 1u << c)})); sign = -sign; }
        const Ex r = expand(add(t));
        if (sizeOf(r) > 4000) throw AlgebraError("too long");
        return known_[used] = r;
    };
    return minor(0, 0);
}

class System {
public:
    System(const std::string& whole) : whole_(whole) {}
    bool lost = false, periodic = false, onlyReal = false, free = false;
    using Answer = std::map<std::string, Ex>;

    std::vector<Answer> solve(List f, std::vector<std::string> names, int depth = 0) {
        if (depth > 8) { lost = true; return {}; }
        Background::spend(4096);
        List left;
        for (Ex e : f) {
            e = numerator(shorter(e));
            if (isNothingNow(e)) continue;
            if (!hasAny(e, names)) return {};          // 1 = 0
            if (std::find(left.begin(), left.end(), e) == left.end()) left.push_back(e);
        }
        if (left.empty()) { Answer a; for (const std::string& n : names) { a[n] = symbol(n); free = true; } return {a}; }
        // Products: one factor or the other
        for (size_t i = 0; i < left.size(); i++) if (left[i]->form == Form::Product) {
            std::vector<Answer> out;
            for (Ex p : left[i]->args) if (hasAny(p, names)) { List g = left; g[i] = p->form == Form::Power && !hasAny(p->args[1], names) ? p->args[0] : p; join(out, solve(g, names, depth + 1)); }
            return out;
        }
        std::vector<Answer> out;
        if (linear(left, names, out)) return out;
        const auto replace = [&](const std::string& name, const List& values, size_t without) {
            std::vector<std::string> rest;
            for (const std::string& n : names) if (n != name) rest.push_back(n);
            std::vector<Answer> all;
            for (Ex v : values) {
                List g;
                bool possible = true;
                for (size_t i = 0; i < left.size(); i++) if (i != without) try { g.push_back(substitute(left[i], symbol(name), v)); } catch (const AlgebraError&) { possible = false; }
                if (!possible) continue;
                for (Answer a : solve(g, rest, depth + 1)) {
                    Ex w = v;
                    try { for (const auto& [n, value] : a) w = substitute(w, symbol(n), value); a[name] = shorter(w); all.push_back(a); } catch (const AlgebraError&) {}
                }
            }
            return all;
        };
        // An unknown that is alone in some equation: y = x^2 + 1
        for (const bool any : {false, true}) for (size_t i = 0; i < left.size(); i++) for (const std::string& n : names) {
            List c;
            if (!polynomialIn(left[i], n, c) || c.size() != 2 || hasAny(c[1], names) || (!any && !c[1]->isNumber())) continue;
            return replace(n, {shorter(negative(over(c[0], c[1])))}, i);
        }
        // An equation with only one unknown
        for (size_t i = 0; i < left.size(); i++) {
            std::vector<std::string> inside;
            for (const std::string& n : names) if (has(left[i], n)) inside.push_back(n);
            if (inside.size() != 1) continue;
            Finder s(inside[0], whole_);
            const List r = s.roots(left[i]);
            lost = lost || s.lost || !s.numbers.empty(); periodic = periodic || s.periodic; onlyReal = onlyReal || s.onlyReal;
            return replace(inside[0], r, i);
        }
        // Two polynomials without one of the unknowns
        if (left.size() >= 2) for (const std::string& n : names) {
            std::vector<List> c(left.size());
            bool good = true;
            std::vector<size_t> with;
            for (size_t i = 0; i < left.size() && good; i++) { good = polynomialIn(left[i], n, c[i]); if (c[i].size() > 1) with.push_back(i); }
            for (const std::string& o : names) for (Ex e : left) { List p; good = good && polynomialIn(e, o, p); }
            if (!good || with.size() < 2) continue;
            std::sort(with.begin(), with.end(), [&](size_t a, size_t b) { return c[a].size() < c[b].size(); });
            try {
                List g;
                for (size_t i = 0; i < left.size(); i++) if (c[i].size() <= 1) g.push_back(left[i]);
                for (size_t k = 1; k < with.size(); k++) g.push_back(factored(resultant(c[with[0]], c[with[k]]), names));
                std::vector<std::string> rest;
                for (const std::string& o : names) if (o != n) rest.push_back(o);
                const std::vector<Answer> first = solve(g, rest, depth + 1);
                for (const Answer& a : first) {
                    // The unknown that is missing comes from the shortest equation, and all of them decide
                    for (const size_t i : with) {
                        Ex e = left[i];
                        for (const auto& [o, v] : a) e = substitute(e, symbol(o), v);
                        if (isNothing(e)) continue;
                        Finder s(n, whole_);
                        const List r = s.roots(e);
                        lost = lost || s.lost || !s.numbers.empty();
                        for (Ex y : r) { Answer b = a; b[n] = y; bool fit = true; for (Ex z : left) { Ex w = z; for (const auto& [o, v] : b) w = substitute(w, symbol(o), v); fit = fit && isNothing(w); } if (fit) out.push_back(b); }
                        break;
                    }
                }
                return out;
            } catch (const AlgebraError&) { out.clear(); }
        }
        // Any function that can be undone
        for (size_t i = 0; i < left.size(); i++) for (const std::string& n : names) {
            if (!has(left[i], n) || left.size() == 1) continue;
            Finder s(n, whole_);
            const List r = s.roots(left[i]);
            if (r.empty() || s.lost || !s.numbers.empty()) continue;
            periodic = periodic || s.periodic; onlyReal = onlyReal || s.onlyReal;
            return replace(n, r, i);
        }
        if (left.size() == 1 && names.size() > 1) {    // one equation with several: the last unknown is a function of the others
            for (size_t k = names.size(); k-- > 0;) if (has(left[0], names[k])) {
                Finder s(names[k], whole_);
                const List r = s.roots(left[0]);
                if (r.empty() || s.lost) continue;
                periodic = periodic || s.periodic; onlyReal = onlyReal || s.onlyReal;
                return replace(names[k], r, 0);
            }
        }
        lost = true;
        return {};
    }

private:
    const std::string whole_;
    static void join(std::vector<Answer>& a, const std::vector<Answer>& b) { for (const Answer& x : b) if (std::find(a.begin(), a.end(), x) == a.end()) a.push_back(x); }

    // A polynomial of one letter with its factors, so its powers do not grow
    static Ex factored(Ex e, const std::vector<std::string>& names) {
        for (const std::string& n : names) {
            List c;
            if (!has(e, n) || !polynomialIn(e, n, c)) continue;
            std::vector<Rational> p;
            for (Ex k : c) if (k->isNumber()) p.push_back(k->number); else return e;
            List out;
            for (const auto& [f, order] : factorsOf(p)) { List t; for (size_t i = 0; i < f.size(); i++) t.push_back(times(num(f[i]), power(symbol(n), num((int64_t)i)))); out.push_back(add(t)); }
            return out.empty() ? e : mul(out);
        }
        return e;
    }

    // Elimination of Gauss
    bool linear(const List& f, const std::vector<std::string>& names, std::vector<Answer>& out) {
        const size_t n = names.size();
        std::vector<List> rows;
        for (Ex e : f) {
            List row;
            Ex rest = e;
            for (const std::string& name : names) {
                List c;
                if (!polynomialIn(rest, name, c) || c.size() > 2) return false;
                const Ex k = c.size() == 2 ? c[1] : num(0);
                if (hasAny(k, names)) return false;
                row.push_back(k);
                rest = c.empty() ? num(0) : c[0];
            }
            row.push_back(negative(rest));
            rows.push_back(row);
        }
        std::vector<int> where(n, -1);
        size_t r = 0;
        for (size_t c = 0; c < n && r < rows.size(); c++) {
            size_t best = rows.size();
            for (size_t i = r; i < rows.size(); i++) if (!isNothingNow(rows[i][c]) && (best == rows.size() || sizeOf(rows[i][c]) < sizeOf(rows[best][c]))) best = i;
            if (best == rows.size()) continue;
            std::swap(rows[r], rows[best]);
            const Ex p = rows[r][c];
            for (size_t k = 0; k <= n; k++) rows[r][k] = shorter(over(rows[r][k], p));
            for (size_t i = 0; i < rows.size(); i++) if (i != r && !rows[i][c]->is(0)) { const Ex t = rows[i][c]; for (size_t k = 0; k <= n; k++) rows[i][k] = shorter(minus(rows[i][k], times(t, rows[r][k]))); }
            where[c] = (int)r++;
        }
        for (; r < rows.size(); r++) if (!isNothingNow(rows[r][n])) return true;       // no answers
        Answer a;
        for (size_t c = 0; c < n; c++) {
            if (where[c] < 0) { a[names[c]] = symbol(names[c]); free = true; continue; }
            List t{rows[where[c]][n]};
            for (size_t k = c + 1; k < n; k++) if (where[k] < 0) t.push_back(negative(times(rows[where[c]][k], symbol(names[k]))));
            a[names[c]] = shorter(add(t));
        }
        out.push_back(a);
        return true;
    }
};

std::string freeLetter(const List& zeros, const std::vector<std::string>& unknowns) {
    for (const char* n : {"n", "k", "m", "q", "l"}) if (std::none_of(zeros.begin(), zeros.end(), [&](Ex e) { return has(e, n); }) && std::find(unknowns.begin(), unknowns.end(), n) == unknowns.end()) return n;
    return "n_1";
}

} // namespace

Value valueOf(Ex e, const Values& values) {
    try { return compute(toNode(e), values, {}); } catch (const ExpressionError&) { return std::nan(""); }
}

bool polynomialIn(Ex e, const std::string& x, std::vector<Ex>& c) {
    c.clear();
    if (!has(e, x)) { if (!e->is(0)) c.push_back(e); return true; }
    e = expand(e);
    std::vector<std::vector<Ex>> parts;
    for (Ex t : termsOf(e)) {
        int64_t p = 0;
        List rest;
        for (Ex f : partsOfProduct(t)) {
            if (f->form == Form::Symbol && f->name == x) p++;
            else if (f->form == Form::Power && f->args[0]->form == Form::Symbol && f->args[0]->name == x && f->args[1]->isNumber() && f->args[1]->number.integer() && f->args[1]->number.n > 0) p += f->args[1]->number.n;
            else if (has(f, x)) return false;
            else rest.push_back(f);
        }
        if (p > 60) return false;
        if ((size_t)p >= parts.size()) parts.resize(p + 1);
        parts[p].push_back(mul(rest));
    }
    for (const auto& p : parts) c.push_back(add(p));
    while (!c.empty() && isNothing(c.back())) c.pop_back();
    return true;
}

Ex squareRoot(Ex e) {
    if (e->is(0)) return e;
    if (e->isNumber()) {
        if (e->number.n < 0) return nullptr;
        const int64_t a = std::llround(std::sqrt((double)e->number.n)), b = std::llround(std::sqrt((double)e->number.d));
        return a * a == e->number.n && b * b == e->number.d ? num({a, b}) : nullptr;
    }
    if (e->form == Form::Power) return e->args[1]->isNumber() && e->args[1]->number.integer() && e->args[1]->number.n % 2 == 0 ? power(e->args[0], num(e->args[1]->number / Rational(2))) : nullptr;
    if (e->form == Form::Product) { List out; for (Ex f : e->args) { const Ex s = squareRoot(f); if (!s) return nullptr; out.push_back(s); } return mul(out); }
    if (e->form != Form::Sum) return nullptr;
    // 3 + 2 sqrt(2) = (1 + sqrt(2))^2
    std::set<std::string> names = namesOf(e);
    if (names.empty()) {
        if (e->args.size() != 2 || !e->args[0]->isNumber() || e->unit) return nullptr;
        const Ex q = expand(times(e->args[1], e->args[1]));
        if (!q->isNumber() || q->number.n < 0) return nullptr;
        const Rational a = e->args[0]->number;
        const Ex d = squareRoot(num(a * a - q->number));   // sqrt(a + b) = sqrt((a + d)/2) + sqrt((a - d)/2)
        if (!d || a.n < 0) return nullptr;
        const double b = valueOf(e->args[1], {}).re;
        return plus(root(num((a + d->number) / Rational(2))), times(num(b < 0 ? -1 : 1), root(num((a - d->number) / Rational(2)))));
    }
    const std::string v = *names.begin();
    List c;
    if (!polynomialIn(e, v, c) || c.size() % 2 == 0) return nullptr;
    const size_t m = c.size() / 2;
    if (m == 0) return nullptr;
    const Ex top = squareRoot(c.back());
    if (!top) return nullptr;
    List s(m + 1, num(0));
    s[m] = top;
    for (size_t i = 1; i <= m; i++) {
        List t{c[2 * m - i]};
        for (size_t k = 1; k < i; k++) t.push_back(negative(times(s[m - k], s[m - i + k])));
        s[m - i] = shorter(over(add(t), times(num(2), top)));
    }
    List t;
    for (size_t i = 0; i <= m; i++) t.push_back(times(s[i], power(symbol(v), num((int64_t)i))));
    const Ex r = add(t);
    return isNothing(minus(times(r, r), e)) ? r : nullptr;
}

std::vector<C> polynomialRoots(std::vector<C> p) {
    while (!p.empty() && std::abs(p.back()) == 0) p.pop_back();
    std::vector<C> z;
    size_t zeros = 0;
    while (zeros < p.size() && std::abs(p[zeros]) == 0) zeros++;
    p.erase(p.begin(), p.begin() + zeros);
    const int n = (int)p.size() - 1;
    for (size_t i = 0; i < zeros; i++) z.push_back(0);
    if (n < 1) return z;
    // Durand and Kerner, starting on a circle with the size of the roots
    const double size = std::pow(std::abs(p[0] / p[n]), 1.0 / n);
    std::vector<C> r(n);
    for (int i = 0; i < n; i++) r[i] = std::polar(size, 2 * 3.14159265358979 * i / n + 0.4);
    for (int step = 0; step < 2000; step++) {
        double change = 0;
        for (int i = 0; i < n; i++) {
            C v = p[n], d = p[n];
            for (int k = n - 1; k >= 0; k--) v = v * r[i] + p[k];
            for (int k = 0; k < n; k++) if (k != i) d *= r[i] - r[k];
            if (std::abs(d) == 0) { r[i] += C(1e-6, 1e-6) * size; change = 1; continue; }
            const C move = v / d;
            r[i] -= move; change = std::max(change, std::abs(move) / (1e-300 + std::abs(r[i])));
        }
        if (change < 1e-15) break;
    }
    bool real = true;
    for (const C& c : p) real = real && c.imag() == 0;
    for (C& c : r) {
        if (std::fabs(c.imag()) < 1e-10 * std::abs(c) && real) c = c.real();
        if (std::fabs(c.real()) < 1e-10 * std::abs(c) && real) c = C(0, c.imag());
    }
    std::sort(r.begin(), r.end(), [](const C& a, const C& b) { const bool ra = a.imag() == 0, rb = b.imag() == 0; return ra != rb ? ra : std::fabs(a.real() - b.real()) > 1e-9 ? a.real() < b.real() : a.imag() > b.imag(); });
    z.insert(z.end(), r.begin(), r.end());
    return z;
}

std::vector<Ex> exactRoots(Ex f, const std::string& x, bool& all) {
    const std::string whole = freeLetter({f}, {x});
    Finder s(x, whole);
    List out;
    for (Ex r : s.roots(f)) if (fits({f}, {x}, {r}, whole)) out.push_back(r);
    all = !s.lost && s.numbers.empty() && !s.onlyReal && !s.periodic;
    return out;
}

Solved solveEquations(const std::vector<Ex>& zeros, const std::vector<std::string>& unknowns) {
    Solved out;
    out.whole = freeLetter(zeros, unknowns);
    const auto letters = [&] { std::set<std::string> v; for (Ex z : zeros) { const auto n = namesOf(z); v.insert(n.begin(), n.end()); } for (const std::string& u : unknowns) v.erase(u); return v; }();
    const bool numeric = known(letters);
    bool lost = false, onlyReal = false, periodic = false;
    const auto put = [&](List a) {
        // A long formula whose value is 2 is 2, when it is exactly an answer
        for (size_t i = 0; i < a.size(); i++) if (sizeOf(a[i]) > 4 && !has(a[i], out.whole) && namesOf(a[i]).empty()) {
            const Value v = valueOf(a[i], {});
            for (int d = 1; d <= 12 && std::fabs(v.im) < 1e-12; d++) if (std::fabs(v.re * d - std::round(v.re * d)) < 1e-11 * (1 + std::fabs(v.re)) && std::fabs(v.re) < 1e6) {
                List b = a;
                b[i] = num({std::llround(v.re * d), d});
                bool same = true;
                try { for (Ex z : zeros) { for (size_t k = 0; k < b.size(); k++) z = substitute(z, symbol(unknowns[k]), b[k]); same = same && expand(z)->is(0); } } catch (const AlgebraError&) { same = false; }
                if (same) a = b;
                break;
            }
        }
        if (!fits(zeros, unknowns, a, out.whole)) return;
        // Two ways to write the same one
        for (const Solved::Answer& o : out.answers) if (!o.exact.empty()) { bool same = true; for (size_t i = 0; i < a.size(); i++) same = same && isNothing(minus(o.exact[i], a[i])); if (same) return; }
        out.answers.push_back({a, {}});
    };
    std::vector<std::string> notes;
    if (unknowns.size() == 1 && zeros.size() == 1) {
        Finder s(unknowns[0], out.whole);
        const List r = s.roots(zeros[0]);
        if (s.always) { out.always = true; out.whole.clear(); return out; }
        for (Ex a : r) put({a});
        for (const Value& v : s.numbers) out.answers.push_back({{}, {v}});
        lost = s.lost; onlyReal = s.onlyReal; periodic = s.periodic; notes = s.notes;
        if (!s.numbers.empty()) notes.insert(notes.begin(), "These have no short formula, so they were found with numbers");
    } else {
        System s(out.whole);
        for (const auto& a : s.solve(zeros, unknowns)) {
            List v;
            for (const std::string& n : unknowns) v.push_back(a.count(n) ? a.at(n) : symbol(n));
            put(v);
        }
        lost = s.lost; onlyReal = s.onlyReal; periodic = s.periodic;
        if (s.free && !out.answers.empty()) {
            std::string which;
            const List& a = out.answers[0].exact;
            for (size_t i = 0; i < unknowns.size(); i++) if (a[i] == symbol(unknowns[i])) which += (which.empty() ? "" : " and ") + unknowns[i];
            if (!which.empty()) notes.push_back("There are not enough equations: " + which + " can have any value");
        }
    }
    // The real ones first, from the smallest to the largest
    std::stable_sort(out.answers.begin(), out.answers.end(), [&](const Solved::Answer& a, const Solved::Answer& b) {
        const auto v = [&](const Solved::Answer& o) { return o.exact.empty() ? o.numbers[0] : valueOf(o.exact[0], place(namesOf(o.exact[0]), 0, "")); };
        if (!numeric && !(a.exact.empty() && b.exact.empty()) && !letters.empty()) return false;
        if (periodic) return false;
        const Value x = v(a), y = v(b);
        const bool rx = std::fabs(x.im) < 1e-12, ry = std::fabs(y.im) < 1e-12;
        return rx != ry ? rx : std::fabs(x.re - y.re) > 1e-9 ? x.re < y.re : x.im > y.im;
    });
    if (lost && out.answers.empty()) {
        if (!numeric) {
            std::string which;
            for (const std::string& n : letters) if (!valuesNow().count(n)) which += (which.empty() ? "" : ", ") + n;
            throw ExpressionError("No formula was found for this equation. With a value for " + which + " its answers can be found with numbers");
        }
        for (const std::string& n : letters) onlyNow(n);
        bool more = false;
        if (unknowns.size() == 1 && zeros.size() == 1) for (const double r : search(zeros[0], unknowns[0], valuesNow(), more)) out.answers.push_back({{}, {Value(r)}});
        else for (const auto& p : searchMany(zeros, unknowns, valuesNow())) { Solved::Answer a; for (const double v : p) a.numbers.push_back(v); out.answers.push_back(a); }
        out.all = false;
        notes = {out.answers.empty() ? "No formula was found, and no real answer was found with numbers" : more ? "No formula was found. These are the nearest to 0, found with numbers. There are others" : "No formula was found. These were found with numbers, and there could be others"};
    } else if (lost) { out.all = false; notes.push_back("There could be others"); }
    if (!periodic || std::none_of(out.answers.begin(), out.answers.end(), [&](const auto& a) { return std::any_of(a.exact.begin(), a.exact.end(), [&](Ex e) { return has(e, out.whole); }); })) out.whole.clear();
    if (!out.whole.empty()) notes.insert(notes.begin(), out.whole + " is any whole number: 0, 1, -1, 2...");
    else if (onlyReal && !lost) notes.push_back(out.answers.empty() ? "There is no real answer" : "Only the real answers");
    if (out.answers.empty() && notes.empty()) notes.push_back("There is no answer");
    for (const std::string& n : notes) out.note += (out.note.empty() ? "" : ". ") + n;
    return out;
}

Ranges solveInequality(const std::vector<Ex>& conditions, const std::string& x) {
    Ranges out;
    std::set<std::string> letters;
    for (Ex c : conditions) { const auto n = namesOf(c); letters.insert(n.begin(), n.end()); }
    letters.erase(x);
    std::string which;
    for (const std::string& n : letters) if (!valuesNow().count(n)) which += (which.empty() ? "" : ", ") + n;
    if (!which.empty()) throw ExpressionError("An inequality needs a value for " + which + ", to know the order of its ends");
    out.whole = freeLetter(conditions, {x});
    // Where something can change: both sides are equal, a denominator is 0, or a root or a logarithm begins
    List ends;
    bool periodic = false, lost = false;
    std::vector<double> places;
    const auto zerosOf = [&](Ex f) {
        if (!has(f, x)) return;
        Finder s(x, out.whole);
        for (Ex r : s.roots(f)) if (fits({f}, {x}, {r}, out.whole)) ends.push_back(r);
        for (const Value& v : s.numbers) if (v.im == 0) places.push_back(v.re);
        periodic = periodic || s.periodic;
        if (s.lost) { bool more = false; for (const double r : search(f, x, valuesNow(), more)) places.push_back(r); lost = true; }
    };
    const std::function<void(Ex)> inside = [&](Ex e) {
        if (!has(e, x)) return;
        if (e->form == Form::Power && has(e->args[0], x) && e->args[1]->isNumber() && (e->args[1]->number.n < 0 || !e->args[1]->number.integer())) zerosOf(e->args[0]);
        if (e->isCall("ln") || e->isCall("sign") || e->isCall("step")) zerosOf(e->args[0]);
        if (e->isCall("tan")) zerosOf(call("cos", {e->args[0]}));
        if (e->isCall("asin") || e->isCall("acos")) { zerosOf(minus(e->args[0], num(1))); zerosOf(plus(e->args[0], num(1))); }
        for (Ex a : e->args) inside(a);
    };
    const std::function<void(Ex)> read = [&](Ex c) {
        if (c->form != Form::Compare) throw ExpressionError("solve needs an equation or an inequality");
        if (c->op == '&') { read(c->args[0]); read(c->args[1]); return; }
        const Ex f = minus(c->args[0], c->args[1]);
        zerosOf(f); inside(f);
    };
    for (Ex c : conditions) read(c);
    // With waves, everything repeats after a period
    double period = 0;
    Ex turn = nullptr;
    if (periodic) {
        const Ex n = symbol(out.whole);
        List flat;
        for (Ex e : ends) {
            const Ex step = has(e, out.whole) ? shorter(minus(substitute(e, n, num(1)), substitute(e, n, num(0)))) : nullptr;
            if (!step) { turn = nullptr; break; }
            const double p = std::fabs(valueOf(step, valuesNow()).re);
            if (!turn || p > period * (1 + 1e-9)) { const Ex longer = signOf(step) < 0 ? negative(step) : step; if (turn && std::fabs(p / period - std::round(p / period)) > 1e-9) { turn = nullptr; break; } turn = longer; period = p; }
        }
        if (!turn || !places.empty()) throw ExpressionError("This inequality mixes waves with other things, and its ranges do not repeat. Draw both sides to see them");
        // Where a cosine is 0 repeats after half of its period, and its sign does not
        const auto test = [&](double at) { bool yes = true; const std::function<bool(Ex)> sign = [&](Ex c) -> bool { if (c->op == '&') return sign(c->args[0]) && sign(c->args[1]); Values v = valuesNow(); v[x] = at; const Value a = valueOf(c->args[0], v), b = valueOf(c->args[1], v); return finite(a) && finite(b) && (c->op == '<' || c->op == 'L' ? a.re < b.re : a.re > b.re); }; for (Ex c : conditions) yes = yes && sign(c); return yes; };
        for (int tries = 0; tries < 4; tries++) {
            bool same = true;
            for (int i = 0; i < 60; i++) { const double at = period * (0.0137 + 0.0731 * i); same = same && test(at) == test(at + period); }
            if (same) break;
            period *= 2; turn = times(num(2), turn);
        }
        for (Ex e : ends) for (int k = -12; k <= 12; k++) { const Ex a = substitute(e, n, num(k)); const double v = valueOf(a, valuesNow()).re; if (v > -1e-9 * period && v < period * (1 - 1e-9)) flat.push_back(a); }
        ends = flat;
    }
    std::vector<std::pair<double, Ex>> marks;
    const auto mark = [&](double v, Ex e) { if (std::isfinite(v) && std::none_of(marks.begin(), marks.end(), [&](const auto& m) { return std::fabs(m.first - v) < 1e-9 * (1 + std::fabs(v)); })) marks.push_back({v, e}); };
    for (Ex e : ends) { const Value v = valueOf(e, valuesNow()); if (std::fabs(v.im) < 1e-10 * (1 + std::fabs(v.re))) mark(v.re, e); }
    for (const double v : places) mark(v, number(v));
    std::sort(marks.begin(), marks.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    const std::function<bool(Ex, double, Ex)> holds = [&](Ex c, double at, Ex exact) -> bool {
        if (c->op == '&') return holds(c->args[0], at, exact) && holds(c->args[1], at, exact);
        Values v = valuesNow();
        v[x] = at;
        const Value a = valueOf(c->args[0], v), b = valueOf(c->args[1], v);
        if (exact && std::max(std::fabs(a.re), std::fabs(b.re)) > 1e14) return false;     // tan(pi/2)
        if (!finite(a) || !finite(b) || std::fabs(a.im) > 1e-7 * (1 + std::fabs(a.re)) || std::fabs(b.im) > 1e-7 * (1 + std::fabs(b.re))) return false;
        const double d = a.re - b.re, small = exact ? 1e-7 * (1 + std::fabs(a.re) + std::fabs(b.re)) : 0;
        if (std::fabs(d) <= small && exact) return c->op == 'L' || c->op == 'G' || c->op == '=';
        return c->op == '<' || c->op == 'L' ? d < 0 : c->op == '>' || c->op == 'G' ? d > 0 : d == 0;
    };
    const auto all = [&](double at, Ex exact) { return std::all_of(conditions.begin(), conditions.end(), [&](Ex c) { return holds(c, at, exact); }); };
    const auto between = [&](double a, double b) {     // most of some places inside
        int yes = 0;
        for (const double t : {0.21, 0.5, 0.83}) yes += all(a + (b - a) * t, nullptr);
        return yes >= 2;
    };
    const auto close = [&](Ranges::Range r) { if (!out.ranges.empty() && out.ranges.back().high && r.low && out.ranges.back().high == r.low && (out.ranges.back().withHigh || r.withLow)) { out.ranges.back().high = r.high; out.ranges.back().withHigh = r.withHigh; } else out.ranges.push_back(r); };
    if (periodic) {
        const size_t n = marks.size();
        for (size_t i = 0; i < n; i++) {
            const bool last = i + 1 == n;
            const double to = last ? marks[0].first + period : marks[i + 1].first;
            const Ex next = last ? plus(marks[0].second, turn) : marks[i + 1].second;
            const bool here = all(marks[i].first, marks[i].second);
            if (between(marks[i].first, to)) close({marks[i].second, next, here, all(to, next)});
            else if (here && !(i && between(marks[i - 1].first, marks[i].first)) && !(i == 0 && between(marks[n - 1].first - period, marks[0].first))) close({marks[i].second, marks[i].second, true, true});
        }
        // The last one can continue in the first one
        if (out.ranges.size() > 1 && isNothing(minus(out.ranges.back().high, plus(out.ranges[0].low, turn))) && (out.ranges.back().withHigh || out.ranges[0].withLow)) {
            out.ranges[0].low = shorter(minus(out.ranges.back().low, turn)); out.ranges[0].withLow = out.ranges.back().withLow; out.ranges.pop_back();
        }
        if (n && out.ranges.size() == 1 && isNothing(minus(out.ranges[0].high, plus(out.ranges[0].low, turn))) && out.ranges[0].withLow) { out.ranges = {{}}; out.whole.clear(); }
        const Ex more = times(turn, symbol(out.whole.empty() ? "n" : out.whole));
        for (Ranges::Range& r : out.ranges) if (r.low && valueOf(r.low, valuesNow()).re > 0.5001 * period) { const Ex back = turn; if (r.low) r.low = shorter(minus(r.low, back)); if (r.high) r.high = shorter(minus(r.high, back)); }
        if (!out.whole.empty()) for (Ranges::Range& r : out.ranges) { if (r.low) r.low = plus(r.low, more); if (r.high) r.high = plus(r.high, more); }
        if (n == 0) { out.whole.clear(); if (between(0, 1)) out.ranges = {{}}; }
    } else {
        out.whole.clear();
        const size_t n = marks.size();
        for (size_t i = 0; i <= n; i++) {
            const double a = i ? marks[i - 1].first : n ? marks[0].first - 2 - std::fabs(marks[0].first) : -1.7, b = i < n ? marks[i].first : n ? marks[n - 1].first + 2 + std::fabs(marks[n - 1].first) : 1.9;
            const bool here = i && all(marks[i - 1].first, marks[i - 1].second);
            if (between(a, b)) close({i ? marks[i - 1].second : nullptr, i < n ? marks[i].second : nullptr, here, i < n && all(marks[i].first, marks[i].second)});
            else if (here && !(!out.ranges.empty() && out.ranges.back().high == marks[i - 1].second)) close({marks[i - 1].second, marks[i - 1].second, true, true});
        }
    }
    if (out.ranges.empty()) { out.note = "It is never true"; out.whole.clear(); }
    else if (out.ranges.size() == 1 && !out.ranges[0].low && !out.ranges[0].high) out.note = "It is always true";
    if (!out.whole.empty()) out.note = out.whole + " is any whole number: 0, 1, -1, 2...";
    if (lost) out.note += std::string(out.note.empty() ? "" : ". ") + "The ends were found with numbers, and there could be others";
    for (const std::string& n : letters) onlyNow(n);
    return out;
}
