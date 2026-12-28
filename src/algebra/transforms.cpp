// The tables and the rules of the transforms, the residues, and the inverses with numbers. See transforms.h
#include "algebra/transforms.h"
#include "algebra/impulses.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <complex>
#include <map>
#include <numeric>
#include <set>

// In symbolic.cpp
void partsOf(Ex e, Ex& real, Ex& imaginary);
Ex exponentialsOf(Ex e, const std::function<bool(Ex)>& which);
Ex wavesOf(Ex e);                                                 // products of sines and cosines as a sum
Ex integralOf(Ex body, const std::string& x, Ex first, Ex last);  // or null. Without limits when first is null
std::vector<std::pair<std::vector<Rational>, int>> factorsOf(std::vector<Rational> p);    // and how many times

namespace {

using List = std::vector<Ex>;
const int MOST = 12;                                   // degree of a polynomial, and order of a pole

List termsOf(Ex e) { return e->form == Form::Sum ? e->args : List{e}; }
List partsOfProduct(Ex e) { return e->form == Form::Product ? e->args : List{e}; }
bool isPower(Ex e, Ex base) { return e == base || (e->form == Form::Power && e->args[0] == base); }
bool contains(Ex e, const std::function<bool(Ex)>& which) { return which(e) || std::any_of(e->args.begin(), e->args.end(), [&](Ex a) { return contains(a, which); }); }

std::set<std::string> namesOf(Ex e) { std::set<std::string> n; collectVariables(toNode(e), n); return n; }
// With the values of the sliders, and other ones for the rest of the names
Value valueOf(Ex e, int which = 0, const std::string& name = "", Value at = 0) {
    Values v = valuesNow();
    double next = 0.83 + 0.37 * which;
    for (const std::string& n : namesOf(e)) if (!v.count(n)) { v[n] = next; next = std::fmod(next * 1.618 + 0.3, 2) + 0.4; }
    if (!name.empty()) v[name] = at;
    try { return compute(toNode(e), v, {}); } catch (const ExpressionError&) { return std::nan(""); }
}
double sizeOfValue(const Value& v) { return std::hypot(v.re, v.im); }
bool isNothing(Ex e) {
    if (e->is(0)) return true;
    if (e->isNumber() || e->form == Form::Symbol) return false;
    if (expand(e)->is(0)) return true;
    // With sliders, the answer is only for the values that they have now
    if (!e->unit) { bool some = false, all = true; for (const std::string& n : namesOf(e)) { some = true; all = all && valuesNow().count(n) > 0; } if (some && all) return signOf(e) == 0 && std::fabs(valueOf(e).re) < 1e-11; }
    return sizeOfValue(valueOf(e, 0)) < 1e-11 && sizeOfValue(valueOf(e, 1)) < 1e-11 && sizeOfValue(valueOf(e, 2)) < 1e-11;
}
Ex shorterOf(Ex a, Ex b) { return sizeOf(b) < sizeOf(a) ? b : a; }
Ex neat(Ex e) { return shorterOf(e, expand(e)); }

// True when it is a number with the values that the sliders have now. Then the answer is only for these values
bool onlyFor(Ex e) {
    const std::set<std::string> names = namesOf(e);
    for (const std::string& n : names) { const auto it = valuesNow().find(n); if (it == valuesNow().end() || it->second.im != 0) return false; }
    if (contains(e, [](Ex a) { return a->form == Form::Unit; })) return false;
    for (const std::string& n : names) onlyNow(n);
    return true;
}

bool lineOf(Ex u, const std::string& x, Ex& slope, Ex& start) {       // slope x + start
    // The derivative of floor(x) is 0 in most places, but it is not a constant
    if (contains(u, [&](Ex e) { return (e->isCall("floor") || e->isCall("ceil") || e->isCall("round") || e->isCall("mod") || e->isCall("sign") || e->isCall("step") || e->isCall("rect") || e->form == Form::Choose) && has(e, x); })) return false;
    slope = expand(differentiate(u, x));
    if (has(slope, x) || slope->is(0)) return false;
    start = expand(substitute(u, symbol(x), num(0)));
    return true;
}

// The coefficients of a polynomial of x, from the constant
bool polynomialOf(Ex e, const std::string& x, List& out) {
    out.clear();
    e = expand(e);
    const Ex X = symbol(x);
    for (Ex t : termsOf(e)) {
        size_t n = 0;
        List c;
        for (Ex f : partsOfProduct(t)) {
            if (f == X) { n++; continue; }
            if (isPower(f, X)) { const Ex p = f->args[1]; if (!p->isNumber() || !p->number.integer() || p->number.n < 0 || p->number.n > MOST) return false; n += (size_t)p->number.n; continue; }
            if (has(f, x)) return false;
            c.push_back(f);
        }
        if (n > (size_t)MOST) return false;
        if (out.size() <= n) out.resize(n + 1, num(0));
        out[n] = plus(out[n], mul(c));
    }
    while (!out.empty() && isNothing(out.back())) out.pop_back();
    return true;
}
Ex fromCoefficients(const List& c, Ex X) { List t; for (size_t i = 0; i < c.size(); i++) t.push_back(times(c[i], power(X, num((int64_t)i)))); return add(t); }

// ------------------------------------------------------------------ Poles

// A complex number as two real expressions, so its square roots stay out of the way
struct Pair { Ex re, im; };
Pair operator+(const Pair& a, const Pair& b) { return {expand(plus(a.re, b.re)), expand(plus(a.im, b.im))}; }
Pair operator-(const Pair& a, const Pair& b) { return {expand(minus(a.re, b.re)), expand(minus(a.im, b.im))}; }
Pair operator*(const Pair& a, const Pair& b) {
    if (a.im->is(0) && b.im->is(0)) return {expand(times(a.re, b.re)), a.im};
    return {expand(minus(times(a.re, b.re), times(a.im, b.im))), expand(plus(times(a.re, b.im), times(a.im, b.re)))};
}
Pair operator/(const Pair& a, const Pair& b) {
    if (b.im->is(0)) return {neat(over(a.re, b.re)), neat(over(a.im, b.re))};
    const Ex d = expand(plus(times(b.re, b.re), times(b.im, b.im)));
    const Pair n = a * Pair{b.re, negative(b.im)};
    return {neat(over(n.re, d)), neat(over(n.im, d))};
}
Pair real(Ex e) { return {e, num(0)}; }

struct Pole { Pair place; int order = 1; bool both = false; };        // both: also its conjugate, with im > 0

// A root with 12 decimals. All of them have the same denominator, so their sums stay small
Rational fractionOf(double v) {
    int64_t d = 1000000000000;
    while (std::fabs(v) * (double)d > 1e17 && d > 1) d /= 10;
    return Rational(std::llround(v * (double)d), d);
}
std::vector<std::complex<double>> rootsOf(const std::vector<std::complex<double>>& c) {
    using C = std::complex<double>;
    const size_t n = c.size() - 1;
    std::vector<C> z(n);
    double size = 0;
    for (size_t i = 0; i < n; i++) size = std::max(size, std::pow(std::abs(c[i] / c[n]), 1.0 / (double)(n - i)));
    for (size_t i = 0; i < n; i++) z[i] = std::polar(size, 0.7 + 6.283185307 * (double)i / (double)n);
    for (int step = 0; step < 1000; step++) {
        double change = 0;
        for (size_t i = 0; i < n; i++) {
            C v = c[n], d = c[n];
            for (size_t k = n; k-- > 0;) v = v * z[i] + c[k];
            for (size_t k = 0; k < n; k++) if (k != i) d *= z[i] - z[k];
            if (d == C(0)) continue;
            const C move = v / d;
            z[i] -= move; change = std::max(change, std::abs(move) / (1e-3 + std::abs(z[i])));
        }
        if (change < 1e-15) break;
    }
    return z;
}

// The zeros of a polynomial. False when they are not known. rounded: some have only 12 digits
bool zerosOf(const List& c, std::vector<Pole>& out, bool& rounded) {
    const Ex zero = num(0);
    const size_t n = c.size() - 1;
    if (n < 1) return true;
    if (n == 1) { out.push_back({real(neat(negative(over(c[0], c[1])))), 1, false}); return true; }
    std::vector<Rational> numbers;
    for (Ex e : c) if (e->isNumber()) numbers.push_back(e->number);
    if (n == 2) {
        const Ex half = neat(over(c[1], times(num(-2), c[2])));
        const Ex d = expand(minus(times(half, half), over(c[0], c[2])));       // (z - half)^2 = d
        if (isNothing(d)) { out.push_back({real(half), 2, false}); return true; }
        if (contains(d, [](Ex e) { return e->form == Form::Unit; })) return false;
        bool open = false;
        for (const std::string& name : namesOf(d)) open = open || !valuesNow().count(name);
        const Ex joined = shorterOf(d, together(d));
        if (open ? signOf(d) < 0 || namesOf(d).size() > 1 : signOf(d) < 0) { out.push_back({{half, root(negative(d))}, 1, true}); return true; }
        const Ex r = root(joined);
        for (const int s : {1, -1}) out.push_back({real(expand(plus(half, times(num(s), r)))), 1, false});
        return true;
    }
    if (c[0]->is(0)) {                                 // z^n a(z)
        List rest = c;
        int order = 0;
        while (rest[0]->is(0)) { rest.erase(rest.begin()); order++; }
        out.push_back({real(zero), order, false});
        return zerosOf(rest, out, rounded);
    }
    if (numbers.size() == c.size()) {
        const auto factors = factorsOf(numbers);
        if (factors.size() == 1 && factors[0].second == 1 && factors[0].first.size() == c.size()) {
            std::vector<std::complex<double>> values;
            for (const Rational& r : numbers) values.push_back(r.value());
            for (const auto& z : rootsOf(values)) {
                if (z.imag() < -1e-12 * std::abs(z)) continue;
                const bool both = z.imag() > 1e-12 * std::abs(z);
                out.push_back({{num(fractionOf(z.real())), num(both ? fractionOf(z.imag()) : Rational(0))}, 1, both});
            }
            rounded = true;
            return true;
        }
        for (const auto& [factor, order] : factors) {
            List own;
            for (const Rational& r : factor) own.push_back(num(r));
            std::vector<Pole> some;
            if (!zerosOf(own, some, rounded)) return false;
            for (Pole p : some) { p.order *= order; out.push_back(p); }
        }
        return true;
    }
    const auto withNumbers = [&] {                     // the roots for the values that the sliders have now
        std::vector<std::complex<double>> values;
        for (Ex e : c) {
            if (!onlyFor(e)) return false;
            const Value v = valueOf(e);
            if (v.im != 0 || !std::isfinite(v.re)) return false;
            values.push_back(v.re);
        }
        if (values.back() == 0.0) return false;
        // z = scale u, so the coefficients have a similar size
        const double scale = std::pow(std::abs(values[0] / values.back()), 1.0 / n);
        if (!(scale > 0) || !std::isfinite(scale)) return false;
        for (size_t i = 0; i < values.size(); i++) values[i] *= std::pow(scale, (double)i - (double)n) / values.back().real();
        const auto roots = rootsOf(values);
        for (size_t i = 0; i < roots.size(); i++) for (size_t k = 0; k < i; k++) if (std::abs(roots[i] - roots[k]) < 1e-4 * (std::abs(roots[i]) + std::abs(roots[k]))) return false;
        for (const auto& u : roots) {
            const std::complex<double> z = u * scale;
            if (z.imag() < -1e-10 * std::abs(z)) continue;
            const bool both = z.imag() > 1e-10 * std::abs(z);
            out.push_back({{num(fractionOf(z.real())), num(both ? fractionOf(z.imag()) : Rational(0))}, 1, both});
        }
        return rounded = true;
    };
    bool even = true;                                  // a z^4 + b z^2 + c, or (z^2 + a)^2
    for (size_t i = 1; i <= n; i += 2) even = even && isNothing(c[i]);
    if (even && n == 4) {
        std::vector<Pole> squares;
        if (!zerosOf({c[0], c[2], c[4]}, squares, rounded)) return false;
        for (const Pole& p : squares) {
            if (p.both) return false;
            const int s = signOf(p.place.re);
            if (!s) return false;
            if (s < 0) out.push_back({{zero, root(negative(p.place.re))}, p.order, true});
            else for (const int k : {1, -1}) out.push_back({real(times(num(k), root(p.place.re))), p.order, false});
        }
        return true;
    }
    return withNumbers();
}

void join(std::vector<Pole>& all, const Pole& p) {
    for (Pole& q : all) if (q.both == p.both && isNothing(minus(q.place.re, p.place.re)) && isNothing(minus(q.place.im, p.place.im))) { q.order += p.order; return; }
    all.push_back(p);
}

// numerator / denominators, where each denominator is a polynomial with an exponent
struct Fraction { List top; std::vector<std::pair<List, int>> below; };
bool fractionFrom(Ex term, const std::string& x, Fraction& out) {
    List up;
    out.below.clear();
    for (Ex f : partsOfProduct(term)) {
        if (f->form == Form::Power && has(f, x) && f->args[1]->isNumber() && f->args[1]->number.integer() && f->args[1]->number.n < 0) {
            List c;
            if (f->args[1]->number.n < -MOST || !polynomialOf(f->args[0], x, c) || c.empty()) return false;
            out.below.push_back({c, (int)-f->args[1]->number.n});
        } else up.push_back(f);
    }
    return polynomialOf(mul(up), x, out.top);
}

// The sum of the residues of fraction * e^(z t), as a function of t. entire has the part without poles, a polynomial
struct Expansion { Ex value; List entire; bool rounded = false; std::vector<std::pair<Pole, Ex>> parts; };
bool residuesOf(const Fraction& f, Ex T, Expansion& out) {
    std::vector<Pole> poles;
    Ex lead = num(1);
    size_t degree = 0;
    for (const auto& [c, order] : f.below) {
        std::vector<Pole> own;
        if (!zerosOf(c, own, out.rounded)) return false;
        for (Pole p : own) { p.order *= order; join(poles, p); }
        lead = times(lead, power(c.back(), num(order)));
        degree += (c.size() - 1) * (size_t)order;
    }
    lead = expand(lead);
    List top = f.top;
    out.entire.clear();
    if (top.size() > degree) {                         // first a division of polynomials
        List all{lead};
        const Ex X = symbol("z'");
        Ex product = num(1);
        for (const auto& [c, order] : f.below) product = times(product, power(fromCoefficients(c, X), num(order)));
        if (!polynomialOf(product, "z'", all)) return false;
        out.entire.assign(top.size() - degree, num(0));
        for (size_t i = out.entire.size(); i-- > 0;) {
            const Ex q = out.entire[i] = neat(over(top[i + degree], all[degree]));
            for (size_t k = 0; k <= degree; k++) top[i + k] = expand(minus(top[i + k], times(q, all[k])));
        }
        top.resize(degree);
        while (!top.empty() && isNothing(top.back())) top.pop_back();
    }
    List total;
    out.parts.clear();
    for (const Pole& p : poles) {
        if (top.empty()) break;
        const size_t m = (size_t)p.order;
        if (m > (size_t)MOST) return false;
        const auto addPart = [&](size_t k, Ex a, Ex b) {        // c/h^i gives c t^(i - 1)/(i - 1)!
            const int64_t i = (int64_t)(m - k);
            const Ex grows = exponential(times(p.place.re, T)), angle = times(p.place.im, T);
            const Ex size = mul({power(T, num(i - 1)), power(call("fact", {num(i - 1)}), num(-1)), grows});
            if (!p.both) total.push_back(times(size, plus(a, times(unitJ(), b))));
            else total.push_back(mul({num(2), size, minus(times(a, call("cos", {angle})), times(b, call("sin", {angle})))}));
            out.parts.push_back({p, total.back()});
        };
        if (out.rounded) {                             // with decimals
            using C = std::complex<double>;
            const auto number = [](Ex e) { const Value v = valueOf(e); return C(v.re, v.im); };
            if (std::any_of(top.begin(), top.end(), [](Ex e) { return !onlyFor(e); }) || !onlyFor(lead)) return false;
            const auto multiplied = [&](const std::vector<C>& a, C c) { std::vector<C> r(m); for (size_t i = 0; i < m; i++) r[i] = a[i] * c + (i ? a[i - 1] : C(0)); return r; };
            const auto placeOf = [&](const Pole& q) { return C(number(q.place.re).real(), number(q.place.im).real()); };
            std::vector<C> above(m), below(m), r(m);
            for (size_t i = top.size(); i-- > 0;) { above = multiplied(above, placeOf(p)); above[0] += number(top[i]); }
            below[0] = number(lead);
            for (const Pole& q : poles) for (const bool conjugate : {false, true}) {
                if ((conjugate && !q.both) || (&q == &p && !conjugate)) continue;
                for (int i = 0; i < q.order; i++) below = multiplied(below, placeOf(p) - (conjugate ? std::conj(placeOf(q)) : placeOf(q)));
            }
            for (size_t k = 0; k < m; k++) {
                C v = above[k];
                for (size_t i = 1; i <= k; i++) v -= below[i] * r[k - i];
                r[k] = v / below[0];
                addPart(k, num(fractionOf(r[k].real())), num(p.both ? fractionOf(r[k].imag()) : Rational(0)));
            }
            continue;
        }
        // Series in h = z - place of the numerator and of the rest of the denominator
        const auto multiplied = [&](std::vector<Pair> a, const Pair& c, bool both) {        // by h + c, or by h + c itself
            std::vector<Pair> r(m, real(num(0)));
            for (size_t i = 0; i < m; i++) { r[i] = a[i] * c; if (both && i) r[i] = r[i] + a[i - 1]; }
            return r;
        };
        std::vector<Pair> above(m, real(num(0))), below(m, real(num(0))), r(m);
        for (size_t i = top.size(); i-- > 0;) { above = multiplied(above, p.place, true); above[0] = above[0] + real(top[i]); }
        below[0] = real(lead);
        for (const Pole& q : poles) for (const bool conjugate : {false, true}) {
            if ((conjugate && !q.both) || (&q == &p && !conjugate)) continue;
            const Pair place = conjugate ? Pair{q.place.re, negative(q.place.im)} : q.place;
            for (int i = 0; i < q.order; i++) below = multiplied(below, p.place - place, true);
        }
        for (size_t k = 0; k < m; k++) {
            Pair v = above[k];
            for (size_t i = 1; i <= k; i++) v = v - below[i] * r[k - i];
            r[k] = v / below[0];
            if (sizeOf(r[k].re) + sizeOf(r[k].im) > 4000) return false;
        }
        for (size_t k = 0; k < m; k++) addPart(k, r[k].re, r[k].im);
    }
    out.value = add(total);
    return true;
}

// ------------------------------------------------------------------ Laplace

class Laplace {
public:
    // Of f(t), as a function of s. Null when some part has no formula
    Ex forward(Ex f, const std::string& t, Ex s) {
        t_ = t; T_ = symbol(t);
        const Ex S = symbol("s'");
        Ex r = nullptr;
        try {
            // The deltas go first
            const Sifted sifted = sift(times(f, exponential(negative(times(S, T_)))), t_, num(0), infinity(), valuesNow());
            Ex rest = f, value = num(0);
            if (sifted.found) { rest = impulsesOf(f, t_).rest; value = sifted.value; }
            r = plus(value, rest->is(0) ? rest : of(opened(rest), S));
        } catch (const AlgebraError&) {}
        if (!r || r->form == Form::Undefined) r = plain(f, S);
        return substitute(neat(r), S, s);
    }

    Ex inverse(Ex F, const std::string& s, Ex t);

private:
    std::string t_;
    Ex T_ = nullptr;
    int depth_ = 0;
    bool in(Ex e) const { return has(e, t_); }
    // The integral itself, for the numbers
    Ex plain(Ex f, Ex S) const { return loopOf('S', t_, num(0), infinity(), times(f, exponential(negative(times(S, T_))))); }

    // Conditions, signs and absolute values of a line as steps
    Ex opened(Ex e) {
        if (!in(e)) return e;
        if (e->form == Form::Choose) {
            const Ex when = indicator(e->args[0]);
            if (!when) return e;
            const Ex yes = opened(e->args[1]), no = e->args[2]->form == Form::Undefined ? num(0) : opened(e->args[2]);
            return plus(times(when, minus(yes, no)), no);
        }
        if (e->form == Form::Loop) return e;
        const Ex r = rebuild(e, [&](Ex a) { return opened(a); });
        Ex a, b;
        if (r->form != Form::Call) return r;
        if (r->isCall("rect")) return minus(call("step", {plus(r->args[0], num({1, 2}))}), call("step", {minus(r->args[0], num({1, 2}))}));
        if ((r->isCall("sign") || r->isCall("abs")) && lineOf(r->args[0], t_, a, b)) {
            const Ex sign = minus(times(num(2), call("step", {r->args[0]})), num(1));
            return r->isCall("sign") ? sign : times(r->args[0], sign);
        }
        if (r->isCall("floor") && lineOf(r->args[0], t_, a, b)) return minus(r->args[0], call("mod", {r->args[0], num(1)}));
        if (r->isCall("ceil") && lineOf(r->args[0], t_, a, b)) return plus(r->args[0], call("mod", {negative(r->args[0]), num(1)}));
        return r;
    }
    Ex indicator(Ex c) const {
        if (c->form != Form::Compare) return nullptr;
        if (c->op == '&') { const Ex a = indicator(c->args[0]), b = indicator(c->args[1]); return a && b ? times(a, b) : nullptr; }
        if (c->op == '=') return num(0);
        const bool less = c->op == '<' || c->op == 'L';
        const Ex u = expand(less ? minus(c->args[1], c->args[0]) : minus(c->args[0], c->args[1]));
        Ex a, b;
        return lineOf(u, t_, a, b) ? call("step", {u}) : nullptr;
    }

    Ex of(Ex f, Ex S) {
        struct Level { int& n; ~Level() { n--; } } level{depth_};
        if (++depth_ > 14) throw AlgebraError("too long");
        if (f->form == Form::Undefined) throw AlgebraError("undefined");
        if (f->is(0)) return f;
        if (!in(f)) return over(f, S);
        const auto wave = [&](Ex e) { return (e->isCall("sin") || e->isCall("cos")) && in(e); };
        const std::function<Ex(Ex)> real = [&](Ex e) -> Ex {                // cosh(u) = (e^u + e^(-u))/2
            e = rebuild(e, real);
            if (!e->isCall("sinh") && !e->isCall("cosh")) return e;
            const Ex grows = exponential(e->args[0]), falls = exponential(negative(e->args[0]));
            return times(num({1, 2}), e->isCall("sinh") ? minus(grows, falls) : plus(grows, falls));
        };
        Ex open = expand(real(f));
        int waves = 0;
        for (Ex t : termsOf(open)) { int here = 0; for (Ex p : partsOfProduct(t)) if (wave(p->form == Form::Power ? p->args[0] : p)) here += p->form == Form::Power ? 2 : 1; waves = std::max(waves, here); }
        if (waves > 1) open = expand(wavesOf(open));
        List divided, total;                           // the ones with 1/t only have a transform together
        for (Ex t : termsOf(open)) {
            bool below = false;
            for (Ex p : partsOfProduct(t)) below = below || (p->form == Form::Power && p->args[0] == T_ && p->args[1]->isNumber() && p->args[1]->number.value() <= -1);
            if (below) divided.push_back(t); else total.push_back(term(t, S));
        }
        if (!divided.empty()) { const Ex r = overTime(divided, S); total.push_back(r ? r : plain(add(divided), S)); }
        return add(total);
    }

    // The place where step(u) changes, and if it is 1 after it
    bool stepAt(Ex u, Ex& place, bool& after) const {
        Ex a, b;
        if (!lineOf(u, t_, a, b)) return false;
        const int s = signOf(a);
        if (!s) return false;
        after = s > 0;
        place = neat(negative(over(b, a)));
        return true;
    }

    Ex term(Ex f, Ex S) {
        List constant, others;
        Ex exponent = num(0), jump = nullptr;
        Rational n = 0;
        for (Ex p : partsOfProduct(f)) {
            const Ex b = p->form == Form::Power ? p->args[0] : p;
            if (!in(p)) constant.push_back(p);
            else if (p == T_) n = n + Rational(1);
            else if (isPower(p, T_) && p->args[1]->isNumber()) n = n + p->args[1]->number;
            else if (p->form == Form::Power && !in(b)) { Ex a, c; const Ex u = b == constantE() ? p->args[1] : times(ln(b), p->args[1]); if (lineOf(u, t_, a, c)) exponent = plus(exponent, u); else others.push_back(p); }
            else if (!jump && b->isCall("step") && (p == b || p->args[1]->number.n > 0)) jump = b;
            else others.push_back(p);
        }
        const Ex c = mul(constant);
        const auto rest = [&] { return mul({power(T_, num(n)), exponential(exponent), mul(others)}); };
        if (jump) {
            Ex place;
            bool after = true;
            if (stepAt(jump->args[0], place, after)) {
                const int s = place->is(0) ? 0 : signOf(place);
                const Ex g = rest();
                if (s <= 0) return after ? times(c, of(g, S)) : num(0);
                // int_a^infty g(t) e^(-st) dt = e^(-as) L[g(t + a)]
                const Ex late = mul({c, exponential(negative(times(place, S))), of(opened(substitute(g, T_, plus(T_, place))), S)});
                return after ? late : minus(times(c, of(g, S)), late);
            }
            others.push_back(jump);
        }
        Ex slope, start;
        if (!exponent->is(0) && lineOf(exponent, t_, slope, start)) {      // e^(at) moves s
            const Ex U = symbol("u'" + std::to_string(depth_));
            const Ex g = of(mul({power(T_, num(n)), mul(others)}), U);
            return mul({c, exponential(start), substitute(g, U, minus(S, slope))});
        }
        if (others.empty()) {                          // t^n
            if (!(n.value() > -1)) throw AlgebraError("no transform");
            return mul({c, factorial(n), power(S, num(-n - Rational(1)))});
        }
        const Ex g = others[0];
        Ex w, phase;
        if (others.size() == 1 && !n.integer() && n.value() > -1 && (g->isCall("sin") || g->isCall("cos")) && lineOf(g->args[0], t_, w, phase)) {
            // The parts of n!/(s - jw)^(n + 1), written so they are also right to the left of the singularities
            const Ex above = num(n + Rational(1)), angle = plus(times(above, call("atan", {over(w, S)})), phase);
            return mul({c, factorial(n), power(S, negative(above)), power(plus(num(1), over(times(w, w), times(S, S))), num((n + Rational(1)) * Rational(-1, 2))), call(g->name, {angle})});
        }
        if (others.size() == 1 && n.integer() && n.n >= 0 && n.n <= MOST) {
            if ((g->isCall("sin") || g->isCall("cos")) && lineOf(g->args[0], t_, w, phase)) {
                // n!/(s - jw)^(n + 1), whose parts are the ones of the cosine and the sine
                Pair up = real(num(1));
                for (int64_t i = 0; i <= n.n; i++) up = up * Pair{S, w};
                const Ex size = power(plus(times(S, S), expand(times(w, w))), num(-n.n - 1)), co = call("cos", {phase}), si = call("sin", {phase});
                const Ex top = g->isCall("sin") ? plus(times(up.im, co), times(up.re, si)) : minus(times(up.re, co), times(up.im, si));
                return mul({c, call("fact", {num(n)}), expand(top), size});
            }
            if (const Ex known = table(g, S)) {
                Ex r = known;
                for (int64_t i = 0; i < n.n; i++) r = negative(differentiate(r, S->name));       // t f(t) is -F'(s)
                return times(c, r);
            }
            if (n.n > 0) if (const Ex r = periodic(g, S)) { Ex d = r; for (int64_t i = 0; i < n.n; i++) d = negative(differentiate(d, S->name)); return times(c, d); }
        }
        const Ex whole = mul({power(T_, num(n)), mul(others)});
        if (const Ex r = periodic(whole, S)) return times(c, r);
        if (contains(whole, [&](Ex e) { return e->isCall("floor") || e->isCall("mod") || e->isCall("round"); })) return times(c, plain(whole, S));
        Ex r = nullptr;
        try { r = integralOf(times(whole, exponential(negative(times(S, T_)))), t_, num(0), infinity()); } catch (const AlgebraError&) {} catch (const ExpressionError&) {}
        while (r && r->form == Form::Choose) r = r->args[1];                // the formula also has a value where the integral has none
        return times(c, r ? r : plain(whole, S));
    }

    static Ex factorial(Rational n) {
        if (n.integer()) return call("fact", {num(n)});
        if (n.d != 2 || n.value() > 12) return call("fact", {num(n)});
        Ex r = root(constantPi());                     // (-1/2)! = sqrt(pi)
        for (Rational k(1, 2); k.value() < n.value() + 0.5; k = k + Rational(1)) r = times(r, num(k));
        return r;
    }

    // Functions with a transform of their own
    Ex table(Ex g, Ex S) {
        Ex a, b;
        const Ex one = num(1);
        if (g->form == Form::Loop && g->op == 'S' && g->args[0]->is(0) && g->args[1] == T_) {        // a convolution, or an integral until t
            const Ex tau = symbol(g->name), other = symbol("r'");
            List first, second;
            const Ex moved = expand(substitute(g->args[2], T_, plus(tau, other)));        // t - tau is other
            List sum;
            for (Ex t : termsOf(moved)) {
                first.clear(); second.clear();
                for (Ex p : partsOfProduct(t)) {
                    List pieces{p};                    // e^(a + b) is e^a e^b
                    if (p->form == Form::Power && !has(p->args[0], g->name) && !has(p->args[0], "r'")) { pieces.clear(); for (Ex u : termsOf(expand(p->args[1]))) pieces.push_back(power(p->args[0], u)); }
                    for (Ex q : pieces) {
                        if (has(q, g->name) && has(q, "r'")) return nullptr;
                        (has(q, "r'") ? second : first).push_back(q);
                    }
                }
                sum.push_back(times(of(opened(substitute(mul(first), tau, T_)), S), of(opened(substitute(mul(second), other, T_)), S)));
            }
            return add(sum);
        }
        if (g->form == Form::Loop && g->op == '+' && !in(g->args[0]) && !in(g->args[1])) return loopOf('+', g->name, g->args[0], g->args[1], of(opened(g->args[2]), S));
        if (g->form == Form::Loop) return nullptr;
        if (g->isCall("besselJ") && g->args[0]->isNumber() && g->args[0]->number.integer() && g->args[0]->number.n >= 0 && lineOf(g->args[1], t_, a, b) && b->is(0)) {
            const Ex r = root(plus(times(S, S), expand(times(a, a))));
            return over(power(over(minus(r, S), a), g->args[0]), r);
        }
        if (g->isCall("erf") && lineOf(g->args[0], t_, a, b) && b->is(0) && signOf(a) > 0)
            return over(call("erfcx", {over(S, times(num(2), a))}), S);
        if (g->isCall("erf") && g->args[0]->form == Form::Power && g->args[0]->args[1] == num({1, 2}) && lineOf(g->args[0]->args[0], t_, a, b) && b->is(0)) return over(root(a), times(S, root(plus(S, a))));
        if (g->isCall("erf") && expand(over(g->args[0], root(T_))) && !has(expand(over(g->args[0], root(T_))), t_)) {
            const Ex k = expand(over(g->args[0], root(T_))), k2 = expand(times(k, k));
            return over(k, times(S, root(plus(S, k2))));
        }
        if (g->isCall("Si") && lineOf(g->args[0], t_, a, b) && b->is(0)) return over(minus(over(constantPi(), num(2)), call("atan", {over(S, a)})), S);
        return nullptr;
    }

    // (c1 e^(at) + c2 cos(wt) + ...)/t. Each part alone has no transform, but together their logarithms do
    Ex overTime(const List& list, Ex S) {
        List total, constants;
        for (Ex t : list) {
            const Ex g = expand(times(t, T_));         // without the 1/t
            for (Ex p : termsOf(expand(wavesOf(g)))) {
                List c;
                Ex exponent = num(0), wave = nullptr, w, phase, slope = num(0), start = num(0);
                for (Ex f : partsOfProduct(p)) {
                    if (!in(f)) c.push_back(f);
                    else if (f->form == Form::Power && f->args[0] == constantE()) exponent = plus(exponent, f->args[1]);
                    else if (!wave && (f->isCall("sin") || f->isCall("cos"))) wave = f;
                    else return nullptr;
                }
                if (!exponent->is(0) && !lineOf(exponent, t_, slope, start)) return nullptr;
                const Ex k = times(mul(c), exponential(start)), U = minus(S, slope);
                if (!wave) { total.push_back(negative(times(k, ln(U)))); constants.push_back(k); continue; }
                if (!lineOf(wave->args[0], t_, w, phase) || !phase->is(0)) return nullptr;
                if (wave->isCall("sin")) total.push_back(times(k, minus(over(constantPi(), num(2)), call("atan", {over(U, w)}))));
                else { total.push_back(mul({num({-1, 2}), k, ln(plus(times(U, U), expand(times(w, w))))})); constants.push_back(k); }
            }
        }
        return isNothing(add(constants)) ? add(total) : nullptr;
    }

    // One period of f, divided by 1 - e^(-sT)
    Ex periodic(Ex f, Ex S) {
        List candidates;
        std::function<void(Ex)> look = [&](Ex e) {
            Ex a, b;
            if ((e->isCall("sin") || e->isCall("cos")) && lineOf(e->args[0], t_, a, b)) for (const int k : {1, 2}) candidates.push_back(over(times(num(k), constantPi()), a));
            if (e->isCall("mod") && !in(e->args[1]) && lineOf(e->args[0], t_, a, b)) candidates.push_back(over(e->args[1], a));
            for (Ex x : e->args) if (in(x)) look(x);
        };
        look(f);
        if (candidates.size() > 1) for (size_t i = 0, n = candidates.size(); i < n; i++) for (const int k : {2, 3, 4, 6}) candidates.push_back(times(num(k), candidates[i]));
        for (Ex period : candidates) {
            if (signOf(period) < 0) period = negative(period);
            const double size = valueOf(period).re;
            bool good = size > 0;
            for (int i = 0; i < 12 && good; i++) {
                const double at = size * (0.0713 + 0.2381 * i);
                const Value p = valueOf(f, 0, t_, at), q = valueOf(f, 0, t_, at + size);
                good = std::fabs(p.re - q.re) < 1e-9 * (1 + std::fabs(p.re)) && std::fabs(p.im - q.im) < 1e-9 * (1 + std::fabs(p.im));
            }
            if (!good) continue;
            // In the first period mod(t, period) is t, and the rest is f(t) step(t) - f(t + period) step(t)
            bool only = true;
            Ex a, b;
            const std::function<Ex(Ex)> once = [&](Ex e) -> Ex {
                if (e->isCall("mod") && lineOf(e->args[0], t_, a, b)) { if (b->is(0) && signOf(a) > 0 && isNothing(minus(over(e->args[1], a), period))) return e->args[0]; only = false; }
                return rebuild(e, once);
            };
            const Ex first = once(f);
            if (only && !contains(first, [&](Ex e) { return (e->isCall("floor") || e->isCall("mod") || e->isCall("sin") || e->isCall("cos")) && in(e); })) try {
                const Ex F = minus(of(expand(opened(first)), S), times(exponential(negative(times(S, period))), of(expand(opened(substitute(first, T_, plus(T_, period)))), S)));
                if (!contains(F, [](Ex e) { return e->form == Form::Loop; })) return over(neat(F), minus(num(1), exponential(negative(times(S, period)))));
            } catch (const AlgebraError&) {}
            const Ex body = times(f, exponential(negative(times(S, T_))));
            Ex r = nullptr;
            try { r = integralOf(body, t_, num(0), period); } catch (const AlgebraError&) {} catch (const ExpressionError&) {}
            if (!r) r = loopOf('S', t_, num(0), period, body);
            return over(neat(r), minus(num(1), exponential(negative(times(S, period)))));
        }
        return nullptr;
    }

    // For the inverse: f(t) of a part without delays, or null
    Ex original(Ex F, const std::string& s, Ex T);
    Ex known(Ex term, const std::string& s, Ex T);
};

// Of one term with roots or exponentials of roots
Ex Laplace::known(Ex term, const std::string& s, Ex T) {
    const Ex S = symbol(s), one = num(1);
    List constant, others;
    Rational n = 0;                                    // s^n
    for (Ex p : partsOfProduct(term)) {
        if (!has(p, s)) constant.push_back(p);
        else if (p == S) n = n + Rational(1);
        else if (isPower(p, S) && p->args[1]->isNumber()) n = n + p->args[1]->number;
        else others.push_back(p);
    }
    const Ex c = mul(constant);
    // The integral of a transform without a formula: it already has the function inside
    if (others.size() == 1 && n == Rational(0) && others[0]->form == Form::Loop && others[0]->op == 'S' && others[0]->args[0]->is(0) && others[0]->args[1] == infinity()) {
        const Ex tau = symbol(others[0]->name), f = neat(expand(times(others[0]->args[2], exponential(times(S, tau)))));
        if (!has(f, s)) return times(c, substitute(f, tau, T));
    }
    if (others.empty()) return n.value() < 0 ? mul({c, power(T, num(-n - Rational(1))), power(factorial(-n - Rational(1)), num(-1))}) : nullptr;
    // (s + a) everywhere is e^(-at) with s
    for (Ex p : others) {
        if (p->form != Form::Power || p->args[1]->isNumber() == false || p->args[1]->number.integer()) continue;
        List q;
        if (!polynomialOf(p->args[0], s, q)) continue;
        if (q.size() == 2 && n == Rational(0) && !q[0]->is(0)) {
            const Ex a = neat(over(q[0], q[1])), moved = neat(substitute(mul(others), S, minus(S, a)));
            if (partsOfProduct(moved).size() <= others.size() + 1) if (const Ex r = known(moved, s, T)) return mul({c, exponential(negative(times(a, T))), r});
        }
        if (others.size() != 1) continue;
        if (q.size() == 2 && n == Rational(-1) && p->args[1]->number == Rational(-1, 2) && signOf(over(q[0], q[1])) > 0) {        // 1/(s sqrt(s + a))
            const Ex a = neat(over(q[0], q[1]));
            return mul({c, power(q[1], num({-1, 2})), power(a, num({-1, 2})), call("erf", {root(times(a, T))})});
        }
        if (q.size() == 3 && (n == Rational(0) || (n == Rational(1) && q[1]->is(0)))) {      // sqrt(s^2 + a^2), from the functions of Bessel
            const Ex half = neat(over(q[1], times(num(2), q[2]))), w2 = expand(minus(over(q[0], q[2]), times(half, half)));
            if (signOf(w2) <= 0) continue;
            const Ex w = root(w2), out = mul({c, power(q[2], p->args[1]), exponential(negative(times(half, T)))});
            if (n == Rational(0) && p->args[1]->number == Rational(-1, 2)) return times(out, call("besselJ", {num(0), times(w, T)}));
            if (p->args[1]->number == Rational(-3, 2)) return n == Rational(0) ? mul({out, T, call("besselJ", {one, times(w, T)}), power(w, num(-1))}) : mul({out, T, call("besselJ", {num(0), times(w, T)})});
        }
    }
    // e^(-k sqrt(s)), the diffusion of heat
    if (others.size() == 1 && others[0]->form == Form::Power && others[0]->args[0] == constantE()) {
        const Ex k = neat(negative(over(others[0]->args[1], root(S))));
        if (has(k, s) || signOf(k) <= 0) return nullptr;
        const Ex bell = exponential(negative(over(times(k, k), times(num(4), T))));
        if (n == Rational(0)) return mul({c, k, bell, over(one, times(num(2), root(constantPi()))), power(T, num({-3, 2}))});
        if (n == Rational(-1, 2)) return mul({c, bell, power(times(constantPi(), T), num({-1, 2}))});
        if (n == Rational(-1)) return times(c, minus(one, call("erf", {over(k, times(num(2), root(T)))})));
    }
    return nullptr;
}

Ex Laplace::original(Ex F, const std::string& s, Ex T) {
    struct Level { int& n; ~Level() { n--; } } level{depth_};
    if (++depth_ > 14) return nullptr;
    // The terms with the same denominator go together
    std::vector<std::pair<Ex, List>> groups;
    List total, odd;
    for (Ex t : termsOf(expand(F))) {
        Fraction f;
        if (!fractionFrom(t, s, f)) { odd.push_back(t); continue; }
        List below, top;
        for (Ex p : partsOfProduct(t)) (p->form == Form::Power && has(p, s) && p->args[1]->number.n < 0 ? below : top).push_back(p);
        const Ex d = mul(below);
        const auto it = std::find_if(groups.begin(), groups.end(), [&](const auto& g) { return g.first == d; });
        if (it == groups.end()) groups.push_back({d, {mul(top)}}); else it->second.push_back(mul(top));
    }
    List high;                                         // polynomial parts of all of them
    for (const auto& [below, top] : groups) {
        Fraction f;
        Expansion r;
        if (!fractionFrom(below, s, f) || !polynomialOf(add(top), s, f.top) || !residuesOf(f, T, r)) return nullptr;
        total.push_back(r.value);
        if (high.size() < r.entire.size()) high.resize(r.entire.size(), num(0));
        for (size_t i = 0; i < r.entire.size(); i++) high[i] = expand(plus(high[i], r.entire[i]));
    }
    for (size_t i = 1; i < high.size(); i++) if (!isNothing(high[i])) throw ExpressionError("This inverse transform has the derivative of a delta, which is not available");
    if (!high.empty() && !isNothing(high[0])) total.push_back(times(high[0], call("dirac", {T})));
    if (odd.empty()) return add(total);
    const auto grows = [&](Ex e) { return contains(e, [&](Ex a) { return (a->isCall("ln") || a->isCall("atan")) && has(a, s); }); };
    List slow;
    for (Ex t : odd) {
        if (grows(t)) { slow.push_back(t); continue; }
        const Ex r = known(t, s, T);
        if (!r) return nullptr;
        total.push_back(r);
    }
    if (!slow.empty()) {                               // the derivative of a logarithm is a fraction: f(t) = -L^(-1)[F'(s)]/t
        const Ex all = add(slow), slope = expand(differentiate(all, s));
        if (grows(slope) || sizeOfValue(valueOf(all, 0, s, 1e9)) > 1e-6) return nullptr;
        const Ex r = original(slope, s, T);
        if (!r || contains(r, [](Ex e) { return e->isCall("dirac"); })) return nullptr;
        total.push_back(negative(over(r, T)));
    }
    return add(total);
}

Ex Laplace::inverse(Ex F, const std::string& s, Ex target) {
    const Ex S = symbol(s), T = symbol("t'"), one = num(1);
    if (F->form == Form::Undefined) return F;
    // The hyperbolic functions as delays
    const std::function<Ex(Ex)> delays = [&](Ex e) -> Ex {
        e = rebuild(e, delays);
        if (e->form == Form::Power && e->args[0]->isCall("tanh") && has(e, s) && e->args[1]->isNumber() && e->args[1]->number.integer()) return power(delays(e->args[0]), e->args[1]);
        if (e->form != Form::Call || !has(e, s) || (e->name != "sinh" && e->name != "cosh" && e->name != "tanh")) return e;
        const Ex u = e->args[0], small = exponential(times(num(-2), u));
        if (e->name == "tanh") return over(minus(one, small), plus(one, small));
        return mul({num({1, 2}), exponential(u), e->name == "sinh" ? minus(one, small) : plus(one, small)});
    };
    Ex value = nullptr;
    try {
        std::map<Ex, List> late;                       // F(s) = sum of e^(-as) G(s)
        struct Echo { Ex delay, factor; };             // 1/(1 - r e^(-as)) = sum of r^n e^(-nas)
        List total;
        const Ex moved = expand(delays(F));
        for (Ex t : termsOf(moved)) {
            Ex delay = num(0);
            List rest;
            std::vector<Echo> echoes;
            for (Ex p : partsOfProduct(t)) {
                Ex a, b;
                if (p->form == Form::Power && p->args[0] == constantE() && lineOf(p->args[1], s, a, b) && !a->unit) { delay = minus(delay, a); rest.push_back(exponential(b)); continue; }
                if (p->form == Form::Power && p->args[1]->is(-1) && p->args[0]->form == Form::Sum && p->args[0]->args.size() == 2) {
                    Ex still = nullptr, wave = nullptr;
                    for (Ex q : p->args[0]->args) (has(q, s) ? wave : still) = q;
                    if (wave && still) {
                        List size;
                        Ex exponent = nullptr;
                        for (Ex q : partsOfProduct(wave)) { if (q->form == Form::Power && q->args[0] == constantE() && has(q, s)) exponent = q->args[1]; else size.push_back(q); }
                        if (exponent && !has(mul(size), s) && lineOf(exponent, s, a, b) && b->is(0) && signOf(a)) {
                            Ex k = mul(size);
                            if (signOf(a) > 0) { std::swap(k, still); rest.push_back(exponential(negative(times(a, S)))); delay = plus(delay, a); rest.pop_back(); a = negative(a); }
                            rest.push_back(power(still, num(-1)));
                            echoes.push_back({negative(a), neat(negative(over(k, still)))});
                            continue;
                        }
                    }
                }
                rest.push_back(p);
            }
            delay = expand(delay);
            if (echoes.empty()) { late[delay].push_back(mul(rest)); continue; }
            if (echoes.size() > 1 || (!delay->is(0) && signOf(delay) < 0)) return loopOf('T', s, target, target, F);
            const Ex g = original(mul(rest), s, T);
            if (!g) return loopOf('T', s, target, target, F);
            const Ex index = symbol("n"), since = minus(T, delay);
            if (contains(g, [](Ex e) { return e->isCall("dirac"); })) {
                total.push_back(loopOf('+', "n", num(0), num(100), times(power(echoes[0].factor, index), substitute(g, T, minus(since, times(index, echoes[0].delay))))));
                continue;
            }
            const Ex sum = loopOf('+', "n", num(0), call("floor", {neat(over(since, echoes[0].delay))}), times(power(echoes[0].factor, index), substitute(g, T, minus(since, times(index, echoes[0].delay)))));
            total.push_back(times(sum, call("step", {since})));
        }
        // By size, so the answer does not depend on the memory
        std::vector<std::pair<Ex, List>> ordered(late.begin(), late.end());
        std::sort(ordered.begin(), ordered.end(), [](const auto& a, const auto& b) { return a.first->id < b.first->id; });
        for (const auto& [delay, parts] : ordered) {
            if (!delay->is(0) && signOf(delay) < 0) throw ExpressionError("This has no inverse transform: e^(as) with a > 0 is a time before 0");
            const Ex G = add(parts), since = expand(minus(T, delay));
            if (G->is(0)) continue;
            Ex g = original(G, s, T);
            if (!g) { total.push_back(loopOf('T', s, since, since, G)); continue; }
            g = neat(g);
            const Ex shifted = substitute(g, T, since);
            if (!contains(g, [](Ex e) { return e->isCall("dirac"); })) { total.push_back(times(shifted, call("step", {since}))); continue; }
            const Impulses p = impulsesOf(g, T->name);
            total.push_back(times(substitute(p.rest, T, since), call("step", {since})));
            for (const Impulse& i : p.list) total.push_back(times(i.weight, call("dirac", {since})));
        }
        value = add(total);
    } catch (const AlgebraError&) {}
    if (!value) return loopOf('T', s, target, target, F);
    return substitute(value, T, target);
}

// ------------------------------------------------------------------ Fourier

// c t^(-n) e^(jat), whose transform is a power with a sign. This gives the ones of sin(t)^3/t^3 and similar ones
Ex pulses(Ex f, const std::string& t, Ex W) {
    const Ex T = symbol(t);
    List total;
    for (Ex p : termsOf(expand(exponentialsOf(expand(f), [&](Ex u) { return has(u, t); })))) {
        List c;
        Ex exponent = num(0);
        int64_t n = 0;
        for (Ex q : partsOfProduct(p)) {
            if (!has(q, t)) c.push_back(q);
            else if (isPower(q, T)) { const Ex k = q == T ? num(1) : q->args[1]; if (!k->isNumber() || !k->number.integer()) return nullptr; n -= k->number.n; }
            else if (q->form == Form::Power && q->args[0] == constantE()) exponent = plus(exponent, q->args[1]);
            else return nullptr;
        }
        Ex slope = num(0), start = num(0);
        if (!exponent->is(0) && !lineOf(exponent, t, slope, start)) return nullptr;
        const Ex a = expand(over(slope, unitJ()));
        if (a->unit || n < 0 || n > MOST) return nullptr;
        const Ex u = expand(minus(W, a)), k = times(mul(c), exponential(start));
        if (n == 0) { total.push_back(mul({num(2), constantPi(), k, call("dirac", {u})})); continue; }
        total.push_back(mul({k, negative(times(unitJ(), constantPi())), power(times(negative(unitJ()), u), num(n - 1)), power(call("fact", {num(n - 1)}), num(-1)), call("sign", {u})}));
    }
    // With a division by 0 that stays, the integral does not exist
    const Value near = valueOf(f, 0, t, 1e-3), nearer = valueOf(f, 0, t, 1e-4);
    if (!(sizeOfValue(nearer) < 5 * sizeOfValue(near) + 1)) return nullptr;
    return add(total);
}

// F(w) = G(jw), a fraction as the ones of a circuit: the poles of G at the left are for t > 0, and the ones at the right for t < 0
Ex circuit(Ex F, const std::string& w, Ex T) {
    if (!contains(F, [](Ex e) { return e->form == Form::Unit; })) return nullptr;
    const Ex s = symbol("s'"), zero = num(0), one = num(1);
    std::map<Ex, List> late;
    for (Ex t : termsOf(expand(substitute(F, symbol(w), negative(times(unitJ(), s)))))) {
        Ex delay = zero;
        List rest;
        for (Ex p : partsOfProduct(t)) {
            Ex a, b;
            if (p->form == Form::Power && p->args[0] == constantE() && lineOf(p->args[1], "s'", a, b) && !a->unit) { delay = minus(delay, a); rest.push_back(exponential(b)); }
            else rest.push_back(p);
        }
        late[expand(delay)].push_back(mul(rest));
    }
    List total;
    for (const auto& [delay, parts] : late) for (Ex t : parts) {
        const Ex since = expand(minus(T, delay));
        Fraction f;
        Expansion r;
        if (!fractionFrom(t, "s'", f) || !residuesOf(f, since, r)) return nullptr;
        for (size_t i = 1; i < r.entire.size(); i++) if (!isNothing(r.entire[i])) return nullptr;
        if (!r.entire.empty()) total.push_back(times(r.entire[0], call("dirac", {since})));
        for (const auto& [pole, value] : r.parts) {
            Ex across = pole.place.re, up;
            if (across->unit) partsOf(expand(pole.place.re), across, up);
            const int side = isNothing(across) ? 0 : signOf(across);
            if (!side && !isNothing(across)) return nullptr;
            if (isNothing(value)) continue;
            if (!side && pole.order > 1) return nullptr;
            total.push_back(side < 0 ? times(value, call("step", {since})) : side > 0 ? negative(times(value, call("step", {negative(since)}))) : mul({num({1, 2}), value, call("sign", {since})}));
        }
    }
    return add(total);
}

Ex fourier(Ex f, const std::string& t, Ex target, bool back) {
    const Ex T = symbol(t), W = symbol("w'"), size = back ? over(num(1), times(num(2), constantPi())) : num(1);
    const Ex body = times(f, exponential(mul({num(back ? 1 : -1), unitJ(), W, T})));
    const auto one = [&](Ex g) -> Ex {
        Ex r = nullptr;
        // n > 2 is the case that the integrals do not know
        const bool power_ = contains(g, [&](Ex e) { return e->form == Form::Power && e->args[0] == T && e->args[1]->isNumber() && e->args[1]->number.n < 0; });
        if (power_) { try { r = pulses(g, t, back ? negative(W) : W); } catch (const AlgebraError&) { r = nullptr; } }
        if (r) return r;
        try { r = integralOf(times(g, exponential(mul({num(back ? 1 : -1), unitJ(), W, T}))), t, negative(infinity()), infinity()); }
        catch (const AlgebraError&) { r = nullptr; } catch (const ExpressionError&) { if (hasImpulses(g, t)) throw; }
        if (r) return r;
        // t g(t) is j G'(w)
        const Ex less = expand(over(g, T));
        if (!contains(less, [&](Ex e) { return isPower(e, T) && e != T && e->args[1]->isNumber() && e->args[1]->number.n < 0; }) && has(g, t) && sizeOf(less) < sizeOf(g)) {
            try {
                Ex G = integralOf(times(less, exponential(mul({num(back ? 1 : -1), unitJ(), W, T}))), t, negative(infinity()), infinity());
                if (G && !hasImpulses(G, "w'")) return mul({num(back ? -1 : 1), unitJ(), differentiateJumps(G, "w'")});
            } catch (const AlgebraError&) {} catch (const ExpressionError&) {}
        }
        return nullptr;
    };
    Ex r = nullptr;
    if (back) try { r = circuit(f, t, W); } catch (const AlgebraError&) { r = nullptr; }
    if (r) return substitute(neat(r), W, target);
    r = one(f);
    if (!r) {                                          // term by term, when all of them have one
        const Ex open = expand(f);
        List total;
        for (Ex p : termsOf(open)) { const Ex q = open->form == Form::Sum ? one(p) : nullptr; if (!q) { total.clear(); break; } total.push_back(q); }
        if (!total.empty()) r = add(total);
    }
    if (!r) r = loopOf('S', t, negative(infinity()), infinity(), body);
    return substitute(neat(times(size, r)), W, target);
}

// ------------------------------------------------------------------ Residues

// c[0] h^low + c[1] h^(low + 1) + ..., where h = z - a
struct Series { int low = 0; List c; };

class Laurent {
public:
    Laurent(const std::string& z, Ex place, size_t count) : z_(z), place_(place), count_(count) {}
    // Throws AlgebraError when it is not a series of this kind, such as e^(1/z)
    Ex residue(Ex f) {
        Series s = of(f);
        const int i = -1 - s.low;
        if (i >= (int)s.c.size()) throw AlgebraError("more terms");
        return i < 0 ? num(0) : s.c[(size_t)i];
    }

private:
    std::string z_;
    Ex place_;
    size_t count_;

    Series trimmed(Series s) const {
        while (!s.c.empty() && isNothing(s.c[0])) { s.c.erase(s.c.begin()); s.low++; }
        return s;
    }
    Series added(const Series& a, const Series& b) const {
        if (a.c.empty() && a.low > 1000) return b;
        if (b.c.empty() && b.low > 1000) return a;
        Series r;
        r.low = std::min(a.low, b.low);
        const int end = std::min(a.low + (int)a.c.size(), b.low + (int)b.c.size());
        for (int i = r.low; i < end; i++) {
            Ex v = num(0);
            for (const Series* s : {&a, &b}) if (i >= s->low) v = plus(v, s->c[(size_t)(i - s->low)]);
            r.c.push_back(neat(v));
        }
        return r;
    }
    Series multiplied(const Series& a, const Series& b) const {
        Series r;
        r.low = a.low + b.low;
        for (size_t k = 0; k < std::min(a.c.size(), b.c.size()); k++) { List t; for (size_t i = 0; i <= k; i++) t.push_back(times(a.c[i], b.c[k - i])); r.c.push_back(neat(add(t))); }
        return r;
    }
    // A power of a series, with r a_0 k r_k = sum of (r i - (k - i)) a_i r_(k - i)
    Series raised(Series a, Rational n) const {
        a = trimmed(a);
        if (a.c.empty()) throw AlgebraError("0 to a power");
        const Rational low = n * Rational(a.low);
        if (!low.integer()) throw AlgebraError("branch");
        Series r;
        r.low = (int)low.n;
        r.c.push_back(power(a.c[0], num(n)));
        for (size_t k = 1; k < a.c.size(); k++) {
            List t;
            for (size_t i = 1; i <= k; i++) t.push_back(mul({num(n * Rational((int64_t)i) - Rational((int64_t)(k - i))), a.c[i], r.c[k - i]}));
            r.c.push_back(neat(over(neat(add(t)), times(num((int64_t)k), a.c[0]))));
        }
        return r;
    }
    List whole(const Series& s) const {                // from h^0
        if (s.low < 0) throw AlgebraError("essential");
        List c((size_t)std::min<int>(s.low, (int)count_), num(0));
        for (Ex e : s.c) if (c.size() < count_) c.push_back(e);
        return c;
    }
    Series exponentialOf(const Series& s) const {
        const List u = whole(trimmed(s));
        Series r;
        if (u.empty()) throw AlgebraError("more terms");
        r.c.push_back(exponential(u[0]));
        for (size_t k = 1; k < u.size(); k++) { List t; for (size_t i = 1; i <= k; i++) t.push_back(mul({num((int64_t)i), u[i], r.c[k - i]})); r.c.push_back(neat(over(add(t), num((int64_t)k)))); }
        return r;
    }
    // sin and cos, or sinh and cosh
    std::pair<Series, Series> waves(const Series& s, bool hyperbolic) const {
        const List u = whole(trimmed(s));
        Series a, b;
        if (u.empty()) throw AlgebraError("more terms");
        a.c.push_back(call(hyperbolic ? "sinh" : "sin", {u[0]})); b.c.push_back(call(hyperbolic ? "cosh" : "cos", {u[0]}));
        for (size_t k = 1; k < u.size(); k++) {
            List p, q;
            for (size_t i = 1; i <= k; i++) { p.push_back(mul({num((int64_t)i), u[i], b.c[k - i]})); q.push_back(mul({num((int64_t)i), u[i], a.c[k - i]})); }
            a.c.push_back(neat(over(add(p), num((int64_t)k)))); b.c.push_back(neat(over(add(q), num(hyperbolic ? (int64_t)k : -(int64_t)k))));
        }
        return {a, b};
    }

    Series of(Ex f) {
        if (!has(f, z_)) { Series r; if (f->is(0)) { r.low = 100000; return r; } r.c.assign(count_, num(0)); r.c[0] = f; return r; }
        switch (f->form) {
        case Form::Symbol: { Series r; r.c.assign(count_, num(0)); r.c[0] = place_; r.c[1] = num(1); return trimmed(r); }
        case Form::Sum: { Series r = of(f->args[0]); for (size_t i = 1; i < f->args.size(); i++) r = added(r, of(f->args[i])); return trimmed(r); }
        case Form::Product: { Series r = of(f->args[0]); for (size_t i = 1; i < f->args.size(); i++) r = multiplied(r, of(f->args[i])); return r; }
        case Form::Power: {
            const Ex b = f->args[0], p = f->args[1];
            if (p->isNumber()) return raised(of(b), p->number);
            if (has(b, z_)) return exponentialOf(of(times(p, ln(b))));
            return exponentialOf(of(b == constantE() ? p : times(p, ln(b))));
        }
        case Form::Call: {
            const std::string& n = f->name;
            if (f->args.size() != 1) break;
            if (n == "sin" || n == "sinh") return trimmed(waves(of(f->args[0]), n == "sinh").first);
            if (n == "cos" || n == "cosh") return trimmed(waves(of(f->args[0]), n == "cosh").second);
            if (n == "tan" || n == "tanh") { const auto [a, b] = waves(of(f->args[0]), n == "tanh"); return multiplied(trimmed(a), raised(b, Rational(-1))); }
            static const std::set<std::string> smooth = {"ln", "atan", "asin", "acos", "erf", "erfi", "erfcx", "Si", "asinh", "atanh"};
            if (!smooth.count(n)) break;
            const List u = whole(trimmed(of(f->args[0])));
            if (u.empty()) throw AlgebraError("more terms");
            const std::string own = "q'";              // Taylor of the function, and then a composition
            Ex d = call(n, {symbol(own)});
            Series r, step, all;
            step.c.assign(u.size(), num(0)); step.c[0] = num(1);
            Series inside; inside.c = u; inside.c[0] = num(0);
            all.low = 0; all.c.assign(u.size(), num(0));
            Rational size = 1;
            for (size_t k = 0; k < u.size(); k++) {
                const Ex v = over(substitute(d, symbol(own), u[0]), num(size));
                if (!std::isfinite(valueOf(v).re)) throw AlgebraError("branch");
                for (size_t i = 0; i < u.size(); i++) all.c[i] = neat(plus(all.c[i], times(v, step.c[i])));
                step = multiplied(step, inside);
                d = differentiate(d, own);
                size = size * Rational((int64_t)k + 1);
            }
            return trimmed(all);
        }
        default: break;
        }
        throw AlgebraError("not analytic");
    }
};

Ex residueAt(Ex f, const std::string& z, Ex place) {
    for (const size_t count : {4, 9, 16}) {
        try {
            const Ex r = neat(Laurent(z, place, count).residue(f));
            if (sizeOf(r) < 2000) return r;
        } catch (const AlgebraError& e) { if (std::string(e.what()) != "more terms" && std::string(e.what()) != "0 to a power") break; }
    }
    return nullptr;
}

// The places inside of a circle where f can have a pole. False when they are not known
bool polesInside(Ex f, const std::string& z, Ex center, Ex radius, List& out) {
    if (!has(f, z) || f->form == Form::Symbol) return true;
    const auto offer = [&](Ex place) {
        const Value c = valueOf(center), p = valueOf(place), r = valueOf(radius);
        const double far = std::hypot(p.re - c.re, p.im - c.im);
        if (std::fabs(far - std::fabs(r.re)) < 1e-9 * (1 + std::fabs(r.re))) {
            char text[80];
            if (std::fabs(p.im) < 1e-12) std::snprintf(text, sizeof text, "%.6g", p.re);
            else if (std::fabs(p.re) < 1e-12) std::snprintf(text, sizeof text, "%.6gj", p.im);
            else std::snprintf(text, sizeof text, "%.6g %c %.6gj", p.re, p.im < 0 ? '-' : '+', std::fabs(p.im));
            throw ExpressionError(std::string("The contour goes over a pole, at ") + text);
        }
        // The answer is only for this side, when the sliders move it
        Ex real, imaginary;
        const Ex d = expand(minus(place, center));
        partsOf(d, real, imaginary);
        signOf(expand(minus(times(radius, radius), plus(times(real, real), times(imaginary, imaginary)))));
        if (far > std::fabs(r.re)) return;
        for (Ex e : out) if (isNothing(minus(e, place))) return;
        out.push_back(place);
    };
    // g = target for all the turns: z = (target + k period - b)/a
    const auto repeated = [&](Ex u, Ex target, Ex period) {
        Ex a, b;
        if (!lineOf(u, z, a, b)) return false;
        const auto number = [](const Value& v) { return std::complex<double>(v.re, v.im); };
        const std::complex<double> first = number(valueOf(over(minus(target, b), a))), step = number(valueOf(over(period, a))), c = number(valueOf(center));
        const double r = std::fabs(valueOf(radius).re), middle = std::real((c - first) / step), wide = r / std::abs(step);
        if (!(wide < 40)) return false;
        for (int64_t k = (int64_t)std::floor(middle - wide) - 1; k <= (int64_t)std::ceil(middle + wide) + 1; k++) offer(expand(over(minus(plus(target, times(num(k), period)), b), a)));
        return true;
    };
    const std::function<bool(Ex)> zeros = [&](Ex g) -> bool {
        if (!has(g, z)) return true;
        List c;
        if (polynomialOf(g, z, c)) {
            std::vector<Pole> all;
            bool rounded = false;
            if (!zerosOf(c, all, rounded) || rounded) return false;
            for (const Pole& p : all) { offer(plus(p.place.re, times(unitJ(), p.place.im))); if (p.both) offer(minus(p.place.re, times(unitJ(), p.place.im))); }
            return true;
        }
        if (g->form == Form::Product) return std::all_of(g->args.begin(), g->args.end(), zeros);
        if (g->form == Form::Power && g->args[1]->isNumber() && g->args[1]->number.integer()) return zeros(g->args[0]);
        if (g->form == Form::Power && g->args[0] == constantE()) return true;
        const Ex pi = constantPi(), jpi = times(unitJ(), pi);
        if (g->isCall("sin")) return repeated(g->args[0], num(0), pi);
        if (g->isCall("cos")) return repeated(g->args[0], over(pi, num(2)), pi);
        if (g->isCall("sinh")) return repeated(g->args[0], num(0), jpi);
        if (g->isCall("cosh")) return repeated(g->args[0], over(jpi, num(2)), jpi);
        if (g->form == Form::Sum && g->args.size() == 2) {                 // c + k e^u
            Ex still = nullptr, wave = nullptr;
            for (Ex q : g->args) (has(q, z) ? wave : still) = q;
            if (!still || !wave) return false;
            List size;
            Ex u = nullptr;
            for (Ex q : partsOfProduct(wave)) { if (q->form == Form::Power && q->args[0] == constantE() && has(q, z)) u = q->args[1]; else size.push_back(q); }
            if (!u || has(mul(size), z)) return false;
            const Ex target = neat(negative(over(still, mul(size))));
            if (target->unit) return false;
            const int s = signOf(target);
            return s && repeated(u, s > 0 ? ln(target) : plus(ln(negative(target)), jpi), times(num(2), jpi));
        }
        return false;
    };
    switch (f->form) {
    case Form::Sum: case Form::Product: return std::all_of(f->args.begin(), f->args.end(), [&](Ex a) { return polesInside(a, z, center, radius, out); });
    case Form::Power: {
        const Ex b = f->args[0], p = f->args[1];
        if (has(p, z)) { List c; return b == constantE() && polynomialOf(p, z, c); }
        if (!p->isNumber() || !p->number.integer()) return false;
        return polesInside(b, z, center, radius, out) && (p->number.n > 0 || zeros(b));
    }
    case Form::Call: {
        List c;
        const std::string& n = f->name;
        if (f->args.size() != 1 || !polynomialOf(f->args[0], z, c)) return false;
        if (n == "tan") return zeros(call("cos", f->args));
        if (n == "tanh") return zeros(call("cosh", f->args));
        return n == "sin" || n == "cos" || n == "sinh" || n == "cosh" || n == "erf";
    }
    default: return false;
    }
}

} // namespace

Ex transformOf(char which, Ex body, const std::string& x, Ex first, Ex second) {
    if (which == 'L') return Laplace().forward(body, x, first);
    if (which == 'l') return Laplace().inverse(body, x, first);
    if (which == 'F' || which == 'f') return fourier(body, x, first, which == 'f');
    if (which == 'R') {
        Ex r = nullptr;
        try { r = residueAt(body, x, first); } catch (const AlgebraError&) {} catch (const ExpressionError&) {}
        return r ? r : loopOf('R', x, first, first, body);
    }
    // The theorem of residues: 2 pi j times the sum of the ones inside
    List poles, total;
    bool known = false;
    try { known = polesInside(body, x, first, second, poles); } catch (const AlgebraError&) {}
    for (Ex p : poles) {
        if (!known) break;
        const Ex r = residueAt(body, x, p);
        if (r) total.push_back(r); else known = false;
    }
    if (known) return neat(mul({num(2), constantPi(), unitJ(), add(total)}));
    const Ex angle = symbol("theta'"), turn = times(second, exponential(times(unitJ(), angle)));
    return loopOf('S', "theta'", num(0), times(num(2), constantPi()), mul({substitute(body, symbol(x), plus(first, turn)), unitJ(), turn}));
}
