#include "algebra/sums.h"
#include "base/background.h"
#include "algebra/limit.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <numeric>

std::vector<std::vector<Rational>> rationalFactors(const std::vector<Rational>& p);       // in symbolic.cpp
std::vector<std::pair<std::vector<Rational>, int>> factorsOf(std::vector<Rational> p);
Ex wavesOf(Ex e);

namespace {

const Ex NONE = nullptr;
bool endless(Ex e) { return e == infinity() || e == negative(infinity()); }
bool whole(Ex e, int64_t* v = nullptr) { if (!e->isNumber() || !e->number.integer()) return false; if (v) *v = e->number.n; return true; }
Ex simpler(Ex e) {
    if (sizeOf(e) > 600) return e;
    Ex best = e;
    for (const Ex other : {expand(e), together(expand(e))}) if (sizeOf(other) < sizeOf(best)) best = other;
    return best;
}
std::vector<Ex> factorsOf(Ex e) { return e->form == Form::Product ? e->args : std::vector<Ex>{e}; }
std::vector<Ex> termsOf(Ex e) { return e->form == Form::Sum ? e->args : std::vector<Ex>{e}; }

// With other values for the letters each time. Unknown letters can be negative
double valueOf(Ex e, int which = 0) {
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
bool zero(Ex e) {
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
int signAlways(Ex e) {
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
void trim(Poly& p) { while (!p.empty() && zero(p.back())) p.pop_back(); }
Poly times(const Poly& a, const Poly& b) {
    if (a.empty() || b.empty()) return {};
    std::vector<std::vector<Ex>> t(a.size() + b.size() - 1);
    for (size_t i = 0; i < a.size(); i++) for (size_t k = 0; k < b.size(); k++) t[i + k].push_back(::times(a[i], b[k]));
    Poly r;
    for (auto& x : t) r.push_back(simpler(add(x)));
    return r;
}
Poly plus(Poly a, const Poly& b, Ex c = num(1)) {
    if (a.size() < b.size()) a.resize(b.size(), num(0));
    for (size_t i = 0; i < b.size(); i++) a[i] = simpler(::plus(a[i], ::times(c, b[i])));
    trim(a);
    return a;
}
Ex at(const Poly& p, Ex x) { std::vector<Ex> t; for (size_t i = 0; i < p.size(); i++) t.push_back(::times(p[i], power(x, num((int64_t)i)))); return add(t); }
Poly shifted(const Poly& p, Ex by) {                   // p(n + by)
    Poly r;
    for (size_t i = p.size(); i-- > 0;) { r = times(r, {by, num(1)}); if (r.empty()) r = {num(0)}; r[0] = ::plus(r[0], p[i]); }
    trim(r);
    return r;
}
bool polynomial(Ex e, const std::string& n, Poly& out) {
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
bool linear(Ex e, const std::string& n, Ex& a, Ex& b) {
    Poly p;
    if (!polynomial(e, n, p) || p.size() != 2) return false;
    b = p[0]; a = p[1];
    return true;
}
// Roots with their order. Complex ones are only the ones of a real polynomial of order 2
struct Root { Ex p; int order; Ex half = nullptr, side = nullptr; int kind = 0; };    // kind 1: half + side, 2: half + j side
bool rootsOf(const Poly& p, int order, std::vector<Root>& out) {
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
bool hyperOf(Ex t, const std::string& n, Hyper& h, bool turned = false) {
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
Ex valueAt(Ex t, const std::string& n, Ex k) { return simpler(substitute(t, symbol(n), k)); }

// ------------------------------------------------------------------ Gosper: T with T(n + 1) - T(n) = t(n), over t(n)

// Solves a small system. Empty when there is no solution
std::vector<Ex> solve(std::vector<std::vector<Ex>> m, size_t unknowns) {
    size_t row = 0;
    std::vector<size_t> pivot;
    for (size_t c = 0; c < unknowns; c++) {
        size_t best = row;
        while (best < m.size() && zero(m[best][c])) best++;
        if (best == m.size()) { pivot.push_back(SIZE_MAX); continue; }
        std::swap(m[row], m[best]);
        for (size_t r = row + 1; r < m.size(); r++) {
            if (zero(m[r][c])) continue;
            const Ex k = over(m[r][c], m[row][c]);
            for (size_t j = c; j <= unknowns; j++) m[r][j] = simpler(minus(m[r][j], ::times(k, m[row][j])));
        }
        pivot.push_back(row++);
    }
    for (size_t r = row; r < m.size(); r++) if (!zero(m[r][unknowns])) return {};
    std::vector<Ex> x(unknowns, num(0));
    for (size_t c = unknowns; c-- > 0;) {
        if (pivot[c] == SIZE_MAX) continue;
        std::vector<Ex> t{m[pivot[c]][unknowns]};
        for (size_t j = c + 1; j < unknowns; j++) t.push_back(negative(::times(m[pivot[c]][j], x[j])));
        x[c] = simpler(over(add(t), m[pivot[c]][c]));
    }
    return x;
}

// The ratio of two terms as c(n + 1)/c(n) a(n)/b(n), where a(n) and b(n + j) have no common factor
bool normal(const Hyper& h, Poly& a, Poly& less, Poly& c) {
    if (h.wave) return false;
    std::vector<Ex> up = h.up, down = h.down;
    for (const Root& r : h.poles) {
        if (r.p->unit) return false;
        for (int i = 0; i < r.order; i++) { up.push_back(negative(r.p)); down.push_back(minus(num(1), r.p)); }     // 1/(n - p)
    }
    c = h.p;
    for (size_t i = 0; i < up.size(); i++) for (size_t k = 0; k < down.size(); k++) {
        int64_t d;
        if (!whole(simpler(minus(up[i], down[k])), &d) || d < 0 || d > 30) continue;
        for (int64_t j = 1; j <= d; j++) c = times(c, {minus(up[i], num(j)), num(1)});
        up.erase(up.begin() + (long)i); down.erase(down.begin() + (long)k);
        i = (size_t)-1;
        break;
    }
    a = {h.z};
    Poly b{num(1)};
    for (Ex u : up) a = times(a, {u, num(1)});
    for (Ex d : down) b = times(b, {d, num(1)});
    less = shifted(b, num(-1));
    return !a.empty();
}
// a(n) x(n + 1) - b(n - 1) x(n) = c(n), where c has degree C: the one of x, or -1
int degreeOf(const Poly& a, const Poly& less, int C) {
    const int A = (int)a.size() - 1, B = (int)less.size() - 1;
    int degree;
    if (A != B || !zero(minus(a.back(), less.back()))) degree = C - std::max(A, B);
    else {
        degree = C - A + 1;
        const Ex e = A > 0 ? simpler(over(minus(less[(size_t)A - 1], a[(size_t)A - 1]), a.back())) : num(0);
        int64_t v;
        if (whole(e, &v) && v > degree && v < 24) degree = (int)v;
    }
    return degree > 24 ? -1 : degree;
}
Ex gosper(const Hyper& h, const std::string& n) {
    Poly a, less, c;
    if (h.p.empty()) return num(0);
    if (!normal(h, a, less, c)) return NONE;
    const int degree = degreeOf(a, less, (int)c.size() - 1);
    if (degree < 0) return NONE;
    std::vector<Poly> columns;
    size_t rows = c.size();
    for (int k = 0; k <= degree; k++) {
        Poly one((size_t)k + 1, num(0));
        one.back() = num(1);
        columns.push_back(plus(times(a, shifted(one, num(1))), times(less, one), num(-1)));
        rows = std::max(rows, columns.back().size());
    }
    std::vector<std::vector<Ex>> m(rows, std::vector<Ex>((size_t)degree + 2, num(0)));
    for (size_t r = 0; r < rows; r++) { for (size_t k = 0; k < columns.size(); k++) if (r < columns[k].size()) m[r][k] = columns[k][r]; if (r < c.size()) m[r][(size_t)degree + 1] = c[r]; }
    const std::vector<Ex> x = solve(m, (size_t)degree + 1);
    if (x.empty()) return NONE;
    const Ex N = symbol(n);
    // b(n - 1) x(n) / c(n), where c has the polynomial that was written
    std::vector<Ex> bottom;
    Poly rest = c;
    return mul({at(less, N), simpler(at(x, N)), power(at(c, N), num(-1))});
}

// ------------------------------------------------------------------ Zeilberger: sums of binomials, with a letter n

// D. Zeilberger, "The method of creative telescoping", J. Symbolic Computation 11, 1991. For a term F(n, k), the algorithm of Gosper
// also finds the a(n) of F(n + 1, k) + a(n) F(n, k) = G(k + 1) - G(k). When F is 0 outside of the sum, the right side adds 0, so
// S(n + 1) = -a(n) S(n) and S(n) is a product. The formula is compared with the sum before it is used

Ex withFactorials(Ex e) {
    if (e->isCall("binom")) { const Ex a = withFactorials(e->args[0]), b = withFactorials(e->args[1]); return over(call("fact", {a}), ::times(call("fact", {b}), call("fact", {expand(minus(a, b))}))); }
    return e->args.empty() ? e : rebuild(e, withFactorials);
}
// n!/(k! (n - k)!) as binom(n, k)
Ex withBinomials(Ex e) {
    if (!e->args.empty()) e = rebuild(e, withBinomials);
    if (e->form != Form::Product && e->form != Form::Power) return e;
    std::vector<Ex> up, down, rest;
    for (Ex f : factorsOf(e)) {
        const Ex b = f->form == Form::Power ? f->args[0] : f;
        int64_t k = 1;
        if (!b->isCall("fact") || (f != b && (!whole(f->args[1], &k) || std::abs(k) > 6))) { rest.push_back(f); continue; }
        for (int64_t i = 0; i < std::abs(k); i++) (k > 0 ? up : down).push_back(b->args[0]);
    }
    // n!/(n - 1)! = n
    bool changed = false, simple = false;
    for (size_t i = 0; i < up.size(); i++) for (size_t a = 0; a < down.size(); a++) {
        int64_t d;
        if (i >= up.size() || !whole(expand(minus(up[i], down[a])), &d) || std::abs(d) > 4) continue;
        for (int64_t q = 1; q <= std::abs(d); q++) rest.push_back(power(::plus(d > 0 ? down[a] : up[i], num(q)), num(d > 0 ? 1 : -1)));
        up.erase(up.begin() + (long)i); down.erase(down.begin() + (long)a);
        simple = true; i = (size_t)-1;
        break;
    }
    // (n + 1)/(n + 1)! = 1/n! and 1/((m + 1) m!) = 1/(m + 1)!, when it completes a binomial
    if (up.size() == 1 && down.size() == 2 && rest.size() < 8) {
        const auto near = [](Ex a, Ex b) { return expand(minus(a, b))->is(0); };
        std::vector<Ex> r = rest, d = down;
        for (size_t i = 0; i < r.size(); i++) for (Ex& f : d) {
            const Ex b = r[i]->form == Form::Power && r[i]->args[1]->is(-1) ? r[i]->args[0] : r[i];
            if (b != r[i] ? !near(b, ::plus(f, num(1))) : !near(b, f)) continue;
            f = expand(::plus(f, num(b != r[i] ? 1 : -1)));
            r.erase(r.begin() + (long)i); i = (size_t)-1;
            break;
        }
        if (r.size() < rest.size() && near(up[0], ::plus(d[0], d[1]))) { rest = r; down = d; }
    }
    for (size_t i = 0; i < up.size(); i++) for (size_t a = 0; a < down.size(); a++) for (size_t b = a + 1; b < down.size(); b++) {
        if (i >= up.size() || !expand(minus(up[i], ::plus(down[a], down[b])))->is(0)) continue;
        rest.push_back(call("binom", {up[i], sizeOf(down[b]) < sizeOf(down[a]) ? down[b] : down[a]}));
        up.erase(up.begin() + (long)i); down.erase(down.begin() + (long)b); down.erase(down.begin() + (long)a);
        changed = true; i = (size_t)-1;
        a = b = down.size();
        break;
    }
    if (!changed && !simple) return e;
    for (Ex u : up) rest.push_back(call("fact", {u}));
    for (Ex d : down) rest.push_back(power(call("fact", {d}), num(-1)));
    return mul(rest);
}

// F(n + 1, k)/F(n, k)
bool shiftOf(Ex t, const std::string& n, const std::string& k, std::vector<Ex>& up, std::vector<Ex>& down) {
    const Ex N = symbol(n), next = ::plus(N, num(1));
    for (Ex f : factorsOf(t)) {
        if (!has(f, n)) continue;
        Ex base = f, exponent = num(1);
        if (f->form == Form::Power) { base = f->args[0]; exponent = f->args[1]; }
        if (!has(base, n)) {
            const Ex s = simpler(minus(substitute(exponent, N, next), exponent));
            if (has(s, n) || has(s, k)) return false;
            up.push_back(power(base, s));
            continue;
        }
        int64_t e, many;
        if (!whole(exponent, &e) || std::abs(e) > 8) return false;
        if (base->isCall("fact")) {
            const Ex u = base->args[0];
            if (!whole(simpler(minus(substitute(u, N, next), u)), &many) || std::abs(many) > 6) return false;
            for (int64_t r = 0; r < std::abs(e); r++) {
                for (int64_t i = 1; i <= many; i++) (e > 0 ? up : down).push_back(::plus(u, num(i)));
                for (int64_t i = 0; i < -many; i++) (e > 0 ? down : up).push_back(minus(u, num(i)));
            }
            continue;
        }
        Poly p;
        if (!polynomial(base, n, p)) return false;
        for (int64_t r = 0; r < std::abs(e); r++) { (e > 0 ? up : down).push_back(substitute(base, N, next)); (e > 0 ? down : up).push_back(base); }
    }
    return true;
}

// (m n + n)/(m + 1) = n
Ex divided(Ex e) {
    std::vector<Ex> up, down;
    for (Ex f : factorsOf(together(e))) if (f->form == Form::Power && f->args[1]->is(-1) && f->args[0]->form == Form::Sum) down.push_back(f->args[0]); else up.push_back(f);
    if (down.size() != 1) return e;
    std::set<std::string> names;
    collectVariables(toNode(down[0]), names);
    for (const std::string& v : names) {
        Poly p, q;
        if (!polynomial(expand(mul(up)), v, p) || !polynomial(expand(down[0]), v, q) || q.size() < 2 || p.size() < q.size()) continue;
        std::vector<Ex> out;
        while (p.size() >= q.size()) {
            const size_t shift = p.size() - q.size();
            const Ex c = simpler(over(p.back(), q.back()));
            out.push_back(::times(c, power(symbol(v), num((int64_t)shift))));
            for (size_t i = 0; i < q.size(); i++) p[i + shift] = simpler(minus(p[i + shift], ::times(c, q[i])));
            p.pop_back();
        }
        if (std::all_of(p.begin(), p.end(), [](Ex c) { return zero(c) || expand(c)->is(0); })) return expand(add(out));
    }
    return e;
}

Ex zeilberger(Ex term, const std::string& k, const std::string& n, Ex first, Ex last) {
    Background::spend(20000);
    std::vector<Ex> up, down;
    if (!shiftOf(term, n, k, up, down)) return NONE;
    Hyper h;
    if (!hyperOf(over(term, mul(down)), k, h, true)) return NONE;
    Poly a, less, c, U{num(1)}, D{num(1)}, p;
    if (!normal(h, a, less, c)) return NONE;
    for (Ex e : up) { if (!polynomial(e, k, p)) return NONE; U = times(U, p); }
    for (Ex e : down) { if (!polynomial(e, k, p)) return NONE; D = times(D, p); }
    U = times(c, U); D = times(c, D);
    if (U.size() > 14 || D.size() > 14) return NONE;
    // a(k) x(k + 1) - b(k - 1) x(k) - A D(k) = U(k): the numbers of x, and A
    const int degree = degreeOf(a, less, (int)std::max(U.size(), D.size()) - 1);
    std::vector<Poly> columns;
    for (int i = 0; i <= degree; i++) { Poly one((size_t)i + 1, num(0)); one.back() = num(1); columns.push_back(plus(times(a, shifted(one, num(1))), times(less, one), num(-1))); }
    columns.push_back(D);
    size_t rows = U.size();
    for (const Poly& q : columns) rows = std::max(rows, q.size());
    std::vector<std::vector<Ex>> m(rows, std::vector<Ex>(columns.size() + 1, num(0)));
    for (size_t r = 0; r < rows; r++) { for (size_t i = 0; i < columns.size(); i++) if (r < columns[i].size()) m[r][i] = i + 1 == columns.size() ? negative(columns[i][r]) : columns[i][r]; if (r < U.size()) m[r][columns.size()] = U[r]; }
    const std::vector<Ex> x = solve(m, columns.size());
    if (x.empty()) return NONE;
    const Ex R = simpler(negative(x.back())), N = symbol(n);       // S(n + 1)/S(n)

    // The first n, after the places where the ratio is 0 or infinite
    std::vector<Root> tops;
    Hyper q;
    if (!zero(R)) { if (!hyperOf(together(R), n, q) || q.factorials || q.wave || !q.z->is(1) || !rootsOf(q.p, 1, tops)) return NONE; }
    int64_t n0 = 0, v;
    for (const std::vector<Root>* all : {&tops, &q.poles}) for (const Root& r : *all) { if (r.p->unit) return NONE; if (whole(r.p, &v) && v >= n0) n0 = v + 1; }
    int64_t from, to;
    if (n0 > 6 || !whole(simpler(substitute(first, N, num(n0))), &from) || !whole(simpler(substitute(last, N, num(n0))), &to) || to - from > 40) return NONE;
    std::vector<Ex> t;
    for (int64_t i = from; i <= to; i++) t.push_back(substitute(substitute(term, N, num(n0)), symbol(k), num(i)));
    const Ex start = simpler(add(t));
    Ex S;
    if (zero(R)) S = choose(compare('>', N, num(n0)), num(0), start);
    else {
        // The product of (i - r) from n0 to n - 1
        Ex C = simpler(::times(q.c, q.p.back()));
        std::vector<Ex> out{start};
        std::vector<std::pair<Ex, int>> roots;
        for (const Root& r : tops) roots.push_back({r.p, r.order});
        for (const Root& r : q.poles) roots.push_back({r.p, -r.order});
        const auto fact = [&](Ex u, int k_) { out.push_back(power(call("fact", {divided(simpler(u))}), num(k_))); };
        const Ex first_ = num(n0);
        for (auto& [r, order] : roots) if (order && r->isNumber() && r->number.d == 3) for (auto& [s, other] : roots) {       // (n + 1/3)(n + 2/3) are of (3n)!
            if (!order || !other || !s->isNumber() || s->number.d != 3 || (order > 0) != (other > 0) || !(r->number - s->number == Rational(1, 3)) || !((r->number + Rational(1, 3)).integer())) continue;
            const int both = order > 0 ? std::min(order, other) : std::max(order, other);
            const Ex shift = num(-(r->number + Rational(1, 3))), M = ::plus(N, shift), M0 = ::plus(first_, shift);
            if (M0->number.n < 0) continue;
            fact(::times(num(3), M), both); fact(M, -both); fact(::times(num(3), M0), -both); fact(M0, both);
            C = over(C, power(num(27), num(both)));
            order -= both; other -= both;
        }
        for (const auto& [r, order] : roots) {
            if (!order) continue;
            if (r->isNumber() && r->number.d == 2 && (Rational(n0) - r->number).value() > 0) {         // (n + 1/2)... are of (2n)!
                const Ex shift = num(-(r->number + Rational(1, 2))), M = ::plus(N, shift), M0 = ::plus(first_, shift);
                fact(::times(num(2), M), order); fact(M, -order); fact(::times(num(2), M0), -order); fact(M0, order);
                C = over(C, power(num(4), num(order)));
                continue;
            }
            // Of (m - n) with another letter m, which is larger
            std::set<std::string> names;
            collectVariables(toNode(r), names);
            Values some;
            double u = 5.3;
            for (const std::string& l : names) some[l] = u += 2.1;
            if (!names.empty() && compute(toNode(r), some, {}).re > 0) { fact(minus(r, first_), order); fact(minus(r, N), -order); C = ::times(C, num(order % 2 ? -1 : 1)); continue; }
            fact(minus(minus(N, r), num(1)), order); fact(minus(minus(first_, r), num(1)), -order);
        }
        out.push_back(power(simpler(C), minus(N, first_)));
        S = withBinomials(mul(out));
    }
    // Is it true
    const NodePtr sum = toNode(loopOf('+', k, first, last, term)), formula = toNode(S);
    std::set<std::string> names, inside;
    collectVariables(sum, names); collectVariables(formula, names);
    const std::function<void(Ex)> look = [&](Ex e) { if (e->isCall("fact")) collectVariables(toNode(e), inside); for (Ex b : e->args) look(b); };
    look(term);
    collectVariables(toNode(last), inside);
    int good = 0;
    for (int i = 0; i < 9; i++) {
        Values values;
        double u = 0.37 + 0.219 * i;
        for (const std::string& l : names) { values[l] = l == n ? (double)(n0 + i) : inside.count(l) ? (double)(9 + i + (int)(u * 7)) : u; u = std::fmod(u * 1.71 + 0.31, 1.6) + 0.1; }
        try {
            const Value p1 = compute(sum, values, {}), p2 = compute(formula, values, {});
            if (!std::isfinite(p1.re)) continue;
            if (!(std::hypot(p1.re - p2.re, p1.im - p2.im) < 1e-8 * (1e-6 + std::fabs(p1.re)) + 1e-12)) return NONE;
            good++;
        } catch (const ExpressionError&) { return NONE; }
    }
    return good >= 6 ? S : NONE;
}

// ------------------------------------------------------------------ Fractions

// f = polynomial + sum of c/(n - p)^k
struct Fraction { Ex c; Root root; int k; };
bool split(const Hyper& h, const std::string& n, Poly& entire, std::vector<Fraction>& out) {
    const Ex N = symbol(n);
    Poly below{num(1)};
    int degree = 0;
    for (const Root& r : h.poles) { degree += r.order; }
    if (degree > 12) return false;
    const Ex top = at(h.p, N);
    std::vector<std::pair<Ex, int>> all;
    for (const Root& r : h.poles) all.push_back({r.p, r.order});
    for (size_t i = 0; i < h.poles.size(); i++) {
        std::vector<Ex> others{top};
        for (size_t k = 0; k < h.poles.size(); k++) if (k != i) others.push_back(power(minus(N, h.poles[k].p), num(-h.poles[k].order)));
        Ex g = mul(others);
        Rational factorial = 1;
        for (int k = h.poles[i].order; k >= 1; k--) {
            const int d = h.poles[i].order - k;
            if (d) { factorial = factorial * Rational(d); g = differentiate(g, n); }
            const Ex c = simpler(over(substitute(g, N, h.poles[i].p), num(factorial)));
            if (!zero(c)) out.push_back({::times(h.c, c), h.poles[i], k});
        }
    }
    // What is left after the division
    if ((int)h.p.size() - 1 >= degree) {
        for (const Root& r : h.poles) for (int i = 0; i < r.order; i++) below = times(below, {negative(r.p), num(1)});
        Poly rest = h.p;
        entire.assign(rest.size() - below.size() + 1, num(0));
        while (rest.size() >= below.size()) {
            const size_t at_ = rest.size() - below.size();
            const Ex c = over(rest.back(), below.back());
            entire[at_] = simpler(::times(h.c, c));
            for (size_t i = 0; i + 1 < below.size(); i++) rest[at_ + i] = simpler(minus(rest[at_ + i], ::times(c, below[i])));
            rest.pop_back();
            trim(rest);
        }
    }
    return true;
}

// Sum of 1/(n - p)^k for all the whole numbers, from the function pi cot(pi p)
Ex allWhole(const Root& r, int k) {
    const std::string a = "a'";
    const Ex A = symbol(a), pi = constantPi();
    int64_t twice = 0;
    Ex f, value;
    if (r.kind && whole(::times(num(2), r.half), &twice)) {
        const Ex u = ::times(pi, A);
        value = r.side;
        const bool odd = twice % 2 != 0;
        if (r.kind == 2) f = mul({pi, unitJ(), odd ? over(call("sinh", {u}), call("cosh", {u})) : over(call("cosh", {u}), call("sinh", {u}))});
        else f = ::times(pi, odd ? over(call("sin", {u}), call("cos", {u})) : negative(over(call("cos", {u}), call("sin", {u}))));
    } else {
        value = r.p;
        if (value->unit) return NONE;
        f = negative(::times(pi, over(call("cos", {::times(pi, A)}), call("sin", {::times(pi, A)}))));
    }
    Rational factorial = 1;
    for (int i = 1; i < k; i++) {
        factorial = factorial * Rational(i);
        f = differentiate(f, a);
        if (r.kind == 2 && value == r.side) f = ::times(f, negative(unitJ()));
    }
    return over(substitute(f, A, value), num(factorial));
}

// From first, which can be a letter, to infinity. The coefficients of 1/(n - p) add 0
Ex fractionsFrom(std::vector<Fraction> all, Ex first) {
    std::vector<Ex> out;
    std::vector<bool> done(all.size(), false);
    int64_t n0 = 0;
    const bool number = whole(first, &n0);
    for (size_t i = 0; i < all.size(); i++) {
        if (done[i]) continue;
        const Fraction& a = all[i];
        if (a.root.kind) {                             // with its symmetric one
            int64_t t = 0;
            if (!number || !whole(simpler(::times(num(2), a.root.half)), &t)) return NONE;
            size_t other = all.size();
            for (size_t k = i + 1; k < all.size(); k++) if (!done[k] && all[k].k == a.k && all[k].root.kind == a.root.kind && all[k].root.half == a.root.half && zero(::plus(all[k].root.side, a.root.side))) other = k;
            if (other == all.size() || !zero(minus(all[other].c, a.k % 2 ? negative(a.c) : a.c))) return NONE;
            const Ex total = allWhole(a.root, a.k);
            if (!total) return NONE;
            std::vector<Ex> sum{total};
            const auto one = [&](int64_t m) { return power(minus(num(m), a.root.p), num(-a.k)); };
            if (std::abs(2 * n0 - t) > 60) return NONE;
            for (int64_t m = t - n0 + 1; m < n0; m++) sum.push_back(negative(one(m)));
            for (int64_t m = n0; m <= t - n0; m++) sum.push_back(one(m));
            out.push_back(::times(a.c, add(sum)));
            done[i] = done[other] = true;
            continue;
        }
        const Ex from = simpler(minus(first, a.root.p));
        out.push_back(a.k == 1 ? negative(::times(a.c, call("harmonic", {simpler(minus(from, num(1)))}))) : ::times(a.c, call("zeta", {num(a.k), from})));
        done[i] = true;
    }
    return add(out);
}

// The terms with even and odd indices: (-1)^n f(n) as f(2m) - f(2m + 1). with: what multiplies each one
Ex rationalSum(Ex f, const std::string& n, Ex first) {
    Hyper h;
    f = together(expand(f));
    if (!hyperOf(f, n, h) || h.wave || h.factorials || !h.z->is(1)) return NONE;
    if (h.poles.empty()) return h.p.empty() ? num(0) : NONE;
    Poly entire;
    std::vector<Fraction> parts;
    if (!split(h, n, entire, parts)) return NONE;
    trim(entire);
    if (!entire.empty()) return NONE;
    std::vector<Ex> first_;
    for (const Fraction& a : parts) if (a.k == 1) first_.push_back(a.c);
    if (!zero(add(first_))) return NONE;
    return fractionsFrom(parts, first);
}

// ------------------------------------------------------------------ Waves over powers: Fourier series

// Sum of cos(m a)/m^k or sin(m a)/m^k from m = 1. Null when it has no formula
Ex waveSeries(bool sine, Ex a, int k) {
    const Ex pi = constantPi(), turn = ::times(num(2), pi);
    if ((k % 2 == 1) == sine) {
        // The polynomial of Bernoulli of the part of the turn
        const Ex part = over(call("mod", {a, turn}), turn);
        std::vector<Ex> t;
        Rational choose_ = 1;                          // B_k(x) = sum of C(k, i) B_i x^(k - i)
        for (int i = 0; i <= k; i++) { t.push_back(mul({num(choose_ * bernoulli(i)), power(part, num(k - i))})); choose_ = choose_ * Rational(k - i, i + 1); }
        Rational factorial = 1;
        for (int i = 2; i <= k; i++) factorial = factorial * Rational(i);
        const int half = sine ? (k - 1) / 2 : k / 2 - 1;
        const Ex r = expand(mul({num(Rational((sine ? half : half + 0) % 2 ? 1 : -1, 1) * (sine ? Rational(1) : Rational(-1))), power(turn, num(k)), over(add(t), num(Rational(2) * factorial))}));
        // At the jump of k = 1 the value is 0
        return k == 1 ? choose(compare('=', call("mod", {a, turn}), num(0)), num(0), r) : r;
    }
    if (k == 1) return negative(ln(::times(num(2), call("abs", {call("sin", {over(a, num(2))})}))));
    return NONE;
}
// The same only with the odd m
Ex oddWaves(bool sine, Ex a, int k) {
    const Ex all = waveSeries(sine, a, k), even = waveSeries(sine, ::times(num(2), a), k);
    if (!all || !even) return NONE;
    if (k == 1 && sine) return mul({over(constantPi(), num(4)), call("sign", {call("sin", {a})})});
    if (k == 1) return negative(over(ln(call("abs", {call("tan", {over(a, num(2))})})), num(2)));
    return minus(all, over(even, power(num(2), num(k))));
}

// c cos(a n + b) f(n) from first, where f has poles at whole numbers, at halves, or at -s and s
Ex waveSum(const Hyper& h, const std::string& n, Ex first) {
    Ex a, b;
    int64_t n0;
    if (!h.wave || h.factorials || !whole(first, &n0) || !linear(h.wave->args[0], n, a, b)) return NONE;
    if (h.z->is(-1)) a = ::plus(a, constantPi());                                    // (-1)^n is half a turn more each time
    else if (!h.z->is(1)) return NONE;
    if (h.wave->isCall("sin")) b = minus(b, over(constantPi(), num(2)));             // now it is a cosine
    Hyper flat = h;
    flat.wave = nullptr; flat.z = num(1);
    Poly entire;
    std::vector<Fraction> parts;
    if (h.poles.empty() || !split(flat, n, entire, parts)) return NONE;
    trim(entire);
    if (!entire.empty()) return NONE;
    std::vector<Ex> out;
    std::vector<bool> done(parts.size(), false);
    const auto cosine = [&](Ex v) { return call("cos", {v}); };
    const auto sine = [&](Ex v) { return call("sin", {v}); };
    for (size_t i = 0; i < parts.size(); i++) {
        if (done[i]) continue;
        const Fraction& q = parts[i];
        int64_t p = 0, twice = 0;
        if (whole(q.root.p, &p)) {                     // m = n - p
            const Ex phase = ::plus(b, ::times(a, num(p))), C = cosine(phase), S = sine(phase);
            const Ex x = C->is(0) ? num(0) : waveSeries(false, a, q.k), y = S->is(0) ? num(0) : waveSeries(true, a, q.k);
            if (!x || !y || n0 <= p || n0 - p > 40) return NONE;
            std::vector<Ex> t{::times(C, x), negative(::times(S, y))};
            for (int64_t m = 1; m < n0 - p; m++) t.push_back(negative(over(cosine(::plus(::times(a, num(m)), phase)), power(num(m), num(q.k)))));
            out.push_back(::times(q.c, add(t)));
        } else if (whole(::times(num(2), q.root.p), &twice)) {                       // m = 2(n - p) is odd
            const Ex slow = over(a, num(2)), phase = ::plus(b, ::times(slow, num(twice))), C = cosine(phase), S = sine(phase);
            const Ex x = C->is(0) ? num(0) : oddWaves(false, slow, q.k), y = S->is(0) ? num(0) : oddWaves(true, slow, q.k);
            const int64_t from = 2 * n0 - twice;
            if (!x || !y || from < 1 || from > 60) return NONE;
            std::vector<Ex> t{::times(C, x), negative(::times(S, y))};
            for (int64_t m = 1; m < from; m += 2) t.push_back(negative(over(cosine(::plus(::times(slow, num(m)), phase)), power(num(m), num(q.k)))));
            out.push_back(mul({power(num(2), num(q.k)), q.c, add(t)}));
        } else {                                       // 1/(n^2 + s^2) and n/(n^2 + s^2)
            if (q.k != 1 || !q.root.kind || !q.root.half->is(0)) return NONE;
            size_t other = parts.size();
            for (size_t k = i + 1; k < parts.size(); k++) if (!done[k] && parts[k].k == 1 && parts[k].root.kind == q.root.kind && parts[k].root.half->is(0)) other = k;
            if (other == parts.size()) return NONE;
            done[other] = true;
            // c1/(n - r) + c2/(n + r) = ((c1 + c2) n + (c1 - c2) r)/(n^2 - r^2)
            const Ex r = q.root.p, N1 = simpler(::plus(q.c, parts[other].c)), N0 = simpler(::times(minus(q.c, parts[other].c), r));
            const Ex s = q.root.side, pi = constantPi(), u = minus(pi, call("mod", {a, ::times(num(2), pi)}));
            const bool complex = q.root.kind == 2;
            const auto ch = [&](Ex v) { return call(complex ? "cosh" : "cos", {v}); };
            const auto sh = [&](Ex v) { return call(complex ? "sinh" : "sin", {v}); };
            const Ex sign = num(complex ? 1 : -1), squares = ::times(sign, ::times(s, s));
            const Ex evenPart = minus(over(mul({pi, ch(::times(s, u))}), mul({num(2), sign, s, sh(::times(pi, s))})), over(num({1, 2}), squares));      // cos(n a)/(n^2 + s^2)
            const Ex oddPart = over(::times(pi, sh(::times(s, u))), ::times(num(2), sh(::times(pi, s))));                                             // n sin(n a)/(n^2 + s^2)
            const Ex C = cosine(b), S = sine(b);
            if ((!zero(N1) && !C->is(0)) || (!zero(N0) && !S->is(0))) return NONE;
            std::vector<Ex> t{mul({N0, C, evenPart}), negative(mul({N1, S, oddPart}))};
            if (n0 > 40 || n0 < -40) return NONE;
            const auto term = [&](int64_t m) { return over(::times(cosine(::plus(::times(a, num(m)), b)), ::plus(::times(N1, num(m)), N0)), ::plus(num(m * m), squares)); };
            for (int64_t m = 1; m < n0; m++) t.push_back(negative(term(m)));
            for (int64_t m = n0; m < 1; m++) t.push_back(term(m));
            out.push_back(add(t));
        }
        done[i] = true;
    }
    return add(out);
}

// ------------------------------------------------------------------ Hypergeometric series

// f with the root of z, or the one of -z when it is negative
Ex byRoot(Ex z, const std::function<Ex(Ex)>& positive_, const std::function<Ex(Ex)>& negative_) {
    const int s = signAlways(z);
    const Ex more = s < 0 ? NONE : positive_(root(z)), less = s > 0 ? NONE : negative_(root(negative(z)));
    if (s) return s > 0 ? more : less;
    return more && less ? choose(compare('>', z, num(0)), more, choose(compare('<', z, num(0)), less, num(1))) : NONE;
}

// Sum of (up)_m/((down)_m m!) Z^m, where (a)_m = a (a + 1)...(a + m - 1)
Ex table(std::vector<Ex> up, std::vector<Ex> down, Ex Z) {
    const auto order = [](Ex a, Ex b) { const double x = valueOf(a), y = valueOf(b); return x < y; };
    std::sort(up.begin(), up.end(), order); std::sort(down.begin(), down.end(), order);
    const Ex one = num(1), two = num(2), h = num({1, 2}), t = num({3, 2}), pi = constantPi();
    const auto are = [](const std::vector<Ex>& a, std::initializer_list<Ex> b) { return a.size() == b.size() && std::equal(a.begin(), a.end(), b.begin()); };
    if (up.empty() && down.empty()) return exponential(Z);
    if (up.size() == 1 && down.empty()) return power(minus(one, Z), negative(up[0]));
    if (up.empty() && down.size() == 1) {
        const Ex b = down[0];
        if (b == h) return byRoot(Z, [&](Ex r) { return call("cosh", {::times(two, r)}); }, [&](Ex r) { return call("cos", {::times(two, r)}); });
        if (b == t) return byRoot(Z, [&](Ex r) { return over(call("sinh", {::times(two, r)}), ::times(two, r)); }, [&](Ex r) { return over(call("sin", {::times(two, r)}), ::times(two, r)); });
        const Ex v = minus(b, one);
        const auto bessel = [&](const char* f) { return [&, f](Ex r) { return mul({call("fact", {v}), power(r, negative(v)), call(f, {v, ::times(two, r)})}); }; };
        return byRoot(Z, bessel("besselI"), bessel("besselJ"));
    }
    if (are(down, {num({1, 4}), h, num({3, 4})}) && up.empty())
        return byRoot(Z, [&](Ex r) { const Ex q = ::times(num(4), root(r)); return over(::plus(call("cosh", {q}), call("cos", {q})), two); }, [&](Ex r) { const Ex q = ::times(num(4), root(over(r, two))); return ::times(call("cosh", {q}), call("cos", {q})); });
    if (up.size() == 1 && down.size() == 1) {
        int64_t m;
        if (up[0]->is(1) && whole(down[0], &m) && m >= 2 && m <= 12) {               // e^Z without its first terms
            std::vector<Ex> less{exponential(Z)};
            Rational factorial = 1;
            for (int64_t i = 0; i < m - 1; i++) { if (i) factorial = factorial * Rational(i); less.push_back(negative(over(power(Z, num(i)), num(factorial)))); }
            return mul({num(factorial * Rational(m - 1)), power(Z, num(1 - m)), add(less)});
        }
        if (up[0] == h && down[0] == t) return byRoot(Z, [&](Ex r) { return over(::times(root(pi), call("erfi", {r})), ::times(two, r)); }, [&](Ex r) { return over(::times(root(pi), call("erf", {r})), ::times(two, r)); });
    }
    if (up.size() == 2 && down.size() == 1) {
        const Ex a = up[0], b = up[1], c = down[0];
        if (Z->is(1)) {                                // Gauss
            const auto gamma = [&](Ex v) { return call("fact", {simpler(minus(v, one))}); };
            return over(::times(gamma(c), gamma(minus(minus(c, a), b))), ::times(gamma(minus(c, a)), gamma(minus(c, b))));
        }
        const Ex rest = minus(one, Z);
        if (a->is(1) && b->is(1) && c->is(2)) return negative(over(ln(rest), Z));
        if (a == h && b->is(1) && c == t) return byRoot(Z, [&](Ex r) { return over(call("atanh", {r}), r); }, [&](Ex r) { return over(call("atan", {r}), r); });
        if (a == h && b == h && c == t) return byRoot(Z, [&](Ex r) { return over(call("asin", {r}), r); }, [&](Ex r) { return over(call("asinh", {r}), r); });
        if (a->is(1) && b->is(1) && c == t) return byRoot(Z, [&](Ex r) { return over(call("asin", {r}), ::times(r, root(rest))); }, [&](Ex r) { return over(call("asinh", {r}), ::times(r, root(rest))); });
        if (a == h && b == h && c->is(1)) return byRoot(Z, [&](Ex r) { return over(::times(two, call("ellipK", {r})), pi); }, [&](Ex) { return NONE; });
        if (a == num({-1, 2}) && b == h && c->is(1)) return byRoot(Z, [&](Ex r) { return over(::times(two, call("ellipE", {r})), pi); }, [&](Ex) { return NONE; });
    }
    return NONE;
}

Ex hyperSum(Hyper h, const std::string& n, Ex t, int64_t n0) {
    const Ex first = num(n0);
    std::vector<Ex> up, down;
    for (Ex u : h.up) up.push_back(simpler(::plus(u, first)));
    for (Ex d : h.down) down.push_back(simpler(::plus(d, first)));
    for (const Root& r : h.poles) { if (r.p->unit) return NONE; for (int i = 0; i < r.order; i++) { const Ex a = simpler(minus(first, r.p)); up.push_back(a); down.push_back(::plus(a, num(1))); } }
    Poly p = shifted(h.p, first);
    if (p.empty()) return num(0);
    // The value for the first index, without the polynomial
    const Ex N = symbol(n);
    Ex start;
    { std::vector<Ex> f; for (Ex a : factorsOf(t)) { Poly q; if (!has(a, n) || !polynomial(a, n, q)) f.push_back(a); else f.push_back(num(1)); } start = substitute(mul(f), N, first); }
    // The 1/m! of the definition
    bool factorial = false;
    for (size_t i = 0; i < down.size() && !factorial; i++) if (down[i]->is(1)) { down.erase(down.begin() + (long)i); factorial = true; }
    if (!factorial) up.push_back(num(1));
    for (size_t i = 0; i < up.size(); i++) for (size_t k = 0; k < down.size(); k++) if (up[i] == down[k]) { up.erase(up.begin() + (long)i); down.erase(down.begin() + (long)k); i = (size_t)-1; break; }
    // (b + k)_m/(b)_m is a polynomial of m
    for (size_t i = 0; i < up.size(); i++) for (size_t k = 0; k < down.size(); k++) {
        int64_t d;
        if (!whole(simpler(minus(up[i], down[k])), &d) || d < 1 || d > 6) continue;
        for (int64_t j = 0; j < d; j++) p = times(p, {num(1), power(::plus(down[k], num(j)), num(-1))});
        up.erase(up.begin() + (long)i); down.erase(down.begin() + (long)k);
        i = (size_t)-1;
        break;
    }
    if (up.size() > down.size() + 1) return NONE;      // it never converges
    if (p.size() == 1) { const Ex v = table(up, down, h.z); return v ? mul({start, p[0], v}) : NONE; }
    // m^k is k times the operation Z d/dZ
    const std::string name = "Z'";
    const Ex Z = symbol(name);
    const int s = signAlways(h.z);
    // The sign of Z must be known by the table
    const Ex inside = s < 0 ? negative(Z) : Z;
    Ex f = table(up, down, inside);
    if (!f) return NONE;
    if (up.size() == down.size() + 1 && h.z->is(1)) return NONE;
    std::vector<Ex> all;
    for (size_t k = 0; k < p.size(); k++) {
        if (k) f = simpler(::times(Z, differentiate(f, name)));
        all.push_back(::times(p[k], f));
    }
    return ::times(start, substitute(add(all), Z, s < 0 ? negative(h.z) : h.z));
}

// ------------------------------------------------------------------ Powers over fractions: sum of z^n/(n - p)^k

Ex powerSum(const Hyper& h, const std::string& n, int64_t n0) {
    Poly entire;
    std::vector<Fraction> parts;
    Hyper flat = h;
    flat.z = num(1);
    if (!split(flat, n, entire, parts)) return NONE;
    trim(entire);
    std::vector<Ex> out;
    const Ex N = symbol(n);
    if (!entire.empty()) {                             // the part without a denominator
        Hyper g;
        g.z = h.z; g.p = entire;
        const Ex T = gosper(g, n);
        if (!T) return NONE;
        out.push_back(negative(substitute(mul({T, at(entire, N), power(h.z, N)}), N, num(n0))));
    }
    for (const Fraction& q : parts) {
        int64_t p, twice;
        if (whole(q.root.p, &p)) {
            if (n0 - p > 40 || n0 <= p) return NONE;
            std::vector<Ex> t{call("polylog", {num(q.k), h.z})};
            for (int64_t m = 1; m < n0 - p; m++) t.push_back(negative(over(power(h.z, num(m)), power(num(m), num(q.k)))));
            out.push_back(mul({q.c, power(h.z, num(p)), add(t)}));
        } else if (q.k == 1 && whole(::times(num(2), q.root.p), &twice)) {
            // Sum of z^m/(m + 1/2) = 2 atanh(sqrt z)/sqrt z
            const int64_t less = (int64_t)std::floor((double)twice / 2 + 0.5);       // n - p = (n - less) + 1/2
            const Ex whole_ = byRoot(h.z, [&](Ex r) { return over(::times(num(2), call("atanh", {r})), r); }, [&](Ex r) { return over(::times(num(2), call("atan", {r})), r); });
            if (!whole_ || n0 < less || n0 - less > 40) return NONE;
            std::vector<Ex> t{whole_};
            for (int64_t m = 0; m < n0 - less; m++) t.push_back(negative(over(power(h.z, num(m)), num(Rational(2 * m + 1, 2)))));
            out.push_back(mul({q.c, power(h.z, num(less)), add(t)}));
        } else return NONE;
    }
    return add(out);
}

// ------------------------------------------------------------------ Everything together

// |x| in an even function is only x
Ex withoutAbsolutes(Ex e) {
    std::vector<Ex> all;
    const std::function<void(Ex)> look = [&](Ex a) { if (a->isCall("abs") && std::find(all.begin(), all.end(), a) == all.end()) all.push_back(a); for (Ex b : a->args) look(b); };
    look(e);
    if (all.size() > 4) return e;
    for (Ex a : all) {
        const Ex other = substitute(e, a, a->args[0]);
        int good = 0, tried = 0;
        for (int i = 0; i < 10; i++) {
            const double u = valueOf(e, i), v = valueOf(other, i);
            if (!std::isfinite(u) && !std::isfinite(v)) continue;
            tried++;
            good += std::fabs(u - v) <= 1e-9 * (1 + std::fabs(u));
        }
        if (tried > 2 && good == tried) e = other;
    }
    return e;
}

// Sum from a whole number to infinity
Ex infiniteSum(Ex term, const std::string& n, int64_t n0) {
    const Ex N = symbol(n);
    // (-1)^n and other values that repeat
    std::vector<Ex> rational, out;
    const Ex flat = expand(term);
    bool alternates = false;
    for (Ex t : termsOf(flat)) {
        Hyper h;
        if (!hyperOf(t, n, h)) return NONE;
        if (h.wave) {
            // The angles that repeat: sin(n pi/2)
            Ex a, b;
            linear(h.wave->args[0], n, a, b);
            const Ex turns = over(a, ::times(num(2), constantPi()));
            if (turns->isNumber() && turns->number.d <= 12 && !h.factorials && (h.z->is(1) || h.z->is(-1))) {
                const int64_t period = turns->number.d * (h.z->is(-1) && turns->number.d % 2 ? 2 : 1);
                std::vector<Ex> each;
                for (int64_t k = 0; k < period; k++) each.push_back(substitute(t, N, ::plus(::times(num(period), N), num(n0 + k))));
                Ex total = add(each);
                const std::function<Ex(Ex)> turn = [&](Ex e) -> Ex {                   // the whole turns go out
                    if (e->isCall("sin") || e->isCall("cos")) { Ex p, q; if (linear(e->args[0], n, p, q)) { const Ex k = over(p, ::times(num(2), constantPi())); if (k->isNumber() && k->number.integer()) return call(e->name, {q}); } }
                    if (e->form == Form::Power && e->args[0]->is(-1)) { Ex p, q; int64_t k; if (linear(e->args[1], n, p, q) && whole(p, &k) && k % 2 == 0) return power(num(-1), q); }
                    return rebuild(e, turn);
                };
                total = turn(total);
                const Ex r = has(total, n) ? rationalSum(total, n, num(0)) : zero(total) ? num(0) : NONE;
                if (!r) return NONE;
                out.push_back(r);
                continue;
            }
            const Ex r = waveSum(h, n, num(n0));
            if (r) { out.push_back(r); continue; }
            return NONE;
        }
        if (h.factorials) { const Ex r = hyperSum(h, n, t, n0); if (!r) return NONE; out.push_back(r); continue; }
        if (h.z->is(1)) rational.push_back(t);
        else if (h.z->is(-1)) { alternates = true; rational.push_back(t); }
        else { const Ex r = powerSum(h, n, n0); if (!r) return NONE; out.push_back(r); }
    }
    if (!rational.empty()) {
        Ex f = add(rational);
        Ex r = NONE;
        if (alternates) {
            const std::function<Ex(Ex)> even = [&](Ex e) -> Ex { if (e->form == Form::Power && e->args[0]->is(-1)) { Ex p, q; int64_t k; if (linear(e->args[1], n, p, q) && whole(p, &k) && k % 2 == 0) return power(num(-1), q); } return rebuild(e, even); };
            const Ex pair = ::plus(even(substitute(f, N, ::times(num(2), N))), even(substitute(f, N, ::plus(::times(num(2), N), num(1)))));
            const int64_t from = (n0 + (n0 % 2 != 0)) / 2;
            r = rationalSum(pair, n, num(from));
            if (r && n0 % 2 != 0) r = ::plus(r, valueAt(f, n, num(n0)));
        } else r = rationalSum(f, n, num(n0));
        if (!r) return NONE;
        out.push_back(r);
    }
    return withoutAbsolutes(add(out));
}

// All the whole numbers
Ex doubleSum(Ex term, const std::string& n) {
    const Ex more = infiniteSum(term, n, 1), less = infiniteSum(substitute(term, symbol(n), negative(symbol(n))), n, 1);
    return more && less ? add({valueAt(term, n, num(0)), more, less}) : NONE;
}

// f(n + 1)/f(n) without the factorials
Ex ratioOf(Ex t, const std::string& n) {
    const Ex N = symbol(n);
    std::vector<Ex> out;
    for (Ex f : factorsOf(t)) {
        if (!has(f, n)) continue;
        Ex base = f, k = num(1);
        if (f->form == Form::Power && !has(f->args[1], n)) { base = f->args[0]; k = f->args[1]; }
        if (base->isCall("fact")) {
            Ex a, b;
            int64_t many;
            if (linear(base->args[0], n, a, b) && whole(a, &many) && many >= 1 && many <= 12) { std::vector<Ex> p; for (int64_t i = 1; i <= many; i++) p.push_back(::plus(base->args[0], num(i))); out.push_back(power(mul(p), k)); continue; }
        }
        if (f->form == Form::Power && !has(f->args[0], n)) { out.push_back(power(f->args[0], simpler(expand(minus(substitute(f->args[1], N, ::plus(N, num(1))), f->args[1]))))); continue; }
        out.push_back(over(substitute(f, N, ::plus(N, num(1))), f));
    }
    return mul(out);
}

std::string number(Ex e) { return plainText(e); }

// The tests. sizes: the term without its waves
struct Tested { int state = 0; Ex condition = nullptr; std::string why; int sign = 0; };
Tested test(Ex term, const std::string& n) {
    Tested out;
    const Ex N = symbol(n);
    // Take out what only changes the sign
    std::vector<Ex> size, turning;
    bool alternates = false, many = false;
    for (Ex f : factorsOf(term)) {
        if (f->form == Form::Power && !has(f->args[0], n) && has(f->args[1], n) && signAlways(f->args[0]) < 0) { alternates = !alternates; size.push_back(power(simpler(negative(f->args[0])), f->args[1])); }
        else if ((f->isCall("sin") || f->isCall("cos"))) { Ex a, b; if (linear(f->args[0], n, a, b)) turning.push_back(f); else { size.push_back(f); many = true; } }
        else if (f->form == Form::Power && !has(f->args[0], n) && has(f->args[1], n) && !signAlways(f->args[0]) && !f->args[0]->unit) { size.push_back(power(call("abs", {f->args[0]}), f->args[1])); }
        else size.push_back(f);
    }
    Ex b = mul(size);
    if (b->unit) return out;
    const Ex end = infinity();
    // How it changes from one term to the next
    const Ex ratio = ratioOf(b, n);
    const Limit r = limitOf(ratio, n, end, Side::Right);
    if (r.value && !r.none) {
        const Ex q = r.value == infinity() ? r.value : simpler(call("abs", {r.value}));
        if (q == infinity()) { out.state = -1; out.why = "It does not converge: each term is much larger than the one before"; out.sign = alternates || !turning.empty() ? 0 : signFar(b, n) % 2; return out; }
        const Ex d = minus(q, num(1));
        if (!zero(d)) {
            const int s = signAlways(d);
            if (s < 0) { out.state = 1; out.why = q->is(0) ? "It converges: the ratio of two terms goes to 0" : "It converges: each term is " + number(q) + " times the one before (ratio test)"; return out; }
            if (s > 0) { out.state = -1; out.why = "It does not converge: each term is " + number(q) + " times the one before (ratio test)"; out.sign = alternates || !turning.empty() ? 0 : signFar(b, n) % 2; return out; }
            out.state = 1; out.condition = compare('<', q, num(1)); out.why = "It converges when the ratio of two terms is less than 1";
            return out;
        }
    }
    // Its terms must go to 0
    const Limit l = limitOf(b, n, end, Side::Right);
    if ((l.none && !many) || (l.value && !l.value->is(0) && !(l.value->isNumber() && l.value->is(0)))) {
        if (l.value && !endless(l.value) && zero(l.value)) {} else {
            out.state = -1;
            out.why = l.none ? "It does not converge: its terms do not go to 0" : endless(l.value) ? "It does not converge: its terms grow without end" : "It does not converge: " + std::string(alternates || !turning.empty() ? "the size of its terms goes to " : "its terms go to ") + number(l.value) + ", not to 0";
            if (!alternates && turning.empty() && l.value) out.sign = l.value == infinity() ? 1 : l.value == negative(infinity()) ? -1 : signAlways(l.value);
            return out;
        }
    }
    // As 1/n^p
    const int s = signFar(b, n);
    if (s == 0) { out.state = 1; out.why = "All its terms are 0"; return out; }
    const Ex positive_ = s == -1 ? negative(b) : b;
    const auto conditional = [&](const char* bare) {
        if (!alternates && turning.empty()) { out.state = -1; out.why = bare; out.sign = s == 2 ? 0 : s; return; }
        // The size must always decrease
        if (s != 2 && signFar(differentiate(positive_, n), n) == -1 && l.value) {
            out.state = 1;
            out.why = turning.empty() ? "It converges because its signs alternate and its terms decrease to 0 (Leibniz). Without the signs it would not" : "It converges because the wave has as much above as below and its size decreases to 0 (Dirichlet). Without the wave it would not";
        }
    };
    const Limit p = s == 2 ? Limit() : limitOf(negative(over(ln(positive_), ln(N))), n, end, Side::Right);
    if (p.value) {
        const Ex d = p.value == infinity() ? p.value : minus(p.value, num(1));
        if (p.value == infinity() || (!endless(p.value) && !zero(d) && signAlways(d) > 0)) { out.state = 1; out.why = p.value == infinity() ? "It converges: its terms decrease faster than any power of 1/" + n : "It converges: its terms decrease as 1/" + n + "^" + number(p.value) + ", and the exponent is larger than 1"; return out; }
        if (endless(p.value) || (!zero(d) && signAlways(d) < 0)) { conditional(("It does not converge: its terms decrease as 1/" + n + "^" + number(p.value) + ", and the exponent is not larger than 1").c_str()); return out; }
        if (!zero(d)) { out.state = 1; out.condition = compare('>', simpler(p.value), num(1)); out.why = "It converges when the exponent is larger than 1"; return out; }
        // As 1/n: the logarithms decide
        const Limit q = limitOf(negative(over(ln(::times(N, positive_)), ln(ln(N)))), n, end, Side::Right);
        if (q.value && (q.value == infinity() || (!endless(q.value) && !zero(minus(q.value, num(1))) && signAlways(minus(q.value, num(1))) > 0))) { out.state = 1; out.why = "It converges: its terms decrease faster than 1/(" + n + " ln " + n + ")"; return out; }
        if (q.value) { conditional(("It does not converge: its terms decrease as 1/" + n + ", as the harmonic series" + (zero(q.value) ? "" : ", or almost")).c_str()); return out; }
    }
    // Bounded waves inside: their size is enough
    if (many || s == 2) {
        const std::function<Ex(Ex)> bounded = [&](Ex e) -> Ex { return e->isCall("sin") || e->isCall("cos") ? num(1) : e->form == Form::Product || (e->form == Form::Power && e->args[1]->isNumber() && e->args[1]->number.n > 0) ? rebuild(e, bounded) : e; };
        const Ex c = bounded(b);
        if (c != b) { const Tested t = test(c, n); if (t.state == 1 && !t.condition) return t; }
    }
    return out;
}

// Whole sum of fractions and other ones: 1/n - 1/(n + 1) converges, although each one does not
Tested testAll(Ex term, const std::string& n) {
    const Ex joined = together(expand(term));
    Tested t = test(joined->form == Form::Sum ? joined : joined, n);
    if (t.state || term->form != Form::Sum) return t;
    // Each one by itself
    std::string why;
    for (Ex a : termsOf(expand(term))) { const Tested one = test(a, n); if (one.state != 1 || one.condition) return t; why = one.why; }
    t.state = 1; t.why = why;
    return t;
}

} // namespace

// ------------------------------------------------------------------ What the program uses

Series seriesOf(char op, Ex term, const std::string& n, Ex first, Ex last) {
    Series out;
    term = withFactorials(term);
    const Ex N = symbol(n);
    if (last == negative(infinity()) || first == infinity()) return out;
    if (first == negative(infinity())) {
        if (op != '+') return out;
        if (last != infinity()) return seriesOf(op, substitute(term, N, negative(N)), n, negative(last), infinity());
        const Tested a = testAll(term, n), b = testAll(substitute(term, N, negative(N)), n);
        out.converges = a.state == 1 && b.state == 1 ? 1 : a.state == -1 || b.state == -1 ? -1 : 0;
        out.why = a.state == -1 ? a.why : b.state == -1 ? b.why : a.why;
        out.condition = a.condition ? a.condition : b.condition;
        if (out.converges < 0) { if (a.state == b.state && a.sign && a.sign == b.sign) out.value = a.sign > 0 ? infinity() : negative(infinity()); return out; }
        try { out.value = doubleSum(term, n); } catch (const AlgebraError&) {} catch (const ExpressionError&) {}
        return out;
    }
    int64_t n0;
    if (!whole(first, &n0)) return out;
    if (op == '*') {
        // The sum of the logarithms
        Hyper h;
        const Ex t = together(expand(term));
        const Limit l = limitOf(term, n, infinity(), Side::Right);
        if (l.value && !endless(l.value) && !zero(minus(l.value, num(1)))) {
            const int small = signAlways(minus(call("abs", {l.value}), num(1)));
            out.converges = small < 0 ? 1 : -1;
            out.why = small < 0 ? "Its factors go to " + number(l.value) + ", so it goes to 0" : "It does not converge: its factors go to " + number(l.value) + ", not to 1";
            if (small < 0) out.value = num(0);
            return out;
        }
        const Tested s = test(simpler(minus(t, num(1))), n);
        out.converges = s.state; out.condition = s.condition;
        if (s.state == 1) out.why = "It converges: the sum of what its factors have over 1 converges too";
        if (s.state < 0) { out.why = "It does not converge: the sum of what its factors have over 1 does not"; if (s.sign) { out.value = s.sign > 0 ? infinity() : num(0); if (s.sign < 0) { out.converges = 1; out.why = "It goes to 0: its factors are less than 1, and they go to 1 too slowly"; } } return out; }
        try {
            if (!s.state || !hyperOf(t, n, h) || h.wave || h.factorials || !h.z->is(1) || !h.c->isNumber()) return out;
            std::vector<Root> tops;
            if (!rootsOf(h.p, 1, tops)) return out;
            // Each (n - p) is a factorial, and the symmetric ones are a sine
            std::vector<std::pair<Root, int>> all;
            for (const Root& r : tops) all.push_back({r, r.order});
            for (const Root& r : h.poles) all.push_back({r, -r.order});
            std::vector<Ex> parts;
            std::vector<bool> done(all.size(), false);
            const Ex pi = constantPi();
            for (size_t i = 0; i < all.size(); i++) {
                if (done[i]) continue;
                const Root& r = all[i].first;
                if (r.kind) {
                    int64_t twice;
                    if (!whole(simpler(::times(num(2), r.half)), &twice)) return out;
                    size_t other = all.size();
                    for (size_t k = i + 1; k < all.size(); k++) if (!done[k] && all[k].first.kind == r.kind && all[k].first.half == r.half && all[k].second == all[i].second) other = k;
                    if (other == all.size() || twice % 2) return out;
                    done[other] = true;
                    // Product of 1/((m - s)(m + s)) from m = 1: fact(-s) fact(s) = pi s/sin(pi s)
                    const Ex s = r.side, u = ::times(pi, s);
                    const Ex pair = over(call(r.kind == 2 ? "sinh" : "sin", {u}), u);
                    std::vector<Ex> k{pair};
                    const int64_t from = n0 - twice / 2;                             // m = n - half
                    if (from > 40 || from < -40) return out;
                    const auto one = [&](int64_t m) { return ::plus(num(m * m), ::times(num(r.kind == 2 ? 1 : -1), ::times(s, s))); };
                    // fact(from - 1 - s) fact(from - 1 + s) with the ones that are missing
                    for (int64_t m = 1; m < from; m++) k.push_back(power(one(m), num(-1)));
                    for (int64_t m = from; m < 1; m++) k.push_back(one(m));
                    parts.push_back(power(mul(k), num(all[i].second)));
                } else parts.push_back(power(call("fact", {simpler(minus(num(n0 - 1), r.p))}), num(-all[i].second)));
                done[i] = true;
            }
            out.value = withoutAbsolutes(mul(parts));
        } catch (const AlgebraError&) {} catch (const ExpressionError&) {}
        return out;
    }
    Tested t;
    try { t = testAll(term, n); } catch (const AlgebraError&) {} catch (const ExpressionError&) {}
    out.converges = t.state; out.why = t.why; out.condition = t.condition;
    if (t.state < 0) { if (t.sign) out.value = t.sign > 0 ? infinity() : negative(infinity()); return out; }
    try {
        // One that telescopes: the last part goes to its limit
        Ex value = NONE;
        const Ex joined = together(expand(term));
        for (const Ex form : {term, joined}) {
            Hyper h;
            if (value || form->form == Form::Sum || !hyperOf(form, n, h) || h.wave) continue;
            if (!h.factorials && h.poles.empty() && !h.z->is(1)) {}                   // z^n P(n)
            const Ex T = gosper(h, n);
            if (!T) continue;
            const Ex whole_ = ::times(T, form);
            const Limit l = t.condition ? Limit{num(0), false, "", nullptr, nullptr} : limitOf(whole_, n, infinity(), Side::Right);
            if (l.value && !endless(l.value)) value = minus(l.value, substitute(whole_, N, first));
        }
        if (!value) value = infiniteSum(term, n, n0);
        if (!value && term->form != Form::Product) value = infiniteSum(joined, n, n0);
        if (!value) { const Ex w = wavesOf(term); if (w != term) value = infiniteSum(w, n, n0); }
        // 1/n^p with any p
        if (!value) for (Ex f : factorsOf(term)) if (f->form == Form::Power && f->args[0] == N && !has(f->args[1], n)) { const Ex c = over(term, f); if (!has(c, n) && n0 >= 1) value = ::times(c, call("zeta", n0 == 1 ? std::vector<Ex>{simpler(negative(f->args[1]))} : std::vector<Ex>{simpler(negative(f->args[1])), num(n0)})); }
        out.value = value;
    } catch (const AlgebraError&) {} catch (const ExpressionError&) {}
    return out;
}

// N (N + 1)(2N + 1)/6 instead of N^3/3 + N^2/2 + N/6
static Ex factored(Ex e) {
    std::set<std::string> names;
    collectVariables(toNode(e), names);
    Poly p;
    if (names.size() != 1 || !polynomial(expand(e), *names.begin(), p) || p.size() < 3 || p.size() > 12 || !std::all_of(p.begin(), p.end(), [](Ex c) { return c->isNumber(); })) return e;
    std::vector<Rational> q;
    for (Ex c : p) q.push_back(c->number);
    Rational scale = q.back();
    std::vector<Ex> out;
    for (const auto& [f, order] : ::factorsOf(q)) {
        int64_t d = 1;
        for (const Rational& c : f) d = std::lcm(d, c.d);
        std::vector<Ex> t;
        for (size_t k = 0; k < f.size(); k++) t.push_back(::times(num(f[k] * Rational(d)), power(symbol(*names.begin()), num((int64_t)k))));
        for (int k = 0; k < order; k++) scale = scale / Rational(d);
        out.push_back(power(add(t), num(order)));
    }
    out.push_back(num(scale));
    const Ex r = mul(out);
    return zero(minus(r, e)) && sizeOf(r) < sizeOf(e) ? r : e;
}

static Ex plainSum(char op, Ex term, const std::string& n, Ex first, Ex last) {
    const Ex N = symbol(n), after = ::plus(last, num(1));
    try {
        if (!has(term, n)) { const Ex count = simpler(minus(after, first)); return op == '+' ? ::times(count, term) : power(term, count); }
        if (op == '*') {
            Hyper h;
            if (!hyperOf(together(expand(term)), n, h) || h.wave || h.factorials) return NONE;
            std::vector<Root> tops;
            if (!rootsOf(h.p, 1, tops)) return NONE;
            const Ex count = simpler(minus(after, first));
            std::vector<Ex> out;
            if (!h.z->is(1)) out.push_back(power(h.z, simpler(closedSum('+', N, n, first, last))));
            const Ex c = simpler(::times(h.c, h.p.back()));
            if (!c->is(1)) out.push_back(power(c, count));
            const auto one = [&](const Root& r, int k) {
                if (r.p->unit) throw AlgebraError("complex");
                out.push_back(power(over(call("fact", {simpler(minus(last, r.p))}), call("fact", {simpler(minus(minus(first, r.p), num(1)))})), num(k * r.order)));
            };
            for (const Root& r : tops) one(r, 1);
            for (const Root& r : h.poles) one(r, -1);
            return mul(out);
        }
        // Each term, but the fractions together
        std::vector<Ex> out, fractions;
        for (Ex t : termsOf(expand(term))) {
            Hyper h;
            if (!hyperOf(t, n, h)) return NONE;
            if (h.wave) {
                Ex a, b;
                linear(h.wave->args[0], n, a, b);
                if (!h.poles.empty() || h.p.size() != 1 || h.factorials || !h.z->is(1)) return NONE;
                // c cos(a n + b): the sine of half the turns over the sine of half a turn
                const Ex half = over(a, num(2));
                out.push_back(mul({h.c, h.p[0], over(call("sin", {expand(::times(half, minus(after, first)))}), call("sin", {half})), call(h.wave->name, {expand(::plus(b, ::times(half, ::plus(first, last))))})}));
                continue;
            }
            if (h.z->is(1) && !h.factorials) { fractions.push_back(t); continue; }
            const Ex T = gosper(h, n);
            if (!T) return NONE;
            const Ex w = ::times(T, t);
            out.push_back(minus(substitute(w, N, after), substitute(w, N, first)));
        }
        if (!fractions.empty()) {
            const Ex f = together(add(fractions));
            Hyper h;
            Ex done = NONE;
            if (hyperOf(f, n, h)) {
                if (const Ex T = gosper(h, n)) { const Ex w = ::times(T, f); done = minus(substitute(w, N, after), substitute(w, N, first)); }
                else {
                    Poly entire;
                    std::vector<Fraction> parts;
                    if (!split(h, n, entire, parts)) return NONE;
                    trim(entire);
                    std::vector<Ex> t;
                    if (!entire.empty()) t.push_back(closedSum('+', at(entire, N), n, first, last));
                    for (const Fraction& q : parts) {
                        if (q.root.p->unit) return NONE;
                        t.push_back(q.k == 1 ? ::times(q.c, minus(call("harmonic", {simpler(minus(last, q.root.p))}), call("harmonic", {simpler(minus(minus(first, q.root.p), num(1)))})))
                                             : ::times(q.c, minus(call("zeta", {num(q.k), simpler(minus(first, q.root.p))}), call("zeta", {num(q.k), simpler(minus(after, q.root.p))}))));
                    }
                    done = add(t);
                }
            }
            if (!done) return NONE;
            out.push_back(done);
        }
        return factored(add(out));
    } catch (const AlgebraError&) {} catch (const ExpressionError&) {}
    return NONE;
}

Ex closedSum(char op, Ex term, const std::string& n, Ex first, Ex last) {
    const Ex t = withFactorials(term);
    if (const Ex r = plainSum(op, t, n, first, last)) return t == term ? r : withBinomials(r);
    if (op != '+' || !has(t, n)) return NONE;
    std::set<std::string> names;                       // the letters of the end are first
    std::vector<std::string> order;
    for (Ex e : {last, first, t}) { std::set<std::string> now; collectVariables(toNode(e), now); for (const std::string& v : now) if (v != n && names.insert(v).second) order.push_back(v); }
    // (-1)^k binom(n, k)/(k + 1) is also something at k = -1, which is added and subtracted
    Ex begin = first, extra = num(0), body = t;
    {
        std::vector<Ex> f = factorsOf(t);
        const Ex K = symbol(n);
        for (size_t i = 0; i < f.size(); i++) {        // k! (k + 1) = (k + 1)!
            if (f[i]->form != Form::Power || !f[i]->args[1]->is(-1)) continue;
            for (Ex& g : f) if (g->form == Form::Power && g->args[1]->is(-1) && g->args[0]->isCall("fact") && has(g, n) && expand(minus(f[i]->args[0], ::plus(g->args[0]->args[0], num(1))))->is(0)) {
                g = power(call("fact", {f[i]->args[0]}), num(-1));
                f.erase(f.begin() + (long)i); i = (size_t)-1;
                break;
            }
        }
        int64_t start;
        if (const Ex whole_ = mul(f); f.size() < factorsOf(t).size() && whole(first, &start)) {
            const Ex at_ = withBinomials(simpler(substitute(whole_, K, num(start - 1))));
            if (!zero(at_) && !has(at_, n)) { begin = num(start - 1); extra = at_; body = whole_; }
        }
    }
    for (const std::string& v : order) {
        if (!has(t, v)) continue;
        try { if (!zero(extra)) if (const Ex r = zeilberger(body, n, v, begin, last)) return simpler(minus(r, extra)); } catch (const AlgebraError&) {} catch (const ExpressionError&) {}
        try { if (const Ex r = zeilberger(t, n, v, first, last)) return r; } catch (const AlgebraError&) {} catch (const ExpressionError&) {}
    }
    return NONE;
}

// ------------------------------------------------------------------ Exact values

Rational bernoulli(int n) {
    static const std::vector<Rational> known = [] {
        std::vector<Rational> b{1};
        for (int m = 1; m <= 24; m++) {
            Rational sum = 0, choose_ = 1;
            for (int k = 0; k < m; k++) { sum = sum + choose_ * b[(size_t)k]; choose_ = choose_ * Rational(m + 1 - k, k + 1); }
            b.push_back(Rational(0) - sum / Rational(m + 1));
        }
        return b;
    }();
    if (n > 24) throw AlgebraError("number too large");
    return known[(size_t)n];
}

Ex exactZeta(Ex s, Ex a) {
    int64_t k;
    const Ex pi = constantPi();
    if (a && !a->is(1)) {
        if (!whole(s, &k) || !a->isNumber() || k < 2 || k > 12) return nullptr;
        const Rational q = a->number;
        if (q.integer() && (q.n < 1 || q.n > 40)) return nullptr;
        const auto less = [&](Rational from, int64_t count) { std::vector<Ex> t; for (int64_t i = 0; i < count; i++) t.push_back(power(num(from + Rational(i)), num(-k))); return add(t); };
        if (q.integer()) return minus(call("zeta", {s}), less(1, q.n - 1));
        const int64_t down = (int64_t)std::floor(q.value());
        if (down > 40 || down < -40) return nullptr;
        if (down > 0) { const Rational r = q - Rational(down); return minus(call("zeta", {s, num(r)}), less(r, down)); }
        if (down < 0) return plus(call("zeta", {s, num(q - Rational(down))}), less(q, -down));
        if (q == Rational(1, 2)) return times(minus(power(num(2), s), num(1)), call("zeta", {s}));
        if (q.value() > 0.5) {                         // both sides together are the derivatives of the cotangent
            const std::string x = "a'";
            Ex f = times(pi, over(call("cos", {times(pi, symbol(x))}), call("sin", {times(pi, symbol(x))})));
            Rational factorial = 1;
            for (int64_t i = 1; i < k; i++) { f = negative(differentiate(f, x)); factorial = factorial * Rational(i); }
            const Rational r = Rational(1) - q;
            const Ex both = over(substitute(f, symbol(x), num(r)), num(factorial));   // zeta(s, r) + (-1)^s zeta(s, 1 - r)
            const Ex other = minus(both, call("zeta", {s, num(r)}));
            return expand(k % 2 ? negative(other) : other);
        }
        return nullptr;
    }
    if (!whole(s, &k)) return nullptr;
    if (k == 1) throw AlgebraError("zeta of 1");
    if (k == 0) return num({-1, 2});
    if (k < 0 && k > -20) return num(Rational(0) - bernoulli((int)(1 - k)) / Rational(1 - k));
    if (k > 0 && k % 2 == 0 && k <= 14) {              // (2 pi)^k |B_k|/(2 k!)
        Rational r = bernoulli((int)k);
        if (r.n < 0) r = -r;
        for (int64_t i = 1; i <= k; i++) r = r * Rational(2, i);
        return times(num(r / Rational(2)), power(pi, num(k)));
    }
    return nullptr;
}

Ex exactHarmonic(Ex x) {
    if (!x->isNumber()) return nullptr;
    const Rational v = x->number;
    if (v.integer()) {
        if (v.n < 0) throw AlgebraError("harmonic of a negative number");
        if (v.n > 30) return nullptr;
        Rational r = 0;
        for (int64_t i = 1; i <= v.n; i++) r = r + Rational(1, i);
        return num(r);
    }
    const int64_t down = (int64_t)std::floor(v.value());
    if (down > 30 || down < -30) return nullptr;
    if (down != -1) {                                  // harmonic(x) = harmonic(x - 1) + 1/x
        std::vector<Ex> t{call("harmonic", {num(v - Rational(down + 1))})};
        for (int64_t i = 0; i < down + 1; i++) t.push_back(num(Rational(1) / (v - Rational(i))));
        for (int64_t i = 1; i <= -(down + 1); i++) t.push_back(num(Rational(-1) / (v + Rational(i))));
        return add(t);
    }
    // Theorem of Gauss for the digamma of p/q, with p/q = x + 1
    const Rational r = v + Rational(1);
    const int64_t p = r.n, q = r.d;
    if (q != 2 && q != 3 && q != 4 && q != 6 && q != 8 && q != 12) return nullptr;
    const Ex pi = constantPi();
    const auto angle = [&](int64_t a, int64_t b) { return times(num(Rational(a, b)), pi); };
    std::vector<Ex> t{negative(ln(num(2 * q))), negative(times(over(pi, num(2)), over(call("cos", {angle(p, q)}), call("sin", {angle(p, q)}))))};
    for (int64_t n = 1; n <= (q - 1) / 2; n++) t.push_back(mul({num(2), call("cos", {angle(2 * n * p, q)}), ln(call("sin", {angle(n, q)}))}));
    return expand(add(t));
}

Ex exactPolylog(Ex s, Ex x) {
    int64_t k;
    if (x->is(0)) return num(0);
    if (!whole(s, &k)) return nullptr;
    if (k == 1) return negative(ln(minus(num(1), x)));
    if (k == 0) return over(x, minus(num(1), x));
    if (k > 1 && x->is(1)) return call("zeta", {s});
    if (k > 1 && x->is(-1)) return negative(times(minus(num(1), power(num(2), num(1 - k))), call("zeta", {s})));
    if (k == 2 && x == num({1, 2})) return minus(over(power(constantPi(), num(2)), num(12)), over(power(ln(num(2)), num(2)), num(2)));
    if (k < 0 && k > -8) { const std::string v = "x'"; Ex f = over(symbol(v), minus(num(1), symbol(v))); for (int64_t i = 0; i < -k; i++) f = times(symbol(v), differentiate(f, v)); return substitute(f, symbol(v), x); }
    return nullptr;
}

// ------------------------------------------------------------------ With numbers

double zetaOf(double s, double a) {
    if (s == 1) return a > 0 || a != std::floor(a) ? INFINITY : NAN;
    if (std::isnan(s) || std::isnan(a)) return NAN;
    double sum = 0;
    if (a <= 0) {                                      // the first ones, which can be negative
        if (a == std::floor(a) || a < -1e5) return NAN;
        if (s != std::floor(s)) return NAN;
        while (a <= 0) { sum += std::pow(a, -s); a += 1; }
    }
    if (s < -6 && a == 1) {                            // the other side of its symmetry
        if (s == 2 * std::floor(s / 2)) return 0;
        return 2 * std::pow(2 * 3.14159265358979323846, s - 1) * std::sin(3.14159265358979323846 * s / 2) * std::tgamma(1 - s) * zetaOf(1 - s, 1);
    }
    // Euler and Maclaurin: the first terms, and the integral of the others with its corrections
    static const double B[] = {1.0 / 6, -1.0 / 30, 1.0 / 42, -1.0 / 30, 5.0 / 66, -691.0 / 2730, 7.0 / 6, -3617.0 / 510};
    const int first = a > 12 ? 0 : 12;
    for (int i = 0; i < first; i++) sum += std::pow(a + i, -s);
    const double x = a + first;
    double all = std::pow(x, 1 - s) / (s - 1) + 0.5 * std::pow(x, -s), k = s * std::pow(x, -s - 1) / 2;
    for (int i = 0; i < 8; i++) {
        all += B[i] * k;
        k *= (s + 2 * i + 1) * (s + 2 * i + 2) / ((2 * i + 3) * (2 * i + 4) * x * x);
    }
    return sum + all;
}

double harmonicOf(double x) {
    if (std::isnan(x)) return x;
    const double pi = 3.14159265358979323846, gamma = 0.57721566490153286061;
    double z = x + 1, r = 0;
    if (z <= 0 && z == std::floor(z)) return NAN;
    if (z < 0.5) { r = -pi / std::tan(pi * z); z = 1 - z; }
    while (z < 9) { r -= 1 / z; z += 1; }
    const double w = 1 / (z * z);
    return r + gamma + std::log(z) - 0.5 / z - w * (1.0 / 12 - w * (1.0 / 120 - w * (1.0 / 252 - w * (1.0 / 240 - w * (1.0 / 132 - w * 691.0 / 32760)))));
}

double lambertOf(double k, double x) {
    const double s = 2.71828182845904523536 * x + 1;
    if (std::isnan(x) || s < -1e-15 || (k != 0 && k != -1) || (k == -1 && x >= 0)) return NAN;
    if (s <= 0) return -1;
    if (std::isinf(x)) return x;
    double w = k == -1 ? (x > -0.25 ? std::log(-x) - std::log(-std::log(-x)) : -1 - std::sqrt(2 * s)) : x < -0.25 ? -1 + std::sqrt(2 * s) : x < 3 ? 0.8 * std::log1p(x) : std::log(x) - std::log(std::log(x));
    for (int i = 0; i < 40; i++) {                     // Halley
        const double e = std::exp(w), f = w * e - x, d = e * (w + 1);
        if (d == 0) break;
        const double step = f / (d - (w + 2) * f / (2 * w + 2));
        if (!std::isfinite(step)) break;
        w -= step;
        if (std::fabs(step) < 1e-16 * (1 + std::fabs(w))) break;
    }
    return w;
}

double polylogOf(double s, double x) {
    if (std::isnan(s) || std::isnan(x) || x > 1) return NAN;
    if (x == 1) return s > 1 ? zetaOf(s, 1) : INFINITY;
    if (x == 0) return 0;
    if (s == 1) return -std::log1p(-x);
    if (s == 0) return x / (1 - x);
    const auto direct = [&](double v) { double sum = 0, p = 1; for (int n = 1; n < 400; n++) { p *= v; const double t = p * std::pow(n, -s); sum += t; if (std::fabs(t) < 1e-17 * std::fabs(sum)) break; } return sum; };
    if (std::fabs(x) <= 0.55) return direct(x);
    if (x < -1) {
        if (s != std::floor(s) || s < 0) return s < 0 && s == std::floor(s) ? (std::fmod(-s, 2) == 0 ? -1 : 1) * polylogOf(s, 1 / x) : NAN;
        const double l = std::log(-x);
        double sum = std::pow(l, s) / std::tgamma(s + 1);
        for (int k = 1; 2 * k <= s; k++) sum += 2 * (1 - std::pow(2, 1 - 2 * k)) * zetaOf(2 * k, 1) * std::pow(l, s - 2 * k) / std::tgamma(s - 2 * k + 1);
        return -(std::fmod(s, 2) == 0 ? 1 : -1) * polylogOf(s, 1 / x) - sum;
    }
    if (x < 0) return std::pow(2, 1 - s) * polylogOf(s, x * x) - polylogOf(s, -x);
    // Near 1, as powers of ln x
    const double m = std::log(x);
    double sum = 0, p = 1;
    const bool integer = s == std::floor(s) && s >= 1;
    for (int k = 0; k < 60; k++) {
        if (k) p *= m / k;
        if (integer && k == (int)s - 1) { double h = 0; for (int i = 1; i <= k; i++) h += 1.0 / i; sum += p * (h - std::log(-m)); continue; }
        const double t = p * zetaOf(s - k, 1);
        sum += t;
        if (k > 8 && std::fabs(p) * (1 + std::fabs(t / (p == 0 ? 1 : p))) < 1e-17) break;
    }
    if (!integer) sum += std::tgamma(1 - s) * std::pow(-m, s - 1);
    return sum;
}

NumberSum sumNumber(const std::function<Value(double)>& f, double first, bool product) {
    NumberSum out;
    using C = std::complex<double>;
    const auto term = [&](double n) -> C {
        Value v = f(n);
        C c(v.re, v.im);
        return product ? std::log(c) : c;
    };
    const auto finish = [&](C v, double error, int state) {
        if (product) v = std::exp(v);
        if (std::fabs(v.imag()) < 1e-13 * std::abs(v)) v = v.real();
        out.value = v.imag() == 0 ? Value(v.real()) : Value(v.real(), v.imag());
        out.error = error; out.state = state;
    };
    std::vector<C> a, s;
    C total = 0;
    double most = 0;
    int small = 0;
    for (int i = 0; i < 400; i++) {
        const C t = term(first + i);
        if (!std::isfinite(t.real()) || !std::isfinite(t.imag())) { if (product && std::isinf(t.real()) && t.real() < 0) { finish(-INFINITY, 0, 1); out.value = 0; return out; } if (std::isinf(t.real()) && i > 20) { out.state = -1; out.value = t.real(); } return out; }
        total += t;
        a.push_back(t); s.push_back(total);
        most = std::max(most, std::abs(total));
        small = std::abs(t) <= 1e-17 * most ? small + 1 : 0;
        if (small > 12) { finish(total, 1e-16 * most / std::max(std::abs(total), 1e-300), 1); return out; }
    }
    // The terms grow, or they do not go to 0
    double early = 0, late = 0;
    for (int i = 100; i < 200; i++) early = std::max(early, std::abs(a[i]));
    for (int i = 300; i < 400; i++) late = std::max(late, std::abs(a[i]));
    const bool same = std::all_of(a.begin() + 200, a.end(), [&](const C& t) { return t.real() * a.back().real() > 0 && std::fabs(t.imag()) <= 1e-12 * std::fabs(t.real()); });
    // With only one sign, they have to decrease faster than 1/n
    if ((late > 0.97 * early && late > 1e-9) || (same && 400 * std::abs(a[399]) >= 0.9999 * 200 * std::abs(a[199]) && 200 * std::abs(a[199]) >= 0.9999 * 100 * std::abs(a[99]))) {
        out.state = -1; out.value = same ? (a.back().real() > 0 ? INFINITY : -INFINITY) : NAN; out.error = 0;
        if (product) out.value = same && a.back().real() < 0 ? Value(0) : out.value;
        return out;
    }
    // Each method gives its best value and the change of its last steps. Levin can stop at a wrong value with a wave that turns
    // slowly, and from another start it stops at the same one. So when the signs change, another method has to agree
    struct Try { C value = NAN; double error = 1e300; };
    std::vector<Try> tries;
    C best = NAN;
    double error = 1e300;
    const auto next_ = [&] { tries.emplace_back(); };
    const auto offer = [&](C v, double e) { if (std::isfinite(v.real()) && std::isfinite(v.imag()) && e < tries.back().error) tries.back() = {v, e}; };
    const auto compare_ = [&] {
        best = NAN; error = 1e300;
        for (size_t i = 0; i < tries.size(); i++) {
            double e = tries[i].error;
            if (!same) { double near_ = 1e300; for (size_t k = 0; k < tries.size(); k++) if (std::max(k, i) > 2 && k != i) near_ = std::min(near_, std::abs(tries[i].value - tries[k].value) + tries[k].error); e += near_; }
            if (e < error) { error = e; best = tries[i].value; }
        }
    };
    // Levin's transformation u, with the remainder (n + 1) a(n). From several places, and the change of the last step is the error
    for (const int from : {0, 8, 30}) {
        next_();                                       // the first three tries
        std::vector<C> top, low;
        C before = NAN, older = NAN;
        for (int k = 0; k < 34 && from + k < (int)a.size(); k++) {
            const double b = 1;
            const C w = (b + k) * a[from + k];
            if (std::abs(w) == 0) break;
            top.push_back(s[from + k] / w); low.push_back(1.0 / w);
            if (k == 0) continue;
            top[k - 1] = top[k] - top[k - 1]; low[k - 1] = low[k] - low[k - 1];
            double fact = 1;
            const double ratio = (b + k - 1) / (b + k);
            for (int j = 2; j <= k; j++) {
                const double c = (b + k - j) * fact / (b + k);
                top[k - j] = top[k - j + 1] - c * top[k - j]; low[k - j] = low[k - j + 1] - c * low[k - j];
                fact *= ratio;
            }
            const C now = top[0] / low[0];
            offer(now, std::abs(now - before) + std::abs(now - older));
            older = before; before = now;
        }
    }
    compare_();
    // The epsilon algorithm for waves, with one of every 1, 4, 16 and 64 sums: the best ones turn about a quarter in each step
    if (!same && error > 1e-10 * std::max(1e-3, std::abs(best))) {
        std::vector<C> all = s;
        for (const int stride : {1, 4, 16, 64}) {
            next_();
            const size_t need = (size_t)stride * 52;
            Background::spend(256);
            C sum = all.back();
            while (all.size() < need) { const C v = term(first + (double)all.size()); if (!std::isfinite(v.real())) break; sum += v; all.push_back(sum); }
            std::vector<C> q;
            for (size_t i = stride - 1; i < all.size() && q.size() < 52; i += stride) q.push_back(all[i]);
            std::vector<C> p(q.size() + 1, 0);
            for (int j = 1; j < 44 && q.size() > 3; j++) {
                std::vector<C> next;
                for (size_t i = 0; i + 1 < q.size(); i++) { const C d = q[i + 1] - q[i]; if (std::abs(d) < 1e-300) break; next.push_back(p[i + 1] + 1.0 / d); }
                if (next.size() + 1 < q.size()) break;
                p = q; q = next;
                if (j % 2 == 0 && q.size() > 2) offer(q.back(), 2 * (std::abs(q[q.size() - 1] - q[q.size() - 2]) + std::abs(q[q.size() - 1] - q[q.size() - 3])));
            }
            compare_();
            if (error < 1e-9 * std::max(1e-3, std::abs(best))) break;
        }
    }
    // For the ones that decrease slowly, Levin with sums of 2, 4, 8... terms (the transformation d of Levin and Sidi)
    if (error > (same ? 1e-11 : 1e-6) * std::max(1e-3, std::abs(best))) {
        next_();
        std::vector<C> S, w;
        C sum = 0;
        double n = 0;
        bool good = true;
        for (int l = 0; l < 18 && good; l++) {
            const double to = std::ldexp(1.0, l);
            C last = 0;
            for (; n < to; n++) { if (((int)n & 255) == 0) Background::spend(256); last = n < (double)a.size() ? a[(size_t)n] : term(first + n); if (!std::isfinite(last.real())) { good = false; break; } sum += last; }
            S.push_back(sum); w.push_back(to * last);
        }
        // E algorithm: the remainder is w(n) times a series of 1/n
        std::vector<C> P, Q;
        C before = NAN, older = NAN;
        for (size_t k = 0; good && k < S.size() && std::abs(w[k]) > 0; k++) {
            P.push_back(S[k] / w[k]); Q.push_back(1.0 / w[k]);
            for (size_t j = 1; j <= k; j++) {
                const double u = std::ldexp(1.0, -(int)k), v = std::ldexp(1.0, -(int)(k - j)), d = u - v;
                P[k - j] = (P[k - j + 1] - P[k - j]) / d; Q[k - j] = (Q[k - j + 1] - Q[k - j]) / d;
            }
            const C now = P[0] / Q[0];
            offer(now, std::abs(now - before) + std::abs(now - older));
            older = before; before = now;
        }
    }
    compare_();
    // Even slower, as 1/(n ln(n)^2): the formula of Euler and Maclaurin changes the rest of the sum into an integral, and with
    // n = e^t its pieces from t to 2t are again a geometric series
    if (error > 1e-6 * std::max(1e-3, std::abs(best)) && same) {
        next_();
        static const double X[] = {0.0765265211334973, 0.2277858511416451, 0.3737060887154195, 0.5108670019508271, 0.6360536807265150, 0.7463319064601508, 0.8391169718222188, 0.9122344282513259, 0.9639719272779138, 0.9931285991850949};
        static const double W[] = {0.1527533871307258, 0.1491729864726037, 0.1420961093183820, 0.1316886384491766, 0.1181945319615184, 0.1019301198172404, 0.0832767415767048, 0.0626720483341091, 0.0406014298003869, 0.0176140071391521};
        const double from = 100;
        const C slope = (term(first + from + 1) - term(first + from - 1)) / 2.0, bend = (term(first + from + 2) - 2.0 * term(first + from + 1) + 2.0 * term(first + from - 1) - term(first + from - 2)) / 2.0;
        C sum = s[99] + a[100] / 2.0 - slope / 12.0 + bend * (1.0 / 72 + 1.0 / 720);
        std::vector<C> t{sum};
        double low = std::log(first + from);
        for (int k = 0; k < 7 && first >= 0; k++) {
            const double high = k == 6 ? 690 : 2 * low, middle = (low + high) / 2, half = (high - low) / 2;
            if (k == 6 && high < 1.9 * low) break;
            C all = 0;
            for (int i = 0; i < 10; i++) for (const double side : {-1.0, 1.0}) { const double n = std::exp(middle + side * half * X[i]); all += W[i] * half * n * term(n); }
            sum += all;
            t.push_back(sum);
            low = high;
        }
        if (t.size() > 5 && std::isfinite(sum.real())) {
            std::vector<C> p(t.size() + 1, 0), q = t;
            for (int j = 1; q.size() > 1; j++) {
                std::vector<C> next;
                for (size_t i = 0; i + 1 < q.size(); i++) { const C d = q[i + 1] - q[i]; if (std::abs(d) < 1e-300) break; next.push_back(p[i + 1] + 1.0 / d); }
                if (next.size() + 1 < q.size()) break;
                p = q; q = next;
                if (j % 2 == 0 && q.size() > 1) offer(q.back(), std::abs(q[q.size() - 1] - q[q.size() - 2]));
            }
        }
    }
    compare_();
    const double relative = error / std::max(1e-3, std::abs(best));
    if (relative < 1e-5) finish(best, relative, 1);
    return out;
}
