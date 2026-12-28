// Sums with a last term. Gosper finds the T whose steps are the terms, and Zeilberger a recurrence for the sums of binomials
#include "algebra/sums_parts.h"
#include "base/background.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <numeric>

namespace summing {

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

} // namespace summing
