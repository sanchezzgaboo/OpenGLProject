// Whether a sum converges, with the tests of a course, and its value from the methods of the other files. See sums_parts.h
#include "algebra/sums_parts.h"
#include "base/background.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <numeric>

using namespace summing;

namespace {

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
