// The value of a sum without an end: fractions, waves over powers (the Fourier series of books), hypergeometric series, and powers
#include "algebra/sums_parts.h"
#include "base/background.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <numeric>

namespace summing {

// ------------------------------------------------------------------ Fractions

// f = polynomial + sum of c/(n - p)^k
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

} // namespace summing
