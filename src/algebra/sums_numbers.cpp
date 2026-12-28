// zeta, harmonic, polylog and lambertw: their exact values, and with numbers. Also a sum without an end with numbers
#include "algebra/sums_parts.h"
#include "base/background.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <numeric>

using namespace summing;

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
