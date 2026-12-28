// Numbers with many digits: the four operations, the usual functions, and the value of an expression. See digits.h
#include "numeric/digits.h"
#include "base/background.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <functional>

namespace {

// ------------------------------------------------------------------ A number: sign * 0.m0 m1 m2... * B^e, with B = 2^32

thread_local int WORDS = 8;                            // of every result

struct Big {
    int sign = 0;
    int64_t e = 0;
    std::vector<uint32_t> m;                           // the first one is not 0

    Big() = default;
    Big(double v) {
        if (v == 0 || !std::isfinite(v)) { if (v != 0) throw ExpressionError("This has no finite value"); return; }
        sign = v < 0 ? -1 : 1;
        v = std::fabs(v);
        int two;
        double f = std::frexp(v, &two);                // v = f 2^two
        e = two > 0 ? (two + 31) / 32 : -((-two) / 32);
        f = std::ldexp(f, two - 32 * (int)e);
        for (int i = 0; i < 3 && f > 0; i++) { f *= 4294967296.0; const double w = std::floor(f); m.push_back((uint32_t)w); f -= w; }
        tidy();
    }
    bool zero() const { return sign == 0; }
    void tidy() {
        size_t skip = 0;
        while (skip < m.size() && !m[skip]) skip++;
        if (skip) { m.erase(m.begin(), m.begin() + (long)skip); e -= (int64_t)skip; }
        if ((int)m.size() > WORDS) m.resize((size_t)WORDS);
        while (!m.empty() && !m.back()) m.pop_back();
        if (m.empty()) { sign = 0; e = 0; }
    }
    double value() const {
        if (!sign) return 0;
        double f = 0;
        for (size_t i = std::min<size_t>(m.size(), 4); i-- > 0;) f = (f + m[i]) / 4294967296.0;
        if (e > 40) return sign * INFINITY;
        if (e < -40) return 0;
        return sign * std::ldexp(f, (int)(32 * e));
    }
    double log2() const {                              // of its size
        double f = 0;
        for (size_t i = std::min<size_t>(m.size(), 3); i-- > 0;) f = (f + m[i]) / 4294967296.0;
        return sign ? std::log2(f) + 32.0 * (double)e : -INFINITY;
    }
    bool integer() const { return !sign || (e > 0 && (int64_t)m.size() <= e); }
};

int compareSizes(const Big& a, const Big& b) {
    if (!a.sign || !b.sign) return (a.sign != 0) - (b.sign != 0);
    if (a.e != b.e) return a.e < b.e ? -1 : 1;
    for (size_t i = 0; i < std::max(a.m.size(), b.m.size()); i++) {
        const uint32_t x = i < a.m.size() ? a.m[i] : 0, y = i < b.m.size() ? b.m[i] : 0;
        if (x != y) return x < y ? -1 : 1;
    }
    return 0;
}
int compare(const Big& a, const Big& b) { return a.sign != b.sign ? (a.sign < b.sign ? -1 : 1) : a.sign * compareSizes(a, b); }
Big operator-(Big a) { a.sign = -a.sign; return a; }

Big added(const Big& a, const Big& b, bool less) {     // of the sizes, where a is not smaller
    const int64_t shift = a.e - b.e;
    if (shift > WORDS + 1) return a;
    const size_t n = std::min<size_t>(std::max(a.m.size(), b.m.size() + (size_t)shift), (size_t)WORDS + 2);
    Big r;
    r.sign = a.sign; r.e = a.e + 1;
    r.m.assign(n + 1, 0);
    int64_t carry = 0;
    for (size_t i = n; i-- > 0;) {
        const int64_t x = i < a.m.size() ? a.m[i] : 0, y = i >= (size_t)shift && i - (size_t)shift < b.m.size() ? b.m[i - (size_t)shift] : 0;
        int64_t v = less ? x - y + carry : x + y + carry;
        carry = 0;
        if (v < 0) { v += 4294967296LL; carry = -1; } else if (v >= 4294967296LL) { v -= 4294967296LL; carry = 1; }
        r.m[i + 1] = (uint32_t)v;
    }
    r.m[0] = (uint32_t)carry;
    r.tidy();
    return r;
}
Big operator+(const Big& a, const Big& b) {
    if (!a.sign) return b;
    if (!b.sign) return a;
    const int c = compareSizes(a, b);
    if (a.sign != b.sign && c == 0) return {};
    return c >= 0 ? added(a, b, a.sign != b.sign) : added(b, a, a.sign != b.sign);
}
Big operator-(const Big& a, const Big& b) { return a + (-b); }
Big operator*(const Big& a, const Big& b) {
    if (!a.sign || !b.sign) return {};
    Big r;
    r.sign = a.sign * b.sign; r.e = a.e + b.e;
    std::vector<uint32_t> out(a.m.size() + b.m.size(), 0);
    const size_t keep = (size_t)WORDS + 2;
    for (size_t i = a.m.size(); i-- > 0;) {
        if (i > keep) continue;
        uint64_t carry = 0;
        const size_t last = std::min(b.m.size(), keep + 1 > i ? keep + 1 - i : 0);
        for (size_t k = last; k-- > 0;) {
            const uint64_t v = (uint64_t)a.m[i] * b.m[k] + out[i + k + 1] + carry;
            out[i + k + 1] = (uint32_t)v;
            carry = v >> 32;
        }
        for (size_t k = i + 1; carry && k-- > 0;) { const uint64_t v = (uint64_t)out[k] + carry; out[k] = (uint32_t)v; carry = v >> 32; }
    }
    r.m = std::move(out);
    r.tidy();
    return r;
}
Big timesSmall(Big a, uint32_t k) {
    if (!a.sign || !k) return {};
    uint64_t carry = 0;
    for (size_t i = a.m.size(); i-- > 0;) { const uint64_t v = (uint64_t)a.m[i] * k + carry; a.m[i] = (uint32_t)v; carry = v >> 32; }
    if (carry) { a.m.insert(a.m.begin(), (uint32_t)carry); a.e++; }
    a.tidy();
    return a;
}
Big overSmall(Big a, uint32_t k) {
    if (!a.sign) return a;
    a.m.resize((size_t)WORDS + 1, 0);
    uint64_t left = 0;
    for (uint32_t& w : a.m) { const uint64_t v = (left << 32) + w; w = (uint32_t)(v / k); left = v % k; }
    a.tidy();
    return a;
}
int turns() { return (int)std::ceil(std::log2(WORDS * 32 / 45.0 + 1)) + 1; }       // of Newton
Big inverse(const Big& a) {
    if (!a.sign) throw ExpressionError("This divides by 0");
    if (a.m.size() == 1) { Big r = overSmall(Big(1), a.m[0]); r.sign = a.sign; r.e = r.e - a.e + 1; return r; }
    Big f = a;
    f.e = 0; f.sign = 1;                               // from 1/B to 1
    Big x(1 / f.value());
    for (int i = turns(); i-- > 0;) x = x + x * (Big(1) - f * x);
    x.e -= a.e; x.sign = a.sign;
    return x;
}
Big operator/(const Big& a, const Big& b) { return a * inverse(b); }
Big squareRoot(const Big& a) {
    if (a.sign < 0) throw ExpressionError("This goes through complex numbers, and digits works with real ones");
    if (!a.sign) return a;
    Big f = a;
    const int64_t half = a.e >= 0 ? a.e / 2 : -((-a.e + 1) / 2);
    f.e = a.e - 2 * half;                              // 0 or 1
    Big y(1 / std::sqrt(f.value()));
    for (int i = turns(); i-- > 0;) y = y + overSmall(y * (Big(1) - f * y * y), 2);
    Big r = f * y;
    r = r + overSmall((f - r * r) * y, 2);
    r.e += half;
    return r;
}
Big floorOf(const Big& a) {
    if (!a.sign || a.integer()) return a;
    Big r = a;
    if (a.e <= 0) return a.sign < 0 ? Big(-1) : Big();
    r.m.resize((size_t)a.e);
    r.tidy();
    return a.sign < 0 ? r - Big(1) : r;
}
int64_t toWhole(const Big& a) { const double v = a.value(); if (std::fabs(v) > 9e15) throw ExpressionError("This number is too large"); return (int64_t)std::llround(v); }
Big powerOf(Big a, int64_t n) {
    if (n < 0) return inverse(powerOf(a, -n));
    Big r(1);
    for (; n; n >>= 1) { if (n & 1) r = r * a; if (n > 1) a = a * a; }
    return r;
}
bool tiny(const Big& term, const Big& sum) { return !term.sign || (sum.sign && term.e < sum.e - WORDS - 1); }
void work(long n = 1) { Background::spend(n * (20L * WORDS + WORDS * WORDS)); }

// ------------------------------------------------------------------ Constants, for the digits of now

const Big& kept(const char* name, const std::function<Big()>& make) {
    thread_local std::map<std::pair<std::string, int>, Big> all;
    const auto key = std::make_pair(std::string(name), WORDS);
    if (const auto it = all.find(key); it != all.end()) return it->second;
    if (all.size() > 200) all.clear();
    const Big v = make();
    return all[key] = v;
}
Big arctanOfInverse(uint32_t n) {                      // atan(1/n)
    Big t = overSmall(Big(1), n), r = t;
    for (uint32_t k = 3;; k += 2) { t = -overSmall(t, n * n); if (tiny(t, r)) return r; r = r + overSmall(t, k); }
}
const Big& PI_() { return kept("pi", [] { return timesSmall(timesSmall(arctanOfInverse(5), 4) - arctanOfInverse(239), 4); }); }
const Big& LN2() { return kept("ln2", [] { Big t = overSmall(Big(2), 3), r = t; for (uint32_t k = 3;; k += 2) { t = overSmall(t, 9); if (tiny(t, r)) return r; r = r + overSmall(t, k); } }); }
Big exponential(const Big& x);
const Big& E_() { return kept("e", [] { return exponential(Big(1)); }); }

// ------------------------------------------------------------------ Functions

Big scaled(Big a, int64_t two) {                       // a 2^two
    if (!a.sign) return a;
    const int64_t words = two >= 0 ? two / 32 : -((-two + 31) / 32);
    a.e += words;
    return timesSmall(a, 1u << (two - 32 * words));
}
Big exponential(const Big& x) {
    if (!x.sign) return Big(1);
    if (x.value() > 1e9) throw ExpressionError("This number is too large");
    if (x.value() < -1e9) return {};
    work();
    const int64_t k = std::llround(x.value() / 0.69314718055994531);
    const int half = 6 + (int)std::sqrt(WORDS * 8.0);
    const Big r = scaled(k ? x - LN2() * Big((double)k) : x, -half);
    Big t = r, s = r;                                  // e^r - 1, so the small ones keep their digits
    for (uint32_t n = 2; t.sign; n++) { t = overSmall(t * r, n); if (tiny(t, s)) break; s = s + t; }
    for (int i = 0; i < half; i++) s = scaled(s, 1) + s * s;
    return scaled(s + Big(1), k);
}
Big logarithm(const Big& x) {
    if (x.sign < 0) throw ExpressionError("This goes through complex numbers, and digits works with real ones");
    if (!x.sign) throw ExpressionError("The logarithm of 0 is infinite");
    const double two = std::floor(x.log2() + 0.5);
    const Big f = scaled(x, -(int64_t)two);            // near 1
    Big y(std::log(f.value()));
    const Big near = f - Big(1);
    if (near.sign && near.log2() < -30) y = near;
    for (int bits = 40; bits < 40 * WORDS + 80; bits *= 3) { const Big v = exponential(y); y = y + scaled((f - v) / (f + v), 1); }
    return two ? y + LN2() * Big(two) : y;
}
void waves(const Big& x, Big& sine, Big& cosine) {
    work();
    const double size = x.log2();
    if (size > 32.0 * WORDS - 40) throw ExpressionError("This angle is too large");
    const Big half = scaled(PI_(), -1);
    const Big q = floorOf(x / half + Big(0.5));
    const Big r = x - half * q;
    const int cut = 4 + (int)std::sqrt(WORDS * 4.0);
    const Big a = scaled(r, -cut), a2 = a * a;
    Big t = a, s = a;
    for (uint32_t n = 2; t.sign; n += 2) { t = -overSmall(t * a2, n * (n + 1)); if (tiny(t, s)) break; s = s + t; }
    // 1 - cos, so it keeps its digits
    t = scaled(a2, -1); Big c = t;
    for (uint32_t n = 3; t.sign; n += 2) { t = -overSmall(t * a2, n * (n + 1)); if (tiny(t, c)) break; c = c + t; }
    for (int i = 0; i < cut; i++) { const Big o = scaled(s, 1) * (Big(1) - c); c = scaled(s * s, 1); s = o; }
    const Big k = Big(1) - c;
    const Big four = q - scaled(floorOf(scaled(q, -2)), 2);
    switch (toWhole(four)) {
    case 0: sine = s; cosine = k; break;
    case 1: sine = k; cosine = -s; break;
    case 2: sine = -s; cosine = -k; break;
    default: sine = -k; cosine = s;
    }
}
Big sine(const Big& x) { Big s, c; waves(x, s, c); return s; }
Big cosine(const Big& x) { Big s, c; waves(x, s, c); return c; }
Big arctangent(Big x) {
    if (!x.sign) return x;
    const bool turned = compareSizes(x, Big(1)) > 0;
    const int sign = x.sign;
    x.sign = 1;
    if (turned) x = inverse(x);
    int half = 0;
    for (const int most = 3 + (int)std::sqrt(WORDS * 2.0); half < most && x.log2() > -most; half++) x = x / (Big(1) + squareRoot(Big(1) + x * x));
    const Big x2 = x * x;
    Big t = x, r = x;
    for (uint32_t k = 3; t.sign; k += 2) { t = -(t * x2); if (tiny(t, r)) break; r = r + overSmall(t, k); }
    r = scaled(r, half);
    if (turned) r = scaled(PI_(), -1) - r;
    r.sign *= sign;
    work(2);
    return r;
}
Big arcsine(const Big& x) {
    const Big left = (Big(1) - x) * (Big(1) + x);
    if (left.sign < 0) throw ExpressionError("This goes through complex numbers, and digits works with real ones");
    if (!left.sign) return x.sign > 0 ? scaled(PI_(), -1) : -scaled(PI_(), -1);
    return arctangent(x / squareRoot(left));
}
Big hyperbolicSine(const Big& x) {
    if (x.log2() < -8) { const Big x2 = x * x; Big t = x, r = x; for (uint32_t n = 2; t.sign; n += 2) { t = overSmall(t * x2, n * (n + 1)); if (tiny(t, r)) break; r = r + t; } return r; }
    const Big v = exponential(x);
    return scaled(v - inverse(v), -1);
}
Big hyperbolicArctangent(const Big& x) { return scaled(logarithm((Big(1) + x) / (Big(1) - x)), -1); }

struct Precision {                                     // more digits for a while
    const int before = WORDS;
    explicit Precision(int more) { WORDS += more; }
    ~Precision() { WORDS = before; }
};

// x!, with the formula of J. L. Spouge, "Computation of the gamma, digamma, and trigamma functions", SIAM J. Numer. Anal. 31, 1994
Big factorial(const Big& x) {
    if (x.integer()) {
        if (x.sign < 0) throw ExpressionError("The factorial of a negative whole number is infinite");
        const int64_t n = toWhole(x);
        if (n <= 3000) { Big r(1); for (int64_t i = 2; i <= n; i++) r = timesSmall(r, (uint32_t)i); work(1 + n / 50); return r; }
    }
    if (x.value() < -0.5) { const Big p = PI_() * x; return p / (sine(p) * factorial(-x)); }          // x! (-x)! = pi x/sin(pi x)
    if (x.value() > 1e7) throw ExpressionError("This factorial is too large");
    const int a = (int)std::ceil(WORDS * 32 * 0.3771 / 1 + 4);     // each unit gives 2.65 bits
    Precision more(WORDS / 2 + 2);
    work(a);
    Big sum = squareRoot(scaled(PI_(), 1)), c = exponential(Big((double)a - 1));          // e^(a - k)/(k - 1)!, without its power
    const Big inverseE = inverse(E_());
    for (int k = 1; k < a; k++) {
        const Big root_ = squareRoot(Big((double)(a - k))) * powerOf(Big((double)(a - k)), k - 1);
        const Big one = c * root_ / (x + Big((double)k));
        sum = k % 2 ? sum + one : sum - one;
        c = overSmall(c * inverseE, (uint32_t)k);
    }
    const Big z = x + Big((double)a);
    return exponential((x + Big(0.5)) * logarithm(z) - z) * sum;
}
// The constant of Euler: R. P. Brent and E. M. McMillan, "Some new algorithms for high-precision computation of Euler's constant", 1980
const Big& GAMMA_() {
    return kept("gamma", [] {
        Precision more(3);
        const uint32_t n = (uint32_t)std::ceil(WORDS * 32 * 0.1733) + 2;       // e^(-4n) is the error
        Big b(1), a, v(1), u;                          // b = n^k/k!, squared
        a = u = -logarithm(Big((double)n));
        for (uint32_t k = 1; k < 20 * n; k++) {
            b = overSmall(overSmall(timesSmall(timesSmall(b, n), n), k), k);
            a = overSmall(overSmall(timesSmall(timesSmall(a, n), n), k) + b, k);
            u = u + a; v = v + b;
            if (k > n && tiny(b, v) && tiny(a, u)) break;
        }
        work(8L * n);
        return u / v;
    });
}
// P. Borwein, "An efficient algorithm for the Riemann zeta function", 2000
Big zetaOfBig(const Big& s) {
    const Big one = s - Big(1);
    if (!one.sign) throw ExpressionError("zeta(1) is infinite");
    if (s.value() < 0.5) {                             // zeta(s) = 2^s pi^(s-1) sin(pi s/2) (-s)! zeta(1-s)
        if (s.integer() && toWhole(s) % 2 == 0) return s.sign ? Big() : Big(-0.5);
        return exponential(s * LN2() + (s - Big(1)) * logarithm(PI_())) * sine(scaled(PI_() * s, -1)) * factorial(-s) * zetaOfBig(Big(1) - s);
    }
    const int n = (int)std::ceil(WORDS * 32 / 2.54) + 3;
    Precision more(2);
    std::vector<Big> d;
    Big t = inverse(Big((double)n)), sum;              // (n + i - 1)! 4^i/((n - i)! (2 i)!)
    t = t;
    for (int i = 0; i <= n; i++) {
        sum = sum + t;
        d.push_back(sum);
        if (i < n) t = overSmall(overSmall(timesSmall(timesSmall(timesSmall(t, (uint32_t)(n + i)), (uint32_t)(n - i)), 4), (uint32_t)(2 * i + 1)), (uint32_t)(2 * i + 2));
    }
    work(4L * n);
    Big r;
    const bool whole = s.integer() && s.value() < 200;
    const int64_t w = whole ? toWhole(s) : 0;
    for (int k = 0; k < n; k++) {
        const Big p = whole ? inverse(powerOf(Big((double)k + 1), w)) : exponential(-(s * logarithm(Big((double)k + 1))));
        const Big one_ = (d[(size_t)k] - d[(size_t)n]) * p;
        r = k % 2 ? r - one_ : r + one_;
    }
    return -(r / (d[(size_t)n] * (Big(1) - exponential((Big(1) - s) * LN2()))));
}
Big errorFunction(const Big& x) {                      // 2x e^(-x^2)/sqrt(pi) sum of (2x^2)^n/(1 3 5...(2n + 1))
    if (!x.sign) return x;
    const Big x2 = x * x;
    if (x2.value() > WORDS * 32 * 0.7 + 20) return x.sign > 0 ? Big(1) : Big(-1);
    const Big y = scaled(x2, 1);
    Big t(1), r(1);
    for (uint32_t n = 1;; n++) { t = overSmall(t * y, 2 * n + 1); if (tiny(t, r)) break; r = r + t; work(); }
    return scaled(x * exponential(-x2) * r / squareRoot(PI_()), 1);
}
// The series of Si, Ci, Ei and of the ones of Bessel change of sign, and what they lose is seen from outside
Big integralSeries(const Big& x, int from, int step, bool turns_) {        // sum of x^k/(k k!)
    Big t(1), r;
    for (int k = 1; k < 200000; k++) {
        t = overSmall(t * x, (uint32_t)k);
        if (k < from || (k - from) % step) continue;
        const Big one = overSmall(t, (uint32_t)k);
        if (k > std::fabs(x.value()) && tiny(one, r)) break;
        r = turns_ && (k - from) / step % 2 ? r - one : r + one;
        work();
    }
    return r;
}
Big bessel(const Big& order, const Big& x, bool same) {
    if (!order.integer() && x.sign < 0) throw ExpressionError("This goes through complex numbers, and digits works with real ones");
    if (order.integer() && order.sign < 0) { const Big r = bessel(-order, x, same); return !same && toWhole(order) % 2 ? -r : r; }
    if (!x.sign) return order.sign ? Big() : Big(1);
    const Big half = scaled(x, -1), h2 = half * half;
    Big t = (order.integer() ? powerOf(half, toWhole(order)) : exponential(order * logarithm(half))) / factorial(order), r = t;
    for (int k = 1; k < 200000; k++) {
        t = overSmall(t * h2, (uint32_t)k) / (order + Big((double)k));
        if (!same) t = -t;
        if (k > std::fabs(half.value()) && tiny(t, r)) break;
        r = r + t;
        work();
    }
    return r;
}
void complete(const Big& k, Big& K, Big& E) {          // with the arithmetic-geometric mean
    Big a(1), b = squareRoot((Big(1) - k) * (Big(1) + k)), sum = scaled(k * k, -1), c;
    if (!b.sign) throw ExpressionError("ellipK(1) is infinite");
    for (int i = 0; i < 60; i++) {
        c = scaled(a - b, -1);
        const Big next = scaled(a + b, -1);
        b = squareRoot(a * b); a = next;
        sum = sum + scaled(c * c, i);
        if (tiny(c * c, a)) break;
    }
    K = PI_() / scaled(a, 1);
    E = K * (Big(1) - sum);
}

// ------------------------------------------------------------------ Decimals

Big ten(int64_t n) { return powerOf(Big(10), n); }
Big fromText(const std::string& s) {                   // 12.5 and 1e-7, with all their digits
    Big r;
    int64_t point = -1, count = 0, exponent = 0;
    bool less = false;
    for (size_t i = 0; i < s.size(); i++) {
        if (s[i] == '-' && i == 0) less = true;
        else if (s[i] == '.') point = count;
        else if (s[i] == 'e' || s[i] == 'E') { exponent = std::atoll(s.c_str() + i + 1); break; }
        else if (std::isdigit((unsigned char)s[i])) { r = timesSmall(r, 10) + Big(s[i] - '0'); count++; }
    }
    const int64_t shift = exponent - (point < 0 ? 0 : count - point);
    r = shift ? shift > 0 ? r * ten(shift) : r / ten(-shift) : r;
    return less ? -r : r;
}
std::string toText(const Big& a, int count) {
    if (!a.sign) return "0";
    int64_t places = (int64_t)std::floor(a.log2() * 0.30102999566398120) + 1;      // before the point
    std::string s;
    for (int again = 0; again < 3; again++) {
        Big y = a;
        y.sign = 1;
        const int64_t shift = count - places;
        y = floorOf((shift >= 0 ? y * ten(shift) : y / ten(-shift)) + Big(0.5));
        // The whole number to base 10^9
        std::vector<uint32_t> w = y.m;
        w.resize((size_t)std::max<int64_t>(y.e, 0), 0);
        s.clear();
        while (!w.empty()) {
            uint64_t left = 0;
            for (uint32_t& x : w) { const uint64_t v = (left << 32) + x; x = (uint32_t)(v / 1000000000u); left = v % 1000000000u; }
            size_t skip = 0;
            while (skip < w.size() && !w[skip]) skip++;
            w.erase(w.begin(), w.begin() + (long)skip);
            char t[12];
            std::snprintf(t, sizeof t, w.empty() ? "%u" : "%09u", (unsigned)left);
            s = t + s;
        }
        if ((int)s.size() == count) break;
        places += (int64_t)s.size() - count;
    }
    const std::string sign = a.sign < 0 ? "-" : "";
    if (places > std::max(count, 21) || places < -5) {
        std::string t = s.substr(0, 1) + "." + s.substr(1);
        return sign + t + "e" + std::to_string(places - 1);
    }
    if (places <= 0) return sign + "0." + std::string((size_t)-places, '0') + s;
    if (places >= (int64_t)s.size()) return sign + s + std::string((size_t)places - s.size(), '0');
    return sign + s.substr(0, (size_t)places) + "." + s.substr((size_t)places);
}

// ------------------------------------------------------------------ Expressions

using Known = std::map<std::string, Big>;

class Calculator {
public:
    Calculator(const Functions& functions, const Values& values) : functions_(functions), values_(values) {}

    Big go(const NodePtr& n, const Known& known) {
        using Type = Node::Type;
        Background::spend(200);
        const auto arg = [&](size_t i) { return go(n->args[i], known); };
        switch (n->type) {
        case Type::Number: {
            if (!n->name.empty()) return fromText(n->name);
            if (std::isinf(n->value)) throw ExpressionError("Infinity can only be an end of an integral or of a sum");
            if (n->value == 3.14159265358979323846) return PI_();
            if (n->value == 2.71828182845904523536) return E_();
            return written(n->value);
        }
        case Type::Variable: {
            if (const auto it = known.find(n->name); it != known.end()) return it->second;
            const auto v = values_.find(n->name);
            if (v == values_.end()) throw ExpressionError("No value for " + n->name);
            if (v->second.im != 0) throw ExpressionError("This goes through complex numbers, and digits works with real ones");
            return written(v->second.re);
        }
        case Type::Imaginary: throw ExpressionError("This goes through complex numbers, and digits works with real ones");
        case Type::Negate: return -arg(0);
        case Type::Binary: {
            if (n->op == '^') return raised(n, known);
            const Big a = arg(0), b = arg(1);
            switch (n->op) {
            case '+': return a + b;
            case '-': return a - b;
            case '*': return a * b;
            default: return a / b;
            }
        }
        case Type::Call: return called(n, known);
        case Type::UserCall: {
            const auto f = functions_.find(n->name);
            if (f == functions_.end() || !f->second.body) throw ExpressionError(n->name + " is not a function");
            Known inside;
            for (size_t i = 0; i < f->second.params.size() && i < n->args.size(); i++) inside[f->second.params[i]] = arg(i);
            if (++depth_ > 60) throw ExpressionError("This function calls itself too many times");
            const Big r = go(f->second.body, inside);
            depth_--;
            return r;
        }
        case Type::Choose: {
            const Big truth = condition(n->args[0], known) ? Big(1) : Big();
            if (truth.sign) return arg(1);
            if (n->args.size() > 2 && n->args[2]) return arg(2);
            throw ExpressionError("Outside of its restriction this has no value");
        }
        case Type::Loop: return loop(n, known);
        default: throw ExpressionError("digits works with normal functions, sums and integrals, and this has another thing inside");
        }
    }

private:
    const Functions& functions_;
    const Values& values_;
    int depth_ = 0;

    static Big written(double v) {                     // 0.1 is what was written, and not the nearest number of the processor
        if (v == std::floor(v) && std::fabs(v) < 1e15) return Big(v);
        char t[40];
        for (int d = 15; d <= 17; d++) { std::snprintf(t, sizeof t, "%.*g", d, v); if (std::strtod(t, nullptr) == v) break; }
        // 1/3 of a formula is a fraction with a small denominator
        if (std::strlen(t) > 15) for (int q = 3; q < 2000; q++) { const double p = std::round(v * q); if (std::fabs(p) < 1e6 && p / q == v) return Big(p) / Big((double)q); }
        return fromText(t);
    }
    bool condition(const NodePtr& n, const Known& known) {
        if (n->type != Node::Type::Compare) throw ExpressionError("This condition cannot be used with digits");
        if (n->op == '&') return condition(n->args[0], known) && condition(n->args[1], known);
        const int c = compare(go(n->args[0], known), go(n->args[1], known));
        return n->op == '<' ? c < 0 : n->op == '>' ? c > 0 : n->op == 'L' ? c <= 0 : n->op == 'G' ? c >= 0 : c == 0;
    }
    Big raised(const NodePtr& n, const Known& known) {
        const Big a = go(n->args[0], known);
        const NodePtr& p = n->args[1];
        // Roots: x^(1/3) of a negative number is complex, as in the rest of the program
        const Big b = go(p, known);
        if (b.integer() && std::fabs(b.value()) < 1e9) return powerOf(a, toWhole(b));
        if (!a.sign) { if (b.sign > 0) return a; throw ExpressionError("This divides by 0"); }
        if (compare(b, Big(0.5)) == 0) return squareRoot(a);
        if (a.sign < 0) throw ExpressionError("This goes through complex numbers, and digits works with real ones");
        if (n->args[0]->type == Node::Type::Number && n->args[0]->value == 2.71828182845904523536) return exponential(b);
        return exponential(b * logarithm(a));
    }
    Big called(const NodePtr& n, const Known& known) {
        std::vector<Big> a;
        for (const NodePtr& p : n->args) a.push_back(go(p, known));
        const std::string& f = n->name;
        const Big& x = a[0];
        const auto among = [&](std::initializer_list<const char*> names) { return std::any_of(names.begin(), names.end(), [&](const char* m) { return f == m; }); };
        if (a.size() == 1) {
            if (f == "sin") return sine(x);
            if (f == "cos") return cosine(x);
            if (f == "tan") { Big s, c; waves(x, s, c); return s / c; }
            if (f == "sec") return inverse(cosine(x));
            if (f == "csc") return inverse(sine(x));
            if (f == "cot") { Big s, c; waves(x, s, c); return c / s; }
            if (among({"asin", "arcsin"})) return arcsine(x);
            if (among({"acos", "arccos"})) return scaled(PI_(), -1) - arcsine(x);
            if (among({"atan", "arctan"})) return arctangent(x);
            if (f == "sinh") return hyperbolicSine(x);
            if (f == "cosh") { const Big v = exponential(x); return scaled(v + inverse(v), -1); }
            if (f == "tanh") { const Big s = hyperbolicSine(x), v = exponential(x); return s / scaled(v + inverse(v), -1); }
            if (among({"asinh", "arcsinh"})) { const Big q = squareRoot(Big(1) + x * x); return x.sign < 0 ? -logarithm(q - x) : logarithm(q + x); }
            if (among({"acosh", "arccosh"})) return logarithm(x + squareRoot((x - Big(1)) * (x + Big(1))));
            if (among({"atanh", "arctanh"})) return hyperbolicArctangent(x);
            if (f == "exp") return exponential(x);
            if (f == "ln") return logarithm(x);
            if (f == "log") return logarithm(x) / logarithm(Big(10));
            if (f == "sqrt") return squareRoot(x);
            if (f == "cbrt") { if (!x.sign) return x; Big b = x; b.sign = 1; Big r = exponential(overSmall(logarithm(b), 3)); r.sign = x.sign; return r; }
            if (f == "abs") return x.sign < 0 ? -x : x;
            if (f == "floor") return floorOf(x);
            if (f == "ceil") return -floorOf(-x);
            if (f == "round") return floorOf(x + Big(0.5));
            if (f == "sign") return Big(x.sign);
            if (f == "step") return x.sign > 0 ? Big(1) : x.sign ? Big() : Big(0.5);
            if (f == "rect") { Big b = x; b.sign = b.sign ? 1 : 0; const int c = compare(b, Big(0.5)); return c < 0 ? Big(1) : c ? Big() : Big(0.5); }
            if (f == "kronecker") return x.sign ? Big() : Big(1);
            if (f == "sinc") { if (!x.sign) return Big(1); const Big p = PI_() * x; return sine(p) / p; }
            if (f == "fact") return factorial(x);
            if (f == "zeta") return zetaOfBig(x);
            if (f == "erf") return errorFunction(x);
            if (f == "erfcx") return exponential(x * x) * (Big(1) - errorFunction(x));
            if (f == "Si") return integralSeries(x, 1, 2, true);
            if (f == "Ci") return GAMMA_() + logarithm(x) - integralSeries(x, 2, 2, true);
            if (f == "Ei") { Big b = x; b.sign = b.sign ? 1 : 0; return GAMMA_() + logarithm(b) + integralSeries(x, 1, 1, false); }
            if (f == "harmonic" && x.integer() && x.sign >= 0 && x.value() < 1e5) { Big r; for (int64_t i = toWhole(x); i > 0; i--) r = r + overSmall(Big(1), (uint32_t)i); work((long)(x.value() / 20)); return r; }
            if (f == "ellipK" || f == "ellipE") { Big K, E; if (f == "ellipE" && compareSizes(x, Big(1)) == 0) return Big(1); complete(x, K, E); return f == "ellipK" ? K : E; }
            if (f == "lambertw") return lambert(Big(), x);
        } else if (a.size() == 2) {
            const Big& y = a[1];
            if (f == "log") return logarithm(x) / logarithm(y);
            if (f == "min") return compare(x, y) < 0 ? x : y;
            if (f == "max") return compare(x, y) > 0 ? x : y;
            if (f == "mod") return x - y * floorOf(x / y);
            if (f == "besselJ" || f == "besselI") return bessel(x, y, f == "besselI");
            if (f == "lambertw") return lambert(x, y);
            if (f == "binom") {
                if (y.integer() && y.value() < 5000) { if (y.sign < 0) return {}; Big r(1); for (int64_t i = 1; i <= toWhole(y); i++) r = overSmall(r * (x - y + Big((double)i)), (uint32_t)i); return r; }
                return factorial(x) / (factorial(y) * factorial(x - y));
            }
            if (among({"atan", "arctan"})) {           // of the point (y, x)
                if (y.sign > 0) return arctangent(x / y);
                if (!y.sign) return x.sign > 0 ? scaled(PI_(), -1) : -scaled(PI_(), -1);
                return x.sign < 0 ? arctangent(x / y) - PI_() : arctangent(x / y) + PI_();
            }
        }
        throw ExpressionError(f + " is not available with many digits");
    }
    static Big lambert(const Big& k, const Big& x) {
        const double start = lambertStart(k.value(), x.value());
        if (!std::isfinite(start)) throw ExpressionError("This goes through complex numbers, and digits works with real ones");
        Big w(start);
        for (int i = turns() + 2; i-- > 0;) { const Big v = exponential(w), d = v * (w + Big(1)); if (!d.sign) break; w = w - (w * v - x) / d; }
        return w;
    }
    static double lambertStart(double k, double x);

    Big loop(const NodePtr& n, Known known) {
        const auto end = [&](size_t i, Big& v) -> int {      // 1 or -1 when it is infinite
            double s = 0;
            try { s = compute(n->args[i], valuesOf(known), functions_).re; } catch (const ExpressionError&) {}
            if (std::isinf(s)) return s > 0 ? 1 : -1;
            v = go(n->args[i], known);
            return 0;
        };
        const NodePtr& body = n->args[2];
        Big a, b;
        const int low = end(0, a), high = end(1, b);
        if (n->op == '+' || n->op == '*') {
            if (low || high < 0) throw ExpressionError("With many digits a sum must have a first term");
            Big r = n->op == '+' ? Big() : Big(1);
            const Big first = -floorOf(-a), last = floorOf(b);
            const double count = high ? INFINITY : (last - first).value() + 1;
            if (!high && count > 200000) throw ExpressionError("This sum has too many terms for so many digits");
            int small = 0;
            Big before;
            for (double i = 0; i < count; i++) {
                known[n->name] = first + Big(i);
                const Big t = go(body, known);
                r = n->op == '+' ? r + t : r * t;
                const Big size = n->op == '+' ? t : t - Big(1);
                if (high) {
                    small = tiny(size, n->op == '+' ? r : Big(1)) ? small + 1 : 0;
                    if (small > 3) return r;
                    // A sum such as 1/n^2 would need more terms than atoms
                    if ((i > 400 && size.sign && before.sign && (size.log2() - before.log2()) * (WORDS * 32) / std::max(1.0, i) * 0 == 0 && i > 60.0 * WORDS + 3000)) throw ExpressionError("This sum converges too slowly to have so many digits. If it has a formula, write digits of the formula");
                    before = size;
                }
            }
            return r;
        }
        if (n->op != 'S') throw ExpressionError("digits works with normal functions, sums and integrals, and this has another thing inside");
        return integral(n->name, body, known, a, b, low, high);
    }
    Values valuesOf(const Known& known) const { Values v = values_; for (const auto& [name, x] : known) v[name] = x.value(); return v; }

    // The points come together at the ends, where the weights go to 0 faster than any exponential
    Big integral(const std::string& x, const NodePtr& body, Known& known, const Big& a, const Big& b, int low, int high) {
        if (low > 0 || high < 0) throw ExpressionError("Write the lower limit first");
        if (!low && !high && compare(a, b) == 0) return {};
        const Big half = low || high ? Big() : scaled(b - a, -1), middle = low || high ? Big() : scaled(a + b, -1), quarter = scaled(PI_(), -1);
        // The place and its weight for one t
        const auto sample = [&](const Big& t, Big& sum) {
            const Big up = exponential(t), down = inverse(up), s = quarter * scaled(up - down, -1), c = quarter * scaled(up + down, -1);
            Big at, weight;
            if (low && high) { const Big v = exponential(s), w = inverse(v); at = scaled(v - w, -1); weight = c * scaled(v + w, -1); }
            else if (low || high) { const Big v = exponential(s); at = low ? b - v : a + v; weight = c * v; }
            else {
                const Big v = exponential(-(s.sign < 0 ? -s : s)), v2 = v * v, d = inverse(Big(1) + v2);          // 1 - tanh = 2 v^2/(1 + v^2)
                const Big left = scaled(v2 * d, 1) * half;
                at = s.sign < 0 ? a + left : b - left;
                weight = half * c * scaled(v2 * d * d, 2);
                if (!s.sign) at = middle;
            }
            known[x] = at;
            Big f;
            try { f = go(body, known); }
            catch (const ExpressionError& e) { if (!low && !high && (compare(at, a) == 0 || compare(at, b) == 0)) return false; if (std::strstr(e.what(), "divides by 0") || std::strstr(e.what(), "infinite")) return false; throw; }
            const Big one = f * weight;
            sum = sum + one;
            return !tiny(one, sum);
        };
        Big sum, before;
        double h = 1;
        sample(Big(), sum);
        double reach = 0;
        for (int level = 0; level < 14; level++) {
            if (level) h /= 2;
            for (const int side : {1, -1}) {
                int small = 0;
                for (int k = 1;; k += level ? 2 : 1) {
                    const double t = k * h;
                    if (t > (reach > 0 ? reach : 7.5)) break;
                    if (sample(Big(side * t), sum)) small = 0; else if (++small > 3 && t > 2) break;
                }
            }
            const Big now = sum * Big(h);
            if (level > 2) {
                const Big change = now - before;
                if (tiny(change, now) || (now.sign && change.log2() < now.log2() - 32.0 * WORDS / 2 - 8) || (!now.sign && !change.sign)) return now;      // the next level would have twice the digits
                if (level > 5 && now.sign && change.log2() > now.log2() - 12) throw ExpressionError("This integral does not converge, or its function has a jump. Divide it where the jump is");
            }
            before = now;
        }
        throw ExpressionError("This integral converges too slowly to have so many digits. Divide it where the function has a corner or a jump");
    }
};

} // namespace

double lambertOf(double k, double x);                  // in sums.cpp
double Calculator::lambertStart(double k, double x) { return lambertOf(k, x); }

Digits digitsOf(const NodePtr& node, int count, const Values& known, const Functions& functions) {
    Precision whole(0);                                // it returns to its value at the end
    int words = count / 9 + 4;                         // each word has 9.6 digits
    WORDS = words;
    Big a = Calculator(functions, known).go(node, {});
    Digits out;
    for (int tries = 0; tries < 9; tries++) {
        words += 2 + words / 3;
        WORDS = words;
        const Big b = Calculator(functions, known).go(node, {}), d = a - b;
        const double digits = !b.sign && !a.sign ? INFINITY : !d.sign ? INFINITY : (b.log2() - d.log2()) * 0.30102999566398120;
        if (digits > count + 1) { out.text = toText(b, count); out.value = b.value(); out.used = (int)(words * 9.6); return out; }
        // Everything cancels, each time with more digits
        if (tries > 1 && b.log2() < -3.33 * count - 20 && b.log2() < a.log2() - 20) { out.text = "0"; out.zero = true; out.used = (int)(words * 9.6); return out; }
        a = b;
    }
    throw ExpressionError("This number loses its digits, also with " + std::to_string((int)(words * 9.6)) + " of them");
}
