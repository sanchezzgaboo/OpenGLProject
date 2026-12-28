#ifndef MODULAR_H
#define MODULAR_H

#include "algebra/integrals.h"

#ifdef _MSC_VER
#include <intrin.h>
#endif

// Whole numbers modulo the prime 2^61 - 1, and the value of an expression with them. Only for the integrals
namespace integrals {
// ------------------------------------------------------------------ Integers modulo 2^61 - 1

const uint64_t PRIME = (1ull << 61) - 1;
inline uint64_t reduce(uint64_t a) { a = (a & PRIME) + (a >> 61); return a >= PRIME ? a - PRIME : a; }
inline uint64_t mAdd(uint64_t a, uint64_t b) { return reduce(a + b); }
inline uint64_t mSub(uint64_t a, uint64_t b) { return reduce(a + PRIME - b); }
inline uint64_t mMul(uint64_t a, uint64_t b) {
#ifdef _MSC_VER
    uint64_t high; const uint64_t low = _umul128(a, b, &high);
#else
    const unsigned __int128 p = (unsigned __int128)a * b; const uint64_t low = (uint64_t)p, high = (uint64_t)(p >> 64);
#endif
    return mAdd(low & PRIME, (high << 3) | (low >> 61));
}
inline uint64_t mPow(uint64_t a, uint64_t n) { uint64_t r = 1; for (; n; n >>= 1, a = mMul(a, a)) if (n & 1) r = mMul(r, a); return r; }
inline uint64_t mInverse(uint64_t a) { return mPow(a, PRIME - 2); }
inline uint64_t mInteger(int64_t v) { return v < 0 ? mSub(0, reduce((uint64_t)-v)) : reduce((uint64_t)v); }
inline uint64_t mRational(Rational r) { return mMul(mInteger(r.n), mInverse(mInteger(r.d))); }

// The small fraction that is this number modulo the prime
inline bool reconstruct(uint64_t v, Rational& out) {
    int64_t a = (int64_t)PRIME, b = (int64_t)v, x = 0, y = 1;
    while (b > (1ll << 26)) { const int64_t q = a / b; std::swap(a, b); b -= q * a; std::swap(x, y); y -= q * x; }
    if (std::abs(y) > (1ll << 26) || y == 0) return false;
    out = Rational(b, y);
    return true;
}

struct NoValue {};                                     // a division by 0, or a root that does not exist

// Value of an expression at a random place. The kernels (e^x, ln x, atan x) are independent numbers, but
// e^(2x) = (e^x)^2, sin^2 + cos^2 = 1 and sqrt(u)^2 = u are true
class Sampler {
public:
    explicit Sampler(uint64_t seed) : state_(seed * 0x9E3779B97F4A7C15ull + 1) {}
    uint64_t value(Ex e) {
        if (const auto it = known_.find(e); it != known_.end()) return it->second;
        const uint64_t v = calculate(e);
        return known_[e] = v;
    }

private:
    uint64_t state_;
    std::unordered_map<Ex, uint64_t> known_, exponentials_;
    std::unordered_map<Ex, std::pair<uint64_t, uint64_t>> angles_;
    static const int PARTS = 24;                       // e^(x/24) is the independent number

    uint64_t random() { state_ ^= state_ << 13; state_ ^= state_ >> 7; state_ ^= state_ << 17; return reduce(state_) % (PRIME - 1) + 1; }
    uint64_t inverse(uint64_t a) { if (a == 0) throw NoValue(); return mInverse(a); }
    static std::pair<Ex, int64_t> piece(Ex t) {        // t = piece * k / 24
        Ex rest = t;
        Rational c = 1;
        if (t->isNumber()) { rest = num(1); c = t->number; }
        else if (t->form == Form::Product && t->args[0]->isNumber()) { c = t->args[0]->number; rest = mul({t->args.begin() + 1, t->args.end()}); }
        c = c * Rational(PARTS);
        if (!c.integer() || std::abs(c.n) > 100000) throw AlgebraError("exponent");
        return {rest, c.n};
    }
    uint64_t exponential(Ex u) {
        uint64_t r = 1;
        for (Ex t : u->form == Form::Sum ? u->args : std::vector<Ex>{u}) {
            const auto [rest, k] = piece(t);
            uint64_t& g = exponentials_[rest];
            if (!g) g = random();
            r = mMul(r, mPow(k < 0 ? mInverse(g) : g, (uint64_t)std::abs(k)));
        }
        return r;
    }
    std::pair<uint64_t, uint64_t> angle(Ex u) {        // cos and sin
        using Pair = std::pair<uint64_t, uint64_t>;
        auto turn = [](Pair a, Pair b) { return Pair(mSub(mMul(a.first, b.first), mMul(a.second, b.second)), mAdd(mMul(a.first, b.second), mMul(a.second, b.first))); };
        Pair r{1, 0};
        for (Ex t : u->form == Form::Sum ? u->args : std::vector<Ex>{u}) {
            auto [rest, k] = piece(t);
            auto [it, isNew] = angles_.try_emplace(rest);
            if (isNew) {
                const uint64_t s = random(), d = inverse(mAdd(1, mMul(s, s)));
                it->second = {mMul(mSub(1, mMul(s, s)), d), mMul(mAdd(s, s), d)};
            }
            Pair p = it->second;
            if (k < 0) { p.second = mSub(0, p.second); k = -k; }
            for (; k; k >>= 1, p = turn(p, p)) if (k & 1) r = turn(r, p);
        }
        return r;
    }
    uint64_t calculate(Ex e) {
        switch (e->form) {
        case Form::Number: return mRational(e->number);
        case Form::Sum: { uint64_t r = 0; for (Ex a : e->args) r = mAdd(r, value(a)); return r; }
        case Form::Product: { uint64_t r = 1; for (Ex a : e->args) r = mMul(r, value(a)); return r; }
        case Form::Power: {
            const Ex b = e->args[0], p = e->args[1];
            if (b->form == Form::Constant && b->name == "e") return exponential(p);
            if (!p->isNumber()) return random();
            uint64_t v = value(b);
            if (p->number.d == 2) {                    // the prime is 3 modulo 4, so this is the root when it exists
                const uint64_t r = mPow(v, (PRIME + 1) / 4);
                if (mMul(r, r) != v) throw NoValue();
                v = r;
            } else if (!p->number.integer()) throw AlgebraError("root");
            const int64_t n = p->number.n;
            return mPow(n < 0 ? inverse(v) : v, (uint64_t)std::abs(n));
        }
        case Form::Call: {
            const Ex u = e->args[0];
            const std::string& f = e->name;
            if (f == "sin") return angle(u).second;
            if (f == "cos") return angle(u).first;
            if (f == "tan") { const auto [c, s] = angle(u); return mMul(s, inverse(c)); }
            if (f == "sinh" || f == "cosh" || f == "tanh") {
                const uint64_t g = exponential(u), i = mInverse(g), half = mInverse(2);
                const uint64_t s = mMul(mSub(g, i), half), c = mMul(mAdd(g, i), half);
                return f == "sinh" ? s : f == "cosh" ? c : mMul(s, inverse(c));
            }
            return random();
        }
        default: return random();
        }
    }
};

} // namespace integrals

#endif // MODULAR_H
