// Polynomials with fractions, and the numbers modulo the prime 2^61 - 1. With them a system of equations with exact numbers is as quick
// as one with doubles, and the fractions are found again at the end
#include "algebra/modular.h"

#ifdef _MSC_VER
#include <intrin.h>
#endif
#include <algorithm>
#include <cmath>
#include <complex>
#include <mutex>
#include <numeric>
#include <tuple>

using namespace integrals;

namespace integrals {

using Poly = std::vector<Rational>;                    // from the constant to the highest power

void trim(Poly& p) { while (!p.empty() && p.back() == 0) p.pop_back(); }
Poly multiply(const Poly& a, const Poly& b) {
    if (a.empty() || b.empty()) return {};
    Poly r(a.size() + b.size() - 1);
    for (size_t i = 0; i < a.size(); i++) for (size_t k = 0; k < b.size(); k++) r[i + k] = r[i + k] + a[i] * b[k];
    return r;
}
Poly divide(Poly a, const Poly& b, Poly* rest) {
    Poly q(a.size() >= b.size() ? a.size() - b.size() + 1 : 0);
    for (size_t i = q.size(); i-- > 0;) {
        q[i] = a[i + b.size() - 1] / b.back();
        for (size_t k = 0; k < b.size(); k++) a[i + k] = a[i + k] - q[i] * b[k];
    }
    trim(a);
    if (rest) *rest = a;
    return q;
}
Poly derivative(const Poly& p) { Poly r; for (size_t i = 1; i < p.size(); i++) r.push_back(p[i] * Rational((int64_t)i)); return r; }
Poly monic(Poly p) { const Rational c = p.back(); for (Rational& x : p) x = x / c; return p; }
Poly divisor(Poly a, Poly b) { while (!b.empty()) { Poly r; divide(a, b, &r); a = b; b = r.empty() ? r : monic(r); } return monic(a); }

// Factors without repetition, with rational coefficients. The roots are found with decimals, and each group of
// them that seems to give a rational factor is tested with an exact division
std::vector<Poly> factors(Poly p) {
    using C = std::complex<double>;
    std::vector<Poly> out;
    p = monic(p);
    const int n = (int)p.size() - 1;
    if (n <= 1 || n > 12) { out.push_back(p); return out; }
    std::vector<C> z(n);
    for (int i = 0; i < n; i++) z[i] = std::pow(C(0.4, 0.9), i) * 1.3;
    for (int step = 0; step < 500; step++) {
        double change = 0;
        for (int i = 0; i < n; i++) {
            C v = 1, d = 1;
            for (int k = n - 1; k >= 0; k--) v = v * z[i] + p[k].value();
            for (int k = 0; k < n; k++) if (k != i) d *= z[i] - z[k];
            const C move = v / d;
            z[i] -= move; change = std::max(change, std::abs(move) / (1 + std::abs(z[i])));
        }
        if (change < 1e-15) break;
    }
    int64_t common = 1;
    for (const Rational& c : p) common = common / std::gcd(common, c.d) * c.d;
    for (int size = 1; size <= (int)z.size() / 2; size++) {
        std::vector<int> pick(size);
        std::iota(pick.begin(), pick.end(), 0);
        for (;;) {
            std::vector<C> q{1};
            for (const int i : pick) { q.push_back(0); for (size_t k = q.size() - 1; k > 0; k--) q[k] = q[k - 1] - z[i] * q[k]; q[0] *= -z[i]; }
            bool good = true;
            Poly candidate;
            for (const C& c : q) {
                const double v = c.real() * (double)common;
                if (std::fabs(c.imag()) > 1e-6 * (1 + std::abs(c)) || std::fabs(v - std::round(v)) > 1e-5 || std::fabs(v) > 1e12) { good = false; break; }
                candidate.push_back(Rational(std::llround(v), common));
            }
            Poly rest, quotient;
            if (good) { quotient = divide(p, candidate, &rest); good = rest.empty(); }
            if (good) {
                out.push_back(candidate);
                p = quotient;
                for (int i = size; i-- > 0;) z.erase(z.begin() + pick[i]);
                if ((int)z.size() < 2 * size) break;
                std::iota(pick.begin(), pick.end(), 0);
                continue;
            }
            int i = size - 1;
            while (i >= 0 && pick[i] == (int)z.size() - size + i) i--;
            if (i < 0) break;
            pick[i]++;
            for (int k = i + 1; k < size; k++) pick[k] = pick[k - 1] + 1;
        }
    }
    if (p.size() > 1) out.push_back(p);
    return out;
}

} // namespace integrals

std::vector<std::pair<std::vector<Rational>, int>> factorsOf(std::vector<Rational> p) {
    std::vector<std::pair<Poly, int>> out;
    trim(p);
    p = monic(p);
    // p, its divisor with p'... In each step a factor loses one repetition
    for (int order = 1; p.size() > 1; order++) {
        const Poly repeated = divisor(p, derivative(p)), once = divide(p, repeated, nullptr);
        const Poly later = divisor(once, repeated);
        const Poly own = divide(once, later, nullptr);
        if (own.size() > 1) for (const Poly& f : factors(own)) out.push_back({f, order});
        p = repeated;
    }
    return out;
}

std::vector<std::vector<Rational>> rationalFactors(const std::vector<Rational>& p) { return factors(p); }
