// What goes through the faces of the bricks of a gas, which is almost all the time of its calculation. This file is compiled twice, as
// kernels.cpp: for any processor, and for the ones with AVX2, that do eight faces at a time and not four. See docs/GAS.md
#include "physics/air/gas_kernel.h"

#include <math.h>

#ifdef _MSC_VER
#define INLINE __forceinline
#else
#define INLINE inline __attribute__((always_inline))
#endif

#ifdef KERNELS_AVX2
#include <immintrin.h>
#define KERNELS gasAvx2
namespace {
struct V { __m256 v; INLINE V() {} INLINE V(__m256 a) : v(a) {} INLINE V(float a) : v(_mm256_set1_ps(a)) {} };
enum { WIDE = 8 };
INLINE V load(const float* p) { return _mm256_loadu_ps(p); }
INLINE void store(float* p, V a) { _mm256_storeu_ps(p, a.v); }
INLINE V operator+(V a, V b) { return _mm256_add_ps(a.v, b.v); }
INLINE V operator-(V a, V b) { return _mm256_sub_ps(a.v, b.v); }
INLINE V operator*(V a, V b) { return _mm256_mul_ps(a.v, b.v); }
INLINE V operator/(V a, V b) { return _mm256_div_ps(a.v, b.v); }
INLINE V operator<(V a, V b) { return _mm256_cmp_ps(a.v, b.v, _CMP_LT_OQ); }
INLINE V operator&(V a, V b) { return _mm256_and_ps(a.v, b.v); }
INLINE V low(V a, V b) { return _mm256_min_ps(a.v, b.v); }
INLINE V high(V a, V b) { return _mm256_max_ps(a.v, b.v); }
INLINE V root(V a) { return _mm256_sqrt_ps(a.v); }
INLINE V size(V a) { return _mm256_andnot_ps(_mm256_set1_ps(-0.0f), a.v); }
INLINE V pick(V mask, V yes, V no) { return _mm256_blendv_ps(no.v, yes.v, mask.v); }
INLINE int some(V mask) { return _mm256_movemask_ps(mask.v); }
}
#elif defined(_M_X64) || defined(__x86_64__)
#include <emmintrin.h>
#define KERNELS gasBasic
namespace {
struct V { __m128 v; INLINE V() {} INLINE V(__m128 a) : v(a) {} INLINE V(float a) : v(_mm_set1_ps(a)) {} };
enum { WIDE = 4 };
INLINE V load(const float* p) { return _mm_loadu_ps(p); }
INLINE void store(float* p, V a) { _mm_storeu_ps(p, a.v); }
INLINE V operator+(V a, V b) { return _mm_add_ps(a.v, b.v); }
INLINE V operator-(V a, V b) { return _mm_sub_ps(a.v, b.v); }
INLINE V operator*(V a, V b) { return _mm_mul_ps(a.v, b.v); }
INLINE V operator/(V a, V b) { return _mm_div_ps(a.v, b.v); }
INLINE V operator<(V a, V b) { return _mm_cmplt_ps(a.v, b.v); }
INLINE V operator&(V a, V b) { return _mm_and_ps(a.v, b.v); }
INLINE V low(V a, V b) { return _mm_min_ps(a.v, b.v); }
INLINE V high(V a, V b) { return _mm_max_ps(a.v, b.v); }
INLINE V root(V a) { return _mm_sqrt_ps(a.v); }
INLINE V size(V a) { return _mm_andnot_ps(_mm_set1_ps(-0.0f), a.v); }
INLINE V pick(V mask, V yes, V no) { return _mm_or_ps(_mm_and_ps(mask.v, yes.v), _mm_andnot_ps(mask.v, no.v)); }
INLINE int some(V mask) { return _mm_movemask_ps(mask.v); }
}
#else
#define KERNELS gasBasic
namespace {
struct V { float v; V() {} V(float a) : v(a) {} };
enum { WIDE = 1 };
INLINE V load(const float* p) { return *p; }
INLINE void store(float* p, V a) { *p = a.v; }
INLINE V operator+(V a, V b) { return a.v + b.v; }
INLINE V operator-(V a, V b) { return a.v - b.v; }
INLINE V operator*(V a, V b) { return a.v * b.v; }
INLINE V operator/(V a, V b) { return a.v / b.v; }
INLINE V operator<(V a, V b) { return a.v < b.v ? 1.0f : 0.0f; }
INLINE V operator&(V a, V b) { return a.v != 0 && b.v != 0 ? 1.0f : 0.0f; }
INLINE V low(V a, V b) { return a.v < b.v ? a.v : b.v; }
INLINE V high(V a, V b) { return a.v > b.v ? a.v : b.v; }
INLINE V root(V a) { return sqrtf(a.v); }
INLINE V size(V a) { return fabsf(a.v); }
INLINE V pick(V mask, V yes, V no) { return mask.v != 0 ? yes : no; }
INLINE int some(V mask) { return mask.v != 0; }
}
#endif

namespace {
const float GAMMA = 1.4f, STILL = 1 / 1.4f, PRANDTL = 0.71f;

// Value at the face between c and d, from the means of five bricks. Three parabolas, and only the ones that have no jump inside (TENO5: Fu,
// Hu and Adams, 2016). Where all is smooth it is of fifth order
INLINE V face(V a, V b, V c, V d, V e) {
    const V b0 = b - V(2) * c + d, b1 = c - V(2) * d + e, b2 = a - V(2) * b + c;
    const V s0 = b - d, s1 = V(3) * c - V(4) * d + e, s2 = a - V(4) * b + V(3) * c;
    const V k = V(13 / 12.0f), q = V(0.25f), tiny = V(1e-7f);
    const V r0 = k * b0 * b0 + q * s0 * s0 + tiny, r1 = k * b1 * b1 + q * s1 * s1 + tiny, r2 = k * b2 * b2 + q * s2 * s2 + tiny;
    // A parabola is only left when its changes are more than 5 times smaller or larger than the ones of another one. Almost always none is
    const V large = high(r0, high(r1, r2)), little = low(r0, low(r1, r2));
    if (!some(V(5) * little < large)) return V(1 / 60.0f) * (V(2) * a - V(13) * b + V(47) * c + V(27) * d - V(3) * e);
    const V jump = size(r1 - r2);
    const auto sixth = [&](V r) { const V x = low(V(1) + jump / r, V(1e5f)), y = x * x; return y * y * y; };
    const V g0 = sixth(r0), g1 = sixth(r1), g2 = sixth(r2), least = V(1e-5f) * (g0 + g1 + g2);
    const V w0 = pick(g0 < least, V(0), V(0.6f)), w1 = pick(g1 < least, V(0), V(0.3f)), w2 = pick(g2 < least, V(0), V(0.1f));
    return (w0 * (V(5) * c - b + V(2) * d) + w1 * (V(2) * c + V(5) * d - e) + w2 * (V(2) * a - V(7) * b + V(11) * c)) / (V(6) * (w0 + w1 + w2));
}

template <bool Flat> void row(const GasRow& r) {
    const ptrdiff_t s = r.along, t = r.side, o = r.other;
    const int N = 1 + r.normal, T = 1 + (r.normal + 1) % (Flat ? 2 : 3), O = Flat ? 3 : 1 + (r.normal + 2) % 3;
    const V half(0.5f), one(1), zero(0), more(1 / (GAMMA - 1)), moves(r.slow ? 0.0f : 0.5f), stiff(r.slow ? 1.0f : GAMMA), work(r.slow ? 0.0f : 1.0f);      // moves: of the energy of the speed
    for (int i = 0; i < r.count; i += WIDE) {
        V left[5], right[5], cell[2][5];
        const int order[] = {0, N, T, O, 4};     // density, across the face, along it, and pressure
        for (int k = 0; k < 5; k++) {
            if (Flat && k == 3) { left[k] = right[k] = cell[0][k] = cell[1][k] = zero; continue; }
            const float* p = r.w[order[k]] + i;
            const V a = load(p - 2 * s), b = load(p - s), c = load(p), d = load(p + s), e = load(p + 2 * s), f = load(p + 3 * s);
            left[k] = face(a, b, c, d, e); right[k] = face(f, e, d, c, b);
            cell[0][k] = c; cell[1][k] = d;
        }
        // Next to a very strong shock a parabola can give a density or a pressure that is not possible. Then, the mean of the brick
        V full[2];                               // pressures
        for (int side = 0; side < 2; side++) {
            V* q = side ? right : left;
            const V poor = q[0] < V(0.2f) * cell[side][0], weak = (q[4] + V(STILL)) < V(0.2f) * (cell[side][4] + V(STILL));
            if (some(poor) | some(weak)) for (int k = 0; k < 5; k++) q[k] = pick(poor, cell[side][k], pick(weak, cell[side][k], q[k]));
            full[side] = q[4] + V(STILL);
        }
        // Inside of a strong shock, half of the way to the means. With the parabolas, a shock that moves slowly through the bricks leaves waves behind it that
        // are not real, and they are 8 times larger
        {
            const float* p = r.w[4] + i;
            const V a = load(p - s), b = load(p), c = load(p + s), d = load(p + 2 * s), twice(2 * STILL);
            const V jump = high(size(c - b) / (c + b + twice), high(size(b - a) / (a + b + twice), size(d - c) / (c + d + twice)));
            // Where the air expands, only if the change is very large or almost no air is left
            const float* v = r.w[N] + i;
            const V least = pick(load(v + 2 * s) < load(v - s), V(0.1f), pick(low(b, c) < V(-0.85f * STILL), V(0.1f), V(0.4f)));
            const V in = half * low(one, high(zero, V(6) * (jump - least)));
            if (some(zero < in)) for (int side = 0; side < 2; side++) {
                V* q = side ? right : left;
                for (int k = 0; k < 5; k++) q[k] = q[k] + in * (cell[side][k] - q[k]);
                full[side] = q[4] + V(STILL);
            }
        }
        const V c0 = root(stiff * full[0] / left[0]), c1 = root(stiff * full[1] / right[0]);
        // In slow air the flux of a shock would stop the small swirls (Thornber, Mosedale, Drikakis, Youngs and Williams, 2008). But
        // where a speed goes up and down from each brick to the next one, that is not air, and it has to stop
        const V m0 = left[1] * left[1] + left[2] * left[2] + left[3] * left[3], m1 = right[1] * right[1] + right[2] * right[2] + right[3] * right[3];
        const V slow = low(one, root(high(m0 / (c0 * c0), m1 / (c1 * c1))));
        for (int k = 1; k < (Flat ? 3 : 4); k++) {
            const float* p = r.w[order[k]] + i;
            const V up = cell[1][k] - cell[0][k], zigzag = (up * (cell[0][k] - load(p - s)) < zero) & (up * (load(p + 2 * s) - cell[1][k]) < zero);
            const V mean = half * (left[k] + right[k]), away = half * pick(zigzag, one, slow) * (left[k] - right[k]);
            left[k] = mean + away; right[k] = mean - away;
        }

        // The two waves and the contact between them (HLLC: Toro, Spruce and Speares, 1994)
        const V s0 = low(left[1] - c0, right[1] - c1), s1 = high(left[1] + c0, right[1] + c1);
        const V a0 = left[0] * (s0 - left[1]), a1 = right[0] * (s1 - right[1]);
        const V middle = (right[4] - left[4] + a0 * left[1] - a1 * right[1]) / (a0 - a1);
        const V back = middle < zero;            // the air comes from the right
        V q[5];
        for (int k = 0; k < 5; k++) q[k] = pick(back, right[k], left[k]);
        const V press = pick(back, full[1], full[0]), wave = pick(back, s1, s0), reach = pick(back, high(s1, zero), low(s0, zero));
        const V kinetic = moves * (q[1] * q[1] + q[2] * q[2] + q[3] * q[3]), energy = press * more + q[0] * kinetic;
        const V ahead = wave - q[1], dense = q[0] * ahead / (wave - middle);
        const V mass = q[0] * q[1] + reach * (dense - q[0]);
        V flux[5];
        flux[0] = mass;
        flux[1] = q[0] * q[1] * q[1] + q[4] + reach * (dense * middle - q[0] * q[1]);
        flux[2] = mass * q[2]; flux[3] = mass * q[3];
        if (r.slow) {
            // It is never hotter or colder than what is around it, or a parabola next to something hot would make cold air from nothing (as in MP5: Suresh and Huynh, 1997)
            const auto warm = [&](ptrdiff_t d) { return (load(r.w[4] + i + d) + V(STILL)) / load(r.w[0] + i + d); };
            const V to = mass < zero, t0 = warm(0), t1 = warm(s), c = pick(to, t1, t0), d = pick(to, t0, t1), b = pick(to, warm(2 * s), warm(-s));
            const V ahead2 = d - c, behind2 = V(2) * (c - b), end = c + pick(ahead2 * behind2 < zero, zero, pick(size(ahead2) < size(behind2), ahead2, behind2));
            flux[4] = mass * high(low(c, end), low(high(c, end), press / q[0])) * more;
        }
        else flux[4] = q[1] * (energy + press) + reach * (dense * (energy / q[0] + (middle - q[1]) * (middle + press / (q[0] * ahead))) - energy);
        // A strong shock along the face makes that flux unstable. There, the one without the contact, that is more diffuse
        {
            const float* p = r.w[4] + i;
            const auto jump = [&](ptrdiff_t d) {
                const V a = load(p + d), b = load(p - d), c = load(p + s + d), e = load(p + s - d);
                return high(size(a - b) / (a + b + V(2 * STILL)), size(c - e) / (c + e + V(2 * STILL)));
            };
            V strong = jump(t);
            if (!Flat) strong = high(strong, jump(o));
            strong = low(one, high(zero, V(6) * (strong - V(0.12f))));
            if (some(zero < strong)) {
                const V b0 = low(s0, zero), b1 = high(s1, zero), over = one / (b1 - b0);
                const V e0 = full[0] * more + moves * left[0] * (left[1] * left[1] + left[2] * left[2] + left[3] * left[3]), e1 = full[1] * more + moves * right[0] * (right[1] * right[1] + right[2] * right[2] + right[3] * right[3]);
                const V u0[] = {left[0], left[0] * left[1], left[0] * left[2], left[0] * left[3], e0}, u1[] = {right[0], right[0] * right[1], right[0] * right[2], right[0] * right[3], e1};
                for (int k = 0; k < 5; k++) {
                    const V f0 = left[1] * u0[k] + (k == 1 ? left[4] : k == 4 ? work * left[1] * full[0] : zero), f1 = right[1] * u1[k] + (k == 1 ? right[4] : k == 4 ? work * right[1] * full[1] : zero);
                    flux[k] = flux[k] + strong * ((b1 * f0 - b0 * f1 + b0 * b1 * (u1[k] - u0[k])) * over - flux[k]);
                }
            }
        }

        // Viscosity, that grows with the temperature, and conduction of heat
        if (r.viscosity > 0) {
            const auto across = [&](int k) { const float* p = r.w[order[k]] + i; return V(1.25f) * (cell[1][k] - cell[0][k]) - V(1 / 12.0f) * (load(p + 2 * s) - load(p - s)); };
            const auto beside = [&](int k, ptrdiff_t d) { const float* p = r.w[order[k]] + i; return V(0.25f) * (load(p + d) - load(p - d) + load(p + s + d) - load(p + s - d)); };
            const V t0 = (cell[0][4] + V(STILL)) / cell[0][0], t1 = (cell[1][4] + V(STILL)) / cell[1][0], warm = high(V(0.05f), half * V(GAMMA) * (t0 + t1));
            const V sticky = V(r.viscosity) * root(warm * root(warm));
            const V nn = across(1), tt = beside(2, t), oo = Flat ? zero : beside(3, o);
            const V pull = sticky * (V(4 / 3.0f) * nn - V(2 / 3.0f) * (tt + oo)), shear = sticky * (across(2) + beside(1, t)), twist = Flat ? zero : sticky * (across(3) + beside(1, o));
            flux[1] = flux[1] - pull; flux[2] = flux[2] - shear; flux[3] = flux[3] - twist;
            flux[4] = flux[4] - moves * (pull * (cell[0][1] + cell[1][1]) + shear * (cell[0][2] + cell[1][2]) + twist * (cell[0][3] + cell[1][3])) - sticky * stiff * V(1 / ((GAMMA - 1) * PRANDTL)) * (t1 - t0);
        }
        store(r.f[0] + i, flux[0]); store(r.f[N] + i, flux[1]); store(r.f[T] + i, flux[2]);
        if (!Flat) store(r.f[O] + i, flux[3]);
        store(r.f[4] + i, flux[4]);

        // The smoke goes with the air
        const V from = flux[0] < zero;
        for (int k = 5; k < GAS_VALUES; k++) {
            const float* p = r.w[k] + i;
            const V b = load(p - s), c = load(p), d = load(p + s), e = load(p + 2 * s);
            if (!some(zero < b + c + d + e)) { store(r.f[k] + i, zero); continue; }
            const V a = load(p - 2 * s), f = load(p + 3 * s);
            store(r.f[k] + i, flux[0] * high(zero, face(pick(from, f, a), pick(from, e, b), pick(from, d, c), pick(from, c, d), pick(from, b, e))));
        }
    }
}
void fluxes(const GasRow& r) { r.flat ? row<true>(r) : row<false>(r); }

void values(float* const u[GAS_VALUES], float* const w[GAS_VALUES], const float* air, int count, bool flat, bool slow, GasLimits& out) {
    const V thin(0.005f), weak(0.002f * STILL), half(0.5f), moves(slow ? 0.0f : 0.5f), stiff(slow ? 1.0f : GAMMA);
    V speed(0), mach(0), least(1e9f), lower(1e9f);
    for (int i = 0; i < count; i += WIDE) {
        const V in = load(air + i), solid = in < half;
        V d = load(u[0] + i), x = load(u[1] + i), y = load(u[2] + i), z = flat ? V(0) : load(u[3] + i), e = load(u[4] + i);
        // Written so that something that is not a number is also wrong
        const V right = thin < d;
        if (int lanes = some(right); lanes != (1 << WIDE) - 1) {
            d = pick(right, d, thin); x = pick(right, x, V(0)); y = pick(right, y, V(0)); z = pick(right, z, V(0));
            for (int k = 0; k < WIDE; k++) out.bad += !(lanes >> k & 1);
            store(u[0] + i, d); store(u[1] + i, x); store(u[2] + i, y); if (!flat) store(u[3] + i, z);
        }
        const V over = V(1) / d;
        x = x * over; y = y * over; z = z * over;
        const V fast = x * x + y * y + z * z;
        V p = V(GAMMA - 1) * (e - moves * d * fast);
        const V fine = weak < (p + V(STILL));
        if (int lanes = some(fine); lanes != (1 << WIDE) - 1) {
            p = pick(fine, p, weak - V(STILL));
            for (int k = 0; k < WIDE; k++) out.bad += !(lanes >> k & 1);
            store(u[4] + i, p * V(1 / (GAMMA - 1)) + moves * d * fast);
        }
        const V sound = root(stiff * (p + V(STILL)) * over);
        store(w[0] + i, d); store(w[1] + i, x); store(w[2] + i, y); if (!flat) store(w[3] + i, z); store(w[4] + i, p);
        for (int k = 5; k < GAS_VALUES; k++) store(w[k] + i, load(u[k] + i) * over);
        speed = high(speed, pick(solid, V(0), size(x) + size(y) + size(z) + V(flat ? 2.0f : 3.0f) * sound));
        mach = high(mach, pick(solid, V(0), fast / (sound * sound)));
        least = low(least, pick(solid, V(1e9f), d)); lower = low(lower, pick(solid, V(1e9f), p + V(STILL)));
    }
    float a[WIDE], b[WIDE], c[WIDE], d[WIDE];
    store(a, speed); store(b, mach); store(c, least); store(d, lower);
    for (int k = 0; k < WIDE; k++) {
        if (a[k] > out.speed) out.speed = a[k];
        if (sqrtf(b[k]) > out.mach) out.mach = sqrtf(b[k]);
        if (c[k] < out.thin) out.thin = c[k];
        if (d[k] < out.weak) out.weak = d[k];
    }
}

void advance(float* u, const float* before, const float* change, const float* air, float keep, float step, int count) {
    const V k(keep), rest(1 - keep), h(step);
    for (int i = 0; i < count; i += WIDE) {
        const V now = load(u + i) + h * load(change + i) * load(air + i);
        store(u + i, keep == 0 ? now : k * load(before + i) + rest * now);
    }
}
}

extern const GasKernels KERNELS = {fluxes, values, advance};
