// The sum over all the segments of the wires, which is almost all the time of the magnetic field. This file is compiled
// twice, as kernels.cpp: for any processor, and for the ones with AVX2, which do four segments at a time and not two.
// The compilers do not do it by themselves because of the choices, so the instructions are written here
#include <math.h>

#ifdef KERNELS_AVX2
#include <immintrin.h>
#define KERNEL magneticAvx2
typedef __m256d Pack;
enum { WIDE = 4 };
#define F(name) _mm256_##name##_pd
static inline Pack choose(Pack no, Pack yes, Pack sign) { return _mm256_blendv_pd(no, yes, sign); }
#else
#define KERNEL magneticBasic
#if defined(_M_X64) || defined(__x86_64__)
#include <emmintrin.h>
typedef __m128d Pack;
enum { WIDE = 2 };
#define F(name) _mm_##name##_pd
static inline Pack choose(Pack no, Pack yes, Pack sign) { const Pack m = _mm_cmplt_pd(sign, _mm_setzero_pd()); return _mm_or_pd(_mm_and_pd(m, yes), _mm_andnot_pd(m, no)); }
#else
typedef double Pack;
enum { WIDE = 1 };
#define F(name) pack_##name
static inline double pack_add(double a, double b) { return a + b; }
static inline double pack_sub(double a, double b) { return a - b; }
static inline double pack_mul(double a, double b) { return a * b; }
static inline double pack_div(double a, double b) { return a / b; }
static inline double pack_max(double a, double b) { return a > b ? a : b; }
static inline double pack_sqrt(double a) { return sqrt(a); }
static inline double pack_set1(double a) { return a; }
static inline double pack_setzero() { return 0; }
static inline double pack_loadu(const double* a) { return *a; }
static inline void pack_storeu(double* a, double b) { *a = b; }
static inline double choose(double no, double yes, double sign) { return sign < 0 ? yes : no; }
#endif
#endif

static inline Pack plus(Pack a, Pack b) { return F(add)(a, b); }
static inline Pack minus(Pack a, Pack b) { return F(sub)(a, b); }
static inline Pack times(Pack a, Pack b) { return F(mul)(a, b); }
static inline Pack dot(Pack ax, Pack ay, Pack az, Pack bx, Pack by, Pack bz) { return plus(plus(times(ax, bx), times(ay, by)), times(az, bz)); }
static inline double total(Pack a) { double v[WIDE], s = 0; F(storeu)(v, a); for (int i = 0; i < WIDE; i++) s += v[i]; return s; }

// x, y, z: count + 1 nodes, and WIDE numbers more. Between the nodes i and i + 1 there is a segment with the current w[i], which is 0
// between two wires and after the last one. thin: square of the radius of the wire.
// The field of a straight segment (Hanson and Hirshman, 2002), with a and b from its ends to the place, is
// a x b (|a| + |b|)/(|a||b| (|a||b| + a.b)). Beside the segment a.b < 0, the last sum loses its digits, and it is written as
// |a x b|^2/(|a||b| - a.b). There |a x b| is the length by the distance to the wire, so inside of it the field is smaller
void KERNEL(const double* x, const double* y, const double* z, const double* w, int count, double thin, const double* place, double* out) {
    const Pack px = F(set1)(place[0]), py = F(set1)(place[1]), pz = F(set1)(place[2]), radius = F(set1)(thin), tiny = F(set1)(1e-200), one = F(set1)(1.0), zero = F(setzero)();
    Pack sx = zero, sy = zero, sz = zero;
    for (int i = 0; i < count; i += WIDE) {
        const Pack ax = minus(px, F(loadu)(x + i)), ay = minus(py, F(loadu)(y + i)), az = minus(pz, F(loadu)(z + i));
        const Pack bx = minus(px, F(loadu)(x + i + 1)), by = minus(py, F(loadu)(y + i + 1)), bz = minus(pz, F(loadu)(z + i + 1));
        const Pack la = F(sqrt)(dot(ax, ay, az, ax, ay, az)), lb = F(sqrt)(dot(bx, by, bz, bx, by, bz));
        const Pack cx = minus(times(ay, bz), times(az, by)), cy = minus(times(az, bx), times(ax, bz)), cz = minus(times(ax, by), times(ay, bx));
        const Pack dx = minus(ax, bx), dy = minus(ay, by), dz = minus(az, bz);
        const Pack both = times(la, lb), side = dot(ax, ay, az, bx, by, bz);
        const Pack beside = times(both, F(max)(dot(cx, cy, cz, cx, cy, cz), times(dot(dx, dy, dz, dx, dy, dz), radius)));
        const Pack far = times(F(max)(both, radius), plus(both, side));
        const Pack above = choose(one, minus(both, side), side), below = plus(choose(far, beside, side), tiny);
        const Pack f = F(div)(times(times(F(loadu)(w + i), plus(la, lb)), above), below);
        sx = plus(sx, times(f, cx)); sy = plus(sy, times(f, cy)); sz = plus(sz, times(f, cz));
    }
    out[0] = total(sx); out[1] = total(sy); out[2] = total(sz);
}
