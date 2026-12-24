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
static inline bool some(Pack sign) { return _mm256_movemask_pd(sign) != 0; }       // some of them is less than 0
#else
#define KERNEL magneticBasic
#if defined(_M_X64) || defined(__x86_64__)
#include <emmintrin.h>
typedef __m128d Pack;
enum { WIDE = 2 };
#define F(name) _mm_##name##_pd
static inline Pack choose(Pack no, Pack yes, Pack sign) { const Pack m = _mm_cmplt_pd(sign, _mm_setzero_pd()); return _mm_or_pd(_mm_and_pd(m, yes), _mm_andnot_pd(m, no)); }
static inline bool some(Pack sign) { return _mm_movemask_pd(sign) != 0; }
#else
typedef double Pack;
enum { WIDE = 1 };
#define F(name) pack_##name
static inline double pack_add(double a, double b) { return a + b; }
static inline double pack_sub(double a, double b) { return a - b; }
static inline double pack_mul(double a, double b) { return a * b; }
static inline double pack_div(double a, double b) { return a / b; }
static inline double pack_sqrt(double a) { return sqrt(a); }
static inline double pack_set1(double a) { return a; }
static inline double pack_setzero() { return 0; }
static inline double pack_loadu(const double* a) { return *a; }
static inline void pack_storeu(double* a, double b) { *a = b; }
static inline double choose(double no, double yes, double sign) { return sign < 0 ? yes : no; }
static inline bool some(double sign) { return sign < 0; }
#endif
#endif

static inline Pack plus(Pack a, Pack b) { return F(add)(a, b); }
static inline Pack minus(Pack a, Pack b) { return F(sub)(a, b); }
static inline Pack times(Pack a, Pack b) { return F(mul)(a, b); }
static inline Pack dot(Pack ax, Pack ay, Pack az, Pack bx, Pack by, Pack bz) { return plus(plus(times(ax, bx), times(ay, by)), times(az, bz)); }
static inline double total(Pack a) { double v[WIDE], s = 0; F(storeu)(v, a); for (int i = 0; i < WIDE; i++) s += v[i]; return s; }

// The current of a wire is in all its section, and not in a line. If each small piece of the line becomes a ball with the radius of the
// wire and the density 1/sqrt(radius^2 - r^2), seen along a straight wire the section is uniform, and out of the ball nothing changes.
// The part of the ball until r is q(r) = 2/pi (asin(r/a) - r/a sqrt(1 - r^2/a^2)), and its integral along a segment has a formula.
// Unlike with a rule for each segment, the result does not depend on how the curve is divided
static double antiderivative(double z, double beside2, double thin) {
    const double r2 = beside2 + z * z, r = sqrt(r2);
    if (r2 >= thin) return z / r;
    const double a = sqrt(thin), s2 = thin - beside2, s = sqrt(s2), root = sqrt(thin - r2), sine = z / s;
    const double q = 0.63661977236758134 * (asin(r / a) - r * root / thin);
    return z / r * q - 0.63661977236758134 / thin * (s2 * asin(sine > 1 ? 1 : sine < -1 ? -1 : sine) - z * root);
}

static void inside(const double* n, const double* m, double current, double thin, const double* p, double* out) {
    const double dx = m[0] - n[0], dy = m[1] - n[1], dz = m[2] - n[2], length = sqrt(dx * dx + dy * dy + dz * dz);
    if (!(length > 0)) return;
    const double ux = dx / length, uy = dy / length, uz = dz / length, ax = p[0] - n[0], ay = p[1] - n[1], az = p[2] - n[2], along = ax * ux + ay * uy + az * uz;
    const double sx = ax - along * ux, sy = ay - along * uy, sz = az - along * uz;
    double beside2 = sx * sx + sy * sy + sz * sz;
    if (beside2 < 1e-12 * thin) beside2 = 1e-12 * thin;
    const double from = -along, to = length - along;
    double sum = 0;
    if (beside2 >= thin) sum = antiderivative(to, beside2, thin) - antiderivative(from, beside2, thin);
    else {                                                         // the parts before, in and after the ball around the place
        const double s = sqrt(thin - beside2), a = sqrt(thin), edge = s / a, chord = edge - s * s / thin;     // both antiderivatives at the border
        const double low = from < -s ? -s : from, high = to > s ? s : to;
        if (from < -s) sum += (to < -s ? to / sqrt(beside2 + to * to) : -edge) - from / sqrt(beside2 + from * from);
        if (to > s) sum += to / sqrt(beside2 + to * to) - (from > s ? from / sqrt(beside2 + from * from) : edge);
        if (low < high) sum += (high == s ? chord : antiderivative(high, beside2, thin)) - (low == -s ? -chord : antiderivative(low, beside2, thin));
    }
    const double f = current * sum / beside2;
    out[0] += f * (uy * sz - uz * sy); out[1] += f * (uz * sx - ux * sz); out[2] += f * (ux * sy - uy * sx);
}

// x, y, z: count + 1 nodes, and WIDE numbers more. Between the nodes i and i + 1 there is a segment with the current w[i], which is 0
// between two wires and after the last one. thin: square of the radius of the wire.
// The field of a straight segment (Hanson and Hirshman, 2002), with a and b from its ends to the place, is
// a x b (|a| + |b|)/(|a||b| (|a||b| + a.b)). Beside the segment a.b < 0, the last sum loses its digits, and it is written as
// |a x b|^2/(|a||b| - a.b). The segments that can be nearer than the radius are calculated apart
void KERNEL(const double* x, const double* y, const double* z, const double* w, int count, double thin, const double* place, double* out) {
    const Pack px = F(set1)(place[0]), py = F(set1)(place[1]), pz = F(set1)(place[2]), twice = F(set1)(2 * sqrt(thin)), tiny = F(set1)(1e-200), one = F(set1)(1.0), zero = F(setzero)();
    Pack sx = zero, sy = zero, sz = zero;
    double near[3] = {0, 0, 0};
    for (int i = 0; i < count; i += WIDE) {
        const Pack ax = minus(px, F(loadu)(x + i)), ay = minus(py, F(loadu)(y + i)), az = minus(pz, F(loadu)(z + i));
        const Pack bx = minus(px, F(loadu)(x + i + 1)), by = minus(py, F(loadu)(y + i + 1)), bz = minus(pz, F(loadu)(z + i + 1));
        const Pack la = F(sqrt)(dot(ax, ay, az, ax, ay, az)), lb = F(sqrt)(dot(bx, by, bz, bx, by, bz));
        const Pack cx = minus(times(ay, bz), times(az, by)), cy = minus(times(az, bx), times(ax, bz)), cz = minus(times(ax, by), times(ay, bx));
        const Pack dx = minus(ax, bx), dy = minus(ay, by), dz = minus(az, bz);
        const Pack both = times(la, lb), side = dot(ax, ay, az, bx, by, bz), sum = plus(la, lb);
        const Pack beside = times(both, dot(cx, cy, cz, cx, cy, cz)), far = times(both, plus(both, side));
        const Pack above = choose(one, minus(both, side), side), below = plus(choose(far, beside, side), tiny);
        // Less than 0 when |a| + |b| < length + 2 radius, as in all the places that are nearer than the radius
        const Pack more = minus(sum, twice), check = choose(minus(times(more, more), dot(dx, dy, dz, dx, dy, dz)), more, more);
        const Pack f = choose(F(div)(times(times(F(loadu)(w + i), sum), above), below), zero, check);
        double marks[WIDE];
        if (some(check)) {
            F(storeu)(marks, check);
            for (int k = 0; k < WIDE; k++) if (marks[k] < 0 && w[i + k] != 0) {
                const double n[] = {x[i + k], y[i + k], z[i + k]}, m[] = {x[i + k + 1], y[i + k + 1], z[i + k + 1]};
                inside(n, m, w[i + k], thin, place, near);
            }
        }
        sx = plus(sx, times(f, cx)); sy = plus(sy, times(f, cy)); sz = plus(sz, times(f, cz));
    }
    out[0] = total(sx) + near[0]; out[1] = total(sy) + near[1]; out[2] = total(sz) + near[2];
}
