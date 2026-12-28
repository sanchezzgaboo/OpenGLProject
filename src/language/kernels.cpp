// The loops that calculate a list of steps, see tape.h. This file is compiled twice: for any processor, and for the ones with AVX2
// (KERNELS_AVX2), which do four operations at a time. It must not include C++ headers with
// functions, because the linker could use their AVX2 version in an old processor.
#include <math.h>
#include <string.h>

#ifdef KERNELS_AVX2
#include <immintrin.h>
#define KERNEL kernelAvx2
#define POWERS powersAvx2
#else
#define KERNEL kernelBasic
#define POWERS powersBasic
#endif

// NaN. This file is compiled without them, so a[i] != a[i] would be always false
static inline bool none(double v) { unsigned long long bits; memcpy(&bits, &v, sizeof bits); return (bits & 0x7FFFFFFFFFFFFFFFull) > 0x7FF0000000000000ull; }

// The numbers are the ones of Tape::Op
bool KERNEL(int op, const double* first, const double* second, double* result, int n) {
    const double* const __restrict a = first;
    const double* const __restrict b = second;
    double* const __restrict r = result;
#define EACH(expression) for (int i = 0; i < n; i++) r[i] = expression; return true
    switch (op) {
    case 2: EACH(-a[i]);
    case 3: EACH(a[i] + b[i]);
    case 4: EACH(a[i] - b[i]);
    case 5: EACH(a[i] * b[i]);
    case 6: EACH(a[i] / b[i]);
    case 7: EACH(pow(a[i], b[i]));
    case 8: EACH(none(a[i]) ? a[i] : none(b[i]) || b[i] < a[i] ? b[i] : a[i]);
    case 9: EACH(none(a[i]) ? a[i] : none(b[i]) || a[i] < b[i] ? b[i] : a[i]);
    case 10: EACH(a[i] - b[i] * floor(a[i] / b[i]));
    case 11: EACH(atan2(a[i], b[i]));
    case 12: EACH(sqrt(a[i] * a[i] + b[i] * b[i]));
    case 13: EACH(sin(a[i]));
    case 14: EACH(cos(a[i]));
    case 15: EACH(tan(a[i]));
    case 16: EACH(sinh(a[i]));
    case 17: EACH(cosh(a[i]));
    case 18: EACH(tanh(a[i]));
    case 19: EACH(exp(a[i]));
    case 20: EACH(log(a[i]));
    case 21: EACH(sqrt(a[i]));
    case 22: EACH(cbrt(a[i]));
    case 23: EACH(asin(a[i]));
    case 24: EACH(acos(a[i]));
    case 25: EACH(atan(a[i]));
    case 26: EACH(fabs(a[i]));
    case 27: EACH(floor(a[i]));
    case 28: EACH(ceil(a[i]));
    case 29: EACH(floor(a[i] + 0.5));
    case 30: EACH(none(a[i]) ? a[i] : (double)((a[i] > 0) - (a[i] < 0)));
    case 32: EACH((double)(a[i] < b[i]));
    case 33: EACH((double)(a[i] <= b[i]));
    case 34: EACH((double)(a[i] == b[i]));
    case 35: EACH(a[i] != 0 ? b[i] : 0);
    default: return false;
    }
#undef EACH
}

// Sum of (cr[k] + j ci[k]) z^k for k < terms, for n values of z = zr + j zi, from the last term to the first one (Horner)
void POWERS(const double* cr, const double* ci, int terms, const double* zr, const double* zi, double* re, double* im, int n) {
    int i = 0;
#ifdef KERNELS_AVX2
    for (; i + 12 <= n; i += 12) {                             // three registers at a time: each step waits for the one before
        const __m256d x0 = _mm256_loadu_pd(zr + i), x1 = _mm256_loadu_pd(zr + i + 4), x2 = _mm256_loadu_pd(zr + i + 8);
        const __m256d y0 = _mm256_loadu_pd(zi + i), y1 = _mm256_loadu_pd(zi + i + 4), y2 = _mm256_loadu_pd(zi + i + 8);
        __m256d a0 = _mm256_setzero_pd(), a1 = a0, a2 = a0, b0 = a0, b1 = a0, b2 = a0;
        for (int k = terms; k-- > 0;) {
            const __m256d c = _mm256_broadcast_sd(cr + k), d = _mm256_broadcast_sd(ci + k);
            const __m256d r0 = _mm256_fnmadd_pd(b0, y0, _mm256_fmadd_pd(a0, x0, c)), r1 = _mm256_fnmadd_pd(b1, y1, _mm256_fmadd_pd(a1, x1, c)), r2 = _mm256_fnmadd_pd(b2, y2, _mm256_fmadd_pd(a2, x2, c));
            b0 = _mm256_fmadd_pd(a0, y0, _mm256_fmadd_pd(b0, x0, d)); b1 = _mm256_fmadd_pd(a1, y1, _mm256_fmadd_pd(b1, x1, d)); b2 = _mm256_fmadd_pd(a2, y2, _mm256_fmadd_pd(b2, x2, d));
            a0 = r0; a1 = r1; a2 = r2;
        }
        _mm256_storeu_pd(re + i, a0); _mm256_storeu_pd(re + i + 4, a1); _mm256_storeu_pd(re + i + 8, a2);
        _mm256_storeu_pd(im + i, b0); _mm256_storeu_pd(im + i + 4, b1); _mm256_storeu_pd(im + i + 8, b2);
    }
#endif
    for (; i < n; i += 4) {
        const int m = n - i < 4 ? n - i : 4;
        double x[4] = {0, 0, 0, 0}, y[4] = {0, 0, 0, 0}, a[4] = {0, 0, 0, 0}, b[4] = {0, 0, 0, 0};
        for (int p = 0; p < m; p++) { x[p] = zr[i + p]; y[p] = zi[i + p]; }
        for (int k = terms; k-- > 0;) for (int p = 0; p < 4; p++) {
            const double r = a[p] * x[p] - b[p] * y[p] + cr[k];
            b[p] = a[p] * y[p] + b[p] * x[p] + ci[k];
            a[p] = r;
        }
        for (int p = 0; p < m; p++) { re[i + p] = a[p]; im[i + p] = b[p]; }
    }
}
