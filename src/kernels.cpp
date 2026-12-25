// Loops of Tape. This file is compiled twice: for any processor, and for the ones with AVX2
// (KERNELS_AVX2), which do four operations at a time. It must not include C++ headers with
// functions, because the linker could use their AVX2 version in an old processor.
#include <math.h>
#include <string.h>

#ifdef KERNELS_AVX2
#define KERNEL kernelAvx2
#else
#define KERNEL kernelBasic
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
