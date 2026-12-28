#ifndef SOLID_MATRIX_H
#define SOLID_MATRIX_H

#include "base/background.h"

#include <algorithm>
#include <vector>

// Equations of the bricks: each point is only joined to its six neighbours. For the magnetic potential and for the heat
// The matrix has one number for each point and for each side of the bricks
struct SolidMatrix {
    int n = 0, stride[3] = {};
    std::vector<double> diagonal, side[3], inverse;       // side: positive, from each point to the next one
    void prepare() {                                        // incomplete Cholesky, with what it forgets added to the diagonal
        inverse.assign(n, 0);
        for (int i = 0; i < n; i++) {
            double d = diagonal[i];
            for (int k = 0; k < 3; k++) if (const int b = i - stride[k]; b >= 0 && side[k][b] != 0) {
                const double c = side[k][b], g = c * inverse[b];
                double forgotten = 0;
                for (int m = 0; m < 3; m++) if (m != k) forgotten += side[m][b];
                d -= g * (c + 0.97 * forgotten);
            }
            if (!(d > 1e-3 * diagonal[i])) d = diagonal[i];
            inverse[i] = 1 / d;
        }
    }
    void solve(const std::vector<double>& r, std::vector<double>& z) const {
        const double *a = side[0].data(), *b = side[1].data(), *c = side[2].data();
        const int s = stride[1], t = stride[2];
        for (int i = 0; i < n; i++) {
            double v = r[i];
            if (i >= 1) v += a[i - 1] * z[i - 1];
            if (i >= s) v += b[i - s] * z[i - s];
            if (i >= t) v += c[i - t] * z[i - t];
            z[i] = v * inverse[i];
        }
        for (int i = n; i-- > 0;) {
            double v = 0;
            if (i + 1 < n) v += a[i] * z[i + 1];
            if (i + s < n) v += b[i] * z[i + s];
            if (i + t < n) v += c[i] * z[i + t];
            z[i] += v * inverse[i];
        }
    }
    void times(const std::vector<double>& x, std::vector<double>& y) const {
        const double *a = side[0].data(), *b = side[1].data(), *c = side[2].data();
        const int s = stride[1], t = stride[2];
        for (int i = 0; i < n; i++) {
            double v = diagonal[i] * x[i];
            if (i >= 1) v -= a[i - 1] * x[i - 1];
            if (i + 1 < n) v -= a[i] * x[i + 1];
            if (i >= s) v -= b[i - s] * x[i - s];
            if (i + s < n) v -= b[i] * x[i + s];
            if (i >= t) v -= c[i - t] * x[i - t];
            if (i + t < n) v -= c[i] * x[i + t];
            y[i] = v;
        }
    }
    // Conjugate gradients. x starts with the last solution. size: the one of the sources, to know when the rest is small
    int gradients(const std::vector<double>& right, std::vector<double>& x, double tolerance, int most = 2000) const {
        std::vector<double> r(n), z(n), p(n), q(n);
        times(x, q);
        double size = 0, now = 0, rz = 0;
        const auto dot = [this](const std::vector<double>& u, const std::vector<double>& v) { double s = 0; for (int i = 0; i < n; i++) s += u[i] * v[i]; return s; };
        for (int i = 0; i < n; i++) r[i] = right[i] - q[i];
        solve(right, z);
        size = dot(right, z);
        if (!(size > 0)) { std::fill(x.begin(), x.end(), 0.0); return 0; }
        solve(r, z);
        rz = dot(r, z);
        p = z;
        int k = 0;
        for (; k < most && rz > tolerance * tolerance * size; k++) {
            times(p, q);
            const double a = rz / dot(p, q);
            for (int i = 0; i < n; i++) { x[i] += a * p[i]; r[i] -= a * q[i]; }
            solve(r, z);
            now = dot(r, z);
            const double b = now / rz;
            rz = now;
            for (int i = 0; i < n; i++) p[i] = z[i] + b * p[i];
            Background::spend(n / 4);
        }
        return k;
    }
};

#endif // SOLID_MATRIX_H
