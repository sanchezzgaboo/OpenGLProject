// The equations of the induced currents in 3D, and their preconditioner. See solid_currents.h
#include "physics/solid/solid_currents.h"

#include "base/background.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <type_traits>

using Complex = std::complex<double>;
static const float WEAK = 1e-7f;

// The products of std::complex also look for infinities, and they are slower
static inline void less(double& a, double b, double c) { a -= b * c; }
static inline void less(Complex& a, const Complex& b, const Complex& c) { a = Complex(a.real() - (b.real() * c.real() - b.imag() * c.imag()), a.imag() - (b.real() * c.imag() + b.imag() * c.real())); }
static inline double by(double a, double b) { return a * b; }
static inline Complex by(const Complex& a, const Complex& b) { return Complex(a.real() * b.real() - a.imag() * b.imag(), a.real() * b.imag() + a.imag() * b.real()); }

template <class Number> SolidCurrentsOf<Number>::SolidCurrentsOf(const int (&points)[3], const std::vector<double> (&h)[3], const std::vector<float>& sigma, Number slowness) : slowness_(slowness), sigma_(sigma) {
    for (int d = 0; d < 3; d++) { n_[d] = points[d]; c_[d] = points[d] - 1; h_[d] = h[d]; }
    stride_[0] = 1; stride_[1] = n_[0]; stride_[2] = n_[0] * n_[1];
    const int all = n_[0] * n_[1] * n_[2], along[] = {1, c_[0], c_[0] * c_[1]};
    // The metals that touch are one body, and each body has its box
    std::vector<char> seen(sigma.size(), 0);
    std::vector<int> stack;
    for (int first = 0; first < (int)sigma.size(); first++) {
        if (seen[first] || !(sigma[first] > 0)) continue;
        int low[3] = {c_[0], c_[1], c_[2]}, high[3] = {-1, -1, -1};
        float least = std::numeric_limits<float>::max();
        seen[first] = 1;
        stack.push_back(first);
        while (!stack.empty()) {
            const int q = stack.back();
            stack.pop_back();
            const int at[] = {q % c_[0], q / c_[0] % c_[1], q / along[2]};
            least = std::min(least, sigma[q]);
            for (int d = 0; d < 3; d++) {
                low[d] = std::min(low[d], at[d]); high[d] = std::max(high[d], at[d]);
                for (const int way : {-1, 1}) {
                    if (at[d] + way < 0 || at[d] + way >= c_[d]) continue;
                    const int next = q + way * along[d];
                    if (!seen[next] && sigma[next] > 0) { seen[next] = 1; stack.push_back(next); }
                }
            }
        }
        for (int k = low[2]; k <= high[2]; k++) for (int j = low[1]; j <= high[1]; j++) for (int i = low[0]; i <= high[0]; i++)
            if (float& s = sigma_[cell(i, j, k)]; s <= 0) s = s == 0 ? -WEAK * least : std::min(s, -WEAK * least);
    }
    // T exists in the sides that only have bricks of the boxes around them
    for (auto& e : edge_) e.assign(all, -1);
    node_.assign(all, -1);
    for (int k = 0; k < n_[2]; k++) for (int j = 0; j < n_[1]; j++) for (int i = 0; i < n_[0]; i++) {
        const int q = i + stride_[1] * j + stride_[2] * k, at[] = {i, j, k};
        for (int d = 0; d < 3; d++) {
            const int e = (d + 1) % 3, f = (d + 2) % 3;
            if (at[d] >= c_[d] || at[e] < 1 || at[f] < 1 || at[e] >= c_[e] || at[f] >= c_[f]) continue;
            const int b = cell(i, j, k);
            if (sigma_[b] != 0 && sigma_[b - along[e]] != 0 && sigma_[b - along[f]] != 0 && sigma_[b - along[e] - along[f]] != 0) { edge_[d][q] = total_++; edges_++; }
        }
        node_[q] = total_++;
    }
    for (int d = 0; d < 3; d++) {
        const int e = (d + 1) % 3, f = (d + 2) % 3;
        int i[3];
        for (i[2] = 0; i[2] < c_[2]; i[2]++) for (i[1] = 0; i[1] < c_[1]; i[1]++) for (i[0] = 0; i[0] < c_[0]; i[0]++) {
            const int q = i[0] + stride_[1] * i[1] + stride_[2] * i[2], b = cell(i[0], i[1], i[2]);
            if (i[d] < 1 || sigma_[b] == 0 || sigma_[b - along[d]] == 0) continue;
            const Face face = {{edge_[e][q], edge_[f][q + stride_[e]], edge_[e][q + stride_[f]], edge_[f][q]},
                               (h_[d][i[d]] / std::fabs(sigma_[b]) + h_[d][i[d] - 1] / std::fabs(sigma_[b - along[d]])) / (2 * h_[e][i[e]] * h_[f][i[f]])};
            if (std::any_of(face.side, face.side + 4, [](int s) { return s >= 0; })) faces_.push_back(face);
        }
    }
}

template <class Number> void SolidCurrentsOf<Number>::prepare(const std::vector<double> (&side)[3], const std::vector<double>& border) {
    struct Entry { int column; Number value; };
    std::vector<std::array<Entry, 16>> rows(total_);
    std::vector<char> count(total_, 0);
    diagonal_.assign(total_, 0);
    const auto put = [&](int a, int b, Number v) {
        if (a == b) { diagonal_[a] += v; return; }
        if (a < b) std::swap(a, b);
        for (int k = 0; k < count[a]; k++) if (rows[a][k].column == b) { rows[a][k].value += v; return; }
        rows[a][count[a]++] = {b, v};
    };
    for (int d = 0; d < 3; d++) {
        side_[d] = &side[d];
        for (int q = 0; q + stride_[d] < (int)node_.size(); q++) if (const double p = side[d][q]; p != 0) {
            const int a = node_[q], b = node_[q + stride_[d]], e = edge_[d][q];
            diagonal_[a] += p; diagonal_[b] += p; put(a, b, -p);
            if (e >= 0) { diagonal_[e] += p; put(e, a, p); put(e, b, -p); }
        }
    }
    for (size_t q = 0; q < node_.size(); q++) diagonal_[node_[q]] += border[q];
    static const double sign[] = {1, 1, -1, -1};
    for (const Face& f : faces_) for (int a = 0; a < 4; a++) if (f.side[a] >= 0) for (int b = 0; b <= a; b++) if (f.side[b] >= 0) put(f.side[a], f.side[b], sign[a] * sign[b] * f.ohms * slowness_);
    scale_.resize(total_);
    for (int i = 0; i < total_; i++) scale_[i] = 1 / std::sqrt(std::abs(diagonal_[i]));
    row_.assign(total_ + 1, 0); column_.clear(); value_.clear();
    for (int i = 0; i < total_; i++) {
        std::sort(rows[i].begin(), rows[i].begin() + count[i], [](const Entry& a, const Entry& b) { return a.column < b.column; });
        for (int k = 0; k < count[i]; k++) { column_.push_back(rows[i][k].column); value_.push_back(rows[i][k].value * scale_[i] * scale_[rows[i][k].column]); }
        diagonal_[i] *= scale_[i] * scale_[i];
        row_[i + 1] = (int)column_.size();
    }
    // Incomplete factors, that only change the diagonal. Without metals, what they forget is added to it, which needs fewer steps
    const double shift = edges_ ? 2 : 1;
    inverse_.resize(total_); factor_.resize(total_);
    std::vector<double> forgotten(edges_ ? 0 : total_, 0);
    if (!edges_) for (int i = 0; i < total_; i++) for (int k = row_[i]; k < row_[i + 1]; k++) forgotten[column_[k]] += std::abs(value_[k]) / scale_[i];
    for (int i = 0; i < total_; i++) {
        Number v = diagonal_[i] * shift;
        for (int k = row_[i]; k < row_[i + 1]; k++) {
            v -= value_[k] * value_[k] * inverse_[column_[k]];
            if (!edges_) { const double a = std::abs(value_[k]); v -= a * 0.97 * (scale_[i] * forgotten[column_[k]] - a) * inverse_[column_[k]]; }
        }
        if (!(std::abs(v) > (edges_ ? 0.02 : 1e-3))) v = diagonal_[i];
        factor_[i] = v; inverse_[i] = 1.0 / v;
    }
}

// Conjugate gradients for symmetric matrices, also complex, with the trick of S. Eisenstat (1981): each step only goes once through the matrix
template <class Number> int SolidCurrentsOf<Number>::solve(const std::vector<float>* const (&given)[3], std::vector<Number>& x, double tolerance) const {
    std::vector<Number> right(total_, 0);
    for (int d = 0; d < 3; d++) for (int q = 0; q + stride_[d] < (int)node_.size(); q++) if (const double v = (*given[d])[q] * (*side_[d])[q]; v != 0) {
        if (const int e = edge_[d][q]; e >= 0) right[e] -= v;
        right[node_[q]] -= v; right[node_[q + stride_[d]]] += v;
    }
    return gradients(std::move(right), x, tolerance);
}

template <class Number> void SolidCurrentsOf<Number>::resist(const std::vector<Number>& x, std::vector<Number>& right) const {
    static const double sign[] = {1, 1, -1, -1};
    for (const Face& f : faces_) {
        Number amperes = 0;
        for (int a = 0; a < 4; a++) if (f.side[a] >= 0) amperes += sign[a] * x[f.side[a]];
        amperes *= f.ohms * slowness_;
        for (int a = 0; a < 4; a++) if (f.side[a] >= 0) right[f.side[a]] -= sign[a] * amperes;
    }
}

template <class Number> void SolidCurrentsOf<Number>::forward(std::vector<Number>& v) const {
    for (size_t i = 0; i < v.size(); i++) {
        Number a = v[i];
        for (int k = row_[i]; k < row_[i + 1]; k++) less(a, value_[k], v[column_[k]]);
        v[i] = by(a, inverse_[i]);
    }
}
template <class Number> void SolidCurrentsOf<Number>::times(const std::vector<Number>& x, std::vector<Number>& y) const {
    y.assign(total_, 0);
    for (int i = 0; i < total_; i++) {
        const Number in = x[i] / scale_[i];
        Number sum = diagonal_[i] * in;
        for (int k = row_[i]; k < row_[i + 1]; k++) { const int j = column_[k]; sum += value_[k] * (x[j] / scale_[j]); y[j] += value_[k] * in; }
        y[i] += sum;
    }
    for (int i = 0; i < total_; i++) y[i] /= scale_[i];
}
template <class Number> double SolidCurrentsOf<Number>::size(const std::vector<Number>& v) const { double a = 0; for (size_t i = 0; i < v.size(); i++) a += std::norm(v[i]) * std::abs(factor_[i]); return std::sqrt(a); }
template <class Number> double SolidCurrentsOf<Number>::sizeOf(std::vector<Number> right) const {
    for (size_t i = 0; i < right.size(); i++) right[i] *= scale_[i];
    forward(right);
    return size(right);
}

template <class Number> int SolidCurrentsOf<Number>::gradients(std::vector<Number> right, std::vector<Number>& x, double tolerance, double least) const {
    const int n = total_;
    for (int i = 0; i < n; i++) right[i] *= scale_[i];
    x.resize(n, 0);
    // With the matrix as L + D + L', and G the diagonal of the factors: the unknown is y = (G + L') x, and both sides are divided by G + L
    std::vector<Number> y(n), r(n), p(n), t(n), q(n);
    const auto backward = [&](std::vector<Number>& v) {
        for (int i = n; i-- > 0;) {
            const Number a = by(v[i], inverse_[i]);
            v[i] = a;
            for (int k = row_[i]; k < row_[i + 1]; k++) less(v[column_[k]], value_[k], a);
        }
    };
    r = right;
    forward(r);
    const double all = size(r), enough = std::max(tolerance * all, least);
    if (!(all > 0)) { std::fill(x.begin(), x.end(), Number(0)); return 0; }
    bool started = false;
    for (int i = 0; i < n; i++) { y[i] = x[i] / scale_[i]; started = started || y[i] != 0.0; }
    if (started) {
        for (int i = 0; i < n; i++) {
            Number s = diagonal_[i] * y[i];
            for (int k = row_[i]; k < row_[i + 1]; k++) { s += value_[k] * y[column_[k]]; q[column_[k]] += value_[k] * y[i]; }
            q[i] = s;
        }
        for (int i = 0; i < n; i++) r[i] = right[i] - q[i];
        forward(r);
    }
    Number rz = 0;
    for (int i = 0; i < n; i++) { p[i] = factor_[i] * r[i]; rz += r[i] * p[i]; }
    int k = 0;
    constexpr int MOST = 3000;
    for (; k < MOST && size(r) > enough; k++) {
        t = p;
        backward(t);
        for (int i = 0; i < n; i++) q[i] = p[i] + (diagonal_[i] - 2.0 * factor_[i]) * t[i];
        forward(q);
        Number pq = 0;
        for (int i = 0; i < n; i++) { q[i] += t[i]; pq += p[i] * q[i]; }
        const Number a = rz / pq;
        Number now = 0;
        for (int i = 0; i < n; i++) { y[i] += a * t[i]; r[i] -= a * q[i]; now += r[i] * r[i] * factor_[i]; }
        const Number b = now / rz;
        rz = now;
        for (int i = 0; i < n; i++) p[i] = factor_[i] * r[i] + b * p[i];
        Background::spend(n / 2);
    }
    for (int i = 0; i < n; i++) x[i] = y[i] * scale_[i];
    return k < MOST ? k : -k;
}

template <class Number> void SolidCurrentsOf<Number>::results(const std::vector<Number>& x, std::vector<float> (&re)[3], std::vector<float> (&im)[3], std::vector<double>& watts) const {
    const int along[] = {1, c_[0], c_[0] * c_[1]};
    watts.assign(sigma_.size(), 0);
    const double mean = std::is_same_v<Number, double> ? 0.5 : 0.25;      // of half a brick, and of all the turn when it alternates
    for (int d = 0; d < 3; d++) {
        re[d].assign(sigma_.size(), 0); im[d].assign(sigma_.size(), 0);
        const int e = (d + 1) % 3, f = (d + 2) % 3;
        int i[3];
        for (i[2] = 0; i[2] < c_[2]; i[2]++) for (i[1] = 0; i[1] < c_[1]; i[1]++) for (i[0] = 0; i[0] < c_[0]; i[0]++) {
            const int q = i[0] + stride_[1] * i[1] + stride_[2] * i[2], b = cell(i[0], i[1], i[2]);
            if (i[d] < 1 || sigma_[b] == 0 || sigma_[b - along[d]] == 0) continue;
            const int side[] = {edge_[e][q], edge_[f][q + stride_[e]], edge_[e][q + stride_[f]], edge_[f][q]};
            if (std::all_of(side, side + 4, [](int s) { return s < 0; })) continue;
            const auto of = [&](int s) { return s < 0 ? Number(0) : x[s]; };
            const Number amperes = of(side[0]) + of(side[1]) - of(side[2]) - of(side[3]);
            const double area = h_[e][i[e]] * h_[f][i[f]];
            for (const int back : {0, 1}) {
                const int cell = b - back * along[d];
                if (sigma_[cell] <= 0) continue;
                re[d][cell] += (float)(std::real(amperes) / area / 2); im[d][cell] += (float)(std::imag(amperes) / area / 2);
                watts[cell] += mean * std::norm(amperes) * h_[d][i[d] - back] / (sigma_[cell] * area);
            }
        }
    }
}

template class SolidCurrentsOf<Complex>;
template class SolidCurrentsOf<double>;
