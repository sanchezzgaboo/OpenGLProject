#ifndef FEM_PARTS_H
#define FEM_PARTS_H

// What fem.cpp and waves.cpp share: the triangle of second order, the matrix, and the last steps of a solution
#include "base/background.h"
#include "physics/fem/fem.h"

#ifdef _MSC_VER
#pragma warning(push, 0)
#endif
#include <Eigen/LU>
#include <Eigen/SparseCore>
#include <Eigen/OrderingMethods>
#ifdef _MSC_VER
#pragma warning(pop)
#endif

#include <algorithm>
#include <cmath>
#include <functional>
#include <numeric>

namespace fem {
using glm::dvec2;
using Complex = std::complex<double>;

// ---- Triangle of second order. The corners are (1, 0), (0, 1) and (0, 0), and N3 is in front of the first one
inline const double QUAD[7][3] = {{1 / 3.0, 1 / 3.0, 0.225},
    {0.059715871789770, 0.470142064105115, 0.132394152788506}, {0.470142064105115, 0.059715871789770, 0.132394152788506}, {0.470142064105115, 0.470142064105115, 0.132394152788506},
    {0.797426985353087, 0.101286507323456, 0.125939180544827}, {0.101286507323456, 0.797426985353087, 0.125939180544827}, {0.101286507323456, 0.101286507323456, 0.125939180544827}};
inline const double NODES[6][2] = {{1, 0}, {0, 1}, {0, 0}, {0, 0.5}, {0.5, 0}, {0.5, 0.5}};
inline void shapes(double a, double b, double* n, double (*d)[2]) {
    const double c = 1 - a - b;
    n[0] = a * (2 * a - 1); n[1] = b * (2 * b - 1); n[2] = c * (2 * c - 1); n[3] = 4 * b * c; n[4] = 4 * a * c; n[5] = 4 * a * b;
    d[0][0] = 4 * a - 1; d[0][1] = 0; d[1][0] = 0; d[1][1] = 4 * b - 1; d[2][0] = d[2][1] = 1 - 4 * c;
    d[3][0] = -4 * b; d[3][1] = 4 * (c - b); d[4][0] = 4 * (c - a); d[4][1] = -4 * a; d[5][0] = 4 * b; d[5][1] = 4 * a;
}
struct Spot { double n[6]; dvec2 g[6]; double w; dvec2 p; };     // values, gradients, weight and place
inline Spot spot(const dvec2* p, double a, double b, double weight) {
    Spot s;
    double d[6][2];
    shapes(a, b, s.n, d);
    dvec2 u(0), v(0);
    s.p = dvec2(0);
    for (int i = 0; i < 6; i++) { u += p[i] * d[i][0]; v += p[i] * d[i][1]; s.p += p[i] * s.n[i]; }
    const double det = u.x * v.y - u.y * v.x;
    for (int i = 0; i < 6; i++) s.g[i] = dvec2(v.y * d[i][0] - u.y * d[i][1], u.x * d[i][1] - v.x * d[i][0]) / det;
    s.w = weight * std::fabs(det) / 2;
    return s;
}

// ---- L D L^T of a symmetric matrix, also when it is complex (then without conjugates). It goes row by row, and each row only
// visits the columns that it needs, which are found in the elimination tree (Liu; T. Davis, "Direct Methods for Sparse Linear Systems")
template <class T> class Symmetric {
public:
    // The lower part of row i has these columns
    void pattern(int n, const std::vector<std::pair<int, int>>& places) {
        n_ = n;
        Eigen::SparseMatrix<double> full(n, n);
        std::vector<Eigen::Triplet<double>> all;
        all.reserve(places.size() + n);
        for (const auto& [i, j] : places) all.emplace_back(i, j, 1.0);
        for (int i = 0; i < n; i++) all.emplace_back(i, i, 1.0);
        full.setFromTriplets(all.begin(), all.end());
        Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic, int> order;
        Eigen::AMDOrdering<int>()(full, order);
        where_.resize(n);
        const auto& index = order.indices();
        for (int k = 0; k < n; k++) where_[index[k]] = k;
        // Upper part, by columns
        std::vector<std::vector<int>> columns(n);
        for (int c = 0; c < full.outerSize(); c++) for (Eigen::SparseMatrix<double>::InnerIterator it(full, c); it; ++it) {
            const int i = where_[it.row()], j = where_[it.col()];
            columns[std::max(i, j)].push_back(std::min(i, j));
        }
        start_.assign(n + 1, 0);
        rows_.clear();
        for (int c = 0; c < n; c++) {
            std::sort(columns[c].begin(), columns[c].end());
            columns[c].erase(std::unique(columns[c].begin(), columns[c].end()), columns[c].end());
            rows_.insert(rows_.end(), columns[c].begin(), columns[c].end());
            start_[c + 1] = (int)rows_.size();
        }
        a_.assign(rows_.size(), T(0));
        // Tree and size of each column of L
        parent_.assign(n, -1);
        std::vector<int> flag(n, -1), count(n, 0);
        for (int k = 0; k < n; k++) {
            flag[k] = k;
            for (int p = start_[k]; p < start_[k + 1]; p++) for (int i = rows_[p]; i < k && flag[i] != k; i = parent_[i]) {
                if (parent_[i] < 0) parent_[i] = k;
                count[i]++;
                flag[i] = k;
            }
        }
        lp_.assign(n + 1, 0);
        for (int k = 0; k < n; k++) lp_[k + 1] = lp_[k] + count[k];
        li_.resize(lp_[n]); lx_.resize(lp_[n]); d_.resize(n);
    }
    int position(int i, int j) const {           // of a value, for add
        const int a = where_[i], b = where_[j], c = std::max(a, b), r = std::min(a, b);
        return (int)(std::lower_bound(rows_.begin() + start_[c], rows_.begin() + start_[c + 1], r) - rows_.begin());
    }
    void clear() { std::fill(a_.begin(), a_.end(), T(0)); }
    void add(int position, T v) { a_[position] += v; }
    size_t fill() const { return li_.size(); }

    bool factor() {
        std::vector<T> y(n_, T(0));
        std::vector<int> flag(n_, -1), stack(n_), path(n_), used(n_, 0);
        for (int k = 0; k < n_; k++) {
            if (k % 1024 == 0) Background::spend(1024 * 20);
            int top = n_;
            flag[k] = k;
            T d(0);
            for (int p = start_[k]; p < start_[k + 1]; p++) {
                int i = rows_[p];
                if (i == k) { d = a_[p]; continue; }
                y[i] = a_[p];
                int length = 0;
                for (; flag[i] != k; i = parent_[i]) { path[length++] = i; flag[i] = k; }
                while (length > 0) stack[--top] = path[--length];
            }
            for (; top < n_; top++) {
                const int i = stack[top];
                const T v = y[i];
                y[i] = T(0);
                const int from = lp_[i], to = from + used[i];
                const T* x = lx_.data();
                const int* r = li_.data();
                for (int p = from; p < to; p++) y[r[p]] -= x[p] * v;
                const T l = v / d_[i];
                d -= l * v;
                li_[to] = k; lx_[to] = l;
                used[i]++;
            }
            if (!(std::abs(d) > 0) || !std::isfinite(std::abs(d))) return false;
            d_[k] = d;
        }
        return true;
    }
    // What is missing in a solution, from 0 to 1, and x becomes better
    double refine(const std::vector<T>& b, std::vector<T>& x) const {
        std::vector<T> y(n_), r(n_);
        for (int i = 0; i < n_; i++) y[where_[i]] = x[i];
        for (int k = 0; k < n_; k++) for (int p = start_[k]; p < start_[k + 1]; p++) { const int i = rows_[p]; r[k] += a_[p] * y[i]; if (i != k) r[i] += a_[p] * y[k]; }
        std::vector<T> missing(n_);
        double all = 0, wrong = 0;
        for (int i = 0; i < n_; i++) { missing[i] = b[i] - r[where_[i]]; all += std::norm(b[i]); wrong += std::norm(missing[i]); }
        const std::vector<T> more = solve(missing);
        for (int i = 0; i < n_; i++) x[i] += more[i];
        return all > 0 ? std::sqrt(wrong / all) : 0;
    }
    std::vector<T> solve(const std::vector<T>& b) const {
        std::vector<T> x(n_), out(n_);
        for (int i = 0; i < n_; i++) x[where_[i]] = b[i];
        for (int k = 0; k < n_; k++) { const T v = x[k]; for (int p = lp_[k]; p < lp_[k + 1]; p++) x[li_[p]] -= lx_[p] * v; }
        for (int k = 0; k < n_; k++) x[k] /= d_[k];
        for (int k = n_ - 1; k >= 0; k--) { T v = x[k]; for (int p = lp_[k]; p < lp_[k + 1]; p++) v -= lx_[p] * x[li_[p]]; x[k] = v; }
        for (int i = 0; i < n_; i++) out[i] = x[where_[i]];
        return out;
    }

private:
    int n_ = 0;
    std::vector<int> where_, start_, rows_, parent_, lp_, li_;
    std::vector<T> a_, lx_, d_;
};

// The field is a little different in each triangle, and the mean of the ones around a point is better. It fills field and smooth
void smoothField(FemSolution& out, const std::vector<dvec2>& points, const std::vector<Spot>& spots, const std::function<FemSolution::Field(const Spot&, int)>& fieldOf);
void locate(FemSolution& out);                   // what FemSolution::at needs

} // namespace fem

#endif // FEM_PARTS_H
