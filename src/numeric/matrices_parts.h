#ifndef MATRICES_PARTS_H
#define MATRICES_PARTS_H

// The operations of matrices.h for one kind of number. Eigen needs a lot of time to compile, so the real numbers are in matrices.cpp and
// the complex ones in matrices_complex.cpp, and both are compiled at the same time
#include "numeric/matrices.h"

#include <algorithm>
#include <cmath>
#include <numeric>

#ifdef _MSC_VER
#pragma warning(push, 0)
#endif
// Eigen asks to put everything inline, and then this file takes minutes to compile and it is not faster
#define EIGEN_STRONG_INLINE inline
#include <Eigen/Dense>
#ifdef _MSC_VER
#pragma warning(pop)
#endif

namespace {

// By columns, as Eigen prefers. Another order would compile all of its algorithms again
using Real = Eigen::MatrixXd;
using Complex = std::complex<double>;
using Full = Eigen::MatrixXcd;

template <class M> NumberMatrix cellsOf(const M& m, double size = 0) {
    NumberMatrix out{(int)m.rows(), (int)m.cols(), {}};
    for (int i = 0; i < m.rows(); i++) for (int k = 0; k < m.cols(); k++) {
        // What is left by the rounding, such as 1e-17
        const auto clean = [&](double v) { return std::fabs(v) < 1e-14 * size ? 0.0 : v; };
        if constexpr (std::is_same_v<typename M::Scalar, Complex>) out.cells.push_back(m(i, k).imag() == 0 ? Value(clean(m(i, k).real())) : Value(clean(m(i, k).real()), clean(m(i, k).imag())));
        else out.cells.push_back(clean(m(i, k)));
    }
    return out;
}

template <class M> int rankOf(const M& m) { return (int)Eigen::FullPivLU<M>(m).rank(); }

template <class M> M reduced(M m) {              // reduced row echelon form
    const double small = 1e-12 * std::max(1e-300, (double)m.cwiseAbs().maxCoeff());
    int row = 0;
    for (int c = 0; c < m.cols() && row < m.rows(); c++) {
        int best = 0;
        if (!(m.col(c).tail(m.rows() - row).cwiseAbs().maxCoeff(&best) > small)) { m.col(c).tail(m.rows() - row).setZero(); continue; }
        m.row(row).swap(m.row(row + best));
        m.row(row) /= typename M::Scalar(m(row, c));
        for (int i = 0; i < m.rows(); i++) if (i != row) { const auto f = m(i, c); m.row(i) -= f * m.row(row); m(i, c) = 0; }
        row++;
    }
    return m;
}

// The same order always: from the smallest one, and each vector with length 1 and its largest cell positive
NumberMatrix eigen(const Eigen::VectorXcd& values, Eigen::MatrixXcd vectors, bool wantVectors) {
    const double size = values.size() ? values.cwiseAbs().maxCoeff() : 0;
    const auto clean = [&](Complex v) { return std::fabs(v.imag()) < 1e-12 * size ? Complex(v.real(), 0) : v; };
    std::vector<int> order(values.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
        const Complex p = clean(values[a]), q = clean(values[b]);
        return std::fabs(p.real() - q.real()) > 1e-12 * size ? p.real() < q.real() : p.imag() < q.imag();
    });
    if (!wantVectors) {
        Full out(values.size(), 1);
        for (size_t i = 0; i < order.size(); i++) out(i, 0) = clean(values[order[i]]);
        return cellsOf(out, size);
    }
    Full out(vectors.rows(), vectors.cols());
    for (size_t k = 0; k < order.size(); k++) {
        Eigen::VectorXcd v = vectors.col(order[k]).normalized();
        int largest = 0;
        v.cwiseAbs().maxCoeff(&largest);
        for (int i = 0; i < v.size(); i++) if (std::abs(v[i]) > 0.999999 * std::abs(v[largest])) { largest = i; break; }
        v *= std::conj(v[largest]) / std::abs(v[largest]);
        for (int i = 0; i < v.size(); i++) out(i, k) = std::fabs(v[i].imag()) < 1e-13 ? Complex(v[i].real(), 0) : v[i];
    }
    return cellsOf(out, 1);
}

template <class M> NumberMatrix run(const std::string& f, const M& a, double extra) {
    using Scalar = typename M::Scalar;
    const double nothing = std::nan("");
    const double size = a.size() ? a.cwiseAbs().maxCoeff() : 0;
    const M bad = M::Constant(a.rows(), a.cols(), Scalar(nothing));
    if (!a.allFinite()) {
        int r = 0, c = 0;
        resultSize(f, (int)a.rows(), (int)a.cols(), r, c);
        return {r, c, std::vector<Value>((size_t)r * c, nothing)};
    }
    if (f == "det") { M d(1, 1); d(0, 0) = a.rows() ? a.partialPivLu().determinant() : Scalar(1); return cellsOf(d); }
    if (f == "inv") {
        const Eigen::PartialPivLU<M> lu(a);
        return lu.rcond() > 1e-15 ? cellsOf(M(lu.inverse())) : cellsOf(bad);      // it has no inverse
    }
    if (f == "pow") {
        M base = a, out = M::Identity(a.rows(), a.cols());
        if (extra < 0) { const Eigen::PartialPivLU<M> lu(a); if (!(lu.rcond() > 1e-15)) return cellsOf(bad); base = lu.inverse(); }
        for (long long n = (long long)std::fabs(extra); n; n >>= 1) { if (n & 1) out = (out * base).eval(); base = (base * base).eval(); }
        return cellsOf(out);
    }
    if (f == "rank") { M r(1, 1); r(0, 0) = (double)rankOf(a); return cellsOf(r); }
    if (f == "rref") return cellsOf(reduced(a), 1);
    if (f == "solve") {
        const int n = (int)a.rows(), extraColumns = (int)a.cols() - n;
        const M left = a.leftCols(n), right = a.rightCols(extraColumns);
        const Eigen::PartialPivLU<M> lu(left);
        return lu.rcond() > 1e-15 ? cellsOf(M(lu.solve(right))) : cellsOf(M(M::Constant(n, extraColumns, Scalar(nothing))));
    }
    // Eigenvalues. A symmetric matrix has its own method, which is faster and always gives real values
    const bool vectors = f == "eigenvectors";
    if ((a - a.adjoint()).cwiseAbs().maxCoeff() <= 1e-14 * size) {
        const Eigen::SelfAdjointEigenSolver<M> solver(a, vectors ? Eigen::ComputeEigenvectors : Eigen::EigenvaluesOnly);
        return eigen(solver.eigenvalues().template cast<Complex>(), vectors ? Eigen::MatrixXcd(solver.eigenvectors().template cast<Complex>()) : Eigen::MatrixXcd(), vectors);
    }
    if constexpr (std::is_same_v<Scalar, Complex>) {
        const Eigen::ComplexEigenSolver<Eigen::MatrixXcd> solver(a, vectors);
        return eigen(solver.eigenvalues(), vectors ? solver.eigenvectors() : Eigen::MatrixXcd(), vectors);
    } else {
        const Eigen::EigenSolver<Eigen::MatrixXd> solver(a, vectors);
        return eigen(solver.eigenvalues(), vectors ? Eigen::MatrixXcd(solver.eigenvectors()) : Eigen::MatrixXcd(), vectors);
    }
}

} // namespace

#endif // MATRICES_PARTS_H
