#include "matrices.h"

#include <algorithm>
#include <cmath>
#include <numeric>

#ifdef _MSC_VER
#pragma warning(push, 0)
#endif
// Eigen asks to put everything inline, and then this file takes minutes to compile and it is not faster
#define EIGEN_STRONG_INLINE inline
#include <Eigen/Dense>
#include <unsupported/Eigen/MatrixFunctions>
#ifdef _MSC_VER
#pragma warning(pop)
#endif

namespace {

using Real = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
using Complex = std::complex<double>;
using Full = Eigen::Matrix<Complex, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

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
    using Column = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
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
    const Column c = a;
    if ((c - c.adjoint()).cwiseAbs().maxCoeff() <= 1e-14 * size) {
        const Eigen::SelfAdjointEigenSolver<Column> solver(c, vectors ? Eigen::ComputeEigenvectors : Eigen::EigenvaluesOnly);
        return eigen(solver.eigenvalues().template cast<Complex>(), vectors ? Eigen::MatrixXcd(solver.eigenvectors().template cast<Complex>()) : Eigen::MatrixXcd(), vectors);
    }
    if constexpr (std::is_same_v<Scalar, Complex>) {
        const Eigen::ComplexEigenSolver<Eigen::MatrixXcd> solver(c, vectors);
        return eigen(solver.eigenvalues(), vectors ? solver.eigenvectors() : Eigen::MatrixXcd(), vectors);
    } else {
        const Eigen::EigenSolver<Eigen::MatrixXd> solver(c, vectors);
        return eigen(solver.eigenvalues(), vectors ? Eigen::MatrixXcd(solver.eigenvectors()) : Eigen::MatrixXcd(), vectors);
    }
}

// The ones that are not used often only exist for complex numbers
NumberMatrix rare(const std::string& f, const Eigen::MatrixXcd& a) {
    const double size = a.size() ? a.cwiseAbs().maxCoeff() : 0;
    Full out;
    if (f == "expm") out = a.exp();
    else if (f == "sqrtm") out = a.sqrt();
    else if (f == "logm") out = a.log();
    else {
        const Eigen::JacobiSVD<Eigen::MatrixXcd> svd(a, Eigen::ComputeThinU | Eigen::ComputeThinV);
        const Eigen::VectorXd s = svd.singularValues();
        if (f == "singular") return cellsOf(Real(s), size);
        Eigen::VectorXcd inverse(s.size());
        for (int i = 0; i < s.size(); i++) inverse[i] = s[i] > 1e-13 * s[0] ? 1 / s[i] : 0;
        out = svd.matrixV() * inverse.asDiagonal() * svd.matrixU().adjoint();
    }
    const double most = out.size() ? out.cwiseAbs().maxCoeff() : 0;
    if (out.imag().cwiseAbs().maxCoeff() < 1e-13 * std::max(1e-300, most)) return cellsOf(Real(out.real()), most);
    return cellsOf(out, most);
}
bool isRare(const std::string& f) { return f == "expm" || f == "sqrtm" || f == "logm" || f == "singular" || f == "pinv"; }

} // namespace

bool resultSize(const std::string& f, int rows, int cols, int& outRows, int& outCols) {
    static const std::vector<std::string> square = {"det", "inv", "pow", "expm", "sqrtm", "logm", "eigenvalues", "eigenvectors"};
    if (std::find(square.begin(), square.end(), f) != square.end()) {
        if (rows != cols) throw ExpressionError("This needs a square matrix, and this one is " + std::to_string(rows) + " by " + std::to_string(cols));
        outRows = f == "det" ? 1 : rows;
        outCols = f == "det" || f == "eigenvalues" ? 1 : cols;
    } else if (f == "rank") outRows = outCols = 1;
    else if (f == "rref") { outRows = rows; outCols = cols; }
    else if (f == "singular") { outRows = std::min(rows, cols); outCols = 1; }
    else if (f == "pinv") { outRows = cols; outCols = rows; }
    else if (f == "solve") { if (cols <= rows) throw ExpressionError("The matrix must be square"); outRows = rows; outCols = cols - rows; }
    else return false;
    return true;
}

NumberMatrix calculate(const std::string& f, const NumberMatrix& a, double extra) {
    const bool complex = std::any_of(a.cells.begin(), a.cells.end(), [](const Value& v) { return v.complex && v.im != 0; });
    if (complex || isRare(f)) {
        Full m(a.rows, a.cols);
        for (int i = 0; i < a.rows; i++) for (int k = 0; k < a.cols; k++) { const Value& v = a.cells[(size_t)i * a.cols + k]; m(i, k) = {v.re, v.im}; }
        if (isRare(f) && m.allFinite()) return rare(f, m);
        return run(f, m, extra);
    }
    Real m(a.rows, a.cols);
    for (int i = 0; i < a.rows; i++) for (int k = 0; k < a.cols; k++) m(i, k) = a.cells[(size_t)i * a.cols + k].re;
    return run(f, m, extra);
}

// AAA: r(z) = sum of w_k f_k/(z - z_k) over sum of w_k/(z - z_k). Each step takes the place with the largest error as z_k,
// and the weights are the last singular vector of the matrix of Loewner. Y. Nakatsukasa, O. Sete and L. N. Trefethen,
// "The AAA algorithm for rational approximation", SIAM J. Sci. Comput. 40, 2018
bool polesFrom(const std::vector<std::complex<double>>& z, const std::vector<std::complex<double>>& f, std::vector<std::complex<double>>& out) {
    using C = std::complex<double>;
    using Matrix = Eigen::MatrixXcd;
    double most = 0;
    C mean = 0;
    for (const C& v : f) { most = std::max(most, std::abs(v)); mean += v / (double)f.size(); }
    std::vector<char> used(z.size());
    std::vector<C> places, values, now(z.size(), mean);
    Eigen::VectorXcd w;
    double error = 0;
    for (size_t step = 0; step < 40 && step + 2 < z.size() / 2; step++) {
        size_t worst = 0;
        error = -1;
        for (size_t i = 0; i < z.size(); i++) if (!used[i] && std::abs(f[i] - now[i]) > error) { error = std::abs(f[i] - now[i]); worst = i; }
        if (error <= 1e-13 * most && step) break;
        used[worst] = 1; places.push_back(z[worst]); values.push_back(f[worst]);
        const size_t m = places.size();
        Matrix A(z.size() - m, m);
        for (size_t i = 0, row = 0; i < z.size(); i++) if (!used[i]) { for (size_t k = 0; k < m; k++) A((Eigen::Index)row, (Eigen::Index)k) = (f[i] - values[k]) / (z[i] - places[k]); row++; }
        // The triangle of a QR has the same singular vectors, and it is small
        const Matrix R = Eigen::HouseholderQR<Matrix>(A).matrixQR().topRows((Eigen::Index)m).triangularView<Eigen::Upper>();
        w = Eigen::JacobiSVD<Matrix>(R, Eigen::ComputeFullV).matrixV().col((Eigen::Index)m - 1);
        for (size_t i = 0; i < z.size(); i++) if (!used[i]) {
            C top = 0, bottom = 0;
            for (size_t k = 0; k < m; k++) { const C c = w((Eigen::Index)k) / (z[i] - places[k]); top += c * values[k]; bottom += c; }
            now[i] = top / bottom;
        }
    }
    if (!(error <= 1e-9 * most) || places.size() < 2) return false;
    // sum of w_k/(z - z_k) = 0 at the eigenvalues of D - 1 (w^T D)/(sum of w), and it adds one at 0
    const Eigen::Index m = (Eigen::Index)places.size();
    const C total = w.sum(), origin = places[0] + C(0.317, 0.111);
    if (std::abs(total) < 1e-14) return false;
    Matrix M(m, m);
    for (Eigen::Index r = 0; r < m; r++) for (Eigen::Index k = 0; k < m; k++) M(r, k) = (r == k ? places[(size_t)k] - origin : C(0)) - w(k) * (places[(size_t)k] - origin) / total;
    const Eigen::VectorXcd poles = Eigen::ComplexEigenSolver<Matrix>(M, false).eigenvalues();
    Eigen::Index extra = 0;
    for (Eigen::Index i = 1; i < m; i++) if (std::abs(poles(i)) < std::abs(poles(extra))) extra = i;
    for (Eigen::Index i = 0; i < m; i++) if (i != extra) {
        const C p = poles(i) + origin;
        C top = 0, slope = 0;
        for (Eigen::Index k = 0; k < m; k++) { const C d = p - places[(size_t)k]; top += w(k) * values[(size_t)k] / d; slope -= w(k) / (d * d); }
        const C residue = top / slope;
        if (std::isfinite(std::abs(residue)) && std::abs(residue) > 1e-13 * most) out.push_back(p);
    }
    return true;
}
