// The operations of matrices.h with complex numbers, and which of both is used
#include "numeric/matrices_parts.h"

#include <unsupported/Eigen/MatrixFunctions>

namespace {

// The ones that are not used often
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

NumberMatrix calculateComplex(const std::string& f, const NumberMatrix& a, double extra) {
    Full m(a.rows, a.cols);
    for (int i = 0; i < a.rows; i++) for (int k = 0; k < a.cols; k++) { const Value& v = a.cells[(size_t)i * a.cols + k]; m(i, k) = {v.re, v.im}; }
    if (isRare(f) && m.allFinite()) return rare(f, m);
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
