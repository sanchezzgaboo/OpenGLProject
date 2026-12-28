// The operations of matrices.h with real numbers
#include "numeric/matrices_parts.h"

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

NumberMatrix calculateComplex(const std::string& f, const NumberMatrix& a, double extra);      // in matrices_complex.cpp

NumberMatrix calculate(const std::string& f, const NumberMatrix& a, double extra) {
    const bool rare = f == "expm" || f == "sqrtm" || f == "logm" || f == "singular" || f == "pinv";      // they only exist for complex numbers
    if (rare || std::any_of(a.cells.begin(), a.cells.end(), [](const Value& v) { return v.complex && v.im != 0; })) return calculateComplex(f, a, extra);
    Real m(a.rows, a.cols);
    for (int i = 0; i < a.rows; i++) for (int k = 0; k < a.cols; k++) m(i, k) = a.cells[(size_t)i * a.cols + k].re;
    return run(f, m, extra);
}
