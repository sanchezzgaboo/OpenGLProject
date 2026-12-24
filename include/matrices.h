#ifndef MATRICES_H
#define MATRICES_H

#include "expression.h"

// Numerical linear algebra, with the library Eigen. The rest of the program sees an operation with a matrix as many
// expressions with numbers, one for each cell of the result (see vectors.h).

struct NumberMatrix {
    int rows = 0, cols = 0;
    std::vector<Value> cells;                    // row by row
};

// Size of the result, or false when there is no such operation. Throws ExpressionError when the size of the matrix is wrong
bool resultSize(const std::string& operation, int rows, int cols, int& outRows, int& outCols);
// det, inv, pow, expm, sqrtm, logm, rank, rref, eigenvalues, eigenvectors, singular, pinv, and solve, whose matrix is A
// with b in more columns at its right. extra: the exponent of pow
NumberMatrix calculate(const std::string& operation, const NumberMatrix& a, double extra = 0);

#endif // MATRICES_H
