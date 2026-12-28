#ifndef FIT_H
#define FIT_H

#include "language/expression.h"

// Tables of data, and the formula that is nearest to them.
//
// The letters that only multiply, such as a and c of a e^(-b x) + c, are calculated with a linear system for each value of the
// others (G. H. Golub and V. Pereyra, "The differentiation of pseudo-inverses and nonlinear least squares problems whose variables
// separate", 1973), so only the others are searched: first many values, of the size that the data suggest, and then the best ones
// with the steps of Levenberg and Marquardt ("An algorithm for least-squares estimation of nonlinear parameters", 1963).

struct Table {
    int cols = 0;
    std::vector<double> cells;                 // row by row
    std::vector<std::string> titles;           // when the first row has words
    size_t rows() const { return cols ? cells.size() / (size_t)cols : 0; }
};
// Text of a spreadsheet, of a file .csv or written by hand: columns with tabs, commas, ; or spaces. 1,5 is also 1.5 when it cannot be
// two columns. throws ExpressionError with the number of the row that is wrong
Table tableFrom(const std::string& text);
std::string tableText(const Table& t);         // in one line: 1,2;3,4

struct Fit {
    std::vector<std::string> names;            // of the letters
    std::vector<double> values, errors;        // errors: a standard deviation
    double rest = 0;                           // the sum of the squares of the differences
    double deviation = 0;                      // of each point: sqrt(rest/(points - letters))
    double r2 = 0;
    size_t points = 0;
    std::string note;
};
// A table is a letter of the formulas whose name is what this gives, so a line with 10000 points is as quick as another one
std::string keepTable(const std::string& text);        // throws ExpressionError
std::shared_ptr<const Table> keptTable(const std::string& name);

// f has x, or x and y when the table has three columns. The last column is the value
Fit fitOf(const NodePtr& f, const std::vector<std::string>& letters, const std::vector<double>& cells, int cols, const Values& known, const Functions& functions);

#endif // FIT_H
