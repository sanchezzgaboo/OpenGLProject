#ifndef ANSWERS_H
#define ANSWERS_H

#include "algebra/symbolic.h"

// The operations of the list whose answer has several rows, such as solve(x^2 = 4, x). Each one becomes normal expressions, so
// the other lines can use it, and rows of text for the list

struct Row {
    std::string label;             // before the formula, or above it when it is long
    std::string latex;
    NodePtr value;                 // the same answer, to write its decimals after it. Or null
    std::string help;              // a tooltip
};
struct Answer {
    std::vector<Row> rows;
    std::vector<NodePtr> cells;    // its value, row by row. Empty when it has none
    int height = 1;                // how many rows of cells
    bool vector = false;           // only one place
    bool function = false;         // its cell is an expression that can be drawn, as the ones that are written
    std::vector<std::vector<NodePtr>> places;      // to draw them: x and y, and also z
    std::string note;
};
using AnswerPtr = std::shared_ptr<const Answer>;
std::string decimals(double x, int digits);     // 1.5\cdot 10^{-9}, as LaTeX

// known: the values of the sliders. Their letters stay in the answers, and an answer is remembered while their signs do not change.
// All of them throw ExpressionError
// solve(x^2 = 4, x), solve(x + y = 3, x - y = 1, x, y), solve(x^2 < 4, x). Without unknowns, they are guessed
// series(f, x = a, n): the powers of x - a until n. a can be infinity
AnswerPtr seriesAnswer(const NodePtr& f, const std::string& x, const NodePtr& at, int n, const Functions& functions, const Values& known);
// steps(int x e^x dx), also with limits: the integral as it is done by hand. f: an integral, or only the function
AnswerPtr stepsAnswer(const NodePtr& f, const Functions& functions, const Values& known);
// dsolve(y'' + y = sin(t), y(0) = 1, y'(0) = 0). The functions are letters such as y and y'', and a condition is y'(at) = value
struct OdeStart { size_t function; int order; NodePtr at, value; };
AnswerPtr odeAnswer(const std::vector<NodePtr>& zeros, const std::vector<std::string>& unknowns, const std::vector<OdeStart>& starts, const std::string& t, const Functions& functions, const Values& known);
// fit(T, a x + b). f: with x, or with x and y. The letters without a value are found. column: the one of the values, from 1, or 0
AnswerPtr fitAnswer(const std::string& table, const std::vector<double>& cells, int cols, const NodePtr& f, int column, const Functions& functions, const Values& known);
// digits(f, 50)
AnswerPtr digitsAnswer(const NodePtr& f, int count, const Functions& functions, const Values& known);
// lim_((x,y)->(0,0)) f
AnswerPtr limitAnswer(const NodePtr& f, const std::vector<std::string>& names, const std::vector<NodePtr>& places, const Functions& functions, const Values& known);
AnswerPtr simplifyAnswer(const NodePtr& node, const Functions& functions, const Values& known);
AnswerPtr solveAnswer(const std::vector<NodePtr>& equations, std::vector<std::string> unknowns, const Functions& functions, const Values& known);

#endif // ANSWERS_H
