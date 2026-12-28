#ifndef SYMBOLIC_H
#define SYMBOLIC_H

#include "language/expression.h"

// Exact derivatives and integrals

struct Exact {
    bool found = false;
    std::string latex;
    bool partial = false;      // some integral stays as it is
    bool constant = false;     // "+ C" belongs after it
    std::string note;          // why a sum converges, or why a limit is this one
};

// 1/(x^2 + a) has a different integral when a < 0, so the values of the sliders are used to know the signs.
// The answer stays the same for other values while these signs do not change
using Assumptions = std::vector<std::pair<NodePtr, int>>;
bool holds(const Assumptions& assumptions, const Values& values);
class Algebra;
void signsOf(const Algebra& algebra, Assumptions& out);                // the ones that it used

bool hasCalculus(const NodePtr& node, const Functions& functions);     // an integral, a derivative, a limit or a sum without an end
bool isWholeAnswer(const NodePtr& node);                               // it is only a limit or a sum without an end
bool hasLongSum(const NodePtr& node);                                  // one with an end that could have a shorter formula
// All the derivatives and the integrals of an expression, without them. Throws only what Background does
Exact exactForm(const NodePtr& node, const Functions& functions, const Values& values, Assumptions& assumptions);
// The derivatives and the integrals without limits, as normal expressions. The other nodes do not change.
// Throws ExpressionError when it is not possible
NodePtr withoutCalculus(const NodePtr& node, const Functions& functions, const Values& values, Assumptions& assumptions);

// The answer of an integral with limits, or null when it is not known
NodePtr formulaOf(const NodePtr& integral, const Functions& functions, const Values& values, Assumptions& assumptions);
// The same expression, where the integrals that have a formula also carry it, to calculate them with it. Before that,
// each formula is compared with the numerical integral in many places
NodePtr withFormulas(const NodePtr& node, const Functions& functions, const Values& values, Assumptions& assumptions);
std::string theoremIn(const NodePtr& node);    // the one that withFormulas chose, or empty

// Tools for calculus with several variables. The functions of the user are replaced by their definition
NodePtr simplified(const NodePtr& node, const Functions& functions);                        // the same node when it cannot be shorter
NodePtr derivativeOf(const NodePtr& node, const std::string& name, const Functions& functions);
bool isZero(const NodePtr& node, const Functions& functions);                                // for all the values of its names
NodePtr antiderivativeOf(const NodePtr& node, const std::string& name, const Functions& functions);    // or null
std::string latexOf(const NodePtr& node, const Functions& functions);                        // or empty

#endif // SYMBOLIC_H
