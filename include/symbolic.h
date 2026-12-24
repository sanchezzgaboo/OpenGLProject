#ifndef SYMBOLIC_H
#define SYMBOLIC_H

#include "expression.h"

// Exact derivatives and integrals

struct Exact {
    bool found = false;
    std::string latex;
    bool partial = false;      // some integral stays as it is
    bool constant = false;     // "+ C" belongs after it
};

// 1/(x^2 + a) has a different integral when a < 0, so the values of the sliders are used to know the signs.
// The answer stays the same for other values while these signs do not change
using Assumptions = std::vector<std::pair<NodePtr, int>>;
bool holds(const Assumptions& assumptions, const Values& values);

bool hasCalculus(const NodePtr& node, const Functions& functions);     // an integral or a derivative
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

#endif // SYMBOLIC_H
