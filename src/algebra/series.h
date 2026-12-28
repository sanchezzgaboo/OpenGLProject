#ifndef SERIES_H
#define SERIES_H

#include "language/expression.h"

// Sums whose terms are waves and exponentials of the index, such as the answer of a filter to the pulses of a
// switched converter. They are geometric series, so they have a value that takes the same time for 10 terms or for a million:
//   sum of e^(p + k a) cos(q + k b), k from 0 to n - 1  =  Re[ e^(p + jq) (z^n - 1)/(z - 1) ],  z = e^(a + jb)
// Conditions that are lines of the index, such as {x - n T > 0: ...}, change the first or the last term.

// Functions that the result uses. Their names start with a number, so the user cannot write them
void addSeries(Functions& functions);
// The same expression without the sums that have a formula, or the same node when there are none.
NodePtr withoutSeries(const NodePtr& node, const Values& constants, const Functions& functions);
// The parts that do not depend on x, y or z as new constants with the name prefix + number, so the graphics card
// receives them already calculated, and its program does not change when a slider moves
NodePtr withConstants(const NodePtr& node, const std::string& prefix, const Functions& functions, Values& constants);

#endif // SERIES_H
