#ifndef IMPULSES_H
#define IMPULSES_H

#include "algebra/algebra.h"

// The delta of Dirac, delta(t). It is not a function with values, so it is never calculated with numbers: an integral
// takes it out with int f(t) delta(t - a) dt = f(a), and a graph draws it as an arrow with the height of its area.
// The discrete one, delta[n], is a normal function: 1 at n = 0, and 0 in the other whole numbers.

bool hasImpulses(Ex e, const std::string& x);                  // some delta(u), where u has x
// If an integral of this expression can have or make some. The functions of the user are also searched
bool canHaveImpulses(const NodePtr& node, const Functions& functions);
bool mentionsImpulses(const NodePtr& node, const Functions& functions);     // only if delta( is written

// e = sum of weight delta(u) + rest. index is the one of a sum around, or empty. Throws ExpressionError when it is not
// linear, such as delta(t)^2
struct Impulse { Ex inside, weight; std::vector<Ex> sums; };
struct Impulses { std::vector<Impulse> list; Ex rest = nullptr; };
Impulses impulsesOf(Ex e, const std::string& x);

// The part of an integral that comes from the deltas, and what is left inside of it. In (-infinity, infinity) also
// int e^(j w t) dt = 2 pi delta(w). A delta at the first limit counts, and one at the last limit does not, so
// int_0^infty delta(t) dt = 1, as in the transform of Laplace. first and last are null without limits
struct Sifted { bool found = false; Ex value = nullptr, rest = nullptr; };
Sifted sift(Ex body, const std::string& x, Ex first, Ex last, const Values& values);

Ex sampled(Ex e, const std::string& x);                        // f(x) delta(x - a) as f(a) delta(x - a)

// To draw f(x): the arrows, as places and weights with the letters of the sliders, and the function without them
struct DeltaArrow { NodePtr place, weight; std::vector<NodePtr> sums; };
std::vector<DeltaArrow> arrowsOf(const NodePtr& f, const std::string& x, const Functions& functions, const Values& values);
NodePtr withoutImpulses(const NodePtr& f, const Functions& functions);

#endif // IMPULSES_H
