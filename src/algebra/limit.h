#ifndef LIMIT_H
#define LIMIT_H

#include "algebra/algebra.h"

// Limits, from the right, from the left or from both sides.
//
// The exact ones use the algorithm of D. Gruntz ("On computing limits in a symbolic manipulation system", ETH Zurich, 1996),
// which is also the one of Maple, SymPy and Maxima: the place goes to infinity, the part of the expression that changes most is
// called 1/w, and everything is written as a series of powers of w. Only its first term matters, and its coefficient changes
// less, so the same is done with it until nothing changes. Series do not lose the parts that cancel, as (1 - cos x)/x^2.
// Waves that never stop, such as sin(1/x) near 0, are an angle that can have any value, so x sin(1/x) goes to 0 and sin(1/x) has
// no limit.
//
// The numbers use the extrapolation of Richardson and the algorithm epsilon of Wynn with points that are nearer each time.

enum class Side { Both, Right, Left };

struct Limit {
    Ex value = nullptr;            // infinity() or its negative are possible. Null when it was not found, or there is none
    bool none = false;             // it is known that there is no limit
    std::string why;               // the reason, for the user
    Ex left = nullptr, right = nullptr;                // when they are different
};
// place can be infinity() or its negative, and then the side is not used
Limit limitOf(Ex f, const std::string& x, Ex place, Side side);
// With several letters at the same time. Two paths with different values show that there is none
struct ManyLimit {
    Ex value = nullptr;                                // null when it has none, or it was not found
    bool none = false;
    std::string why, proof;                            // proof: how it is known, also when it is not a proof
    bool proven = false;
    std::vector<std::pair<std::string, Ex>> paths;     // y = m x, and its limit. Null: that path has none
};
ManyLimit limitOfMany(Ex f, const std::vector<std::string>& names, const std::vector<Ex>& places);
// Sign of the values near infinity: 1, -1, 0 when it is always 0, and 2 when it is not known or it changes all the time
int signFar(Ex f, const std::string& x);
std::string plainText(Ex e);                           // for the messages: 0.5, infinity

struct NumberLimit { Value value = std::nan(""); double error = 1; };        // error: relative to its size
// f receives the distance to the place, or the place itself when it goes to infinity
NumberLimit limitNumber(const std::function<Value(double)>& f, bool far);

Ex constantGamma();                                    // 0.5772..., of Euler

#endif // LIMIT_H
