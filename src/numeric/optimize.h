#ifndef OPTIMIZE_H
#define OPTIMIZE_H

#include "language/tape.h"

// Maximums and minimums with the multipliers of Lagrange

struct Restriction {
    NodePtr function;                            // g = 0, or g <= 0
    bool inequality = false;
    bool open = false;                           // g < 0: its border is not part of the region
};

struct Extreme {
    enum Type { Maximum, Minimum, Saddle, Unknown } type = Unknown;
    std::vector<double> place;                   // one for each name
    double value = 0;
    std::vector<std::pair<int, double>> multipliers;     // number of the restriction and its lambda. It is 0 for the inequalities that are not at their border
    bool local = false;                          // the function has larger values (or smaller, for a minimum) in other places of the restrictions
    bool singular = false;                       // the gradients of the restrictions do not allow a multiplier here, such as in a cusp
    int equal = 0;                               // other points of a curve with the same value
};

struct Extremes {
    std::vector<Extreme> points;                 // from the largest value to the smallest one
    bool more = false;                           // there are too many, and these are the nearest to the origin
};

// It solves grad f = sum of lambda grad g with Newton (Levenberg-Marquardt) from many places at the same time.
// The derivatives are exact. An inequality is tried at its border and without it.
// Then f is compared at all the solutions, and at hundreds of other places that satisfy the restrictions: if one of them is
// better than the best solution it searches again from there, and if it stays better the extreme is only local
Extremes findExtremes(const NodePtr& f, const std::vector<Restriction>& restrictions, const std::vector<std::string>& names,
                      const Values& constants, const Functions& functions);

#endif // OPTIMIZE_H
