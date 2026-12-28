#ifndef DIGITS_H
#define DIGITS_H

#include "language/expression.h"

// Numbers with as many digits as are asked for, to check a formula where the 16 digits of the processor are not enough.
//
// Everything is calculated twice, the second time with more digits, until both agree: so what is lost in a subtraction of numbers
// that are almost equal is seen and calculated again. The functions use their series, integrals the rule of Takahasi and Mori
// ("Double exponential formulas for numerical integration", 1974), and pi the formula of Machin.

struct Digits {
    std::string text;              // 3.14159..., rounded, or with 10^ when it is very large or small. It is 0 when it is smaller than all its digits
    double value = 0;
    int used = 0;                  // digits of the last calculation
    bool zero = false;             // it is 0 with all of these digits, although it was not written as 0
};
Digits digitsOf(const NodePtr& node, int count, const Values& known, const Functions& functions);        // throws ExpressionError

#endif // DIGITS_H
