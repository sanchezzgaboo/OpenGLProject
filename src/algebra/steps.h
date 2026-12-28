#ifndef STEPS_H
#define STEPS_H

#include "algebra/algebra.h"

// An integral as it is done by hand, line by line, with the rule of each one.
//
// The rules are the ones of a first course, and they are tried in the order in which a person would do it: the table, a sum, a
// substitution, parts, partial fractions, the identities of the waves and a substitution with waves. What they cannot do goes to
// the table of the program, and then the line says so. The derivative of each line, with the integrals that are still open, must be
// the function: a rule whose line does not obey is not used.

struct IntegralSteps {
    struct Line {
        std::string rule;                              // in words
        std::string latex;                             // what the integral is equal to
        NodePtr slope;                                 // the derivative of the line, to check it
        std::string help;                              // the rule, with letters
    };
    std::vector<Line> lines;
    Ex answer = nullptr;                               // null when nobody knows it
    bool known = true;                                 // all of it was done with the rules
};
IntegralSteps stepsOf(Ex f, const std::string& x, int patience = 600);     // integrals that it can try, inside of each other

// An integral with limits whose function has jumps or corners: it is divided there, and inside of each piece it is another formula.
// Null when it was not found
struct IntegralPiece { Ex first, last, inside, value; };
Ex integralInPieces(Ex f, const std::string& x, Ex first, Ex last, const Values& known, std::vector<IntegralPiece>& pieces);

std::string typedText(Ex e);                           // as it is typed: x^2 e^(-x)/2

#endif // STEPS_H
