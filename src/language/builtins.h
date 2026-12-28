#ifndef BUILTINS_H
#define BUILTINS_H

#include "language/expression.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>

// What the parser, the evaluator and the translator for the graphics card share. Only the files of this folder use it.
// The rest of the program uses expression.h
namespace language {

const double PI = 3.14159265358979323846;
const double E = 2.71828182845904523536;
const double NOT_A_NUMBER = std::numeric_limits<double>::quiet_NaN();
const char* const STEM_ERROR = "stem must be alone in its line";
const char* const LIMITS_ERROR = "The limits must be real numbers";

using Complex = std::complex<double>;

// ---------------------------------------------------------------- The functions that have a name, in builtins.cpp

struct Builtin {
    const char* name;
    const char* glsl;
    int minArgs, maxArgs;
    double (*real)(double);                    // null: see twoValues
    const char* glslComplex = nullptr;         // null: only the processor can do it with complex numbers, or nobody
    Complex (*complex)(const Complex&) = nullptr;
    bool realResult = false;                   // also with a complex value
};
const Builtin& builtinAt(int index);           // Node::builtin
const Builtin* findBuiltin(const std::string& name);                   // or null
int indexOf(const Builtin* b);
double twoValues(const char* name, double a, double b);                // the ones of two numbers
Complex logarithm(const Complex& a);

bool isLoop(const std::string& name);          // sum, prod, int, lim...
bool isIntegral(const std::string& name);
bool isVectorWord(const std::string& name);    // dot, cross...
bool isFreeWord(const std::string& name);      // it also works without a bracket, as in curl F
bool wordOfFunction(const std::string& name);

// ---------------------------------------------------------------- Pieces of a tree, in nodes.cpp

NodePtr number(double v);
NodePtr make(Node::Type type, const std::string& name, std::vector<NodePtr> args, char op = 0);
NodePtr makeCall(const Builtin* b, std::vector<NodePtr> args);
NodePtr binary(char op, NodePtr a, NodePtr b);
bool hasVariable(const NodePtr& n, const std::string& name);

inline bool isLetter(char c) { return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z'); }
inline bool isDigit(char c) { return c >= '0' && c <= '9'; }
inline bool isInteger(double v) { return std::fabs(v) < 1e15 && v == std::floor(v); }

// ---------------------------------------------------------------- The evaluator, in evaluator.cpp

// The same expression with many values: it is prepared only once
class ManyValues {
public:
    ManyValues(const Values& constants, const Functions& functions);
    ~ManyValues();
    Value eval(const NodePtr& n, const std::string& name = "", double value = 0);
    Value eval(const NodePtr& n, const std::vector<std::string>& names, const double* values);
    double limit(const NodePtr& n);            // one end of a sum or of an integral
private:
    struct Inside;
    std::unique_ptr<Inside> inside_;
};

} // namespace language

#endif // BUILTINS_H
