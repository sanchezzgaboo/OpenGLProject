#ifndef ALGEBRA_H
#define ALGEBRA_H

#include "language/expression.h"

#include <cstdint>
#include <deque>
#include <functional>
#include <unordered_map>

// Expressions for symbolic mathematics. Each different expression exists only once ("hash consing"), so two
// of them are equal when their pointers are equal, and what is known of one is remembered by its position.
// See B. Zhu et al., "Efficient Symbolic Computation via Hash Consing", 2025.
// Sums and products have any number of terms, in order and already simplified, as in GiNaC and SymEngine.

// The calculation cannot continue: numbers that are too large, a division by 0...
struct AlgebraError : std::runtime_error { using std::runtime_error::runtime_error; };

struct Rational {
    int64_t n = 0, d = 1;
    Rational(int64_t a = 0) : n(a) {}
    Rational(int64_t a, int64_t b);
    bool integer() const { return d == 1; }
    double value() const { return (double)n / (double)d; }
    bool operator==(const Rational& o) const { return n == o.n && d == o.d; }
    bool operator!=(const Rational& o) const { return !(*this == o); }
    bool operator<(const Rational& o) const { return value() < o.value(); }
};
Rational operator+(Rational a, Rational b);
Rational operator-(Rational a, Rational b);
Rational operator*(Rational a, Rational b);
Rational operator/(Rational a, Rational b);
inline Rational operator-(Rational a) { return Rational(-a.n, a.d); }

enum class Form : unsigned char {
    Number,
    Constant,    // pi or e
    Unit,        // j
    Undefined,   // outside of { }
    Symbol,
    Sum, Product,
    Power,       // base, exponent
    Call,        // sin, ln...
    Loop,        // sum, product or integral that stays as it is: first, last, body
    Compare, Choose
};

struct Term {
    Form form = Form::Number;
    char op = 0;                       // Loop and Compare, as in Node
    Rational number;
    std::string name;                  // Constant, Symbol, Call, and the index of a Loop
    std::vector<const Term*> args;
    unsigned id = 0;
    bool unit = false;                 // j is inside

    bool is(int64_t v) const { return form == Form::Number && number == Rational(v); }
    bool isNumber() const { return form == Form::Number; }
    bool isCall(const char* f) const { return form == Form::Call && name == f; }
};
using Ex = const Term*;

struct FactTools;                      // see facts.h

// One thread works with one Algebra, which owns its expressions
class Algebra {
public:
    Algebra();
    ~Algebra();
    Algebra(const Algebra&) = delete;

    Ex intern(Term t);
    std::unordered_map<uint64_t, Ex> derivatives;      // by the position of both
    Values values;                                     // of the sliders
    std::set<std::string> fixed;                      // the answer is only for the values that these names have
    std::map<Ex, int> assumed;                         // signs that were used, so the answer is only for them
    std::vector<std::string> notes;                    // why a sum converges, for the user
    std::shared_ptr<FactTools> facts;                  // or null
    bool closed = false;                               // look for the formula of the sums whose ends are letters or far away

private:
    std::deque<Term> terms_;
    std::unordered_multimap<uint64_t, Ex> known_;
    Algebra* previous_;
};

Ex num(Rational v);
Ex symbol(const std::string& name);
Ex constantPi();
Ex constantE();
Ex namedConstant(const std::string& name);             // pi, e, infty or gamma, the one of Euler
Ex infinity();                                         // only an end of an integral or of a sum, or a whole answer
bool isEndless(Ex e);                                  // infinity, or its negative
Ex unitJ();
Ex undefined();
Ex add(std::vector<Ex> terms);
Ex mul(std::vector<Ex> factors);
Ex power(Ex base, Ex exponent);
Ex call(std::string name, std::vector<Ex> args);
Ex loopOf(char op, const std::string& name, Ex first, Ex last, Ex body);
Ex choose(Ex condition, Ex yes, Ex no);
Ex compare(char op, Ex a, Ex b);

inline Ex operator+(const Term& a, const Term& b) { return add({&a, &b}); }
inline Ex plus(Ex a, Ex b) { return add({a, b}); }
inline Ex times(Ex a, Ex b) { return mul({a, b}); }
inline Ex negative(Ex a) { return mul({num(-1), a}); }
inline Ex minus(Ex a, Ex b) { return add({a, negative(b)}); }
inline Ex over(Ex a, Ex b) { return mul({a, power(b, num(-1))}); }
inline Ex root(Ex a) { return power(a, num({1, 2})); }
inline Ex exponential(Ex a) { return power(constantE(), a); }
inline Ex ln(Ex a) { return call("ln", {a}); }

bool has(Ex e, const std::string& name);
Ex substitute(Ex e, Ex from, Ex to);                   // also inside powers: with x^2 -> u, x^4 is u^2
Ex rebuild(Ex e, const std::function<Ex(Ex)>& change);  // the same expression with other pieces
Ex expand(Ex e);
Ex together(Ex e);                                     // a sum of fractions as only one
Ex differentiate(Ex e, const std::string& name);
Ex differentiateJumps(Ex e, const std::string& name);     // the same, but the one of a jump is a delta and not 0
Algebra* currentAlgebra();
// From assume(...). They are proven, so they are not part of the assumptions of an answer
bool hasFacts();
bool neverNegative(Ex e);
int provenSign(Ex e);                                  // 1 or -1, and 0 when it is not known
bool isWhole(Ex e);
int parityOf(Ex e);                                    // 0 even, 1 odd, and -1 when it is not known
const Values& valuesNow();                             // of the sliders
void onlyNow(const std::string& name);              // the answer is only for its value
Rational coefficient(Ex e, Ex* rest = nullptr);        // its number, and what it multiplies
size_t sizeOf(Ex e);                                   // number of pieces, to choose the shortest of two
int signOf(Ex e);                                      // -1, 1, or 0 when it is not known or not real. It is an assumption
std::string termText(Ex e);                            // LaTeX

NodePtr toNode(Ex e);
// functions are replaced by their definition. solve receives the integrals, and can return null
using Solver = std::function<Ex(Ex body, const std::string& name, Ex first, Ex last)>;
Ex fromNode(const NodePtr& node, const Functions& functions, const Solver& solve);
bool onlyNumbers(Ex e);                                // it has something that has no formula, see transforms.h and limit.h
void explain(const std::string& note);                 // once

#endif // ALGEBRA_H
