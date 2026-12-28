#ifndef EXPRESSION_H
#define EXPRESSION_H

#include <functional>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

// Text typed by the user -> syntax tree -> GLSL code (GPU) or a number (CPU).

struct Node;
using NodePtr = std::shared_ptr<const Node>;

struct Node {
    enum class Type { Number, Imaginary, Variable, Negate, Binary, Call, UserCall, Loop, Compare, Choose, Derivative, Antiderivative,
                      Matrix, Operation, Reference,      // vectors, matrices and their operations. See vectors.h
                      Numeric,                           // one cell of the result of an operation with a matrix, done with numbers
                      Theorem,                           // an integral, and the same one with another theorem
                      Transform };                       // laplace, fourier, residue... As a Loop, with what transforms.h says in op
    Type type = Type::Number;
    double value = 0;              // Number, and the order of a Derivative
    char op = 0;                   // Binary: + - * / ^   Loop: + sum, * product, S integral, L stems
                                   // Compare: < > =, L less or equal, G greater or equal, & both conditions
    int builtin = -1;              // Call: position in the table of functions
    std::string name;              // Variable, Call, UserCall, and the index of a Loop
                                   // of a Derivative and an Antiderivative: its variable
    std::vector<NodePtr> args;     // of a Loop: first value, last value, body, and of an integral also its formula if it is known.
                                   // Of Choose: condition, value, value if not
    // Matrix: its cells row by row, with the number of rows in value, and op is v when it is written as (a, b)
    // Operation: name is dot, curl... An integral over a curve, a surface or a region has its letter (r, s, n, S, A or V) in op,
    // the region and the function. Reference: a function without its values, as in grad(f)
    // lagrange: the function, and then its restrictions, each one a Compare, a region or its name
    // Numeric: the cells. name is the operation and the number of rows, and value is the position in the result
    // Theorem: the integral as it is, and then the other ways. name has the theorems of these, separated by |
};

// The message of this error is shown to the user under the expression.
struct ExpressionError : std::runtime_error {
    using std::runtime_error::runtime_error;
};
// A limit that does not exist, or a sum that does not converge. It is an answer, and not a mistake in the text
struct NoValue : ExpressionError { using ExpressionError::ExpressionError; };

// Real or complex number. A real calculation without a real result, such as sqrt(-1), gives a complex one
struct Value {
    double re = 0, im = 0;
    bool complex = false;
    Value(double r = 0) : re(r) {}
    Value(double r, double i) : re(r), im(i), complex(true) {}
};

struct MathOptions {
    bool exact = true;             // the formula of the integrals and derivatives
    bool formulas = true;          // the integrals are calculated with their formulas, when they are known
    bool deltaIsLetter = false;    // the list has delta = ..., so delta(x) is a product
    bool zetaIsLetter = false;
    bool alsoI = false;            // j is always the imaginary unit, and with this also i
    bool degrees = false;
    int complexAs = 0;             // what a curve shows of a complex value: 0 re, 1 im, 2 abs, 3 arg
    int units = 0;                 // 1: mm is a millimetre, except the letters of other lines. 2: also them. See units.h
    const std::set<std::string>* letters = nullptr;
    int maxTerms = 500;            // of each sum in the graphics card. The processor does the longer ones
};

// Function written by the user, such as f(x) = x^2
struct UserFunction {
    std::vector<std::string> params;
    NodePtr body;                  // null when its definition has an error
};

// One line of the list: "lhs relation rhs", or only "lhs"
struct Statement {
    NodePtr lhs, rhs;              // rhs is null when there is no relation
    std::string relation;          // "", "=", "<", ">", "<=", ">="
    std::string defines;           // name of the function or constant that it defines
    std::vector<std::string> params; // not empty when it defines a function
    std::vector<NodePtr> point;    // of (a, b) or (a, b, c). Then lhs is the first one
    bool solved = false;           // lhs is the answer of a limit or an integral, and not what was written
    bool none = false;             // it has no answer
};

// If the text defines a function, returns true with its name and parameters.
bool functionHeader(const std::string& text, std::string& name, std::vector<std::string>& params,
                    const MathOptions& options = {});

// functions: names that must be read as a function when followed by "("
Statement parseStatement(const std::string& text, const std::set<std::string>& functions, const MathOptions& options = {});

// Operations with vectors and matrices, such as dot and curl
extern const std::vector<std::string> VECTOR_WORDS;
std::vector<std::string> functionNames();        // all of them
NodePtr makeNode(Node::Type type, const std::string& name, std::vector<NodePtr> args, char op = 0, double value = 0);
NodePtr callBuiltin(const std::string& name, const NodePtr& argument);
NodePtr callBuiltin(const std::string& name, const std::vector<NodePtr>& arguments);
void collectFunctions(const NodePtr& node, std::set<std::string>& functions);

// In y = x^2 {1 < y < 5}, y is the value of the curve: returns the right side with y replaced in the
// conditions. Returns the same node when it cannot be done
NodePtr replaceInConditions(const NodePtr& node, const std::string& name);
// For a slider such as a = 2 {0 <= a <= 5}: leaves only the number in value, and gives the limits,
// which can be null. False when it is not written like that
bool sliderLimits(NodePtr& value, const std::string& name, NodePtr& low, NodePtr& high);

using Values = std::map<std::string, Value>;
using Functions = std::map<std::string, UserFunction>;

// Names without a value inside the expression. The index of a sum is not one of them.
// With functions, it also looks inside the functions that it calls.
bool isEndless(const NodePtr& n);                      // infty or -infty
void collectVariables(const NodePtr& node, std::set<std::string>& variables, const Functions* functions = nullptr);

// Throws ExpressionError. Integrals are remembered, because the same ones are needed many times.
Value compute(const NodePtr& node, const Values& values, const Functions& functions);
// The same for many values of one name
void computeMany(const NodePtr& node, const std::string& name, const double* values, int count, const Values& constants, const Functions& functions, Value* results);
// And for many points: inputs[i] has the values of names[i]
void computeMany(const NodePtr& node, const std::vector<std::string>& names, const double* const* inputs, int count, const Values& constants, const Functions& functions, Value* results);
// The same for real results, without exceptions: any problem gives NaN
double evaluate(const NodePtr& node, const Values& values, const Functions& functions);

// Text that is equal only when the expression and everything that it depends on are equal
std::string contentOf(const NodePtr& node, const Values& constants, const Functions& functions);

// Period of a function of x, such as a Fourier series. 0 when it has no period, or it was not found
double findPeriod(const NodePtr& node, const std::string& variable, const Values& values, const Functions& functions);

// The graphics card would need too much time, and LongFunction must do it
struct TooManyTerms : ExpressionError {
    using ExpressionError::ExpressionError;
};

// Or it does not have the precision or the functions
struct NeedsProcessor : TooManyTerms {
    using TooManyTerms::TooManyTerms;
};

// Code for the graphics card
struct ShaderCode {
    std::string source;                        // uniforms and functions, with float F(float v_x, float v_y, float v_z)
    std::set<std::string> uniforms;            // constants, written as u_name
    std::vector<std::vector<float>> tables;    // see u_tables in GLSL_LIBRARY
    bool complex = false;                      // it has complex numbers, and projection was applied
    double terms = 0;                          // of all the nested sums, for each point
    bool usesReach = false;                    // some table depends on the visible part of the graph
};
// A curve such as sqrt(x) exists only where the result is real. The ones written with complex
// numbers show one of their parts.
// projection: function applied to a complex result, or empty to reject it
// onlyGraphics: the processor cannot do it, so an integral with little precision is accepted
// reach: largest coordinate that is visible. Integrals up to x are calculated once until there
ShaderCode toGLSL(const NodePtr& node, const Values& constants, const Functions& functions,
                  const MathOptions& options, const std::string& projection, double reach = 0, bool onlyGraphics = false);

// Greek letters that can be used as names, written omega or \omega
extern const std::vector<std::string> GREEK_LETTERS;
// Symbols pasted from other programs, as LaTeX commands
std::string symbolsToLatex(std::string text);
// Known word at position i of the text, such as sin or omega, or an empty string
std::string knownWord(const std::string& text, size_t i);

// Copy of the tree where change gives the new nodes, or null to look inside
NodePtr rewrite(const NodePtr& node, const std::function<NodePtr(const NodePtr&)>& change);
// The same with other names for its variables, and without mixing them with the ones of its sums and integrals
NodePtr renamed(const NodePtr& node, const std::map<std::string, NodePtr>& names);

// GLSL functions that the generated code needs
std::string glslLibrary(const std::string& code);

#endif // EXPRESSION_H
