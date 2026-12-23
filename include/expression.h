#ifndef EXPRESSION_H
#define EXPRESSION_H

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
    enum class Type { Number, Variable, Negate, Binary, Call, UserCall };
    Type type = Type::Number;
    double value = 0;              // Number
    char op = 0;                   // Binary: + - * / ^
    std::string name;              // Variable, Call, UserCall
    std::vector<NodePtr> args;
};

// The message of this error is shown to the user under the expression.
struct ExpressionError : std::runtime_error {
    using std::runtime_error::runtime_error;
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
};

// If the text defines a function, returns true with its name and parameters.
bool functionHeader(const std::string& text, std::string& name, std::vector<std::string>& params);

// functions: names that must be read as a function when followed by "("
Statement parseStatement(const std::string& text, const std::set<std::string>& functions);

bool isBuiltinFunction(const std::string& name);
void collectVariables(const NodePtr& node, std::set<std::string>& variables);
void collectFunctions(const NodePtr& node, std::set<std::string>& functions);

using Values = std::map<std::string, double>;
using Functions = std::map<std::string, UserFunction>;

double evaluate(const NodePtr& node, const Values& values, const Functions& functions, int depth = 0);

// GLSL expression. locals are written as v_name and the other names as u_name.
std::string toGLSL(const NodePtr& node, const std::set<std::string>& locals);

// GLSL functions that the generated code needs
extern const char* const GLSL_LIBRARY;

#endif // EXPRESSION_H
