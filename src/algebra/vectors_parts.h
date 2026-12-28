#ifndef VECTORS_PARTS_H
#define VECTORS_PARTS_H

#include "algebra/vectors.h"
#include "base/background.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <mutex>

// What the files of the vectors share. The rest of the program uses vectors.h:
//   vectors.cpp             what each name of the list is, and the operations with vectors and matrices
//   vectors_calculus.cpp    grad, div, curl and the other derivatives, also in other coordinates
//   vectors_integrals.cpp   integrals over curves, surfaces and regions, and the theorems of Green, Stokes and Gauss
namespace several {

using Type = Node::Type;
using Nodes = std::vector<NodePtr>;
using Names3 = std::map<std::string, NodePtr>;
const double PI = 3.14159265358979323846;
const std::vector<std::string> XYZ = {"x", "y", "z"};
const char* const NOT_HERE = "A vector or a matrix cannot be used here";

inline NodePtr num(double v) { return makeNode(Type::Number, "", {}, 0, v); }
inline NodePtr var(const std::string& name) { return makeNode(Type::Variable, name, {}); }
inline bool isNumber(const NodePtr& n) { return n->type == Type::Number; }
inline bool is(const NodePtr& n, double v) { return isNumber(n) && n->value == v; }
inline bool whole(double v) { return std::fabs(v) < 1e9 && v == std::floor(v); }
// Only whole numbers are joined, so 1/3 stays exact
NodePtr neg(const NodePtr& a);
NodePtr mul(const NodePtr& a, const NodePtr& b);
// k pi with a simple k is written with pi, so the formulas are exact
inline NodePtr angle(double a) {
    const double k = a / PI;
    for (const int d : {1, 2, 3, 4, 6, 12}) {
        const double n = std::round(k * d);
        if (n == 0 || std::fabs(k * d - n) > 1e-11) continue;
        const NodePtr top = n == 1 ? num(PI) : makeNode(Type::Binary, "", {num(n), num(PI)}, '*');
        return d == 1 ? top : makeNode(Type::Binary, "", {top, num(d)}, '/');
    }
    return num(a);
}
inline NodePtr neg(const NodePtr& a) {
    if (isNumber(a)) return num(a->value == 0 ? 0 : -a->value);
    return a->type == Type::Negate ? a->args[0] : makeNode(Type::Negate, "", {a});
}
inline NodePtr add(const NodePtr& a, const NodePtr& b) {
    if (is(a, 0)) return b;
    if (is(b, 0)) return a;
    if (isNumber(a) && isNumber(b) && whole(a->value) && whole(b->value)) return num(a->value + b->value);
    if (b->type == Type::Negate) return makeNode(Type::Binary, "", {a, b->args[0]}, '-');
    return makeNode(Type::Binary, "", {a, b}, '+');
}
inline NodePtr sub(const NodePtr& a, const NodePtr& b) {
    if (is(b, 0)) return a;
    if (is(a, 0)) return neg(b);
    if (isNumber(a) && isNumber(b) && whole(a->value) && whole(b->value)) return num(a->value - b->value);
    return makeNode(Type::Binary, "", {a, b}, '-');
}
inline NodePtr mul(const NodePtr& a, const NodePtr& b) {
    if (is(a, 0) || is(b, 0)) return num(0);
    if (is(a, 1)) return b;
    if (is(b, 1)) return a;
    if (is(a, -1)) return neg(b);
    if (is(b, -1)) return neg(a);
    if (isNumber(a) && isNumber(b) && whole(a->value) && whole(b->value)) return num(a->value * b->value);
    return makeNode(Type::Binary, "", {a, b}, '*');
}
inline NodePtr div(const NodePtr& a, const NodePtr& b) { return is(b, 1) || is(a, 0) ? a : makeNode(Type::Binary, "", {a, b}, '/'); }
inline NodePtr power(const NodePtr& a, double n) { return n == 1 ? a : makeNode(Type::Binary, "", {a, num(n)}, '^'); }
inline NodePtr fun(const char* name, const NodePtr& a) { return callBuiltin(name, a); }
inline NodePtr sine(const std::string& v) { return fun("sin", var(v)); }
inline NodePtr cosine(const std::string& v) { return fun("cos", var(v)); }
inline NodePtr loop(const std::string& name, const NodePtr& low, const NodePtr& high, const NodePtr& body) { return is(body, 0) ? num(0) : makeNode(Type::Loop, name, {low, high, body}, 'S'); }

inline std::set<std::string> namesIn(const NodePtr& n) { std::set<std::string> v; collectVariables(n, v); return v; }
inline bool has(const NodePtr& n, const std::string& name) { return namesIn(n).count(name) != 0; }
inline bool isComparison(const NodePtr& n) { return n->type == Type::Compare; }
inline size_t sizeOf(const NodePtr& n, size_t most = 100000) {
    size_t total = 1;
    for (const NodePtr& a : n->args) { if (total > most) return total; total += sizeOf(a, most - total); }
    return total;
}
inline bool mayBeComplex(const NodePtr& n) { return n->type == Type::Imaginary || std::any_of(n->args.begin(), n->args.end(), mayBeComplex); }

inline NodePtr dot(const Nodes& a, const Nodes& b) {
    NodePtr s = num(0);
    for (size_t i = 0; i < a.size(); i++) s = add(s, mul(a[i], b[i]));
    return s;
}
inline Nodes cross(const Nodes& a, const Nodes& b) {
    Nodes out;
    for (int i = 0; i < 3; i++) out.push_back(sub(mul(a[(i + 1) % 3], b[(i + 2) % 3]), mul(a[(i + 2) % 3], b[(i + 1) % 3])));
    return out;
}
inline NodePtr length(const Nodes& v) {
    NodePtr s = num(0);
    for (const NodePtr& c : v) s = add(s, power(mayBeComplex(c) ? fun("abs", c) : c, 2));
    return fun("sqrt", s);
}
inline Tensor scalar(const NodePtr& n) { Tensor t; t.cells = {n}; return t; }
inline Tensor column(const Nodes& cells) { Tensor t; t.rows = (int)cells.size(); t.cells = cells; t.vector = true; return t; }
inline std::string sizeText(const Tensor& t) { return t.scalar() ? "a number" : t.vector ? "a vector with " + std::to_string(t.rows) + " values" : "a matrix of " + std::to_string(t.rows) + " by " + std::to_string(t.cols); }
// A row such as [1, 2, 3] is also accepted where a vector is needed
inline const Nodes& vectorOf(const Tensor& t, const std::string& where) {
    if (t.scalar() || (t.rows != 1 && t.cols != 1)) throw ExpressionError(where + " needs a vector, and this is " + sizeText(t));
    return t.cells;
}
inline void same(const Tensor& a, const Tensor& b, const std::string& what) {
    if (a.cells.size() != b.cells.size() || (a.rows != b.rows && !a.vector && !b.vector)) throw ExpressionError(what + ": one is " + sizeText(a) + " and the other one is " + sizeText(b));
}
inline NodePtr renamedIn(const NodePtr& n, const std::vector<std::string>& names, const Nodes& values) {
    Names3 map;
    for (size_t i = 0; i < names.size(); i++) if (!(values[i]->type == Type::Variable && values[i]->name == names[i])) map[names[i]] = values[i];
    return renamed(n, map);
}

inline bool isAngle(const std::string& n) { return n == "theta" || n == "phi"; }
inline bool isRadius(const std::string& n) { return n == "r" || n == "rho"; }
// r, theta or rho, theta, z, or a sphere. Empty when it is another thing
enum class Curved { No, Circle, Cylinder, Sphere };
inline Curved curvedKind(const std::vector<std::string>& n) {
    if (n.size() < 2 || n.size() > 3 || !isRadius(n[0])) return Curved::No;
    if (n.size() == 2) return isAngle(n[1]) ? Curved::Circle : Curved::No;
    if (isAngle(n[1]) && isAngle(n[2]) && n[1] != n[2]) return Curved::Sphere;
    return isAngle(n[1]) && n[2] == "z" ? Curved::Cylinder : Curved::No;
}
// The angle from the z axis is phi with rho, and theta with r, as in the graphs
inline std::string polarAngle(const std::vector<std::string>& n) { return n[0] == "rho" ? "phi" : "theta"; }

// The derivatives and the shorter forms are needed again for each frame
template <class F> NodePtr cached(const char* kind, const NodePtr& n, const std::string& extra, const Functions& functions, const F& work) {
    static std::map<std::string, NodePtr> all;
    const std::string key = kind + extra + "|" + contentOf(n, {}, functions);
    static std::mutex mutex;                     // a Job can also be here
    {
        std::lock_guard<std::mutex> lock(mutex);
        const auto it = all.find(key);
        if (it != all.end()) return it->second;
    }
    const NodePtr r = work();
    std::lock_guard<std::mutex> lock(mutex);
    if (all.size() > 4000) all.clear();
    all[key] = r;
    return r;
}

void listConditions(const NodePtr& c, Nodes& out);     // of a region: each one is a function that is negative inside. In vectors.cpp

} // namespace several

#endif // VECTORS_PARTS_H
