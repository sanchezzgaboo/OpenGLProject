#include "algebra/vectors.h"
#include "base/background.h"
#include "numeric/fit.h"
#include "numeric/matrices.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <mutex>
#include <numeric>
#include <optional>

namespace {

using Type = Node::Type;
using Nodes = std::vector<NodePtr>;
using Names3 = std::map<std::string, NodePtr>;
const double PI = 3.14159265358979323846;
const std::vector<std::string> XYZ = {"x", "y", "z"};
const char* const NOT_HERE = "A vector or a matrix cannot be used here";

NodePtr num(double v) { return makeNode(Type::Number, "", {}, 0, v); }
NodePtr var(const std::string& name) { return makeNode(Type::Variable, name, {}); }
bool isNumber(const NodePtr& n) { return n->type == Type::Number; }
bool is(const NodePtr& n, double v) { return isNumber(n) && n->value == v; }
bool whole(double v) { return std::fabs(v) < 1e9 && v == std::floor(v); }
// Only whole numbers are joined, so 1/3 stays exact
NodePtr neg(const NodePtr& a);
NodePtr mul(const NodePtr& a, const NodePtr& b);
// k pi with a simple k is written with pi, so the formulas are exact
NodePtr angle(double a) {
    const double k = a / PI;
    for (const int d : {1, 2, 3, 4, 6, 12}) {
        const double n = std::round(k * d);
        if (n == 0 || std::fabs(k * d - n) > 1e-11) continue;
        const NodePtr top = n == 1 ? num(PI) : makeNode(Type::Binary, "", {num(n), num(PI)}, '*');
        return d == 1 ? top : makeNode(Type::Binary, "", {top, num(d)}, '/');
    }
    return num(a);
}
NodePtr neg(const NodePtr& a) {
    if (isNumber(a)) return num(a->value == 0 ? 0 : -a->value);
    return a->type == Type::Negate ? a->args[0] : makeNode(Type::Negate, "", {a});
}
NodePtr add(const NodePtr& a, const NodePtr& b) {
    if (is(a, 0)) return b;
    if (is(b, 0)) return a;
    if (isNumber(a) && isNumber(b) && whole(a->value) && whole(b->value)) return num(a->value + b->value);
    if (b->type == Type::Negate) return makeNode(Type::Binary, "", {a, b->args[0]}, '-');
    return makeNode(Type::Binary, "", {a, b}, '+');
}
NodePtr sub(const NodePtr& a, const NodePtr& b) {
    if (is(b, 0)) return a;
    if (is(a, 0)) return neg(b);
    if (isNumber(a) && isNumber(b) && whole(a->value) && whole(b->value)) return num(a->value - b->value);
    return makeNode(Type::Binary, "", {a, b}, '-');
}
NodePtr mul(const NodePtr& a, const NodePtr& b) {
    if (is(a, 0) || is(b, 0)) return num(0);
    if (is(a, 1)) return b;
    if (is(b, 1)) return a;
    if (is(a, -1)) return neg(b);
    if (is(b, -1)) return neg(a);
    if (isNumber(a) && isNumber(b) && whole(a->value) && whole(b->value)) return num(a->value * b->value);
    return makeNode(Type::Binary, "", {a, b}, '*');
}
NodePtr div(const NodePtr& a, const NodePtr& b) { return is(b, 1) || is(a, 0) ? a : makeNode(Type::Binary, "", {a, b}, '/'); }
NodePtr power(const NodePtr& a, double n) { return n == 1 ? a : makeNode(Type::Binary, "", {a, num(n)}, '^'); }
NodePtr fun(const char* name, const NodePtr& a) { return callBuiltin(name, a); }
NodePtr sine(const std::string& v) { return fun("sin", var(v)); }
NodePtr cosine(const std::string& v) { return fun("cos", var(v)); }
NodePtr loop(const std::string& name, const NodePtr& low, const NodePtr& high, const NodePtr& body) { return is(body, 0) ? num(0) : makeNode(Type::Loop, name, {low, high, body}, 'S'); }

std::set<std::string> namesIn(const NodePtr& n) { std::set<std::string> v; collectVariables(n, v); return v; }
bool has(const NodePtr& n, const std::string& name) { return namesIn(n).count(name) != 0; }
bool isComparison(const NodePtr& n) { return n->type == Type::Compare; }
size_t sizeOf(const NodePtr& n, size_t most = 100000) {
    size_t total = 1;
    for (const NodePtr& a : n->args) { if (total > most) return total; total += sizeOf(a, most - total); }
    return total;
}
bool mayBeComplex(const NodePtr& n) { return n->type == Type::Imaginary || std::any_of(n->args.begin(), n->args.end(), mayBeComplex); }

NodePtr dot(const Nodes& a, const Nodes& b) {
    NodePtr s = num(0);
    for (size_t i = 0; i < a.size(); i++) s = add(s, mul(a[i], b[i]));
    return s;
}
Nodes cross(const Nodes& a, const Nodes& b) {
    Nodes out;
    for (int i = 0; i < 3; i++) out.push_back(sub(mul(a[(i + 1) % 3], b[(i + 2) % 3]), mul(a[(i + 2) % 3], b[(i + 1) % 3])));
    return out;
}
NodePtr length(const Nodes& v) {
    NodePtr s = num(0);
    for (const NodePtr& c : v) s = add(s, power(mayBeComplex(c) ? fun("abs", c) : c, 2));
    return fun("sqrt", s);
}
Tensor scalar(const NodePtr& n) { Tensor t; t.cells = {n}; return t; }
Tensor column(const Nodes& cells) { Tensor t; t.rows = (int)cells.size(); t.cells = cells; t.vector = true; return t; }
std::string sizeText(const Tensor& t) { return t.scalar() ? "a number" : t.vector ? "a vector with " + std::to_string(t.rows) + " values" : "a matrix of " + std::to_string(t.rows) + " by " + std::to_string(t.cols); }
// A row such as [1, 2, 3] is also accepted where a vector is needed
const Nodes& vectorOf(const Tensor& t, const std::string& where) {
    if (t.scalar() || (t.rows != 1 && t.cols != 1)) throw ExpressionError(where + " needs a vector, and this is " + sizeText(t));
    return t.cells;
}
void same(const Tensor& a, const Tensor& b, const std::string& what) {
    if (a.cells.size() != b.cells.size() || (a.rows != b.rows && !a.vector && !b.vector)) throw ExpressionError(what + ": one is " + sizeText(a) + " and the other one is " + sizeText(b));
}
NodePtr renamedIn(const NodePtr& n, const std::vector<std::string>& names, const Nodes& values) {
    Names3 map;
    for (size_t i = 0; i < names.size(); i++) if (!(values[i]->type == Type::Variable && values[i]->name == names[i])) map[names[i]] = values[i];
    return renamed(n, map);
}

bool isAngle(const std::string& n) { return n == "theta" || n == "phi"; }
bool isRadius(const std::string& n) { return n == "r" || n == "rho"; }
// r, theta or rho, theta, z, or a sphere. Empty when it is another thing
enum class Curved { No, Circle, Cylinder, Sphere };
Curved curvedKind(const std::vector<std::string>& n) {
    if (n.size() < 2 || n.size() > 3 || !isRadius(n[0])) return Curved::No;
    if (n.size() == 2) return isAngle(n[1]) ? Curved::Circle : Curved::No;
    if (isAngle(n[1]) && isAngle(n[2]) && n[1] != n[2]) return Curved::Sphere;
    return isAngle(n[1]) && n[2] == "z" ? Curved::Cylinder : Curved::No;
}
// The angle from the z axis is phi with rho, and theta with r, as in the graphs
std::string polarAngle(const std::vector<std::string>& n) { return n[0] == "rho" ? "phi" : "theta"; }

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

} // namespace

NodePtr withoutConditions(const NodePtr& node) {
    return rewrite(node, [](const NodePtr& n) -> NodePtr {
        return n->type == Type::Choose && n->args[1]->type == Type::Number && n->args[2]->type == Type::Number && std::isnan(n->args[2]->value) ? n->args[1] : nullptr;
    });
}

int halfTurn(const std::vector<NodePtr>& parts, const std::vector<std::string>& names, double turn, const Values& constants, const Functions& functions) {
    if (names.size() != 2) return -1;
    for (const int half : {1, 0}) {
        bool same = true, moves = false;
        Values v = constants;
        for (const double t : {0.137, 0.291, 0.418, 0.683, 0.871}) for (const NodePtr& p : parts) {
            const double a = turn * t, b = turn * std::fmod(t * 2.7 + 0.11, 1);
            const auto at = [&](double around, double down) -> double { v[names[1 - half]] = around; v[names[half]] = down; try { return compute(p, v, functions).re; } catch (const ExpressionError&) { return NAN; } };
            const double x = at(a, b);
            if (!(std::fabs(x - at(a + turn / 2, turn - b)) < 1e-9 * (1 + std::fabs(x))) || !(std::fabs(x - at(a + turn, b)) < 1e-9 * (1 + std::fabs(x)))) same = false;
            moves = moves || std::fabs(x - at(a + turn / 2, b)) > 1e-6;
            if (!same) break;
        }
        if (same && moves) return half;
    }
    return -1;
}

// In (t, t^2) {0 < t < 2}, the limits of t
void readLimits(const NodePtr& n, const std::string& name, NodePtr& low, NodePtr& high) {
    const auto itself = [&](const NodePtr& a) { return a->type == Type::Variable && a->name == name; };
    if (n->type == Type::Binary && n->op == '*') { for (const NodePtr& a : n->args) readLimits(a, name, low, high); return; }
    if (n->type == Type::Choose) { if (n->args[2]->type == Type::Number && std::isnan(n->args[2]->value)) readLimits(n->args[0], name, low, high); return; }
    if (n->type != Type::Compare || n->op == '=') return;
    if (n->op == '&') { for (const NodePtr& a : n->args) readLimits(a, name, low, high); return; }
    const bool first = itself(n->args[0]);
    if (first == itself(n->args[1])) return;
    const NodePtr& other = n->args[first ? 1 : 0];
    if (has(other, name)) return;
    ((n->op == '<' || n->op == 'L') == first ? high : low) = other;
}

// {x > 0, y > 0} is read as cases, and in a region all of them are needed
bool isRegionNode(const NodePtr& n) {
    if (n->type != Type::Choose || !is(n->args[1], 1)) return false;
    if (n->args[2]->type == Type::Choose) return isRegionNode(n->args[2]);
    if (!isNumber(n->args[2]) || !std::isnan(n->args[2]->value)) return false;
    const auto v = namesIn(n);
    return v.count("x") || v.count("y") || v.count("z");
}

static void listConditions(const NodePtr& c, Nodes& out) {       // g < 0
    if (c->type == Type::Choose) { listConditions(c->args[0], out); listConditions(c->args[2], out); return; }
    if (isNumber(c)) return;
    if (c->type != Type::Compare || c->op == '=') throw ExpressionError("A region needs conditions with < or >");
    if (c->op == '&') { for (const NodePtr& a : c->args) listConditions(a, out); return; }
    const bool less = c->op == '<' || c->op == 'L';
    out.push_back(less ? sub(c->args[0], c->args[1]) : sub(c->args[1], c->args[0]));
}

NodePtr regionFunction(const NodePtr& condition) {
    Nodes all;
    listConditions(condition, all);
    NodePtr f = all[0];
    for (size_t i = 1; i < all.size(); i++) f = callBuiltin("max", {f, all[i]});
    return f;
}

Vectors::Vectors(std::map<std::string, Definition> definitions, Functions functions, bool is3D, const MathOptions& options)
    : definitions_(std::move(definitions)), functions_(std::move(functions)), is3D_(is3D), options_(options) {}

// ------------------------------------------------------------------ Names of the list

Vectors::State& Vectors::stateOf(const std::string& name) {
    State& s = states_[name];
    if (s.is != State::Unknown) return s;
    const auto it = definitions_.find(name);
    if (it == definitions_.end() || !it->second.node) { s.is = State::Scalar; s.value = scalar(var(name)); return s; }
    const Definition& d = it->second;
    s.is = State::Working;
    if (isRegionNode(d.node)) { s.is = State::Failed; s.error = name + " is a region. Use it below an integral"; return s; }
    if (!needed(d.node)) { s.is = State::Scalar; s.value = scalar(d.node); return s; }
    const auto saved = fields_;
    fields_ = nullptr;
    try {
        s.value = lower(d.node, d.params);
        s.is = s.value.scalar() ? State::Scalar : State::Many;
        if (s.is == State::Scalar && !d.params.empty()) functions_[name] = {d.params, s.value.cells[0]};
    } catch (const ExpressionError& e) {
        s.is = d.params.empty() ? State::Failed : State::Inline;      // f(A) = det(A) only has a meaning with its value
        s.error = e.what();
    }
    fields_ = saved;
    return s;
}

Tensor Vectors::value(const std::string& name) {
    const State& s = stateOf(name);
    if (s.is == State::Failed) throw ExpressionError(s.error);
    return s.value;
}
bool Vectors::isTensor(const std::string& name) { return definitions_.count(name) && stateOf(name).is == State::Many; }
bool Vectors::isRegion(const std::string& name) const { const auto d = definitions_.find(name); return d != definitions_.end() && d->second.node && isRegionNode(d->second.node); }

bool Vectors::needed(const NodePtr& n) {
    if (n->type == Type::Matrix || n->type == Type::Operation || n->type == Type::Reference || (n->type == Type::Binary && n->name == "x")) return true;
    if (n->type == Type::Variable && !definitions_.count(n->name)) {
        const size_t mark = n->name.find('_');
        return mark != std::string::npos && isTensor(n->name.substr(0, mark));
    }
    if (n->type == Type::Variable || n->type == Type::UserCall) {
        const auto d = definitions_.find(n->name);
        if (d != definitions_.end() && d->second.params.empty() == (n->type == Type::Variable)) {
            const State& s = stateOf(n->name);
            if (s.is == State::Many || s.is == State::Inline || (s.is == State::Failed && d->second.node)) return true;
        }
    }
    return std::any_of(n->args.begin(), n->args.end(), [&](const NodePtr& a) { return needed(a); });
}

// The numbers of the list, to know signs and periods
const Values& Vectors::known() {
    if (knownReady_) return known_;
    knownReady_ = true;
    for (bool more = true; more;) {
        more = false;
        for (const auto& [name, d] : definitions_) {
            if (known_.count(name) || !d.node || !d.params.empty() || isRegionNode(d.node)) continue;
            const State& s = stateOf(name);
            if (s.is != State::Scalar) continue;
            std::set<std::string> v;
            collectVariables(s.value.cells[0], v, &functions_);
            if (!std::all_of(v.begin(), v.end(), [&](const std::string& n) { return known_.count(n) > 0; })) continue;
            try { Budget budget(75000); known_[name] = compute(s.value.cells[0], known_, functions_); more = true; }
            catch (const ExpressionError&) {} catch (const TooHeavy&) {}
        }
    }
    return known_;
}

// ------------------------------------------------------------------ Small tools

NodePtr Vectors::simple(const NodePtr& n) const { return n->args.empty() ? n : cached("simple", n, "", functions_, [&] { return simplified(n, functions_); }); }
NodePtr Vectors::slope(const NodePtr& n, const std::string& name) const { return cached("slope", n, name, functions_, [&] { return simplified(derivativeOf(n, name, functions_), functions_); }); }
bool Vectors::zero(const NodePtr& n) const { return is(n, 0) || is(cached("zero", n, "", functions_, [&] { return num(isZero(n, functions_) ? 0 : 1); }), 0); }

// Its value. The names without a value take one that is not special
double Vectors::at(const NodePtr& n, Values values) {
    std::set<std::string> names;
    collectVariables(n, names, &functions_);
    double v = 0.6180339887;
    for (const std::string& name : names) {
        v = std::fmod(v * 1.37 + 0.291, 1.9) + 0.2;
        if (values.count(name)) continue;
        const auto k = known().find(name);
        values[name] = k != known().end() ? k->second : Value(v);
    }
    Background::spend(2000);
    try { Budget budget(300000); const Value r = compute(n, values, functions_); return std::fabs(r.im) > 1e-9 ? std::nan("") : r.re; }
    catch (const ExpressionError&) {} catch (const TooHeavy&) {}
    return std::nan("");
}

// 1, -1, or 0 when it changes or is not known
int Vectors::sign(const NodePtr& n) {
    if (isNumber(n)) return (n->value > 0) - (n->value < 0);
    const auto names = namesIn(n);
    const bool all = std::all_of(names.begin(), names.end(), [&](const std::string& s) { return known().count(s) > 0; });
    if (all) {
        const double v = at(n);
        const int s = (v > 1e-12) - (v < -1e-12);
        assumed_.push_back({n, s});
        return s;
    }
    int found = 0;
    double v = 0.73;
    for (int i = 0; i < 24; i++) {
        Values p;
        for (const std::string& s : names) if (!known().count(s)) { v = std::fmod(v * 5.31 + 0.77, 3); p[s] = i % 2 ? -v : v; }
        const double r = at(n, p);
        if (std::isnan(r) || r == 0) continue;
        const int s = r > 0 ? 1 : -1;
        if (found && s != found) return 0;
        found = s;
    }
    return found;
}

Tensor Vectors::each(const Tensor& t, const std::function<NodePtr(const NodePtr&)>& change) const {
    Tensor out = t;
    for (NodePtr& c : out.cells) c = change(c);
    return out;
}

// With the library Eigen, when the values are known
Tensor Vectors::numeric(const std::string& operation, const Tensor& a, double extra) const {
    Tensor out;
    if (!resultSize(operation, a.rows, a.cols, out.rows, out.cols)) throw ExpressionError("Unknown operation");
    char name[80];
    std::snprintf(name, sizeof name, extra != 0 ? "%s %d %.17g" : "%s %d", operation.c_str(), a.rows, extra);
    for (int i = 0; i < out.rows * out.cols; i++) out.cells.push_back(makeNode(Type::Numeric, name, a.cells, 0, i));
    out.list = operation == "eigenvalues" || operation == "singular";
    out.vector = out.list || (operation == "solve" && out.cols == 1);
    return out;
}

Tensor Vectors::product(const Tensor& a, const Tensor& b) const {
    if (a.cols != b.rows) throw ExpressionError("The sizes do not match: " + sizeText(a) + " by " + sizeText(b));
    Tensor out;
    out.rows = a.rows; out.cols = b.cols;
    for (int i = 0; i < a.rows; i++) for (int k = 0; k < b.cols; k++) {
        NodePtr s = num(0);
        for (int m = 0; m < a.cols; m++) s = add(s, mul(a.cells[(size_t)i * a.cols + m], b.cells[(size_t)m * b.cols + k]));
        if (sizeOf(s) > 20000) throw ExpressionError("This product is too long. Use only numbers, or fewer matrices");
        out.cells.push_back(s);
    }
    out.vector = b.vector || (out.cols == 1 && out.rows > 1);
    return out;
}

// With symbols it is exact, but it has n! terms. From 4 by 4 it is done with numbers
NodePtr Vectors::determinant(const Tensor& a) const {
    if (a.rows != a.cols) throw ExpressionError("The determinant needs a square matrix, and this is " + sizeText(a));
    const auto c = [&](int i, int k) { return a.cells[(size_t)i * a.cols + k]; };
    if (a.rows == 1) return c(0, 0);
    if (a.rows == 2) return sub(mul(c(0, 0), c(1, 1)), mul(c(0, 1), c(1, 0)));
    if (a.rows > 3) return numeric("det", a).cells[0];
    NodePtr s = num(0);
    for (int k = 0; k < 3; k++) { const int p = (k + 1) % 3, q = (k + 2) % 3; s = add(s, mul(c(0, k), sub(mul(c(1, p), c(2, q)), mul(c(1, q), c(2, p))))); }
    return s;
}

Tensor Vectors::inverse(const Tensor& a) const {
    if (a.scalar()) return scalar(div(num(1), a.cells[0]));
    if (a.rows != a.cols) throw ExpressionError("Only a square matrix has an inverse, and this is " + sizeText(a));
    if (a.rows > 3) return numeric("inv", a);
    const NodePtr d = determinant(a);
    if (is(simple(d), 0)) throw ExpressionError("The determinant is 0, so this matrix has no inverse. pinv gives the nearest one");
    const auto c = [&](int i, int k) { return a.cells[(size_t)(i % a.rows) * a.cols + k % a.cols]; };
    Tensor out = a;
    for (int i = 0; i < a.rows; i++) for (int k = 0; k < a.cols; k++) {
        NodePtr m = a.rows == 1 ? num(1) : a.rows == 2 ? ((i + k) % 2 ? neg(c(i, k)) : c(1 - i, 1 - k)) : sub(mul(c(k + 1, i + 1), c(k + 2, i + 2)), mul(c(k + 1, i + 2), c(k + 2, i + 1)));
        out.cells[(size_t)i * a.cols + k] = div(m, d);
    }
    return out;
}

// ------------------------------------------------------------------ From vectors to numbers

Tensor Vectors::lower(const NodePtr& node, const std::vector<std::string>& params) {
    Names names;
    for (const std::string& p : params) names[p] = scalar(var(p));
    Tensor t = go(node, names);
    if (t.basis.empty() && !t.scalar() && curvedKind(params) != Curved::No && t.cells.size() == params.size()) t.basis = params;
    return t;
}

NodePtr Vectors::number(const NodePtr& n, const Names& names, const char* error) {
    const Tensor t = go(n, names);
    if (!t.scalar()) throw ExpressionError(error);
    return t.cells[0];
}

Tensor Vectors::go(const NodePtr& n, const Names& names) {
    if (n->args.empty()) {
        if (n->type == Type::Variable) {
            if (const auto it = names.find(n->name); it != names.end()) return it->second;
            if (definitions_.count(n->name) && definitions_[n->name].params.empty()) {
                const State& s = stateOf(n->name);
                if (s.is == State::Many) return s.value;
                if (s.is == State::Failed && isRegion(n->name)) throw ExpressionError(s.error);
                return scalar(n);
            }
            // v_1 and v_x are parts of v, and A_{12} of A
            const size_t mark = n->name.find('_');
            if (mark == std::string::npos) return scalar(n);
            const std::string base = n->name.substr(0, mark), part = n->name.substr(mark + 1);
            const auto local = names.find(base);
            const bool found = local != names.end() ? !local->second.scalar() : isTensor(base);
            if (!found) return scalar(n);
            const Tensor t = local != names.end() ? local->second : stateOf(base).value;
            std::vector<int> at;
            for (const char c : part) at.push_back(c >= '1' && c <= '9' ? c - '0' : c >= 'x' && c <= 'z' ? c - 'x' + 1 : 0);
            if (at.size() == 1 && (t.rows == 1 || t.cols == 1) && at[0] >= 1 && at[0] <= (int)t.cells.size()) return scalar(t.cells[at[0] - 1]);
            if (at.size() == 2 && at[0] >= 1 && at[1] >= 1 && at[0] <= t.rows && at[1] <= t.cols) return scalar(t.cells[(size_t)(at[0] - 1) * t.cols + at[1] - 1]);
            throw ExpressionError(base + " is " + sizeText(t) + ", and it has no part " + part);
        }
        if (n->type == Type::Reference) {
            if (!fields_) throw ExpressionError(n->name + " is a function, write " + n->name + "(x)");
            const auto d = definitions_.find(n->name);
            if (d == definitions_.end() || !d->second.node) throw ExpressionError("The definition of " + n->name + " has an error");
            if (fields_->empty()) *fields_ = d->second.params;
            else if (*fields_ != d->second.params) throw ExpressionError("These functions have different variables");
            Nodes args;
            for (const std::string& p : d->second.params) args.push_back(var(p));
            return go(makeNode(Type::UserCall, n->name, args), {});
        }
        return scalar(n);
    }
    switch (n->type) {
    case Type::Matrix: {
        std::vector<Tensor> cells;
        bool plain = true;
        for (const NodePtr& a : n->args) { cells.push_back(go(a, names)); plain = plain && cells.back().scalar(); }
        const int rows = (int)n->value, cols = (int)n->args.size() / rows;
        Tensor t;
        t.rows = rows; t.cols = cols;
        t.vector = cols == 1 && rows > 1;
        if (plain) { for (const Tensor& c : cells) t.cells.push_back(c.cells[0]); return t; }
        if (n->op == 'v') throw ExpressionError("The components of a vector must be numbers");
        t = {};                                        // [A, b] and [a; b] put matrices together
        t.rows = 0; t.cols = 0;
        for (int i = 0; i < rows; i++) {
            const int height = cells[(size_t)i * cols].rows;
            int width = 0;
            for (int k = 0; k < cols; k++) { if (cells[(size_t)i * cols + k].rows != height) throw ExpressionError("The parts of this matrix have different heights"); width += cells[(size_t)i * cols + k].cols; }
            if (i && width != t.cols) throw ExpressionError("The rows of this matrix have different lengths");
            t.cols = width;
            for (int r = 0; r < height; r++) for (int k = 0; k < cols; k++) { const Tensor& c = cells[(size_t)i * cols + k]; t.cells.insert(t.cells.end(), c.cells.begin() + (size_t)r * c.cols, c.cells.begin() + (size_t)(r + 1) * c.cols); }
            t.rows += height;
        }
        return t;
    }
    case Type::Negate: return each(go(n->args[0], names), neg);
    case Type::Binary: {
        const NodePtr& e = n->args[1];
        if (n->op == '^' && e->type == Type::Variable && (e->name == "T" || e->name == "H")) {
            const Tensor a = go(n->args[0], names);
            if (!a.scalar()) return call(e->name == "T" ? "transpose" : "adjoint", {a});
        }
        return binary(*n, go(n->args[0], names), go(e, names));
    }
    case Type::Call: {
        std::vector<Tensor> values;
        bool plain = true;
        for (const NodePtr& a : n->args) { values.push_back(go(a, names)); plain = plain && values.back().scalar(); }
        if (!plain) return call(n->name, values);
        auto copy = std::make_shared<Node>(*n);
        for (size_t i = 0; i < values.size(); i++) copy->args[i] = values[i].cells[0];
        return scalar(copy);
    }
    case Type::UserCall: {
        std::vector<Tensor> values;
        bool plain = true;
        for (const NodePtr& a : n->args) { values.push_back(go(a, names)); plain = plain && values.back().scalar(); }
        const auto d = definitions_.find(n->name);
        if (d == definitions_.end() || !d->second.node) throw ExpressionError("The definition of " + n->name + " has an error");
        const std::vector<std::string>& params = d->second.params;
        if (values.size() == 1 && params.size() > 1 && values[0].cells.size() == params.size()) {        // f(p) with p = (1, 2)
            const Tensor p = values[0];
            values.clear();
            for (const NodePtr& c : p.cells) values.push_back(scalar(c));
            plain = true;
        }
        if (values.size() != params.size()) throw ExpressionError(n->name + " needs " + std::to_string(params.size()) + (params.size() == 1 ? " value" : " values"));
        const State& s = stateOf(n->name);
        if (plain && s.is != State::Many && s.is != State::Inline) {
            auto copy = std::make_shared<Node>(*n);
            copy->args.clear();
            for (const Tensor& v : values) copy->args.push_back(v.cells[0]);
            return scalar(copy);
        }
        if (plain && s.is == State::Many) {
            Nodes cells;
            for (const Tensor& v : values) cells.push_back(v.cells[0]);
            return each(s.value, [&](const NodePtr& c) { return renamedIn(c, params, cells); });
        }
        if (std::find(calling_.begin(), calling_.end(), n->name) != calling_.end()) throw ExpressionError(n->name + " cannot depend on itself");
        Names inner;
        for (size_t i = 0; i < params.size(); i++) inner[params[i]] = values[i];
        calling_.push_back(n->name);
        struct Pop { std::vector<std::string>& s; ~Pop() { s.pop_back(); } } pop{calling_};
        return go(d->second.node, inner);
    }
    case Type::Derivative: {
        if (n->name == "'") {
            const NodePtr& f = n->args[0];
            const auto d = definitions_.find(f->name);
            if (d != definitions_.end() && d->second.params.size() == 1 && stateOf(f->name).is == State::Many) {
                const std::string& p = d->second.params[0];
                Tensor t = stateOf(f->name).value;
                const NodePtr value = number(f->args[0], names, NOT_HERE);
                for (NodePtr& c : t.cells) { c = withoutConditions(c); for (int i = 0; i < (int)n->value; i++) c = slope(c, p); c = renamedIn(c, {p}, {value}); }
                t.solved = true;
                return t;
            }
            auto copy = std::make_shared<Node>(*n);
            const Tensor inner = go(f, names);
            if (!inner.scalar()) throw ExpressionError(NOT_HERE);
            copy->args = {inner.cells[0]};
            return scalar(copy);
        }
        Names inner = names;
        inner.erase(n->name);
        Tensor t = go(n->args[0], inner);
        const auto value = names.find(n->name);
        const bool other = value != names.end() && !(value->second.scalar() && value->second.cells[0]->type == Type::Variable && value->second.cells[0]->name == n->name);
        if (t.scalar() && !other) return scalar(makeNode(Type::Derivative, n->name, {t.cells[0]}, 0, n->value));
        for (NodePtr& c : t.cells) {
            for (int i = 0; i < (int)n->value; i++) c = slope(c, n->name);
            if (other) { if (!value->second.scalar()) throw ExpressionError(NOT_HERE); c = renamedIn(c, {n->name}, value->second.cells); }
        }
        t.solved = true;
        return t;
    }
    case Type::Loop: case Type::Antiderivative: {
        const bool limits = n->type == Type::Loop;
        Names inner = names;
        inner.erase(n->name);
        std::string index = n->name;
        std::set<std::string> used;
        for (const auto& [name, value] : inner) for (const NodePtr& c : value.cells) if (!(c->type == Type::Variable && c->name == name)) collectVariables(c, used);
        if (used.count(index)) { index += "_q"; inner[n->name] = scalar(var(index)); }
        const Tensor body = go(n->args.back(), inner);
        if (n->op == '*' && !body.scalar()) throw ExpressionError("A product of matrices cannot be written like this");
        Nodes ends;
        if (limits) for (const int i : {0, 1}) ends.push_back(number(n->args[i], names, "The limits must be real numbers"));
        return each(body, [&](const NodePtr& c) {
            Nodes args = ends;
            args.push_back(c);
            return makeNode(n->type, index, args, n->op, n->value);
        });
    }
    case Type::Compare: {
        Nodes args;
        for (const NodePtr& a : n->args) args.push_back(number(a, names, "A condition needs numbers. |v| is the length of a vector"));
        return scalar(makeNode(n->type, n->name, args, n->op, n->value));
    }
    case Type::Choose: {
        const NodePtr c = number(n->args[0], names, NOT_HERE);
        const Tensor a = go(n->args[1], names), b = go(n->args[2], names);
        const Tensor& big = a.scalar() ? b : a;
        const bool rest = b.scalar() && isNumber(b.cells[0]) && std::isnan(b.cells[0]->value);
        if (!rest) same(a, b, "The values inside of { } are different");
        Tensor out = big;
        for (size_t i = 0; i < big.cells.size(); i++) out.cells[i] = makeNode(n->type, "", {c, a.cells[a.scalar() ? 0 : i], b.cells[b.scalar() ? 0 : i]});
        return out;
    }
    case Type::Operation: return operation(*n, names);
    default: return scalar(n);
    }
}

Tensor Vectors::binary(const Node& n, const Tensor& a, const Tensor& b) {
    if (a.scalar() && b.scalar()) return scalar(makeNode(Type::Binary, "", {a.cells[0], b.cells[0]}, n.op));
    Tensor out;
    const std::vector<std::string>& basis = a.basis.empty() ? b.basis : a.basis;
    if (!a.basis.empty() && !b.basis.empty() && a.basis != b.basis) throw ExpressionError("These fields have different coordinates");
    switch (n.op) {
    case '+': case '-':
        if (a.scalar() || b.scalar()) throw ExpressionError("A number and " + sizeText(a.scalar() ? b : a) + " cannot be added");
        same(a, b, n.op == '+' ? "They cannot be added" : "They cannot be subtracted");
        out = a.vector ? a : b;
        for (size_t i = 0; i < out.cells.size(); i++) out.cells[i] = n.op == '+' ? add(a.cells[i], b.cells[i]) : sub(a.cells[i], b.cells[i]);
        break;
    case '*':
        if (a.scalar()) out = each(b, [&](const NodePtr& c) { return mul(a.cells[0], c); });
        else if (b.scalar()) out = each(a, [&](const NodePtr& c) { return mul(b.cells[0], c); });
        else if (n.name == "x" && (a.vector || b.vector)) return call("cross", {a, b});
        else if (a.vector && b.vector) return call("dot", {a, b});
        else out = product(a, b);
        break;
    case '/':
        if (b.scalar()) out = each(a, [&](const NodePtr& c) { return div(c, b.cells[0]); });
        else if (b.vector) throw ExpressionError("It is not possible to divide by a vector");
        else if (a.scalar()) out = each(inverse(b), [&](const NodePtr& c) { return mul(a.cells[0], c); });
        else out = product(a, inverse(b));
        break;
    default: {
        if (!b.scalar()) {
            if (a.scalar() && isNumber(a.cells[0]) && std::fabs(a.cells[0]->value - 2.718281828459045) < 1e-15) return call("expm", {b});
            throw ExpressionError("An exponent cannot be " + sizeText(b) + ". Only e^A is defined");
        }
        const NodePtr p = simple(b.cells[0]);
        if (a.vector) { if (is(p, 2)) return call("dot", {a, a}); throw ExpressionError("A vector only has the exponent 2, which is v * v"); }
        if (!isNumber(p) || !whole(p->value) || std::fabs(p->value) > 100000) throw ExpressionError("The exponent of a matrix must be an integer");
        if (a.rows != a.cols) throw ExpressionError("Only a square matrix has powers, and this is " + sizeText(a));
        const int k = (int)p->value;
        if (std::abs(k) > 3 || (k < 0 && a.rows > 3)) return numeric("pow", a, k);
        if (k == 0) return call("identity", {scalar(num(a.rows))});
        const Tensor base = k < 0 ? inverse(a) : a;
        out = base;
        for (int i = 1; i < std::abs(k); i++) out = product(out, base);
    }
    }
    out.basis = basis;
    out.solved = true;
    return out;
}

// Functions whose values are vectors or matrices
Tensor Vectors::call(const std::string& f, const std::vector<Tensor>& v) {
    const auto count = [&](size_t least, size_t most) { if (v.size() < least || v.size() > most) throw ExpressionError(f + " needs " + std::to_string(least) + (least == 1 ? " value" : " values")); };
    Tensor out;
    if (f == "dot") {
        count(2, 2);
        const Nodes &a = vectorOf(v[0], f), &b = vectorOf(v[1], f);
        if (a.size() != b.size()) throw ExpressionError("The vectors of a dot product need the same length");
        Nodes c = a;
        if (std::any_of(a.begin(), a.end(), mayBeComplex)) for (NodePtr& x : c) x = fun("conj", x);
        out = scalar(::dot(c, b));
    } else if (f == "cross") {
        count(2, 2);
        const Nodes &a = vectorOf(v[0], f), &b = vectorOf(v[1], f);
        if (a.size() == 2 && b.size() == 2) out = scalar(sub(mul(a[0], b[1]), mul(a[1], b[0])));
        else if (a.size() == 3 && b.size() == 3) out = column(::cross(a, b));
        else throw ExpressionError("The cross product needs two vectors with three values");
    } else if (f == "norm" || (f == "abs" && (v[0].rows == 1 || v[0].cols == 1))) { count(1, 1); out = scalar(length(v[0].cells)); }
    else if (f == "unit") { count(1, 1); const NodePtr l = length(vectorOf(v[0], f)); out = each(v[0], [&](const NodePtr& c) { return div(c, l); }); }
    else if (f == "det" || f == "abs") { count(1, 1); out = scalar(determinant(v[0])); }
    else if (f == "inv") { count(1, 1); out = inverse(v[0]); }
    else if (f == "transpose" || f == "adjoint") {
        count(1, 1);
        const Tensor& a = v[0];
        out.rows = a.cols; out.cols = a.rows;
        for (int k = 0; k < a.cols; k++) for (int i = 0; i < a.rows; i++) { const NodePtr& c = a.cells[(size_t)i * a.cols + k]; out.cells.push_back(f == "adjoint" && !isNumber(c) ? fun("conj", c) : c); }
        out.vector = out.cols == 1 && out.rows > 1;
    } else if (f == "vector") {
        if (v.size() != 1 && v.size() != 2) throw ExpressionError("vector needs the start and the end of an arrow");
        const Nodes b = vectorOf(v.back(), f), a = v.size() == 2 ? vectorOf(v[0], f) : Nodes(b.size(), num(0));
        if (a.size() != b.size() || a.size() > 3) throw ExpressionError("The start and the end of an arrow need two or three values");
        out.cells = a;
        out.cells.insert(out.cells.end(), b.begin(), b.end());
        out.rows = 2; out.cols = (int)a.size();
        out.arrow = true;
        return out;
    } else if (f == "trace") {
        count(1, 1);
        if (v[0].rows != v[0].cols) throw ExpressionError("The trace needs a square matrix, and this is " + sizeText(v[0]));
        NodePtr s = num(0);
        for (int i = 0; i < v[0].rows; i++) s = add(s, v[0].cells[(size_t)i * v[0].cols + i]);
        out = scalar(s);
    } else if (f == "identity") {
        count(1, 1);
        const NodePtr n = v[0].scalar() ? simple(v[0].cells[0]) : nullptr;
        if (!n || !isNumber(n) || !whole(n->value) || n->value < 1 || n->value > 50) throw ExpressionError("identity needs an integer from 1 to 50, such as identity(3)");
        out.rows = out.cols = (int)n->value;
        for (int i = 0; i < out.rows; i++) for (int k = 0; k < out.cols; k++) out.cells.push_back(num(i == k));
        return out;
    } else if (f == "eigenvalues" && v[0].rows == 2 && v[0].cols == 2) {
        count(1, 1);
        const Nodes& a = v[0].cells;
        const NodePtr half = div(add(a[0], a[3]), num(2)), root = div(fun("sqrt", add(power(sub(a[0], a[3]), 2), mul(num(4), mul(a[1], a[2])))), num(2));
        out = column({simple(sub(half, root)), simple(add(half, root))});
        out.list = true;
    } else if (f == "solve") {
        count(2, 2);
        const Tensor &a = v[0], &b = v[1];
        if (a.rows != a.cols || b.rows != a.rows) throw ExpressionError("solve(A, b) gives the x of A x = b, with A square and b of the same height");
        if (a.rows <= 3) out = product(inverse(a), b);
        else {
            Tensor both;
            both.rows = a.rows; both.cols = a.cols + b.cols;
            for (int i = 0; i < a.rows; i++) { both.cells.insert(both.cells.end(), a.cells.begin() + (size_t)i * a.cols, a.cells.begin() + (size_t)(i + 1) * a.cols); both.cells.insert(both.cells.end(), b.cells.begin() + (size_t)i * b.cols, b.cells.begin() + (size_t)(i + 1) * b.cols); }
            out = numeric("solve", both);
        }
    } else if (f == "exp" || f == "expm") {
        count(1, 1);
        if (v[0].vector) throw ExpressionError("exp does not accept a vector");
        out = numeric("expm", v[0]);
    } else if (f == "rank" || f == "rref" || f == "eigenvalues" || f == "eigenvectors" || f == "singular" || f == "pinv" || f == "sqrtm" || f == "logm") { count(1, 1); out = numeric(f, v[0]); }
    else if (f == "re" || f == "im" || f == "real" || f == "imag" || f == "conj") out = each(v[0], [&](const NodePtr& c) { return callBuiltin(f, c); });
    else throw ExpressionError(f + " does not accept " + sizeText(v[0].scalar() && v.size() > 1 ? v[1] : v[0]));
    out.solved = true;
    return out;
}

Tensor Vectors::operation(const Node& n, const Names& names) {
    static const std::set<std::string> calculus = {"grad", "div", "curl", "laplacian", "jacobian", "hessian"};
    static const std::set<std::string> integrals = {"int", "iint", "iiint", "oint", "oiint"};
    if (integrals.count(n.name)) { Tensor t = scalar(integral(n, names)); t.solved = true; return t; }
    if (n.name == "cell") {
        const Tensor t = go(n.args[0], names);
        if (t.scalar()) throw ExpressionError("Only a vector or a matrix has parts");
        std::vector<int> at;
        for (size_t i = 1; i < n.args.size(); i++) {
            const NodePtr k = simple(number(n.args[i], names, NOT_HERE));
            if (!isNumber(k) || !whole(k->value) || k->value < 1) throw ExpressionError("The positions of a matrix are integers from 1, as in A_{1,2}");
            at.push_back((int)k->value);
        }
        if (at.size() == 1 && (t.rows == 1 || t.cols == 1) && at[0] <= (int)t.cells.size()) return scalar(t.cells[at[0] - 1]);
        if (at.size() == 1 && at[0] <= t.cols && t.rows > 1) { Nodes c; for (int i = 0; i < t.rows; i++) c.push_back(t.cells[(size_t)i * t.cols + at[0] - 1]); return column(c); }      // a column
        if (at.size() == 2 && at[0] <= t.rows && at[1] <= t.cols) return scalar(t.cells[(size_t)(at[0] - 1) * t.cols + at[1] - 1]);
        throw ExpressionError("This is " + sizeText(t) + ", and that position does not exist");
    }
    if (n.name == "at") {
        std::vector<std::string> coordinates;
        std::vector<Tensor> places;
        for (size_t i = 1; i < n.args.size(); i++) places.push_back(go(n.args[i], names));
        Tensor t = differential(*n.args[0], names, coordinates);
        if (places.size() == 1 && places[0].cells.size() == coordinates.size()) { const Tensor p = places[0]; places.clear(); for (const NodePtr& c : p.cells) places.push_back(scalar(c)); }
        if (places.size() == 1 && coordinates.size() > 1) return binary(*makeNode(Type::Binary, "", {}, '*'), t, places[0]);
        if (places.size() != coordinates.size()) throw ExpressionError("This needs " + std::to_string(coordinates.size()) + " values");
        Nodes values;
        for (const Tensor& p : places) { if (!p.scalar()) throw ExpressionError(NOT_HERE); values.push_back(p.cells[0]); }
        return each(t, [&](const NodePtr& c) { return renamedIn(c, coordinates, values); });
    }
    if (n.name == "lagrange") return extremes(n, names);
    if (n.name == "table") {                           // of a line with data
        const auto t = keptTable(n.args[0]->name);
        if (!t) throw ExpressionError("This table is not ready");
        if (t->rows() > 2000) throw ExpressionError("This table is too long for that. fit accepts it");
        Tensor r;
        r.rows = (int)t->rows(); r.cols = t->cols;
        for (const double v : t->cells) r.cells.push_back(num(v));
        r.list = true;
        return r;
    }
    if (n.name == "assume") throw ExpressionError("assume must be alone in its line, such as assume(n, integer)");
    if (n.name == "simplify" || n.name == "series" || n.name == "steps" || n.name == "dsolve" || n.name == "limit" || n.name == "digits" || n.name == "fit") return answers(n, names);
    if (n.name == "solve") {                           // of a matrix, or of an equation
        const auto isName = [](const NodePtr& a) { return a->type == Type::Variable; };
        bool equation = n.args.size() != 2 || std::any_of(n.args.begin(), n.args.end(), isComparison);
        if (!equation && isName(n.args[1]) && !isTensor(n.args[1]->name)) equation = !definitions_.count(n.args[1]->name) || go(n.args[0], names).scalar();
        if (equation) return answers(n, names);
    }
    if (calculus.count(n.name)) { std::vector<std::string> coordinates; return differential(n, names, coordinates); }
    // dot(F, G) with functions inside of grad and the integrals
    std::vector<Tensor> values;
    for (const NodePtr& a : n.args) values.push_back(go(a, names));
    if (n.name == "adjoint" && values[0].scalar()) throw ExpressionError("Only a matrix can have ' alone. A derivative is written f'(x)");
    if (values[0].scalar() && n.name != "identity" && n.name != "norm" && n.name != "inv") throw ExpressionError(n.name + (values.size() > 1 ? " needs vectors or matrices" : " needs a vector or a matrix"));
    if (values[0].scalar() && n.name == "norm") return scalar(fun("abs", values[0].cells[0]));
    return call(n.name, values);
}

// solve, and the others of answers.h
Tensor Vectors::answers(const Node& n, const Names& names) {
    if (n.name == "simplify") {
        if (n.args.size() != 1) throw ExpressionError("simplify needs one expression, such as simplify(sin(x)^2 + cos(x)^2)");
        return tensorOf(*simplifyAnswer(number(n.args[0], names, "simplify needs an expression whose value is a number"), functions_, known()));
    }
    if (n.name == "steps") {
        if (n.args.size() != 1) throw ExpressionError("steps needs one integral, such as steps(int x e^x dx)");
        const NodePtr& a = n.args[0];
        if (a->type == Type::Derivative) throw ExpressionError("steps explains integrals, such as steps(int x e^x dx)");
        const auto plain = [&](const NodePtr& c) { return number(c, names, "steps needs an integral of numbers"); };
        NodePtr whole;
        if (a->type == Type::Antiderivative) whole = makeNode(a->type, a->name, {plain(a->args[0])});
        else if (a->type == Type::Loop && a->op == 'S') whole = makeNode(a->type, a->name, {plain(a->args[0]), plain(a->args[1]), plain(a->args[2])}, 'S');
        else whole = plain(a);
        return tensorOf(*stepsAnswer(whole, functions_, known()));
    }
    if (n.name == "fit") {                             // fit(T, a x + b), and fit(T, f, 3) for the third column
        if (n.args.size() < 2 || n.args.size() > 3) throw ExpressionError("fit needs a table and a formula with letters, such as fit(T, a x + b)");
        std::shared_ptr<const Table> table;
        std::string key;
        if (n.args[0]->type == Type::Variable) if (const auto d = definitions_.find(n.args[0]->name); d != definitions_.end() && d->second.node && d->second.node->type == Type::Operation && d->second.node->name == "table") {
            key = d->second.node->args[0]->name;
            table = keptTable(key);
        }
        if (!table) {
            const Tensor t = go(n.args[0], names);
            if (t.scalar() || t.function) throw ExpressionError("The first part of fit is a table, or a matrix with two columns, such as fit([0, 1; 1, 3; 2, 5], a x + b)");
            auto own = std::make_shared<Table>();
            own->cols = t.cols;
            for (const NodePtr& c : t.cells) { own->cells.push_back(at(c)); char text[40]; std::snprintf(text, sizeof text, "%.17g,", own->cells.back()); key += text; }
            if (own->cols > 3 && own->rows() <= 3) { Table turned; turned.cols = (int)own->rows(); for (int c = 0; c < own->cols; c++) for (size_t r = 0; r < own->rows(); r++) turned.cells.push_back(own->cells[r * (size_t)own->cols + (size_t)c]); *own = turned; }
            table = own;
        }
        NodePtr f = n.args[1];
        if (f->type == Type::Compare && f->op == '=') { if (f->args[0]->type != Type::Variable) throw ExpressionError("Write the formula alone, or as y = a x + b"); f = f->args[1]; }
        const int column = n.args.size() == 3 ? (int)at(go(n.args[2], names).cells[0]) : 0;
        return tensorOf(*fitAnswer(key, table->cells, table->cols, number(f, names, "fit needs a formula whose value is a number"), column, functions_, known()));
    }
    if (n.name == "digits") {
        if (n.args.empty() || n.args.size() > 2) throw ExpressionError("digits needs a number, and how many digits it must have, such as digits(sqrt(2), 50)");
        double count = 50;
        if (n.args.size() == 2) { try { count = compute(n.args[1], known(), functions_).re; } catch (const ExpressionError&) {} }
        if (!(count >= 1 && count <= 1000) || count != std::floor(count)) throw ExpressionError("The digits must be a whole number until 1000");
        // a = sqrt(2) of another line also has all of its digits
        int depth = 0;
        const std::function<NodePtr(const NodePtr&)> written = [&](const NodePtr& a) -> NodePtr {
            if (a->type != Type::Variable) return nullptr;
            const auto d = definitions_.find(a->name);
            if (d == definitions_.end() || !d->second.node || !d->second.params.empty() || depth > 30) return nullptr;
            depth++;
            const NodePtr r = rewrite(d->second.node, written);
            depth--;
            return r;
        };
        return tensorOf(*digitsAnswer(number(rewrite(n.args[0], written), names, "digits needs an expression whose value is a number"), (int)count, functions_, known()));
    }
    if (n.name == "limit") {                           // lim_((x,y)->(0,0)) f
        const size_t N = (size_t)n.value;
        std::vector<std::string> letters;
        Nodes places;
        for (size_t i = 0; i < N; i++) { letters.push_back(n.args[i]->name); places.push_back(number(n.args[N + i], names, "The place of a limit has numbers, such as (0, 0)")); }
        return tensorOf(*limitAnswer(number(n.args.back(), names, "This limit needs a function whose value is a number"), letters, places, functions_, known()));
    }
    if (n.name == "dsolve") {
        std::vector<std::string> functions;
        { std::string f; for (const char c : n.args[n.args.size() - 2]->name + ",") if (c == ',') { functions.push_back(f); f.clear(); } else f += c; }
        std::string t = n.args.back()->name;
        const auto unknown = [&](std::string name, int& order) { order = 0; while (!name.empty() && name.back() == '\'') { name.pop_back(); order++; } const auto it = std::find(functions.begin(), functions.end(), name); return it == functions.end() ? -1 : (int)(it - functions.begin()); };
        // y(0) = 1 is a condition, and y(t) in an equation is only y
        std::vector<OdeStart> starts;
        Nodes zeros;
        std::set<std::string> names_;
        const auto plain = [&](const NodePtr& a) { return number(a, names, "dsolve needs equations with numbers"); };
        // y (1 - y) is a product, and not the function y at the place 1 - y
        const std::function<NodePtr(const NodePtr&)> products = [&](const NodePtr& a) -> NodePtr {
            int o;
            if (a->type != Type::UserCall || a->args.size() != 1 || a->args[0]->type == Type::Variable || a->args[0]->type == Type::Number || unknown(a->name, o) < 0) return nullptr;
            std::set<std::string> inside;
            collectVariables(a->args[0], inside);
            const bool other = std::any_of(inside.begin(), inside.end(), [&](const std::string& v) { int p; return unknown(v, p) >= 0; });
            return other || o == 0 ? mul(makeNode(Type::Variable, a->name, {}), rewrite(a->args[0], products)) : nullptr;
        };
        const std::function<void(const NodePtr&)> times = [&](const NodePtr& a) {
            int order;
            if (a->type == Type::UserCall && unknown(a->name, order) >= 0) {
                if (a->args.size() != 1 || a->args[0]->type != Type::Variable || (t != "?" && a->args[0]->name != t)) throw ExpressionError("In the equation all of the functions must be at the same place, such as y or y(t)");
                t = a->args[0]->name;
                return;
            }
            for (const NodePtr& b : a->args) times(b);
        };
        std::vector<std::pair<NodePtr, NodePtr>> values;       // of the conditions
        for (size_t i = 0; i + 2 < n.args.size(); i++) {
            const NodePtr& a = n.args[i];
            int order;
            if (a->type == Type::Variable && unknown(a->name, order) < 0 && i > 0) { t = a->name; continue; }       // dsolve(y' = y, x)
            if (a->type != Type::Compare || a->op != '=') { if (a->type == Type::Compare) throw ExpressionError("dsolve needs equations with ="); const NodePtr p = rewrite(a, products); times(p); zeros.push_back(p); continue; }
            const NodePtr& left = a->args[0];
            if (left->type == Type::UserCall && left->args.size() == 1 && unknown(left->name, order) >= 0) {
                std::set<std::string> inside;
                collectVariables(a->args[1], inside);
                const bool other = std::any_of(inside.begin(), inside.end(), [&](const std::string& v) { int o; return unknown(v, o) >= 0; });
                const bool alone = left->args[0]->type == Type::Variable && (left->args[0]->name == t || (t == "?" && order > 0 && zeros.empty()));
                if (!other && !alone) { starts.push_back({(size_t)unknown(left->name, order), order, plain(left->args[0]), plain(a->args[1])}); continue; }
            }
            const NodePtr p = rewrite(a, products);
            times(p);
            zeros.push_back(sub(p->args[0], p->args[1]));
        }
        const std::function<NodePtr(const NodePtr&)> withoutTime = [&](const NodePtr& a) -> NodePtr { int o; return a->type == Type::UserCall && unknown(a->name, o) >= 0 ? makeNode(Type::Variable, a->name, {}) : nullptr; };
        for (NodePtr& z : zeros) { z = plain(rewrite(z, withoutTime)); collectVariables(z, names_, &functions_); }
        if (t == "?") {                                // the usual letters
            // s and z are more often a number, as in y'' + 2 z w y' + w^2 y = 0
            const auto free = std::count_if(names_.begin(), names_.end(), [&](const std::string& v) { int o; return unknown(v, o) < 0 && !known().count(v); });
            for (const char* c : {"t", "x", "s", "z"}) if (t == "?" && names_.count(c) && (free == 1 || *c == 't' || *c == 'x') && std::find(functions.begin(), functions.end(), c) == functions.end()) t = c;
            if (t == "?") t = "t";
        }
        if (std::find(functions.begin(), functions.end(), t) != functions.end()) throw ExpressionError(t + " cannot be the function and the time");
        return tensorOf(*odeAnswer(zeros, functions, starts, t, functions_, known()));
    }
    if (n.name == "series") {                          // series(f, x = a, n), and also series(f, x, a, n) and series(f, n)
        const NodePtr f = number(n.args[0], names, "series needs a function whose value is a number, such as series(sin(x), x = 0, 5)");
        std::string x;
        NodePtr at;
        Nodes numbers;
        for (size_t i = 1; i < n.args.size(); i++) {
            const NodePtr& a = n.args[i];
            if (a->type == Type::Compare && a->op == '=' && a->args[0]->type == Type::Variable) { x = a->args[0]->name; at = number(a->args[1], names, "The point of a series must be a number"); }
            else if (a->type == Type::Variable && x.empty() && i == 1 && !definitions_.count(a->name)) x = a->name;
            else numbers.push_back(number(a, names, "Write a series as series(sin(x), x = 0, 5)"));
        }
        if (!at && numbers.size() > 1) { at = numbers[0]; numbers.erase(numbers.begin()); }
        if (numbers.size() > 1) throw ExpressionError("Write a series as series(sin(x), x = 0, 5)");
        double count = 5;
        if (!numbers.empty()) { try { count = compute(numbers[0], known(), functions_).re; } catch (const ExpressionError&) { throw ExpressionError("The last power of a series must be a whole number"); } }
        if (!(count >= -50 && count <= 40) || count != std::floor(count)) throw ExpressionError("The last power of a series must be a whole number until 40");
        if (x.empty()) x = "x";
        return tensorOf(*seriesAnswer(f, x, at ? at : makeNode(Type::Number, "", {}), (int)count, functions_, known()));
    }
    std::vector<std::string> unknowns;
    Nodes given;
    const std::function<NodePtr(const NodePtr&)> plain = [&](const NodePtr& a) { return isComparison(a) ? makeNode(a->type, "", {plain(a->args[0]), plain(a->args[1])}, a->op) : number(a, names, "solve needs equations with numbers. For a matrix write solve(A, b)"); };
    for (const NodePtr& a : n.args) if (a->type == Type::Variable && !given.empty()) unknowns.push_back(a->name); else if (!unknowns.empty()) throw ExpressionError("Write first the equations and then the letters, such as solve(x + y = 3, x - y = 1, x, y)"); else given.push_back(plain(a));
    return tensorOf(*solveAnswer(given, unknowns, functions_, known()));
}
Tensor Vectors::tensorOf(const Answer& r) {
    Tensor t;
    t.found = r.rows;
    t.places = r.places;
    t.function = r.function;
    note = r.note;
    t.cells = r.cells;
    t.rows = std::max(r.height, 1);
    if (t.cells.empty()) t.cells = {num(std::nan(""))};
    t.cols = (int)t.cells.size() / t.rows;
    t.vector = r.vector;
    if (t.vector) { t.rows = t.cols; t.cols = 1; }
    t.list = !t.vector && t.cells.size() > 1;
    return t;
}

Tensor Vectors::extremes(const Node& n, const Names& names) {
    Tensor t;
    std::vector<std::string> coordinates;
    const auto saved = fields_;
    fields_ = &coordinates;
    try {
        const auto f = go(n.args[0], names);
        if (!f.scalar()) throw ExpressionError("lagrange needs a function with numbers as values, such as lagrange(x y, x^2 + y^2 = 8)");
        t.cells = {f.cells[0]};
        const std::function<void(NodePtr)> put = [&](NodePtr c) {
            if (c->type == Type::Variable) {
                const auto d = definitions_.find(c->name);
                if (d == definitions_.end() || !d->second.node || !isRegionNode(d->second.node)) throw ExpressionError(c->name + " is not a region. Write a restriction as an equation, such as x^2 + y^2 = 8");
                c = d->second.node;
            }
            if (c->type == Type::Choose) { put(c->args[0]); if (c->args[2]->type == Type::Choose) put(c->args[2]); return; }
            if (c->type != Type::Compare) throw ExpressionError("After the function write equations or conditions, such as x^2 + y^2 = 8");
            if (c->op == '&') { for (const NodePtr& a : c->args) put(a); return; }
            const NodePtr a = number(c->args[0], names, NOT_HERE), b = number(c->args[1], names, NOT_HERE);
            const bool greater = c->op == '>' || c->op == 'G';
            t.cells.push_back(greater ? sub(b, a) : sub(a, b));
            t.restrictions += c->op == '=' ? '=' : c->op == '<' || c->op == '>' ? '<' : 'L';
        };
        for (size_t i = 1; i < n.args.size(); i++) put(n.args[i]);
        fields_ = saved;
    } catch (...) { fields_ = saved; throw; }
    for (const std::string& c : coordinates) if (std::find(XYZ.begin(), XYZ.end(), c) == XYZ.end()) throw ExpressionError("The function must use x, y and z");
    if (std::count(t.restrictions.begin(), t.restrictions.end(), '=') > 3 || t.restrictions.size() > 8) throw ExpressionError("There are too many restrictions");
    t.restrictions += " ";                       // not empty, although there are none
    t.rows = (int)t.cells.size();
    t.list = true;
    return t;
}

// ------------------------------------------------------------------ Derivatives with several variables

std::vector<std::string> Vectors::coordinatesOf(const Tensor& t, const std::vector<std::string>& fields) const {
    if (!fields.empty()) return fields;
    if (!t.basis.empty()) return t.basis;
    std::set<std::string> v;
    for (const NodePtr& c : t.cells) collectVariables(c, v, &functions_);
    const auto open = [&](const char* s) { return v.count(s) && !definitions_.count(s); };
    if (!v.count("x") && !v.count("y")) for (const char* r : {"r", "rho"}) if (open(r)) {
        if (open("theta") && open("phi")) return {r, "theta", "phi"};
        const char* angle = open("phi") ? "phi" : "theta";
        if (v.count("z") || t.cells.size() == 3) return {r, angle, "z"};
        return {r, angle};
    }
    if (is3D_ || v.count("z") || t.cells.size() == 3) return XYZ;
    return {"x", "y"};
}

// The length of a small step in each coordinate: 1, r and 1 in a cylinder
Vectors::Frame Vectors::frame(const std::vector<std::string>& n) const {
    Frame f;
    f.names = n;
    f.sizes.assign(n.size(), num(1));
    const Curved kind = curvedKind(n);
    f.curved = kind != Curved::No;
    if (kind == Curved::Circle || kind == Curved::Cylinder) f.sizes[1] = var(n[0]);
    if (kind == Curved::Sphere) {
        const std::string polar = polarAngle(n);
        for (const int i : {1, 2}) f.sizes[i] = n[i] == polar ? var(n[0]) : mul(var(n[0]), sine(polar));
        if (n[1] != polar) f.hand = -1;
    }
    return f;
}

Tensor Vectors::differential(const Node& n, const Names& names, std::vector<std::string>& coordinates) {
    if (n.args.size() != 1) throw ExpressionError(n.name + " needs one function");
    std::vector<std::string> fields;
    const auto saved = fields_;
    fields_ = &fields;
    struct Restore { std::vector<std::string>*& place; std::vector<std::string>* value; ~Restore() { place = value; } } restore{fields_, saved};
    // x, y and z are here the coordinates, although they are also values outside
    Tensor t = go(n.args[0], names);
    Names3 back;
    coordinates = coordinatesOf(t, fields);
    if (saved && saved->empty()) *saved = coordinates;
    const Frame f = frame(coordinates);
    const size_t size = coordinates.size();
    const auto d = [&](const NodePtr& c, size_t i) { return slope(c, coordinates[i]); };
    const auto clean = [&](Tensor out) { out = each(out, [&](const NodePtr& c) { return simple(c); }); out.solved = true; if (f.curved && !out.scalar()) { out.basis = coordinates; if (note.empty()) note = "The components follow the directions of the coordinates"; } return out; };
    NodePtr volume = num(1);
    for (const NodePtr& s : f.sizes) volume = mul(volume, s);
    const std::string help = " has " + std::to_string(size) + " coordinates";
    if (n.name == "jacobian" || (n.name == "grad" && !t.scalar())) {
        if (f.curved) throw ExpressionError("The jacobian is only calculated with x, y and z");
        const Nodes& v = vectorOf(t, n.name);
        Tensor out;
        out.rows = (int)v.size(); out.cols = (int)size;
        for (const NodePtr& c : v) for (size_t i = 0; i < size; i++) out.cells.push_back(d(c, i));
        return clean(out);
    }
    if (n.name == "grad") {
        if (size < 2) throw ExpressionError("The gradient needs a function with two or three variables");
        Nodes out;
        for (size_t i = 0; i < size; i++) out.push_back(div(d(t.cells[0], i), f.sizes[i]));
        return clean(column(out));
    }
    if (n.name == "hessian") {
        if (!t.scalar() || f.curved) throw ExpressionError("The hessian needs a function of x, y and z whose value is a number");
        Tensor out;
        out.rows = out.cols = (int)size;
        for (size_t i = 0; i < size; i++) for (size_t k = 0; k < size; k++) out.cells.push_back(d(d(t.cells[0], i), k));
        return clean(out);
    }
    const auto laplace = [&](const NodePtr& c) {
        NodePtr s = num(0);
        for (size_t i = 0; i < size; i++) s = add(s, d(mul(div(volume, mul(f.sizes[i], f.sizes[i])), d(c, i)), i));
        return div(s, volume);
    };
    if (n.name == "laplacian") {
        if (!t.scalar() && f.curved) throw ExpressionError("The laplacian of a vector is only calculated with x, y and z");
        return clean(each(t, laplace));
    }
    if (t.scalar()) throw ExpressionError(n.name == "div" ? "The divergence needs a vector field, such as (x y, y^2)" : "The curl needs a vector field, such as (-y, x)");
    const Nodes& v = vectorOf(t, n.name);
    if (v.size() != size) throw ExpressionError("The field has " + std::to_string(v.size()) + " components, and the space" + help);
    if (n.name == "div") {
        NodePtr s = num(0);
        for (size_t i = 0; i < size; i++) s = add(s, d(mul(div(volume, f.sizes[i]), v[i]), i));
        return clean(scalar(div(s, volume)));
    }
    const auto turn = [&](size_t i, size_t k) { return sub(d(mul(f.sizes[k], v[k]), i), d(mul(f.sizes[i], v[i]), k)); };
    if (size == 2) return clean(scalar(div(turn(0, 1), volume)));
    Nodes out;
    for (size_t i = 0; i < 3; i++) out.push_back(mul(num(f.hand), div(mul(f.sizes[i], turn((i + 1) % 3, (i + 2) % 3)), volume)));
    return clean(column(out));
}

// The same field, with its components and its places in x, y and z
Tensor Vectors::cartesian(const Tensor& t, const std::vector<std::string>& n) const {
    const Curved kind = curvedKind(n);
    if (kind == Curved::No) {
        Nodes places;
        for (size_t i = 0; i < n.size() && i < 3; i++) places.push_back(var(XYZ[i]));
        if (n.size() > 3) throw ExpressionError("A field has two or three coordinates");
        return each(t, [&](const NodePtr& c) { return renamedIn(c, n, places); });
    }
    const NodePtr x = var("x"), y = var("y"), z = var("z"), flat = fun("sqrt", add(power(x, 2), power(y, 2))), angle = callBuiltin("atan", {y, x});
    const bool sphere = kind == Curved::Sphere;
    const NodePtr radius = sphere ? fun("sqrt", add(add(power(x, 2), power(y, 2)), power(z, 2))) : flat;
    const std::string polar = sphere ? polarAngle(n) : "";
    Nodes places;
    std::vector<Nodes> units;
    for (size_t i = 0; i < n.size(); i++) {
        if (i == 0) { places.push_back(radius); units.push_back(sphere ? Nodes{div(x, radius), div(y, radius), div(z, radius)} : Nodes{div(x, flat), div(y, flat), num(0)}); }
        else if (n[i] == "z") { places.push_back(z); units.push_back({num(0), num(0), num(1)}); }
        else if (sphere && n[i] == polar) { places.push_back(fun("acos", div(z, radius))); units.push_back({div(mul(x, z), mul(radius, flat)), div(mul(y, z), mul(radius, flat)), neg(div(flat, radius))}); }
        else { places.push_back(angle); units.push_back({neg(div(y, flat)), div(x, flat), num(0)}); }
    }
    Tensor out = each(t, [&](const NodePtr& c) { return renamedIn(c, n, places); });
    out.basis.clear();
    if (t.scalar() || t.cells.size() != n.size()) return out;
    Nodes cells;
    for (size_t k = 0; k < (n.size() == 2 ? 2 : 3); k++) {
        NodePtr s = num(0);
        for (size_t i = 0; i < n.size(); i++) s = add(s, mul(out.cells[i], units[i][k]));
        cells.push_back(simple(s));
    }
    out.cells = cells;
    out.rows = (int)cells.size();
    return out;
}

// ------------------------------------------------------------------ Curves, surfaces and regions

Vectors::Shape_ Vectors::shapeOf(const NodePtr& region, const Names& names) {
    Shape_ s;
    if (isComparison(region)) { listConditions(go(region, names).cells[0], s.conditions); return s; }
    const auto d = definitions_.find(region->name);
    const char* help = " is not a curve, a surface nor a region. For example, C = (cos(t), sin(t))";
    if (d == definitions_.end() || !d->second.node) throw ExpressionError(region->name + help);
    if (isRegionNode(d->second.node)) { listConditions(go(d->second.node, names).cells[0], s.conditions); return s; }
    const State& state = stateOf(region->name);
    if (state.is == State::Failed || state.is == State::Inline) throw ExpressionError(state.error);
    if (state.is != State::Many || (state.value.rows != 2 && state.value.rows != 3) || state.value.cols != 1) throw ExpressionError(region->name + help);
    s.names = d->second.params;
    std::set<std::string> open;
    for (const NodePtr& c : state.value.cells) collectVariables(c, open, &functions_);
    if (s.names.empty()) for (const std::string& n : open) if (!definitions_.count(n)) s.names.push_back(n);
    if (s.names.empty() || s.names.size() > 2) throw ExpressionError(region->name + help);
    // The same limits as its graph
    const double turn = options_.degrees ? 360 : 2 * PI;
    for (const NodePtr& c : state.value.cells) s.parts.push_back(simple(withoutConditions(c)));
    const int half = halfTurn(s.parts, s.names, turn, known(), functions_);
    for (const std::string& n : s.names) {
        double high = isAngle(n) ? (n == "phi" && s.names.size() == 2 ? turn / 2 : turn) : 1;
        NodePtr low, up;
        for (const NodePtr& c : state.value.cells) readLimits(c, n, low, up);
        if (const auto w = d->second.domain.find(n); w != d->second.domain.end()) {
            const auto read = [&](const std::string& text, NodePtr& out) { if (text.find_first_not_of(' ') != std::string::npos) out = parseStatement(text, {}, options_).lhs; };
            read(w->second.first, low); read(w->second.second, up);
        }
        if (!up && !low && s.names.size() == 2 && half == (int)s.high.size()) high = turn / 2;
        else if (!up && !isAngle(n)) {
            NodePtr all = num(0);
            for (const NodePtr& p : s.parts) all = add(all, p);
            double period = findPeriod(all, n, known(), functions_);
            if (s.names.size() == 1 && period <= 0) for (const NodePtr& p : s.parts) period = std::max(period, findPeriod(p, n, known(), functions_));
            if (period > 0 && period <= 200 * turn) high = period;
        }
        s.low.push_back(low ? low : num(0));
        s.high.push_back(up ? up : options_.degrees ? num(high) : angle(high));
    }
    return s;
}

bool Vectors::closed(const Shape_& s) {
    if (s.names.size() == 1) {
        for (const NodePtr& p : s.parts) {
            const double a = at(renamedIn(p, s.names, s.low)), b = at(renamedIn(p, s.names, s.high));
            if (!(std::fabs(a - b) < 1e-9 * (1 + std::fabs(a)))) return false;
        }
        return true;
    }
    // The edges of a closed surface cancel each other, for any field
    double limits[2][2];
    for (int i = 0; i < 2; i++) { limits[i][0] = at(s.low[i]); limits[i][1] = at(s.high[i]); }
    double total[3] = {}, size = 0;
    const int STEPS = 48;
    for (int side = 0; side < 4; side++) {
        const int moving = side / 2, fixed = 1 - moving;
        const double way = (moving == 0) == (side % 2 == 0) ? 1 : -1;
        double before[3];
        for (int i = 0; i <= STEPS; i++) {
            Values v;
            v[s.names[fixed]] = limits[fixed][side % 2];
            v[s.names[moving]] = limits[moving][0] + (limits[moving][1] - limits[moving][0]) * i / STEPS;
            double p[3];
            for (int k = 0; k < 3; k++) { p[k] = at(s.parts[k], v); if (!std::isfinite(p[k])) return false; }
            if (i) for (int k = 0; k < 3; k++) {
                const double middle = 0.5 * (p[(k + 1) % 3] + before[(k + 1) % 3]) + 0.3 * (p[(k + 2) % 3] + before[(k + 2) % 3]) * (p[k] + before[k]);
                total[k] += way * middle * (p[k] - before[k]);
                size += std::fabs(middle * (p[k] - before[k]));
            }
            std::copy(p, p + 3, before);
        }
    }
    return std::fabs(total[0]) + std::fabs(total[1]) + std::fabs(total[2]) <= 1e-9 * (size + 1e-9);
}

NodePtr Vectors::alongCurve(const Shape_& c, const Nodes& field) const {
    NodePtr s = num(0);
    for (size_t i = 0; i < c.parts.size(); i++) s = add(s, mul(renamedIn(field[i], {XYZ.begin(), XYZ.begin() + c.parts.size()}, c.parts), slope(c.parts[i], c.names[0])));
    return loop(c.names[0], c.low[0], c.high[0], simple(s));
}

NodePtr Vectors::throughSurface(const Shape_& s, const Nodes& field) const {
    Nodes u, v, f;
    for (const NodePtr& p : s.parts) { u.push_back(slope(p, s.names[0])); v.push_back(slope(p, s.names[1])); }
    for (const NodePtr& c : field) f.push_back(renamedIn(c, XYZ, s.parts));
    return loop(s.names[0], s.low[0], s.high[0], loop(s.names[1], s.low[1], s.high[1], simple(::dot(f, ::cross(u, v)))));
}

// Lines from the origin to each point of the edge fill the region. Their parts outside of it cancel
NodePtr Vectors::inside(const Shape_& s, const NodePtr& f) const {
    const std::string q = "q_s";
    Nodes places;
    for (const NodePtr& p : s.parts) places.push_back(mul(var(q), p));
    const size_t n = s.parts.size();
    const NodePtr body = renamedIn(f, {XYZ.begin(), XYZ.begin() + n}, places);
    NodePtr volume;
    if (n == 2) volume = sub(mul(s.parts[0], slope(s.parts[1], s.names[0])), mul(s.parts[1], slope(s.parts[0], s.names[0])));
    else {
        Nodes u, v;
        for (const NodePtr& p : s.parts) { u.push_back(slope(p, s.names[0])); v.push_back(slope(p, s.names[1])); }
        volume = ::dot(s.parts, ::cross(u, v));
    }
    volume = simple(volume);
    const NodePtr line = mul(power(var(q), (double)n - 1), body);
    // The integral along the line is usually a polynomial
    NodePtr along;
    if (const NodePtr F = antiderivativeOf(line, q, functions_)) {
        along = simple(sub(renamedIn(F, {q}, {num(1)}), renamedIn(F, {q}, {num(0)})));
        for (double v : {0.31, 0.77}) {
            Values p;
            for (const std::string& name : namesIn(along)) { p[name] = v; v = std::fmod(v * 1.7 + 0.2, 1.3); }
            bool good = false;
            try { const Value r = compute(along, p, functions_); good = std::isfinite(r.re) && std::isfinite(r.im); } catch (const ExpressionError&) {}
            if (!good) { along = nullptr; break; }
        }
    }
    NodePtr body2 = along ? simple(mul(along, volume)) : loop(q, num(0), num(1), simple(mul(line, volume)));
    for (size_t i = s.names.size(); i-- > 0;) body2 = loop(s.names[i], s.low[i], s.high[i], body2);
    return body2;
}

NodePtr Vectors::potential(const Nodes& field) const {
    const size_t n = field.size();
    for (size_t i = 0; i < n; i++) for (size_t k = 0; k < i; k++) if (!zero(sub(slope(field[i], XYZ[k]), slope(field[k], XYZ[i])))) return nullptr;
    NodePtr f = num(0);
    for (size_t i = 0; i < n; i++) {
        const NodePtr rest = simple(sub(field[i], slope(f, XYZ[i])));
        if (is(rest, 0)) continue;
        const NodePtr part = antiderivativeOf(rest, XYZ[i], functions_);
        if (!part) return nullptr;
        f = simple(add(f, part));
    }
    return f;
}

// A field with curl(A) = field, when the divergence is 0: A = int_0^1 s field(s r) ds x r
std::vector<NodePtr> Vectors::vectorPotential(const Nodes& field) const {
    if (sizeOf(field[0]) + sizeOf(field[1]) + sizeOf(field[2]) > 150) return {};
    const std::string q = "q_s";
    const Nodes r = {var("x"), var("y"), var("z")};
    Nodes places, along;
    for (const NodePtr& c : r) places.push_back(mul(var(q), c));
    for (const NodePtr& c : field) {
        const NodePtr F = antiderivativeOf(mul(var(q), renamedIn(c, XYZ, places)), q, functions_);
        if (!F) return {};
        along.push_back(simple(sub(renamedIn(F, {q}, {num(1)}), renamedIn(F, {q}, {num(0)}))));
    }
    Nodes out = ::cross(along, r);
    for (NodePtr& c : out) c = simple(c);
    return out;
}

// ------------------------------------------------------------------ Limits of a region

namespace {
struct Side { NodePtr base, factor, inside; };          // base + factor sqrt(inside)
NodePtr valueOf(const Side& s) { return s.inside ? add(s.base, mul(s.factor, fun("sqrt", s.inside))) : s.base; }
NodePtr rooted(const NodePtr& n, const std::set<std::string>& positive) {     // |r| is r, and also sqrt(r^2)
    return rewrite(n, [&](const NodePtr& a) -> NodePtr {
        return a->type == Type::Call && a->name == "abs" && a->args[0]->type == Type::Variable && positive.count(a->args[0]->name) ? a->args[0] : nullptr;
    });
}
}

// Solves the conditions g < 0 for each variable, the inner one first. What the others need goes to them.
// numbers: the last variable can have limits found with numbers
bool Vectors::bounds(Nodes g, std::vector<std::string> order, const std::set<std::string>& positive, bool numbers, Box& out) {
    out.names.clear(); out.low.clear(); out.high.clear();
    for (size_t level = 0; level < order.size(); level++) {
        const std::string& v = order[level];
        const bool last = level + 1 == order.size();
        std::vector<Side> lows, highs;
        std::vector<std::pair<size_t, size_t>> pairs;       // of the same condition
        Nodes rest;
        bool failed = false;
        for (NodePtr& raw : g) {
            const NodePtr c = rooted(simple(raw), positive);
            if (!has(c, v)) { rest.push_back(c); continue; }
            const NodePtr d1 = slope(c, v), d2 = slope(d1, v), zero_ = num(0);
            const auto start = [&](const NodePtr& e) { return simple(renamedIn(e, {v}, {zero_})); };
            if (is(d2, 0)) {
                const int s = sign(d1);
                if (!s) { failed = true; break; }
                (s > 0 ? highs : lows).push_back({simple(neg(div(start(c), d1))), nullptr, nullptr});
                continue;
            }
            NodePtr A, B, C = start(c);
            bool squares = false;
            if (is(slope(d2, v), 0)) { A = simple(div(d2, num(2))); B = start(d1); }
            else if (is(slope(slope(slope(d2, v), v), v), 0) && zero(sub(c, renamedIn(c, {v}, {neg(var(v))})))) {     // a v^4 + b v^2 + c
                squares = true;
                A = simple(div(slope(slope(d2, v), v), num(24))); B = simple(div(start(d2), num(2)));
            } else { failed = true; break; }
            const int s = sign(A);
            const NodePtr disc = simple(sub(power(B, 2), mul(num(4), mul(A, C))));
            const NodePtr middle = simple(div(neg(B), mul(num(2), A)));
            if (s > 0 && !squares) {
                NodePtr inside = simple(div(disc, mul(num(4), power(A, 2))));
                // A condition over all the plane has no edge
                const int real = sign(inside);
                if (real < 0) return false;
                pairs.push_back({lows.size(), highs.size()});
                lows.push_back({middle, num(-1), inside}); highs.push_back({middle, num(1), inside});
                if (real == 0) rest.push_back(simple(neg(disc)));
            } else if (s > 0 && sign(C) < 0) {
                const NodePtr edge = add(middle, div(fun("sqrt", disc), mul(num(2), A)));
                pairs.push_back({lows.size(), highs.size()});
                lows.push_back({num(0), num(-1), edge}); highs.push_back({num(0), num(1), edge});
            } else if (s < 0 && positive.count(v) && !squares && sign(C) > 0) lows.push_back({middle, num(1), simple(div(disc, mul(num(4), power(A, 2))))});
            else { failed = true; break; }
        }
        if (positive.count(v)) lows.push_back({num(0), nullptr, nullptr});
        if (failed || lows.empty() || highs.empty()) {
            if (!last || !numbers) return false;
            // Only numbers are left: the first interval where all of them are true
            for (const NodePtr& c : g) for (const std::string& n : namesIn(c)) if (n != v && !known().count(n)) return false;
            const auto good = [&](double x) { return std::all_of(g.begin(), g.end(), [&](const NodePtr& c) { return at(c, {{v, x}}) < 0; }) && (!positive.count(v) || x > 0); };
            const auto place = [](double u) { return std::sinh(u); };
            double a = NAN, b = NAN;
            const double STEP = 1.0 / 64;
            const auto between = [&](double no, double yes) { for (int i = 0; i < 60; i++) { const double m = 0.5 * (no + yes); (good(m) ? yes : no) = m; } return 0.5 * (no + yes); };
            for (double u = -5; u <= 5 && std::isnan(b); u += STEP) {
                if (std::isnan(a)) { if (good(place(u))) { if (u == -5) return false; a = between(place(u - STEP), place(u)); } }
                else if (!good(place(u))) b = between(place(u), place(u - STEP));
            }
            if (std::isnan(b)) return false;
            for (const auto& [name, value] : known()) for (const NodePtr& c : g) if (has(c, name)) assumed_.push_back({sub(var(name), num(value.re)), 0});      // only for these values
            out.names.push_back(v); out.low.push_back(num(std::fabs(a) < 1e-12 ? 0 : a)); out.high.push_back(num(b));
            return true;
        }
        // Every lower limit goes below every upper one, and that is a condition for the variables outside
        for (size_t i = 0; i < lows.size(); i++) for (size_t k = 0; k < highs.size(); k++) {
            if (std::find(pairs.begin(), pairs.end(), std::pair{i, k}) != pairs.end()) continue;
            const Side &a = lows[i], &b = highs[k];
            if (a.inside && b.inside) {
                // Circles with the same center: only what is inside of the roots
                if (is(simple(sub(a.base, b.base)), 0) && sign(a.factor) < 0 && sign(b.factor) > 0) continue;
                rest.push_back(sub(valueOf(a), valueOf(b)));
            } else if (a.inside || b.inside) {
                // factor sqrt(inside) > w
                const NodePtr w = simple(a.inside ? div(sub(a.base, b.base), neg(a.factor)) : div(sub(a.base, b.base), b.factor)), inside = a.inside ? a.inside : b.inside;
                const int s = is(w, 0) ? 0 : sign(w), direction = a.inside ? -sign(a.factor) : sign(b.factor);
                if (direction > 0) {
                    if (is(w, 0) || s < 0) { if (sign(inside) <= 0) rest.push_back(simple(neg(inside))); }
                    else if (s > 0) rest.push_back(simple(sub(power(w, 2), inside)));
                    else rest.push_back(sub(valueOf(a), valueOf(b)));
                } else { rest.push_back(simple(sub(inside, power(w, 2)))); rest.push_back(simple(w)); }
            } else {
                const NodePtr c = simple(sub(a.base, b.base));
                if (isNumber(c) ? c->value < 0 : sign(c) < 0) continue;
                if (isNumber(c)) throw ExpressionError("This region is empty");
                rest.push_back(c);
            }
        }
        const auto choose = [&](std::vector<Side>& all, const char* f) {
            NodePtr r = simple(valueOf(all[0]));
            for (size_t i = 1; i < all.size(); i++) {
                const NodePtr other = simple(valueOf(all[i])), d = simple(sub(r, other));
                const int s = is(d, 0) ? 1 : sign(d);
                const bool larger = std::strcmp(f, "max") == 0;
                r = s ? ((s > 0) == larger ? r : other) : callBuiltin(f, {r, other});
            }
            return rooted(r, positive);
        };
        out.names.push_back(v);
        out.low.push_back(choose(lows, "max"));
        out.high.push_back(choose(highs, "min"));
        g = rest;
    }
    for (const NodePtr& c : g) { const double v = at(c); if (!(v < 0) && !(isNumber(c) && c->value < 0)) { if (v >= 0) throw ExpressionError("This region is empty"); } }
    return true;
}

// Limits for a region given by conditions. Around an axis or a point, polar or spherical coordinates have simpler ones
bool Vectors::boxOf(Nodes conditions, int dimensions, Box& out) {
    for (NodePtr& c : conditions) c = simple(c);
    for (const NodePtr& c : conditions) {
        const auto v = namesIn(c);
        if (dimensions == 2 && v.count("z")) throw ExpressionError("This region has z, so it needs a triple integral");
    }
    const auto round = [&](const NodePtr& c, const char* a, const char* b) { return zero(sub(mul(var(a), slope(c, b)), mul(var(b), slope(c, a)))); };
    // The part of the turn that conditions such as x > 0 leave
    double from = 0, to = 2 * PI;
    Nodes around, flat;
    for (const NodePtr& c : conditions) {
        const NodePtr a = slope(c, "x"), b = slope(c, "y");
        const bool half = isNumber(a) && isNumber(b) && !has(c, "z") && (a->value != 0 || b->value != 0) && zero(renamedIn(c, {"x", "y"}, {num(0), num(0)}));
        (half ? flat : around).push_back(c);
    }
    bool turns = !around.empty() && std::all_of(around.begin(), around.end(), [&](const NodePtr& c) { return round(c, "x", "y"); });
    if (turns) for (const NodePtr& c : flat) {                              // a x + b y < 0
        double middle = std::atan2(-slope(c, "y")->value, -slope(c, "x")->value), a = middle - PI / 2, b = middle + PI / 2;
        if (to - from > 6.2) { from = a; to = b; continue; }
        while (a > to - 1e-9) { a -= 2 * PI; b -= 2 * PI; }
        while (b < from + 1e-9) { a += 2 * PI; b += 2 * PI; }
        from = std::max(from, a); to = std::min(to, b);
        if (!(from < to - 1e-9)) throw ExpressionError("This region is empty");
    }
    const auto exact = [](double a) { return angle(std::fabs(a) < 1e-12 ? 0 : a); };
    const std::string R = "r_q", T = "theta_q", F = "phi_q";
    const std::set<std::string> positive = {R};
    if (turns && dimensions == 3) {                                         // spherical, with z > 0 as the only other plane
        Nodes ball;
        double low = 0, high = PI;
        bool sphere = true;
        for (const NodePtr& c : around) {
            const NodePtr k = slope(c, "z");
            if (isNumber(k) && k->value != 0 && !has(c, "x") && !has(c, "y") && zero(renamedIn(c, {"z"}, {num(0)}))) { if (k->value < 0) high = PI / 2; else low = PI / 2; continue; }
            sphere = sphere && round(c, "y", "z");
            ball.push_back(rooted(simple(renamedIn(c, XYZ, {var(R), num(0), num(0)})), positive));
        }
        if (sphere && !ball.empty() && low < high) {
            Box b;
            if (bounds(ball, {R}, positive, true, b)) {
                out.names = {R, F, T};
                out.low = {b.low[0], exact(low), exact(from)}; out.high = {b.high[0], exact(high), exact(to)};
                out.place = {mul(mul(var(R), sine(F)), cosine(T)), mul(mul(var(R), sine(F)), sine(T)), mul(var(R), cosine(F))};
                out.turn = 1;
                return true;
            }
        }
    }
    if (turns) {
        Nodes c;
        for (const NodePtr& a : around) c.push_back(rooted(simple(renamedIn(a, {"x", "y"}, {var(R), num(0)})), positive));
        for (const bool numbers : {false, true}) {
            for (const auto& order : dimensions == 2 ? std::vector<std::vector<std::string>>{{R}} : std::vector<std::vector<std::string>>{{"z", R}, {R, "z"}}) {
                Box b;
                if (!bounds(c, order, positive, numbers, b)) continue;
                out.names.assign(b.names.rbegin(), b.names.rend());
                out.low.assign(b.low.rbegin(), b.low.rend()); out.high.assign(b.high.rbegin(), b.high.rend());
                out.names.push_back(T); out.low.push_back(exact(from)); out.high.push_back(exact(to));
                out.place = {mul(var(R), cosine(T)), mul(var(R), sine(T))};
                if (dimensions == 3) out.place.push_back(var("z"));
                return true;
            }
        }
    }
    std::vector<std::string> order(XYZ.begin(), XYZ.begin() + dimensions);
    std::reverse(order.begin(), order.end());
    const std::vector<std::string> start = order;
    std::sort(order.begin(), order.end());
    std::vector<std::vector<std::string>> orders{start};
    do if (order != start) orders.push_back(order); while (std::next_permutation(order.begin(), order.end()));
    for (const bool numbers : {false, true}) for (const auto& o : orders) {
        Box b;
        if (!bounds(conditions, o, {}, numbers, b)) continue;
        out.names.assign(b.names.rbegin(), b.names.rend());
        out.low.assign(b.low.rbegin(), b.low.rend()); out.high.assign(b.high.rbegin(), b.high.rend());
        out.place.clear();
        for (int i = 0; i < dimensions; i++) out.place.push_back(var(XYZ[i]));
        return true;
    }
    return false;
}

// Integral of f, written with x, y and z, over all the region
NodePtr Vectors::over(const Box& b, const NodePtr& f) const {
    const std::vector<std::string> names(XYZ.begin(), XYZ.begin() + b.place.size());
    NodePtr body = renamedIn(f, names, b.place);
    const auto has_ = [&](const char* n) { return std::find(b.names.begin(), b.names.end(), n) != b.names.end(); };
    if (has_("r_q")) body = mul(body, has_("phi_q") ? mul(power(var("r_q"), 2), sine("phi_q")) : var("r_q"));
    body = rooted(simple(body), {"r_q"});
    for (size_t i = b.names.size(); i-- > 0;) body = has(body, b.names[i]) ? loop(b.names[i], b.low[i], b.high[i], body) : mul(body, simple(sub(b.high[i], b.low[i])));
    return body;
}

// What crosses the edge to the outside. In a plane, the work around it, counterclockwise
NodePtr Vectors::edge(const Box& b, const Nodes& field) const {
    const size_t n = b.names.size();
    const std::vector<std::string> names(XYZ.begin(), XYZ.begin() + n);
    // Sign of the determinant of the change of coordinates
    Values middle;
    for (size_t i = 0; i < n; i++) {
        const auto value = [&](const NodePtr& e) { Values v = known_; v.insert(middle.begin(), middle.end()); for (const std::string& s : namesIn(e)) v.emplace(s, 0.7); try { return compute(e, v, functions_).re; } catch (const ExpressionError&) { return 0.5; } };
        middle[b.names[i]] = 0.45 * value(b.low[i]) + 0.55 * value(b.high[i]);
    }
    Tensor jacobian;
    jacobian.rows = jacobian.cols = (int)n;
    for (const NodePtr& p : b.place) for (const std::string& v : b.names) jacobian.cells.push_back(slope(p, v));
    double turn = 1;
    try { Values v = known_; v.insert(middle.begin(), middle.end()); turn = compute(determinant(jacobian), v, functions_).re < 0 ? -1 : 1; } catch (const ExpressionError&) {}
    NodePtr total = num(0);
    for (size_t k = 0; k < n; k++) {
        std::vector<size_t> others;
        for (size_t i = 0; i < n; i++) if (i != k) others.push_back(i);
        const auto face = [&](const NodePtr& end) {          // the function to integrate, and the limits of the others
            const auto put = [&](const NodePtr& e) { return renamedIn(e, {b.names[k]}, {end}); };
            Nodes places;
            for (const NodePtr& p : b.place) places.push_back(simple(put(p)));
            Nodes f;
            for (const NodePtr& c : field) f.push_back(renamedIn(c, names, places));
            Nodes u, v;
            for (const NodePtr& p : places) { u.push_back(slope(p, b.names[others[0]])); if (n == 3) v.push_back(slope(p, b.names[others[1]])); }
            return rooted(simple(n == 2 ? ::dot(f, u) : ::dot(f, ::cross(u, v))), {"r_q"});
        };
        const auto wrap = [&](NodePtr body, const NodePtr& end) {
            for (size_t i = others.size(); i-- > 0;) {
                const auto put = [&](const NodePtr& e) { return simple(renamedIn(e, {b.names[k]}, {end})); };
                body = loop(b.names[others[i]], put(b.low[others[i]]), put(b.high[others[i]]), body);
            }
            return body;
        };
        const NodePtr high = face(b.high[k]), low = face(b.low[k]);
        bool apart = false;                                  // the limits of the others depend on this one
        for (const size_t i : others) apart = apart || has(b.low[i], b.names[k]) || has(b.high[i], b.names[k]);
        NodePtr part;
        if (!apart) part = wrap(simple(sub(high, low)), b.low[k]);
        else part = sub(wrap(high, b.high[k]), wrap(low, b.low[k]));
        total = k % 2 ? sub(total, part) : add(total, part);
    }
    return turn < 0 ? neg(total) : total;
}

// ------------------------------------------------------------------ Integrals over them

NodePtr Vectors::integral(const Node& n, const Names& names) {
    std::vector<std::string> fields;
    const auto saved = fields_;
    fields_ = &fields;
    struct Restore { std::vector<std::string>*& place; std::vector<std::string>* value; ~Restore() { place = value; } } restore{fields_, saved};
    const Shape_ s = shapeOf(n.args[0], names);
    if (!std::strchr("rsnSAV", n.op)) {                   // f(z) dz, where z = x + jy goes along the curve
        fields_ = saved;
        if (s.names.size() != 1 || s.parts.size() != 2) throw ExpressionError("This integral needs a curve C = (x(t), y(t))");
        if (n.name == "oint" && !closed(s)) throw ExpressionError("This curve is not closed. Use int");
        const std::string letter(1, n.op);
        Names open = names;
        open.erase(letter);
        const NodePtr unit = makeNode(Type::Imaginary, "", {}), t = s.low[0];
        const NodePtr f = renamed(number(n.args[1], open, "This integral needs a function whose value is a number"), {{letter, add(s.parts[0], mul(unit, s.parts[1]))}});
        return loop(s.names[0], t, s.high[0], mul(f, add(slope(s.parts[0], s.names[0]), mul(unit, slope(s.parts[1], s.names[0])))));
    }
    Names inside_ = names;                               // x, y and z are the points of the region
    for (const std::string& c : XYZ) inside_.erase(c);
    Tensor f = go(n.args[1], inside_);
    f = cartesian(f, coordinatesOf(f, fields));
    for (NodePtr& c : f.cells) c = simple(withoutConditions(c));
    fields_ = saved;

    const char letter = n.op;
    const bool vector = !f.scalar(), region = !s.conditions.empty(), around = n.name == "oint" || n.name == "oiint";
    const size_t dimensions = region ? (letter == 'V' || letter == 'S' || n.name == "iiint" || n.name == "oiint" ? 3 : 2) : s.parts.size();
    const auto need = [&](bool good, const char* error) { if (!good) throw ExpressionError(error); };
    if (vector) {
        need(f.cells.size() == 2 || f.cells.size() == 3, "The field needs two or three components");
        if (f.cells.size() == 2 && dimensions == 3) f.cells.push_back(num(0));
        need(f.cells.size() == dimensions || (dimensions == 2 && is(f.cells[2], 0)), "The field has three components, and the region is in the plane");
        f.cells.resize(dimensions);
    }

    // What was decided with the values of the sliders is valid while they do not change that
    static std::map<std::string, std::pair<Assumptions, NodePtr>> all;
    static std::mutex mutex;
    std::string key = n.name + letter + (options_.degrees ? "d" : "");
    for (const Nodes* list : std::initializer_list<const Nodes*>{&f.cells, &s.parts, &s.low, &s.high, &s.conditions}) { key += "#"; for (const NodePtr& c : *list) key += contentOf(c, {}, functions_) + "|"; }
    for (const std::string& v : s.names) key += v + ",";
    const bool whole_ = !region && closed(s);
    key += whole_ ? "closed" : "";
    known();
    {
        std::lock_guard<std::mutex> lock(mutex);
        if (const auto it = all.find(key); it != all.end() && holds(it->second.first, known())) return it->second.second;
    }
    assumed_.clear();

    const auto theorem = [&](const NodePtr& direct, const std::vector<std::pair<std::string, NodePtr>>& ways) -> NodePtr {
        std::string words;
        Nodes args{direct};
        for (const auto& [name, node] : ways) if (node) { words += (words.empty() ? "" : "|") + name; args.push_back(node); }
        return args.size() == 1 ? direct : makeNode(Type::Theorem, words, args);
    };
    const auto turned = [&] { return Nodes{neg(f.cells[1]), f.cells[0]}; };      // so its work is the flux
    const auto curl2 = [&](const Nodes& v) { return simple(sub(slope(v[1], "x"), slope(v[0], "y"))); };
    const auto divergence = [&] { NodePtr d = num(0); for (int i = 0; i < 3; i++) d = add(d, slope(f.cells[i], XYZ[i])); return simple(d); };
    const auto build = [&]() -> NodePtr {
        if (region) {
            Box box;
            if (!boxOf(s.conditions, (int)dimensions, box)) throw ExpressionError("The limits of this region were not found. It must have an end in all directions, or write it as int_a^b int_c^d f dy dx");
            if (letter == 'A' || letter == 'V') { need(!vector, "This integral needs a function whose value is a number"); return over(box, f.cells[0]); }
            need(vector, "This integral needs a vector field, such as (x, y, z)");
            if (letter == 'S') { need(dimensions == 3, "Write oiint for the surface around a region"); return theorem(edge(box, f.cells), {{"Gauss", over(box, divergence())}}); }
            need(letter != 's' && dimensions == 2, "Around a region, write dr or dn");
            const Nodes v = letter == 'n' ? turned() : f.cells;
            return theorem(edge(box, v), {{"Green", over(box, curl2(v))}});
        }
        if (s.names.size() == 1) {                          // a curve
            need(!around || whole_, "This curve is not closed. Use int");
            if (letter == 'A') {
                need(whole_ && dimensions == 2, "The curve must be closed, and in the plane");
                need(!vector, "This integral needs a function whose value is a number");
                note = "The region inside of the curve, with Green's theorem";
                const NodePtr area = inside(s, num(1)), value = inside(s, f.cells[0]);
                return sign(area) < 0 ? neg(value) : value;
            }
            if (letter == 's' && !vector) {
                Nodes d;
                for (const NodePtr& p : s.parts) d.push_back(slope(p, s.names[0]));
                return loop(s.names[0], s.low[0], s.high[0], simple(mul(renamedIn(f.cells[0], {XYZ.begin(), XYZ.begin() + dimensions}, s.parts), simple(length(d)))));
            }
            need(vector, "This integral needs a vector field, such as (-y, x). For a number write ds");
            need(letter == 'r' || letter == 's' || letter == 'n', "A curve needs dr, ds or dn");
            need(letter != 'n' || dimensions == 2, "dn only exists in the plane");
            const Nodes v = letter == 'n' ? turned() : f.cells;
            const NodePtr direct = alongCurve(s, v);
            std::vector<std::pair<std::string, NodePtr>> ways;
            if (const NodePtr p = potential(v)) {
                const std::vector<std::string> axes(XYZ.begin(), XYZ.begin() + dimensions);
                const auto end = [&](const Nodes& t) { Nodes q; for (const NodePtr& c : s.parts) q.push_back(simple(renamedIn(c, s.names, t))); return renamedIn(p, axes, q); };
                ways.push_back({"Gradient", simple(sub(end(s.high), end(s.low)))});
            } else if (whole_ && dimensions == 2) {
                const NodePtr c = curl2(v);
                if (sizeOf(c) < sizeOf(v[0]) + sizeOf(v[1])) ways.push_back({"Green", inside(s, c)});
            }
            return theorem(direct, ways);
        }
        need(dimensions == 3, "This surface is flat. Use a region, such as D = {x^2 + y^2 < 4}");
        need(!around || whole_, "This surface is not closed. Use iint");
        // The outside of a closed surface depends on the order of its parameters
        bool turn = false;
        if (whole_ && (around || letter == 'V')) turn = sign(inside(s, num(1))) < 0;
        const auto out = [&](const NodePtr& e) { return turn ? neg(e) : e; };
        if (letter == 'V') {
            need(whole_, "The surface must be closed");
            need(!vector, "This integral needs a function whose value is a number");
            note = "The region inside of the surface, with Gauss's theorem";
            return out(inside(s, f.cells[0]));
        }
        need(letter == 'S' || letter == 'A', "A surface needs dS or dA");
        if (!vector) {
            Nodes u, v;
            for (const NodePtr& p : s.parts) { u.push_back(slope(p, s.names[0])); v.push_back(slope(p, s.names[1])); }
            const Nodes c = ::cross(u, v);
            return loop(s.names[0], s.low[0], s.high[0], loop(s.names[1], s.low[1], s.high[1], simple(mul(renamedIn(f.cells[0], XYZ, s.parts), simple(length(c))))));
        }
        const NodePtr direct = throughSurface(s, f.cells), d = divergence();
        std::vector<std::pair<std::string, NodePtr>> ways;
        if (whole_) ways.push_back({"Gauss", out(inside(s, d))});
        else if (is(d, 0)) {
            // The flux of a curl is the work around the edge
            Nodes A;
            if (n.args[1]->type == Type::Operation && n.args[1]->name == "curl") {
                std::vector<std::string> own;
                fields_ = &own;
                try { Tensor a = go(n.args[1]->args[0], inside_); a = cartesian(a, coordinatesOf(a, own)); if (a.cells.size() == 3) for (const NodePtr& c : a.cells) A.push_back(simple(withoutConditions(c))); } catch (const ExpressionError&) {}
                fields_ = saved;
            }
            if (A.empty()) A = vectorPotential(f.cells);
            if (!A.empty()) {
                NodePtr sum = num(0);
                for (int side = 0; side < 4; side++) {
                    const int moving = side / 2, fixed = 1 - moving;
                    Shape_ c;
                    c.names = {s.names[moving]}; c.low = {s.low[moving]}; c.high = {s.high[moving]};
                    for (const NodePtr& p : s.parts) c.parts.push_back(simple(renamedIn(p, {s.names[fixed]}, {side % 2 ? s.high[fixed] : s.low[fixed]})));
                    const NodePtr part = alongCurve(c, A);
                    sum = (moving == 0) == (side % 2 == 0) ? add(sum, part) : sub(sum, part);
                }
                ways.push_back({"Stokes", sum});
            }
        }
        return theorem(out(direct), ways);
    };
    const NodePtr r = build();
    std::lock_guard<std::mutex> lock(mutex);
    if (all.size() > 200) all.clear();
    all[key] = {assumed_, r};
    return r;
}
