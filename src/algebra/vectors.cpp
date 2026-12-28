// Vectors and matrices become expressions with numbers, one for each component. See vectors.h
#include "algebra/vectors_parts.h"
#include "numeric/fit.h"
#include "numeric/matrices.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <mutex>
#include <numeric>
#include <optional>

using namespace several;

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

void several::listConditions(const NodePtr& c, Nodes& out) {       // g < 0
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
    Listening::tell({"product", {}, {}, {gridOf(a), gridOf(b)}, {}, ""});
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
    if (Listening::on()) { Question q; q.what = n.name; for (const Tensor& v : values) q.grids.push_back(gridOf(v)); Listening::tell(q); }
    const Listening::Pause pause;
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
        Listening::tell({"steps", {whole}, {}, {}, {}, ""});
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
        const NodePtr formula = number(f, names, "fit needs a formula whose value is a number");
        if (Listening::on()) { Question q; q.what = "fit"; q.nodes = {formula}; q.numbers = {(double)table->cols, (double)column}; q.numbers.insert(q.numbers.end(), table->cells.begin(), table->cells.end()); Listening::tell(q); }
        return tensorOf(*fitAnswer(key, table->cells, table->cols, formula, column, functions_, known()));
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
        const NodePtr whole = number(rewrite(n.args[0], written), names, "digits needs an expression whose value is a number");
        Listening::tell({"digits", {whole}, {}, {}, {count}, ""});
        return tensorOf(*digitsAnswer(whole, (int)count, functions_, known()));
    }
    if (n.name == "limit") {                           // lim_((x,y)->(0,0)) f
        const size_t N = (size_t)n.value;
        std::vector<std::string> letters;
        Nodes places;
        for (size_t i = 0; i < N; i++) { letters.push_back(n.args[i]->name); places.push_back(number(n.args[N + i], names, "The place of a limit has numbers, such as (0, 0)")); }
        const NodePtr f = number(n.args.back(), names, "This limit needs a function whose value is a number");
        if (Listening::on()) { Question q; q.what = "limit"; q.nodes = places; q.nodes.push_back(f); q.names = letters; Listening::tell(q); }
        return tensorOf(*limitAnswer(f, letters, places, functions_, known()));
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
        if (Listening::on()) {                         // numbers: how many equations, and then the function and the order of each condition
            Question q;
            q.what = "dsolve"; q.nodes = zeros; q.names = functions; q.text = t; q.numbers = {(double)zeros.size()};
            for (const OdeStart& s : starts) { q.numbers.push_back((double)s.function); q.numbers.push_back(s.order); q.nodes.push_back(s.at); q.nodes.push_back(s.value); }
            Listening::tell(q);
        }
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
        if (!at) at = makeNode(Type::Number, "", {});
        Listening::tell({"series", {f, at}, {x}, {}, {count}, ""});
        return tensorOf(*seriesAnswer(f, x, at, (int)count, functions_, known()));
    }
    std::vector<std::string> unknowns;
    Nodes given;
    const std::function<NodePtr(const NodePtr&)> plain = [&](const NodePtr& a) { return isComparison(a) ? makeNode(a->type, "", {plain(a->args[0]), plain(a->args[1])}, a->op) : number(a, names, "solve needs equations with numbers. For a matrix write solve(A, b)"); };
    for (const NodePtr& a : n.args) if (a->type == Type::Variable && !given.empty()) unknowns.push_back(a->name); else if (!unknowns.empty()) throw ExpressionError("Write first the equations and then the letters, such as solve(x + y = 3, x - y = 1, x, y)"); else given.push_back(plain(a));
    Listening::tell({"solve", given, unknowns, {}, {}, ""});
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
    Listening::tell({"lagrange", t.cells, {}, {}, {}, t.restrictions});
    if (std::count(t.restrictions.begin(), t.restrictions.end(), '=') > 3 || t.restrictions.size() > 8) throw ExpressionError("There are too many restrictions");
    t.restrictions += " ";                       // not empty, although there are none
    t.rows = (int)t.cells.size();
    t.list = true;
    return t;
}
