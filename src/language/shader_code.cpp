// An expression becomes code for the graphics card (GLSL), which draws it. Numbers there have 32 bits, and complex ones are pairs. What
// does not depend on the place is calculated here before, and sent in a table: the coefficients of a series, or an integral
#include "language/builtins.h"
#include "language/tape.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <mutex>
#include <sstream>

using namespace language;

namespace {

class Emitter {
public:
    // Partial: complex only because a real function left its domain, such as sqrt(x) with x < 0
    enum Type { Real, Partial, Full };
    struct Code { std::string text; Type type = Real; double terms = 0; bool complex() const { return type != Real; } };
    struct Local { Type type = Real; bool integer = false; };
    using Locals = std::map<std::string, Local>;

    Emitter(const Values& constants, const Functions& functions, const MathOptions& options)
        : constants_(constants), functions_(functions), options_(options), evaluator_(constants, functions) {}

    std::set<std::string> uniforms;
    std::string prototypes, bodies;
    std::vector<std::vector<float>> tables;
    double reach = 0;
    bool usesReach = false, onlyGraphics = false;

    Code emit(const NodePtr& n, const Locals& locals) {
        Code table;
        if (calculated(n, locals, table)) return table;
        if ((n->type == Node::Type::Binary || n->type == Node::Type::Call) && onlyNumbers(*n)) {       // the processor has more digits
            try { const Value v = compute(n, {}, {}); if (!v.complex && std::isfinite(v.re) && std::fabs(v.re) < 3e38) return {v.re < 0 ? "(" + literal(v.re) + ")" : literal(v.re)}; } catch (const ExpressionError&) {}
        }
        switch (n->type) {
        case Node::Type::Number: return {literal(n->value)};
        case Node::Type::Imaginary: return {"vec2(0.0, 1.0)", Full};
        case Node::Type::Theorem: return emit(n->args[0], locals);
        case Node::Type::Numeric: throw NeedsProcessor("This operation with a matrix cannot be used in an equation in 3D nor in a color");
        case Node::Type::Derivative: case Node::Type::Antiderivative: case Node::Type::Matrix: case Node::Type::Operation: case Node::Type::Reference: throw ExpressionError("A vector or a matrix cannot be used here");
        case Node::Type::Variable: {
            const auto it = locals.find(n->name);
            if (it != locals.end()) return {"v_" + n->name, it->second.type};
            uniforms.insert(n->name);
            const auto constant = constants_.find(n->name);
            return {"u_" + n->name, constant != constants_.end() && constant->second.complex ? Full : Real};
        }
        case Node::Type::Negate: {
            const Code a = emit(n->args[0], locals);
            return {"(-" + a.text + ")", a.type, a.terms};
        }
        case Node::Type::Binary: return arithmetic(*n, locals);
        case Node::Type::Call: return call(*n, locals);
        case Node::Type::UserCall: return userCall(*n, locals);
        case Node::Type::Loop: return loop(*n, locals);
        case Node::Type::Compare: {                      // it is a bool, only used in Choose
            const Code a = emit(n->args[0], locals), b = emit(n->args[1], locals);
            const double terms = a.terms + b.terms;
            if (n->op == '&') return {"(" + a.text + " && " + b.text + ")", Real, terms};
            const char* op = n->op == 'L' ? " <= " : n->op == 'G' ? " >= " : n->op == '=' ? " == " : n->op == '<' ? " < " : " > ";
            const std::string error = "A condition inside { }";
            return {"(" + onlyReal(a, error).text + op + onlyReal(b, error).text + ")", Real, terms};
        }
        case Node::Type::Choose: {
            const Code c = emit(n->args[0], locals), a = emit(n->args[1], locals), b = emit(n->args[2], locals);
            const Type type = std::max(a.type, b.type);
            auto text = [&](const Code& v) { return type == Real ? v.text : asComplex(v); };
            return {"(" + c.text + " ? " + text(a) + " : " + text(b) + ")", type, c.terms + a.terms + b.terms};
        }
        }
        return {"0.0"};
    }

private:
    const Values& constants_;
    const Functions& functions_;
    const MathOptions& options_;
    ManyValues evaluator_;
    std::map<std::string, Code> instances_;              // functions already written, for each type of values
    struct Index { std::string name; double first; int count; };
    std::vector<Index> indices_;                         // sums around with limits that do not depend on x
    int loops_ = 0;

    static bool onlyNumbers(const Node& n) {
        if (n.type != Node::Type::Binary && n.type != Node::Type::Call && n.type != Node::Type::Negate) return n.type == Node::Type::Number;
        return std::all_of(n.args.begin(), n.args.end(), [](const NodePtr& a) { return onlyNumbers(*a); });
    }
    static std::string literal(double value) {
        if (std::isnan(value)) return "m_nan()";
        char text[64];
        // Numbers larger than a GPU float would not compile
        std::snprintf(text, sizeof text, "%.9g", std::min(value, 3e38));
        std::string s = text;
        if (s.find_first_of(".e") == std::string::npos) s += ".0";
        return s;
    }
    static std::string asComplex(const Code& c) { return c.complex() ? c.text : "vec2(" + c.text + ", 0.0)"; }
    static const char* typeName(Type type) { return type != Real ? "vec2" : "float"; }

    static bool integer(const NodePtr& n, const Locals& locals) {
        if (n->type == Node::Type::Number) return isInteger(n->value);
        if (n->type == Node::Type::Variable) { const auto it = locals.find(n->name); return it != locals.end() && it->second.integer; }
        if (n->type == Node::Type::Negate || (n->type == Node::Type::Binary && std::strchr("+-*", n->op)))
            return std::all_of(n->args.begin(), n->args.end(), [&](const NodePtr& a) { return integer(a, locals); });
        return false;
    }

    // True when the value is surely real and not negative, so its root needs no complex numbers
    bool notNegative(const NodePtr& n, const Locals& locals) const {
        auto both = [&] { return notNegative(n->args[0], locals) && notNegative(n->args[1], locals); };
        switch (n->type) {
        case Node::Type::Number: return n->value >= 0;
        case Node::Type::Variable: {
            const auto it = constants_.find(n->name);
            return !locals.count(n->name) && it != constants_.end() && !it->second.complex && it->second.re >= 0;
        }
        case Node::Type::Binary:
            if (n->op == '^') {
                const NodePtr& power = n->args[1];
                if (notNegative(n->args[0], locals)) return true;
                return power->type == Node::Type::Number && isInteger(power->value / 2);
            }
            return n->op != '-' && both();
        case Node::Type::Call: return n->name == "abs";
        default: return false;
        }
    }

    bool hasLoop(const NodePtr& n) const {
        if (n->type == Node::Type::Loop) return true;
        if (n->type == Node::Type::UserCall) {
            const auto f = functions_.find(n->name);
            if (f != functions_.end() && f->second.body && hasLoop(f->second.body)) return true;
        }
        return std::any_of(n->args.begin(), n->args.end(), [&](const NodePtr& a) { return hasLoop(a); });
    }

    // Sums and integrals that only depend on constants, or also on the index of one sum
    bool calculated(const NodePtr& n, const Locals& locals, Code& out) {
        if (n->type == Node::Type::Number || n->type == Node::Type::Variable || !hasLoop(n)) return false;
        std::set<std::string> names;
        collectVariables(n, names);
        std::string local;
        for (const std::string& name : names)
            if (locals.count(name)) { if (!local.empty()) return false; local = name; }
        Index index{"", 0, 1};
        if (!local.empty()) {
            const auto it = std::find_if(indices_.rbegin(), indices_.rend(), [&](const Index& i) { return i.name == local; });
            if (it == indices_.rend() || it->count < 0) return false;
            index = *it;
        }
        std::vector<float> row{(float)index.first, 0};
        std::vector<Value> values(index.count);
        const int groups = index.count < 8 ? 1 : std::min(16, index.count / 4);
        parallelFor(groups, [&](int g) {
            if (groups == 1) { for (int k = 0; k < index.count; k++) values[k] = evaluator_.eval(n, local, index.first + k); return; }
            ManyValues own(constants_, functions_);
            for (int k = g; k < index.count; k += groups) values[k] = own.eval(n, local, index.first + k);
        });
        for (const Value& v : values) {
            if (v.complex && v.im != 0) out.type = Full;
            row.push_back((float)v.re);
            row.push_back((float)v.im);
        }
        out.text = "m_table(" + std::to_string(tables.size()) + ", " + (local.empty() ? "0.0" : "v_" + local) + ")" + (out.complex() ? "" : ".x");
        tables.push_back(row);
        return true;
    }

    Code arithmetic(const Node& n, const Locals& locals) {
        const Code a = emit(n.args[0], locals), b = emit(n.args[1], locals);
        const double terms = a.terms + b.terms;
        const Type type = std::max(a.type, b.type);
        const NodePtr &base = n.args[0], &power = n.args[1];
        if (n.op == '^') {
            if (base->type == Node::Type::Number && base->value == E)
                return {(b.complex() ? "c_exp(" : "exp(") + b.text + ")", type, terms};
            const bool small = power->type == Node::Type::Number && isInteger(power->value) && power->value >= 1 && power->value <= 4;
            if (type == Real && small) return {"m_pow" + std::to_string((int)power->value) + "(" + a.text + ")", Real, terms};
            if (type == Real) {
                const bool real = integer(power, locals) || notNegative(base, locals);
                return {(real ? "m_pow(" : "r_pow(") + a.text + ", " + b.text + ")", real ? Real : Partial, terms};
            }
            if (small && power->value == 2) return {"c_square(" + a.text + ")", type, terms};
            return {"c_pow(" + asComplex(a) + ", " + b.text + ")", type, terms};
        }
        if (n.op == '*' && a.complex() && b.complex()) return {"c_mul(" + a.text + ", " + b.text + ")", type, terms};
        if (n.op == '/' && b.complex()) return {"c_div(" + asComplex(a) + ", " + b.text + ")", type, terms};
        if ((n.op == '+' || n.op == '-') && type != Real) return {"(" + asComplex(a) + " " + n.op + " " + asComplex(b) + ")", type, terms};
        return {"(" + a.text + " " + n.op + " " + b.text + ")", type, terms};
    }

    // For the functions that only accept real numbers
    static Code onlyReal(const Code& a, const std::string& function) {
        if (a.type == Full) throw ExpressionError(function + " does not accept complex numbers");
        return a.type == Real ? a : Code{"c_real(" + a.text + ")", Real, a.terms};
    }

    Code call(const Node& n, const Locals& locals) {
        const Builtin& b = builtinAt(n.builtin);
        if (!*b.glsl) throw NeedsProcessor(n.name + " cannot be used in an equation in 3D nor in a color");
        const Code first = emit(n.args[0], locals);
        if (n.args.size() == 2) {
            const Code second = emit(n.args[1], locals);
            const double terms = first.terms + second.terms;
            if (n.name == "log" && (first.complex() || second.complex() || !notNegative(n.args[0], locals) || !notNegative(n.args[1], locals)))
                return {"c_div(c_ln(" + asComplex(first) + "), c_ln(" + asComplex(second) + "))", std::max({first.type, second.type, Partial}), terms};
            return {b.glsl + ("(" + onlyReal(first, n.name).text) + ", " + onlyReal(second, n.name).text + ")", Real, terms};
        }
        if (!first.complex()) {
            const bool root = n.name == "sqrt" || n.name == "ln" || n.name == "log";
            const bool arc = n.name == "asin" || n.name == "arcsin" || n.name == "acos" || n.name == "arccos" || !std::strcmp(b.glsl, "m_acosh") || !std::strcmp(b.glsl, "m_atanh");
            if (arc || (root && !notNegative(n.args[0], locals))) return {b.glslComplex + ("(vec2(" + first.text + ", 0.0))"), Partial, first.terms};
        }
        if (!b.glslComplex && b.complex && first.type == Full) throw NeedsProcessor(n.name + " of a complex number cannot be used in an equation in 3D nor in a color");
        if (!b.glslComplex) return {b.glsl + ("(" + onlyReal(first, n.name).text + ")"), Real, first.terms};
        return {(first.complex() ? b.glslComplex : b.glsl) + ("(" + first.text + ")"), b.realResult ? Real : first.type, first.terms};
    }

    void define(const std::string& header, const std::string& body) {
        prototypes += header + ";\n";
        bodies += header + " { " + body + " }\n";
    }

    Code userCall(const Node& n, const Locals& locals) {
        const UserFunction& f = functions_.at(n.name);
        std::string name = "f_" + n.name, values, params, types;
        double terms = 0;
        Locals inner;
        for (size_t i = 0; i < n.args.size(); i++) {
            const Code a = emit(n.args[i], locals);
            terms += a.terms;
            const bool whole = a.type == Real && integer(n.args[i], locals);
            inner[f.params[i]] = {a.type, whole};
            types += whole ? 'i' : "rpc"[a.type];
            values += (i ? ", " : "") + a.text;
            params += (i ? ", " : "") + std::string(typeName(a.type)) + " v_" + f.params[i];
        }
        if (types.find_first_not_of('r') != std::string::npos) name += "_" + types;
        auto instance = instances_.find(name);
        if (instance == instances_.end()) {
            std::vector<Index> outside;
            outside.swap(indices_);                      // the function does not see the sums around the call
            const Code body = emit(f.body, inner);
            outside.swap(indices_);
            define(std::string(typeName(body.type)) + " " + name + "(" + params + ")", "return " + body.text + ";");
            instance = instances_.emplace(name, body).first;
        }
        return {name + "(" + values + ")", instance->second.type, terms + instance->second.terms};
    }

    // An integral such as int_0^x sin(t^2) dt, where only the limits depend on x, is the difference
    // of two values of its antiderivative. The table has it, and its slope, at CELLS + 1 points,
    // and between them the graphics card uses a cubic. False when that is not possible.
    static const int CELLS = 4096;
    bool antiderivative(const Node& n, const Locals& locals) {
        if (reach <= 0 || infinite(n.args[0]) || infinite(n.args[1])) return false;
        std::set<std::string> names;
        collectVariables(n.args[2], names);
        names.erase(n.name);
        for (const std::string& name : names) if (locals.count(name)) return false;
        // Where the limits can be
        std::vector<std::string> inputs;
        for (const auto& [name, local] : locals) { if (local.type != Real) return false; inputs.push_back(name); }
        const std::vector<Interval> visible(inputs.size(), Interval{-reach, reach});
        double low = INFINITY, high = -INFINITY, start = 0;
        for (int i = 0; i < 2; i++) {
            const auto limit = Tape::build(n.args[i], constants_, functions_, inputs);
            if (!limit || limit->complex()) return false;
            const Interval v = limit->run(visible.data());
            low = std::min(low, v.low); high = std::max(high, v.high);
            if (i == 0 && v.high - v.low < 1e-5 * (1 + std::fabs(v.low))) start = 0.5 * (v.low + v.high);
        }
        low = std::max(low, -16 * reach); high = std::min(high, 16 * reach);
        if (!(low < high)) return false;
        const auto tape = Tape::build(n.args[2], constants_, functions_, {n.name});
        if (!tape || tape->complex()) return false;

        // Five points of Gauss-Legendre in each cell, and the ones between cells
        static const double X[5] = {-0.9061798459386640, -0.5384693101056831, 0, 0.5384693101056831, 0.9061798459386640};
        static const double W[5] = {0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665, 0.2369268850561891};
        const double h = (high - low) / CELLS;
        std::vector<double> slope(CELLS + 1), piece(CELLS, NOT_A_NUMBER), middle(CELLS);
        const int GROUP = 32;
        parallelFor(CELLS / GROUP, [&](int g) {
            double t[Tape::BLOCK], v[Tape::BLOCK];
            const double* const input = t;
            auto cells = [&](int from, int count) {
                for (int c = 0; c < count; c++) {
                    t[6 * c] = low + (from + c) * h;
                    for (int k = 0; k < 5; k++) t[6 * c + 1 + k] = low + (from + c + 0.5 + 0.5 * X[k]) * h;
                }
                if (!tape->run(&input, 6 * count, v, nullptr)) return false;
                for (int c = 0; c < count; c++) {
                    double sum = 0;
                    for (int k = 0; k < 5; k++) sum += W[k] * v[6 * c + 1 + k];
                    slope[from + c] = v[6 * c]; middle[from + c] = v[6 * c + 3]; piece[from + c] = 0.5 * h * sum;
                }
                return true;
            };
            if (!cells(g * GROUP, GROUP)) for (int c = 0; c < GROUP; c++) if (!cells(g * GROUP + c, 1)) slope[g * GROUP + c] = NOT_A_NUMBER;
        });
        const double* const end = &high;
        if (!tape->run(&end, 1, &slope[CELLS], nullptr)) slope[CELLS] = NOT_A_NUMBER;

        // Where the cubic is not enough, such as a jump, the piece is calculated again with more care
        std::vector<int> difficult;
        double size = 0;
        for (const double p : piece) if (std::isfinite(p)) size += std::fabs(p);
        for (int c = 0; c < CELLS; c++) {
            const double cubic = 1.5 * piece[c] / h - 0.25 * (slope[c] + slope[c + 1]);
            if (std::isfinite(piece[c]) && std::fabs(cubic - middle[c]) * h * 0.15 > 1e-7 * size) difficult.push_back(c);
        }
        if (difficult.size() > CELLS / 16) return false;
        auto exact = std::make_shared<Node>(n);
        for (const int c : difficult) {
            for (int i = 0; i < 2; i++) {
                auto limit = std::make_shared<Node>();
                limit->value = low + (c + i) * h;
                exact->args[i] = limit;
            }
            const Value v = ManyValues(constants_, functions_).eval(std::make_shared<Node>(*exact));
            if (v.im == 0) piece[c] = v.re;
        }

        std::vector<double> total(CELLS + 1, NOT_A_NUMBER);
        const int from = std::clamp((int)std::floor((start - low) / h + 0.5), 0, CELLS);
        total[from] = 0;
        for (int c = from; c < CELLS && std::isfinite(piece[c]); c++) total[c + 1] = total[c] + piece[c];
        for (int c = from; c > 0 && std::isfinite(piece[c - 1]); c--) total[c - 1] = total[c] - piece[c - 1];
        std::vector<float> row{(float)low, (float)(1 / h)};
        for (int c = 0; c <= CELLS; c++) { row.push_back((float)total[c]); row.push_back((float)slope[c]); }
        tables.push_back(row);
        usesReach = true;
        return true;
    }

    static bool infinite(const NodePtr& n) { return n->type == Node::Type::Negate ? infinite(n->args[0]) : n->type == Node::Type::Number && std::isinf(n->value); }
    // The variable of an integral with infinite limits, and its weight, for u between 0 and 1 or -1 and 1
    static int modeOf(const Node& n) { return (infinite(n.args[1]) ? 1 : 0) + (infinite(n.args[0]) ? 2 : 0); }

    // How the graphics card does an integral that is not in a table: with its formula, or adding 5 points in each of some
    // pieces. It has numbers of 7 digits, so both ways are tried in many places of the graph with that precision, and the
    // fastest one that is good enough is used. When none is, the processor must draw the expression.
    struct Plan { int pieces = 40; bool formula = false; double cost = 0; };
    Plan choose(const Node& n, const Locals& locals) {
        // While a slider moves a little, the choice is the same
        std::string key = contentOf(std::make_shared<Node>(n), {}, functions_) + std::to_string(reach) + (onlyGraphics ? "g" : "");
        for (const auto& [name, local] : locals) key += "," + name + std::to_string(local.type) + std::to_string(local.integer);
        std::set<std::string> letters;
        for (const NodePtr& a : n.args) collectVariables(a, letters, &functions_);
        for (const std::string& l : letters) if (const auto c = constants_.find(l); c != constants_.end() && !locals.count(l))
            key += "," + l + std::to_string(c->second.re < 0) + std::to_string(c->second.re == 0 ? -999 : (int)std::floor(2 * std::log2(std::fabs(c->second.re))));
        static std::map<std::string, std::pair<Plan, std::string>> known;
        static std::mutex mutex;
        {
            std::lock_guard<std::mutex> lock(mutex);
            if (const auto it = known.find(key); it != known.end()) { if (!it->second.second.empty()) throw NeedsProcessor(it->second.second); return it->second.first; }
        }
        std::pair<Plan, std::string> result;
        try { result.first = test(n, locals); } catch (const NeedsProcessor& e) { result.second = e.what(); }
        std::lock_guard<std::mutex> lock(mutex);
        if (known.size() > 500) known.clear();
        known[key] = result;
        if (!result.second.empty()) throw NeedsProcessor(result.second);
        return result.first;
    }

    Plan test(const Node& n, const Locals& locals) {
        Plan plan;
        const NodePtr formula = n.args.size() > 3 ? n.args[3] : nullptr;
        std::set<std::string> names;
        for (const NodePtr& a : n.args) if (&a != &n.args[2]) collectVariables(a, names);
        std::set<std::string> inside;
        collectVariables(n.args[2], inside);
        inside.erase(n.name);
        names.insert(inside.begin(), inside.end());
        std::vector<std::string> inputs;
        std::vector<Index> ranges;
        for (const auto& [name, local] : locals) {
            if (!names.count(name)) continue;
            if (local.type != Real) return plan;
            inputs.push_back(name);
            Index range{"", 0, 0};
            if (local.integer) { range = {name, 1, 30}; for (const Index& i : indices_) if (i.name == name && i.count > 0) range = i; }
            ranges.push_back(range);
        }
        const int mode = modeOf(n), COUNT = 72;
        const double size = reach > 0 ? reach : 16;
        std::vector<std::vector<double>> places(inputs.size(), std::vector<double>(COUNT));
        unsigned int seed = 7;
        const auto random = [&] { seed = seed * 1664525u + 1013904223u; return seed / 4294967296.0; };
        for (int i = 0; i < COUNT; i++) for (size_t k = 0; k < inputs.size(); k++) {
            const double u = 2 * random() - 1;
            if (ranges[k].count > 0) places[k][i] = ranges[k].first + std::floor((0.5 + 0.5 * u) * 0.9999 * ranges[k].count);
            // Everywhere, near 0, and in one axis
            else places[k][i] = i < COUNT / 2 ? size * u : i < COUNT - 12 || i % inputs.size() == k ? (u < 0 ? -1 : 1) * size * std::pow(2.0, -13 * std::fabs(u)) : 0.013 * size;
        }
        std::vector<const double*> pointers;
        for (const auto& p : places) pointers.push_back(p.data());
        const auto low = Tape::build(n.args[0], constants_, functions_, inputs), high = Tape::build(n.args[1], constants_, functions_, inputs);
        inputs.push_back(n.name);
        const auto body = Tape::build(n.args[2], constants_, functions_, inputs);
        inputs.pop_back();
        const auto exact = formula ? Tape::build(formula, constants_, functions_, inputs) : nullptr;
        if (!body || !low || !high || low->complex() || high->complex()) {
            // Another integral is inside, or something that only the processor does
            if (exact || onlyGraphics) { plan.formula = exact != nullptr; return plan; }
            throw NeedsProcessor("This integral cannot be used here");
        }
        auto node = std::make_shared<Node>(n);
        std::vector<Value> right(COUNT);
        std::vector<double> sizes;
        for (int i = 0; i < COUNT; i++) {
            std::vector<double> point;
            for (const double* p : pointers) point.push_back(p[i]);
            right[i] = evaluator_.eval(node, inputs, point.data());
            const double s = std::hypot(right[i].re, right[i].im);
            if (std::isfinite(s)) sizes.push_back(s);
        }
        if (sizes.empty()) return plan;
        std::nth_element(sizes.begin(), sizes.begin() + sizes.size() / 2, sizes.end());
        const double usual = sizes[sizes.size() / 2];
        const auto error = [&](int i, double re, double im) {
            const double s = std::hypot(right[i].re, right[i].im);
            if (!std::isfinite(s) || s > 1e6 * usual + 1e6) return 0.0;
            const double e = std::hypot(re - right[i].re, im - right[i].im) / (s + 0.3 * usual + 1e-30);
            return std::isfinite(e) ? e : 1e9;
        };
        const double ENOUGH = 3e-4;
        double worst = INFINITY;
        std::vector<double> re(COUNT), im(COUNT);
        if (exact) {
            bool domain = true;
            for (int i = 0; i < COUNT; i++) {
                std::vector<const double*> one(pointers);
                for (const double*& p : one) p += i;
                re[i] = im[i] = 0;
                if (!exact->runSingle(one.data(), 1, &re[i], &im[i])) { domain = false; re[i] = NOT_A_NUMBER; }
            }
            double e = 0;
            int undefined = 0;
            for (int i = 0; i < COUNT; i++) { if (std::isfinite(re[i]) && std::isfinite(im[i])) e = std::max(e, error(i, re[i], im[i])); else undefined++; }
            if ((domain || !exact->complex()) && undefined < COUNT / 4) { worst = e; plan.formula = true; plan.cost = exact->cost(); }
        }
        const bool good = plan.formula && worst < ENOUGH;
        std::vector<double> a(COUNT), b(COUNT);
        if (!low->run(pointers.data(), COUNT, a.data(), nullptr) || !high->run(pointers.data(), COUNT, b.data(), nullptr)) return plan;
        for (const int pieces : {2, 4, 10, 40}) {
            const int points = 5 * pieces;
            const double cost = points * (body->cost() + 4);
            if (good && cost > plan.cost) break;
            double e = 0;
            std::vector<double> t(points), weight(points), r(points), j(points);
            std::vector<std::vector<double>> held(inputs.size(), std::vector<double>(points));
            std::vector<const double*> all;
            for (const auto& h : held) all.push_back(h.data());
            all.push_back(t.data());
            for (int i = 0; i < COUNT && e < worst; i++) {
                const double from = mode == 3 ? -1 : mode ? 0 : a[i], to = mode ? 1 : b[i], h = 0.5 * (to - from) / pieces;
                static const double X[5] = {-0.9061798459386640, -0.5384693101056831, 0, 0.5384693101056831, 0.9061798459386640};
                static const double W[5] = {0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665, 0.2369268850561891};
                for (int k = 0; k < points; k++) {
                    const double u = from + h * (2 * (k / 5) + 1 + X[k % 5]), d = mode == 3 ? 1 - u * u : 1 - u;
                    weight[k] = h * W[k % 5] * (mode == 0 ? 1 : mode == 3 ? (1 + u * u) / (d * d) : 1 / (d * d));
                    t[k] = mode == 0 ? u : mode == 3 ? u / d : mode == 1 ? a[i] + u / d : b[i] - u / d;
                }
                for (size_t k = 0; k < held.size(); k++) std::fill(held[k].begin(), held[k].end(), places[k][i]);
                std::fill(j.begin(), j.end(), 0.0);
                if (!body->runSingle(all.data(), points, r.data(), j.data())) { e = 1e9; break; }
                double x = 0, y = 0;
                for (int k = 0; k < points; k++) { const double p = weight[k] * r[k], q = weight[k] * j[k]; x += std::isfinite(p) ? p : 0; y += std::isfinite(q) ? q : 0; }
                e = std::max(e, error(i, x, y));
            }
            if (e < (good ? ENOUGH : worst)) { worst = e; plan = {pieces, false, cost}; if (e < ENOUGH) break; }
        }
        if (worst >= ENOUGH && !onlyGraphics) throw NeedsProcessor("This integral cannot be calculated by the graphics card");
        return plan;
    }

    Code loop(const Node& n, const Locals& locals) {
        if (n.op == 'L') throw ExpressionError(STEM_ERROR);
        if (std::strchr("bpm", n.op) || (n.op != 'S' && (infinite(n.args[0]) || infinite(n.args[1])))) throw NeedsProcessor("A limit or a sum without an end cannot be calculated by the graphics card when it has no formula");
        if (n.op == 'T' || n.op == 'R') throw NeedsProcessor("An inverse transform without a formula cannot be calculated by the graphics card");
        Code first = infinite(n.args[0]) ? Code{"0.0"} : emit(n.args[0], locals), last = infinite(n.args[1]) ? Code{"0.0"} : emit(n.args[1], locals);
        if (first.type == Full || last.type == Full) throw ExpressionError(LIMITS_ERROR);
        first = onlyReal(first, n.name);
        last = onlyReal(last, n.name);

        // Number of terms, when it does not depend on x
        Index index{n.name, 0, -1};
        std::set<std::string> names;
        collectVariables(n.args[0], names);
        collectVariables(n.args[1], names);
        const bool known = std::none_of(names.begin(), names.end(), [&](const std::string& s) { return locals.count(s) != 0; });
        double count = n.op == 'S' ? 200 : options_.maxTerms;
        if (known && n.op != 'S') {
            index.first = std::floor(evaluator_.limit(n.args[0]) + 0.5);
            count = std::max(0.0, std::floor(evaluator_.limit(n.args[1]) + 0.5) - index.first + 1);
            if (count > options_.maxTerms) {
                char text[160];
                std::snprintf(text, sizeof text, "This sum has %.0f terms and the maximum here is %d. You can change it in Settings", count, options_.maxTerms);
                throw TooManyTerms(text);
            }
            if (std::isnan(count)) count = 0;
            index.count = (int)count;
        }
        const int primitive = n.op == 'S' && antiderivative(n, locals) ? (int)tables.size() - 1 : -1;
        const Plan plan = n.op == 'S' && primitive < 0 ? choose(n, locals) : Plan();
        if (n.op == 'S') count = plan.formula ? 1 + plan.cost / 40 : 5 * plan.pieces;
        const Code formula = plan.formula ? emit(n.args[3], locals) : Code();
        Locals inner = locals;
        inner[n.name] = {Real, n.op != 'S'};
        indices_.push_back(index);
        const Code body = emit(n.args[2], inner);
        indices_.pop_back();

        const std::string name = "s_" + std::to_string(loops_++), type = typeName(body.type), variable = "v_" + n.name;
        std::string params = "float first, float last", values = first.text + ", " + last.text;
        for (const auto& [local, information] : locals) {
            if (local == n.name) continue;
            params += std::string(", ") + typeName(information.type) + " v_" + local;
            values += ", v_" + local;
        }
        std::string code;
        if (primitive >= 0) {
            const std::string row = std::to_string(primitive), difference = "b - a";
            code = "float a = m_primitive(" + row + ", first), b = m_primitive(" + row + ", last);\n    if (!m_bad(a) && !m_bad(b)) return " +
                   (body.complex() ? "vec2(b - a, 0.0)" : difference) + ";\n    ";
            count = 2;
        }
        const int mode = n.op == 'S' ? modeOf(n) : 0;
        if (plan.formula && (!formula.complex() || body.type == Full)) {     // and where it is 0/0, the sum
            const bool wide = body.complex();
            code = type + " known = " + (wide ? asComplex(formula) : formula.text) + ";\n    if (" + (wide ? "!m_bad(known.x) && !m_bad(known.y)" : "!m_bad(known)") + ") return known;\n    ";
        }
        code += type + " total = " + type + (n.op == '*' ? (body.complex() ? "(1.0, 0.0)" : "(1.0)") : "(0.0)") + ";\n";
        if (n.op == 'S') {
            const std::string pieces = std::to_string(plan.pieces), from = mode == 0 ? "first" : mode == 3 ? "-1.0" : "0.0";
            code += "    float h = 0.5 * (" + (mode ? "1.0 - " + ("(" + from + ")") : std::string("last - first")) + ") / " + pieces + ".0;\n"
                    "    for (int k = 0; k < " + pieces + "; k++) for (int j = 0; j < 5; j++) {\n";
            if (!mode) code += "        float " + variable + " = first + h * (float(2 * k + 1) + G_X[j]);\n"
                               "        total += G_W[j] * " + body.text + ";\n    }\n    return total * h;";
            else code += "        float u = " + from + " + h * (float(2 * k + 1) + G_X[j]), d = " + (mode == 3 ? "1.0 - u * u" : "1.0 - u") + ";\n"
                         "        float " + variable + " = " + (mode == 1 ? "first + u / d" : mode == 2 ? "last - u / d" : "u / d") + ";\n"
                         "        " + type + " part = G_W[j] * " + (mode == 3 ? "(1.0 + u * u)" : "1.0") + " / (d * d) * " + body.text + ";\n"
                         "        if (" + (body.complex() ? "!m_bad(part.x) && !m_bad(part.y)" : "!m_bad(part)") + ") total += part;\n    }\n    return total * h;";
        } else {
            code += "    first = m_round(first);\n    float count = m_round(last) - first + 1.0;\n"
                    "    if (!(count <= " + literal(options_.maxTerms) + ")) return " + type + "(m_nan());\n"
                    "    for (int k = 0; float(k) < count; k++) {\n"
                    "        float " + variable + " = first + float(k);\n        " +
                    (n.op == '+' ? "total += " + body.text : body.complex() ? "total = c_mul(total, " + body.text + ")" : "total *= " + body.text) +
                    ";\n    }\n    return total;";
        }
        define(type + " " + name + "(" + params + ")", code);
        return {name + "(" + values + ")", body.type, first.terms + last.terms + count * std::max(1.0, body.terms)};
    }
};

} // namespace

ShaderCode toGLSL(const NodePtr& node, const Values& constants, const Functions& functions,
                  const MathOptions& options, const std::string& projection, double reach, bool onlyGraphics) {
    Emitter emitter(constants, functions, options);
    emitter.reach = reach;
    emitter.onlyGraphics = onlyGraphics;
    Emitter::Code code = emitter.emit(node, {{"x", {}}, {"y", {}}, {"z", {}}});
    ShaderCode out;
    out.complex = code.type == Emitter::Full;
    if (code.type == Emitter::Partial) code.text = "c_real(" + code.text + ")";
    if (out.complex) {
        if (projection.empty()) throw ExpressionError("Both sides must be real. Use abs( ), arg( ), re( ) or im( )");
        code.text = findBuiltin(projection)->glslComplex + ("(" + code.text + ")");
    }
    for (const std::string& name : emitter.uniforms) {
        const auto it = constants.find(name);
        out.source += std::string("uniform ") + (it != constants.end() && it->second.complex ? "vec2" : "float") + " u_" + name + ";\n";
    }
    out.source += emitter.prototypes + emitter.bodies +
                  "float F(float v_x, float v_y, float v_z) { return " + code.text + "; }\n";
    out.uniforms = emitter.uniforms;
    out.tables = emitter.tables;
    out.terms = code.terms;
    out.usesReach = emitter.usesReach;
    return out;
}

// GLSL leaves the result undefined outside the domain of these functions.
static const char* const GLSL_LIBRARY = R"(
float m_nan() { return uintBitsToFloat(0x7fc00000u); }
bool m_isnan(float a) { return (floatBitsToUint(a) & 0x7fffffffu) > 0x7f800000u; }
bool m_bad(float a) { return (floatBitsToUint(a) & 0x7f800000u) == 0x7f800000u; }
float m_pow1(float a) { return a; }
float m_pow2(float a) { return a * a; }
float m_pow3(float a) { return a * a * a; }
float m_pow4(float a) { return (a * a) * (a * a); }
float m_pow(float a, float b) {
    if (b == 0.0) return 1.0;
    if (a > 0.0) return pow(a, b);
    if (a == 0.0) return b > 0.0 ? 0.0 : m_nan();
    if (b != floor(b)) return m_nan();
    float r = pow(-a, b);
    return mod(b, 2.0) == 0.0 ? r : -r;
}
float m_sqrt(float a) { return a < 0.0 ? m_nan() : sqrt(a); }
float m_cbrt(float a) { return sign(a) * pow(abs(a), 1.0 / 3.0); }
float m_ln(float a) { return a <= 0.0 ? m_nan() : log(a); }
float m_log(float a) { return m_ln(a) / 2.302585093; }
float m_log(float a, float b) { return m_ln(a) / m_ln(b); }
float m_asin(float a) { return abs(a) > 1.0 ? m_nan() : asin(a); }
float m_acos(float a) { return abs(a) > 1.0 ? m_nan() : acos(a); }
float m_atan(float a) { return atan(a); }
float m_atan(float a, float b) { return atan(a, b); }
// Some cards divide with a small error, and then 6/3 is less than 2
float m_mod(float a, float b) { float r = mod(a, b); return abs(r - b) <= 3e-7 * max(abs(a), abs(b)) ? 0.0 : r; }
float m_tanh(float a) { return tanh(clamp(a, -20.0, 20.0)); }
float m_asinh(float a) { float b = abs(a); return sign(a) * (b < 0.1 ? b * (1.0 - b * b * (1.0 / 6.0 - b * b * 0.075)) : log(b + sqrt(b * b + 1.0))); }
float m_acosh(float a) { return a < 1.0 ? m_nan() : log(a + sqrt(a * a - 1.0)); }
float m_atanh(float a) { return abs(a) >= 1.0 ? m_nan() : abs(a) < 0.1 ? a * (1.0 + a * a * (1.0 / 3.0 + a * a * 0.2)) : 0.5 * log((1.0 + a) / (1.0 - a)); }
float m_sec(float a) { return 1.0 / cos(a); }
float m_csc(float a) { return 1.0 / sin(a); }
float m_cot(float a) { return cos(a) / sin(a); }
float m_round(float a) { return floor(a + 0.5); }
float m_fact(float a) {                     // Stirling, after moving to larger numbers
    if (a < -30.0 || (a < 0.0 && a == floor(a))) return m_nan();
    float x = a + 1.0, p = 1.0;
    for (int i = 0; i < 40 && x < 7.0; i++) { p *= x; x += 1.0; }
    float r = exp((x - 0.5) * log(x) - x + 0.918938533 + 1.0 / (12.0 * x) - 1.0 / (360.0 * x * x * x)) / p;
    return a == floor(a) && r < 1e6 ? m_round(r) : r;
}
float m_binom(float n, float k) {
    if (k != floor(k)) return m_fact(n) / (m_fact(k) * m_fact(n - k));
    if (k < 0.0) return 0.0;
    float r = 1.0;
    if (n == floor(n) && n >= 0.0) { if (k > n) return 0.0; k = min(k, n - k); }
    for (float i = 1.0; i <= min(k, 400.0); i++) r *= (n - k + i) / i;
    return r;
}

// Complex numbers are vec2(real part, imaginary part)
float m_re(float a) { return a; }
float m_im(float a) { return 0.0; }
float m_arg(float a) { return a < 0.0 ? 3.141592654 : 0.0; }
float c_re(vec2 a) { return a.x; }
float c_im(vec2 a) { return a.y; }
float c_arg(vec2 a) { return a.y == 0.0 ? (a.x < 0.0 ? 3.141592654 : 0.0) : atan(a.y, a.x); }
// The value where it is real: what a curve such as sqrt(x) can show
float c_real(vec2 a) { return abs(a.y) <= 1e-5 * abs(a.x) ? a.x : m_nan(); }
vec2 c_conj(vec2 a) { return vec2(a.x, -a.y); }
vec2 c_mul(vec2 a, vec2 b) { return vec2(a.x * b.x - a.y * b.y, a.x * b.y + a.y * b.x); }
vec2 c_div(vec2 a, vec2 b) {
    float k = 1.0 / max(abs(b.x), abs(b.y));                  // the square of a large number would not fit
    a *= k; b *= k;
    return vec2(dot(a, b), a.y * b.x - a.x * b.y) / dot(b, b);
}
vec2 c_exp(vec2 a) { return exp(a.x) * vec2(cos(a.y), sin(a.y)); }
vec2 c_square(vec2 a) { return vec2(a.x * a.x - a.y * a.y, 2.0 * a.x * a.y); }
vec2 c_ln(vec2 a) { return a == vec2(0.0) ? vec2(m_nan(), 0.0) : vec2(log(length(a)), c_arg(a)); }
vec2 c_log(vec2 a) { return c_ln(a) / 2.302585093; }
vec2 c_sqrt(vec2 a) {
    if (a.y == 0.0) return a.x >= 0.0 ? vec2(sqrt(a.x), 0.0) : vec2(0.0, sqrt(-a.x));
    float s = sqrt(0.5 * (length(a) + abs(a.x)));
    if (s == 0.0) return vec2(0.0);
    return a.x >= 0.0 ? vec2(s, 0.5 * a.y / s) : vec2(0.5 * abs(a.y) / s, a.y < 0.0 ? -s : s);
}
vec2 c_pow(vec2 a, vec2 b) { return a == vec2(0.0) ? vec2(b == vec2(0.0) ? 1.0 : 0.0, 0.0) : c_exp(c_mul(b, c_ln(a))); }
vec2 r_pow(float a, float b) {              // of real numbers, also when the result is complex
    if (a >= 0.0 || b == floor(b)) return vec2(m_pow(a, b), 0.0);
    return pow(-a, b) * vec2(cos(3.141592654 * b), sin(3.141592654 * b));
}
vec2 c_pow(vec2 a, float b) { return a.y == 0.0 ? r_pow(a.x, b) : c_pow(a, vec2(b, 0.0)); }
vec2 c_sinh(vec2 a) { return vec2(sinh(a.x) * cos(a.y), cosh(a.x) * sin(a.y)); }
vec2 c_cosh(vec2 a) { return vec2(cosh(a.x) * cos(a.y), sinh(a.x) * sin(a.y)); }
vec2 c_tanh(vec2 a) { a.x = clamp(a.x, -20.0, 20.0); return c_div(c_sinh(a), c_cosh(a)); }
vec2 c_sin(vec2 a) { return vec2(sin(a.x) * cosh(a.y), cos(a.x) * sinh(a.y)); }
vec2 c_cos(vec2 a) { return vec2(cos(a.x) * cosh(a.y), -sin(a.x) * sinh(a.y)); }
vec2 c_tan(vec2 a) { a.y = clamp(a.y, -20.0, 20.0); return c_div(c_sin(a), c_cos(a)); }
vec2 c_sec(vec2 a) { a.y = clamp(a.y, -80.0, 80.0); return c_div(vec2(1.0, 0.0), c_cos(a)); }
vec2 c_csc(vec2 a) { a.y = clamp(a.y, -80.0, 80.0); return c_div(vec2(1.0, 0.0), c_sin(a)); }
vec2 c_cot(vec2 a) { a.y = clamp(a.y, -20.0, 20.0); return c_div(c_cos(a), c_sin(a)); }
vec2 c_asin(vec2 a) {
    if (a.y == 0.0 && abs(a.x) <= 1.0) return vec2(asin(a.x), 0.0);
    float side = a.y > 0.0 || (a.y == 0.0 && a.x < 0.0) ? -1.0 : 1.0;    // so the sum has no cancellation
    a *= side;
    vec2 r = c_ln(vec2(-a.y, a.x) + c_sqrt(vec2(1.0, 0.0) - c_square(a)));
    return side * vec2(r.y, -r.x);
}
vec2 c_acos(vec2 a) { return a.y == 0.0 && abs(a.x) <= 1.0 ? vec2(acos(a.x), 0.0) : vec2(1.570796327, 0.0) - c_asin(a); }
vec2 c_atan(vec2 a);
vec2 c_asinh(vec2 a) { vec2 r = c_asin(vec2(-a.y, a.x)); return vec2(r.y, -r.x); }
vec2 c_acosh(vec2 a) { return c_ln(a + c_mul(c_sqrt(a - vec2(1.0, 0.0)), c_sqrt(a + vec2(1.0, 0.0)))); }
vec2 c_atanh(vec2 a) { vec2 r = c_atan(vec2(-a.y, a.x)); return vec2(r.y, -r.x); }
vec2 c_atan(vec2 a) {
    vec2 r = c_ln(vec2(1.0 + a.y, -a.x)) - c_ln(vec2(1.0 - a.y, a.x));
    return 0.5 * vec2(-r.y, r.x);
}

// Values that do not depend on x, y or z, such as Fourier coefficients: the processor
// calculates them once. Each row has the first index and then one value for each index.
uniform sampler2D u_tables;
vec2 m_table(int row, float n) {
    float first = texelFetch(u_tables, ivec2(0, row), 0).x;
    return texelFetch(u_tables, ivec2(1 + int(m_round(n - first)), row), 0).xy;
}

// Antiderivative of a function: each row has its start and the cells for each unit, and
// then its value and its slope between cells
float m_primitive(int row, float x) {
    vec2 head = texelFetch(u_tables, ivec2(0, row), 0).xy;
    float u = (x - head.x) * head.y;
    if (!(u >= 0.0 && u <= 4096.0)) return m_nan();
    int i = min(int(u), 4095);
    vec2 a = texelFetch(u_tables, ivec2(1 + i, row), 0).xy, b = texelFetch(u_tables, ivec2(2 + i, row), 0).xy;
    u -= float(i);
    return a.x + u * u * (3.0 - 2.0 * u) * (b.x - a.x) + u * (1.0 - u) * ((1.0 - u) * a.y - u * b.y) / head.y;
}

// Elliptic integrals: the same methods as in the processor, until 7 digits
float m_carlsonF(vec3 v) {
    if (min(v.x, min(v.y, v.z)) < 0.0) return m_nan();
    for (int i = 0; i < 6; i++) { vec3 s = sqrt(v); v = 0.25 * (v + dot(s, s.yzx)); }
    float a = (v.x + v.y + v.z) / 3.0;
    vec3 d = 1.0 - v / a;
    float e2 = d.x * d.y - d.z * d.z, e3 = d.x * d.y * d.z;
    return (1.0 - e2 / 10.0 + e3 / 14.0 + e2 * e2 / 24.0) / sqrt(a);
}
float m_carlsonC(float e) {                 // R_C(1, 1 + e)
    if (abs(e) < 0.01) return 1.0 - e / 3.0 + e * e / 5.0 - e * e * e / 7.0;
    float d = sqrt(abs(e));
    return e > 0.0 ? atan(d) / d : log((1.0 + d) / sqrt(1.0 + e)) / d;
}
float m_carlsonJ(vec3 v, float p) {
    if (min(v.x, min(v.y, v.z)) < 0.0 || p <= 0.0) return m_nan();
    float scale = 1.0, sum = 0.0;
    for (int i = 0; i < 6; i++) {
        vec3 s = sqrt(v), q = sqrt(p) + s;
        float d = q.x * q.y * q.z, l = dot(s, s.yzx);
        vec3 e = p - v;
        sum += scale / d * m_carlsonC(e.x / d * e.y / d * e.z);
        v = 0.25 * (v + l); p = 0.25 * (p + l); scale *= 0.25;
    }
    float a = (v.x + v.y + v.z + 2.0 * p) / 5.0, P = 1.0 - p / a;
    vec3 d = 1.0 - v / a;
    float e2 = dot(d, d.yzx) - 3.0 * P * P, e3 = d.x * d.y * d.z + 2.0 * e2 * P + 4.0 * P * P * P;
    return scale / (a * sqrt(a)) * (1.0 - 3.0 * e2 / 14.0 + e3 / 6.0 + 9.0 * e2 * e2 / 88.0) + 6.0 * sum;
}
vec2 m_complete(float k) {                  // K and E, with the arithmetic-geometric mean
    if (abs(k) > 1.0) return vec2(m_nan());
    if (abs(k) == 1.0) return vec2(m_nan(), 1.0);
    float a = 1.0, b = sqrt((1.0 - k) * (1.0 + k)), power = 0.5, sum = 0.5 * k * k;
    for (int i = 0; i < 5; i++) {
        float c = 0.5 * (a - b), next = 0.5 * (a + b);
        b = sqrt(a * b); a = next; power *= 2.0; sum += power * c * c;
    }
    float K = 1.570796327 / a;
    return vec2(K, K * (1.0 - sum));
}
float m_ellipK(float k) { return m_complete(k).x; }
float m_ellipE(float k) { return m_complete(k).y; }
float m_ellipPi(float n, float k) {
    if (n >= 1.0 || abs(k) >= 1.0) return m_nan();
    return m_complete(k).x + n / 3.0 * m_carlsonJ(vec3(0.0, (1.0 - k) * (1.0 + k), 1.0), 1.0 - n);
}
float m_ellipF(float phi, float k) {
    float turns = floor(phi / 3.141592654 + 0.5), s = sin(phi), c = cos(phi);
    if (mod(turns, 2.0) != 0.0) s = -s;
    float r = s * m_carlsonF(vec3(c * c, (1.0 - k * s) * (1.0 + k * s), 1.0));
    return turns == 0.0 ? r : r + 2.0 * turns * m_complete(k).x;
}
float m_lambertw(float k, float x) {
    float s = 2.718281828 * x + 1.0;
    if (s < 0.0 || (k < 0.0 && x >= 0.0)) return m_nan();
    float w = k < 0.0 ? (x > -0.25 ? log(-x) - log(-log(-x)) : -1.0 - sqrt(2.0 * s)) : x < 0.0 ? -1.0 + sqrt(2.0 * s) : x < 3.0 ? log(1.0 + x) * 0.8 : log(x) - log(log(x));
    for (int i = 0; i < 5; i++) { float e = exp(w), f = w * e - x, d = e * (w + 1.0); if (abs(d) < 1e-6) break; w -= f / (d - (w + 2.0) * f / (2.0 * w + 2.0)); }
    return w;
}
float m_lambertw(float x) { return m_lambertw(0.0, x); }
float m_ellipE(float phi, float k) {
    float turns = floor(phi / 3.141592654 + 0.5), s = sin(phi), c = cos(phi);
    if (mod(turns, 2.0) != 0.0) s = -s;
    vec3 v = vec3(c * c, (1.0 - k * s) * (1.0 + k * s), 1.0);
    float r = s * m_carlsonF(v) - k * k * s * s * s / 3.0 * m_carlsonJ(v, 1.0);
    return turns == 0.0 ? r : r + 2.0 * turns * m_complete(k).y;
}
float m_legendre(float n, float x) {        // the polynomials use the recurrence that gives each one from the two before it
    float a = 1.0, b = x;
    if (n < 0.0 || n != floor(n)) return m_nan();
    if (n == 0.0) return 1.0;
    for (float k = 1.0; k < n; k++) { float c = ((2.0 * k + 1.0) * x * b - k * a) / (k + 1.0); a = b; b = c; }
    return b;
}
float m_hermite(float n, float x) {
    float a = 1.0, b = 2.0 * x;
    if (n < 0.0 || n != floor(n)) return m_nan();
    if (n == 0.0) return 1.0;
    for (float k = 1.0; k < n; k++) { float c = 2.0 * x * b - 2.0 * k * a; a = b; b = c; }
    return b;
}
float m_laguerre(float n, float x) {
    float a = 1.0, b = 1.0 - x;
    if (n < 0.0 || n != floor(n)) return m_nan();
    if (n == 0.0) return 1.0;
    for (float k = 1.0; k < n; k++) { float c = ((2.0 * k + 1.0 - x) * b - k * a) / (k + 1.0); a = b; b = c; }
    return b;
}
float m_chebyshev(float n, float x) {
    float a = 1.0, b = x;
    if (n < 0.0 || n != floor(n)) return m_nan();
    if (n == 0.0) return 1.0;
    for (float k = 1.0; k < n; k++) { float c = 2.0 * x * b - a; a = b; b = c; }
    return b;
}
float m_sinc(float a) { a *= 3.141592654; return abs(a) < 1e-3 ? 1.0 - a * a / 6.0 : sin(a) / a; }
float m_rect(float a) { return abs(a) < 0.5 ? 1.0 : 0.0; }
float m_dirac(float a) { return 0.0; }
float m_kronecker(float a) { return abs(a) < 1e-6 ? 1.0 : 0.0; }
float m_step(float a) { return a > 0.0 ? 1.0 : 0.0; }
float m_erf(float a) {                      // Numerical Recipes, error below 1.2e-7
    float t = 1.0 / (1.0 + 0.5 * abs(a));
    float r = 1.0 - t * exp(-a * a - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 +
              t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))));
    return a >= 0.0 ? r : -r;
}

float m_erfcx(float a) {
    float t = 1.0 / (1.0 + 0.5 * abs(a));
    float r = t * exp(-1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 +
              t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))));
    return a >= 0.0 ? r : 2.0 * exp(a * a) - r;
}
float m_erfi(float a) {
    if (abs(a) > 9.0) return m_nan();
    float term = a, sum = a;
    for (int k = 1; k < 260; k++) { term *= a * a / float(k); sum += term / float(2 * k + 1); if (abs(term) < 1e-7 * abs(sum)) break; }
    return sum * 1.128379167;
}
vec2 m_SiCi(float a) {                      // the same methods as in the processor
    float t = abs(a);
    vec2 r;
    if (t > 2.0) {
        vec2 b = vec2(1.0, t), c = vec2(1e15, 0.0), d = vec2(b.x, -b.y) / dot(b, b), h = d;
        for (int i = 1; i < 60; i++) {
            float k = -float(i * i);
            b.x += 2.0;
            vec2 q = k * d + b; d = vec2(q.x, -q.y) / dot(q, q);
            c = b + k * vec2(c.x, -c.y) / dot(c, c);
            vec2 s = vec2(c.x * d.x - c.y * d.y, c.x * d.y + c.y * d.x);
            h = vec2(h.x * s.x - h.y * s.y, h.x * s.y + h.y * s.x);
            if (abs(s.x - 1.0) + abs(s.y) < 3e-7) break;
        }
        vec2 e = vec2(cos(t), -sin(t));
        r = vec2(1.570796327 + h.x * e.y + h.y * e.x, -(h.x * e.x - h.y * e.y));
    } else {
        float term = t;
        r = vec2(t, t > 0.0 ? log(t) + 0.577215665 : m_nan());
        for (int k = 2; k < 14; k++) { term *= t / float(k); float s = (k / 2) % 2 == 1 ? -term / float(k) : term / float(k); if (k % 2 == 1) r.x += s; else r.y += s; }
    }
    return vec2(a < 0.0 ? -r.x : r.x, r.y);
}
float m_Si(float a) { return m_SiCi(a).x; }
float m_Ci(float a) { return a < 0.0 ? m_nan() : m_SiCi(a).y; }
float m_Ei(float x) {
    if (x == 0.0) return m_nan();
    if (x < -1.0) {
        float b = 1.0 - x, c = 1e15, d = 1.0 / b, h = d;
        for (int i = 1; i < 60; i++) { float a = -float(i * i); b += 2.0; d = 1.0 / (a * d + b); c = b + a / c; h *= c * d; if (abs(c * d - 1.0) < 3e-7) break; }
        return -h * exp(x);
    }
    if (x > 85.0) return m_nan();
    float sum = 0.0, term = 1.0;
    if (x < 18.0) { for (int k = 1; k < 80; k++) { term *= x / float(k); sum += term / float(k); if (abs(term) < 1e-7 * abs(sum)) break; } return 0.577215665 + log(abs(x)) + sum; }
    sum = 1.0;
    for (int k = 1; k < 18; k++) { term *= float(k) / x; sum += term; }
    return exp(x) / x * sum;
}

// Points and weights of Gauss-Legendre for the integrals
const float G_X[5] = float[5](-0.906179846, -0.538469310, 0.0, 0.538469310, 0.906179846);
const float G_W[5] = float[5](0.236926885, 0.478628670, 0.568888889, 0.478628670, 0.236926885);
)";

// Only the functions that the code uses, because the driver takes time to read them
std::string glslLibrary(const std::string& code) {
    struct Piece { std::string name, text; bool used = false; };
    static const std::vector<Piece> library = [] {
        std::vector<Piece> pieces;
        std::string text = GLSL_LIBRARY;
        for (size_t start = 0; start < text.size();) {
            size_t end = text.find('\n', start);
            end = end == std::string::npos ? text.size() : end + 1;
            const std::string line = text.substr(start, end - start);
            start = end;
            const bool begins = isLetter(line[0]);       // the rest of a function has spaces or a brace
            if (!begins) { if (!pieces.empty()) pieces.back().text += line; continue; }
            size_t last = line.find_first_of("([;=");    // the name is before it
            if (line.compare(0, 5, "const") == 0) last = line.find('[');
            const size_t first = line.find_last_of(' ', last) + 1;
            pieces.push_back({line.substr(first, last - first), line});
        }
        return pieces;
    }();
    std::vector<Piece> pieces = library;
    std::vector<std::string> pending{code + " m_bad m_isnan m_nan"};
    while (!pending.empty()) {
        const std::string text = pending.back();
        pending.pop_back();
        std::set<std::string> words;
        for (size_t i = 0; i < text.size();) {
            size_t j = i;
            while (j < text.size() && (isLetter(text[j]) || isDigit(text[j]) || text[j] == '_')) j++;
            if (j > i) words.insert(text.substr(i, j - i));
            i = std::max(j, i + 1);
        }
        for (Piece& p : pieces) if (!p.used && words.count(p.name)) { p.used = true; pending.push_back(p.text); }
    }
    std::string out;
    for (const Piece& p : pieces) if (p.used) out += p.text;
    return out;
}
