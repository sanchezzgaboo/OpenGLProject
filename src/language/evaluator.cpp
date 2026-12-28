// The value of an expression, with the processor and 64 bits. The tree becomes a list of steps where the names are positions, so an
// integral can calculate thousands of points quickly. Integrals, limits, sums without an end and transforms are done here with numbers
#include "language/builtins.h"
#include "algebra/facts.h"
#include "algebra/limit.h"
#include "algebra/sums.h"
#include "language/tape.h"
#include "language/units.h"
#include "numeric/matrices.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <mutex>
#include <queue>
#include <sstream>

using namespace language;

namespace {


Complex toComplex(const Value& v) { return {v.re, v.im + 0.0}; }
Value fromComplex(const Complex& c) { return {c.real(), c.imag()}; }

// The real number, also when a complex calculation gave a real result
double onlyReal(const Value& v, const std::string& error) {
    if (v.complex && std::fabs(v.im) > 1e-12 * std::fabs(v.re)) throw ExpressionError(error);
    return v.re;
}

Value power(const Value& a, const Value& b) {
    if (!a.complex && !b.complex) {
        const double r = std::pow(a.re, b.re);
        if (!std::isnan(r) || std::isnan(a.re) || std::isnan(b.re)) return r;
        const double size = std::pow(-a.re, b.re);      // (-1)^0.5 = j
        const double quarter = std::fmod(b.re, 2) * 2;  // exact for square roots
        if (quarter == std::floor(quarter)) return Value(0, std::fabs(quarter) == 1 ? size * quarter : -size * quarter / 3);
        return Value(size * std::cos(PI * b.re), size * std::sin(PI * b.re));
    }
    if (!b.complex && isInteger(b.re) && std::fabs(b.re) <= 64) {   // exact: i^2 = -1
        Complex r = 1;
        for (int i = 0; i < (int)std::fabs(b.re); i++) r *= toComplex(a);
        return fromComplex(b.re < 0 ? 1.0 / r : r);
    }
    if (a.re == E && a.im == 0) return fromComplex(std::exp(toComplex(b)));
    if (a.re == 0 && a.im == 0) return Value(b.re == 0 && b.im == 0 ? 1 : 0, 0);
    return fromComplex(std::exp(toComplex(b) * logarithm(toComplex(a))));
}

Value arithmetic(char op, const Value& a, const Value& b) {
    const bool complex = a.complex || b.complex;
    switch (op) {
    case '+': return complex ? Value(a.re + b.re, a.im + b.im) : Value(a.re + b.re);
    case '-': return complex ? Value(a.re - b.re, a.im - b.im) : Value(a.re - b.re);
    case '*': return complex ? Value(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re) : Value(a.re * b.re);
    case '/':
        if (!complex) return a.re / b.re;
        if (!b.complex) return {a.re / b.re, a.im / b.re};
        return fromComplex(toComplex(a) / toComplex(b));
    default: return power(a, b);
    }
}

// Text that is equal only for equal expressions
void describe(const NodePtr& n, std::string& out) {
    char value[40];
    std::snprintf(value, sizeof value, "%d%c%.17g", (int)n->type, n->op ? n->op : ' ', n->value);
    out += value + n->name + "(";
    for (const NodePtr& a : n->args) { describe(a, out); out += ','; }
    out += ')';
}

// The description, and the ones of the functions and constants that it uses. locals: names with other values
std::string content(const NodePtr& n, const Values& constants, const Functions& functions, const std::set<std::string>& locals) {
    std::string text;
    describe(n, text);
    std::set<std::string> names, called;
    std::vector<NodePtr> pending{n};
    auto addConstants = [&](const NodePtr& body, const std::set<std::string>& without) {
        std::set<std::string> v;
        collectVariables(body, v);
        for (const std::string& name : v) if (!without.count(name)) names.insert(name);
    };
    addConstants(n, locals);
    while (!pending.empty()) {
        std::set<std::string> used;
        collectFunctions(pending.back(), used);
        pending.pop_back();
        for (const std::string& name : used) {
            const auto f = functions.find(name);
            if (f == functions.end() || !f->second.body || !called.insert(name).second) continue;
            text += ";" + name;
            for (const std::string& p : f->second.params) text += "," + p;
            text += "=";
            describe(f->second.body, text);
            addConstants(f->second.body, {f->second.params.begin(), f->second.params.end()});
            pending.push_back(f->second.body);
        }
    }
    for (const std::string& name : names) {
        const auto it = constants.find(name);
        char value[80] = "";
        if (it != constants.end()) std::snprintf(value, sizeof value, "%.17g %.17g %d", it->second.re, it->second.im, it->second.complex);
        text += ";" + name + "=" + value;
    }
    return text;
}

// Integrals already calculated, and the fast version of what is inside
struct Remembered {
    std::mutex mutex;                          // several threads calculate coefficients
    std::map<std::vector<double>, Value> values;
    std::shared_ptr<const Tape> tape;
    // Integrals inside of others: all of them at the same time. The limits have the names of the ones outside
    struct Nested { std::vector<std::shared_ptr<const Tape>> limits; std::shared_ptr<const Tape> body; size_t dimensions = 0; };
    std::shared_ptr<const Nested> nested;
    // The coefficients of a series: g(t) times a sine, a cosine or e^(ju), whose phase u = w t + p has the index and g does not.
    // g is calculated only once for all of them
    struct Coefficients {
        std::shared_ptr<const Tape> function, phase;
        char wave = 0;                         // s, c or e
        struct Samples { double fastest = 0; bool good = false; struct Panel { double middle, half; size_t first; }; std::vector<Panel> panels; std::vector<std::complex<double>> values; };
        std::map<std::vector<double>, std::shared_ptr<const Samples>> samples;       // by the limits and the other letters
        std::vector<size_t> others;            // positions of these letters in locals
    };
    std::shared_ptr<Coefficients> coefficients;
    bool compiled = false;
};

// Calculates with the processor. The names are replaced by positions first, because
// a Fourier coefficient evaluates the same expression thousands of times.
class Evaluator {
    static bool isInfinite(const NodePtr& n) { return n->type == Node::Type::Negate ? isInfinite(n->args[0]) : n->type == Node::Type::Number && std::isinf(n->value); }
    static void collectWaves(const NodePtr& n, const std::string& name, const Functions& functions, std::vector<NodePtr>& out, int depth) {
        if (out.size() > 20 || depth > 20 || n->type == Node::Type::Loop) return;
        if (n->type == Node::Type::UserCall) {
            const auto f = functions.find(n->name);
            if (f == functions.end() || !f->second.body || f->second.params.size() != n->args.size()) return;
            std::map<std::string, NodePtr> values;
            for (size_t i = 0; i < n->args.size(); i++) values[f->second.params[i]] = n->args[i];
            collectWaves(renamed(f->second.body, values), name, functions, out, depth + 1);
            return;
        }
        if (n->type == Node::Type::Call && (n->name == "sin" || n->name == "cos") && hasVariable(n->args[0], name)) out.push_back(n->args[0]);
        else if (n->type == Node::Type::Call && n->name == "sinc" && hasVariable(n->args[0], name)) out.push_back(binary('*', number(PI), n->args[0]));
        else if (n->type == Node::Type::Call && n->name.compare(0, 6, "bessel") == 0 && hasVariable(n->args[1], name)) out.push_back(n->args[1]);
        else if (((n->type == Node::Type::Binary && n->op == '^') || (n->type == Node::Type::Call && n->name == "exp")) && hasVariable(n->args.back(), name))
            out.push_back(makeCall(findBuiltin("im"), {n->args.back()}));
        for (const NodePtr& a : n->args) collectWaves(a, name, functions, out, depth);
    }

public:
    Evaluator(const Values& constants, const Functions& functions) : constants_(constants), functions_(functions), stack_(1000) {}

    // index: name with a value from outside, or empty
    Value eval(const NodePtr& n, const std::string& index = "", double value = 0) {
        return eval(n, index.empty() ? std::vector<std::string>() : std::vector<std::string>{index}, &value);
    }
    Value eval(const NodePtr& n, const std::vector<std::string>& names, const double* values) {
        std::string all;
        for (const std::string& name : names) all += name + ",";
        Scope& scope = roots_[{n.get(), all}];
        if (!scope.body) {
            scope.names = names;
            scope.size = names.size();
            scope.body = compile(n, scope);
        }
        std::copy(values, values + names.size(), stack_.begin());
        size_ = scope.size;
        return run(*scope.body, stack_.data());
    }

    double limit(const NodePtr& n) {
        return onlyReal(eval(n), LIMITS_ERROR);
    }

private:
    struct Scope;
    struct Step {
        Node::Type type = Node::Type::Number;
        char op = 0;
        int builtin = -1;
        size_t slot = 0;                       // Variable, and the index of a Loop
        Value value;                           // Number
        std::vector<std::unique_ptr<Step>> args;
        Scope* function = nullptr;             // UserCall
        NodePtr node;                          // integral
        std::vector<size_t> locals;            // integral: names that change its value
        std::vector<std::string> names;        // of a sum: the ones around, and its index
        std::shared_ptr<Remembered> known;     // integral
        std::vector<std::unique_ptr<Step>> waves;   // integral: what is inside of its sines, to know how fast they change
    };
    using StepPtr = std::unique_ptr<Step>;
    struct Scope {                             // a function, with the positions of its names
        std::vector<std::string> names;        // the ones visible at this point
        size_t size = 0;
        StepPtr body;
    };

    const Values& constants_;
    const Functions& functions_;
    std::vector<Value> stack_;
    size_t size_ = 0;
    unsigned steps_ = 0;
    struct Solved { std::string name; std::vector<Value> cells, result; };
    Solved solved_[4];                     // the last matrices
    unsigned solvedNext_ = 0;
    bool reported_ = false;                // the progress
    std::map<std::pair<const Node*, std::string>, Scope> roots_;
    std::map<std::string, Scope> compiled_;

    StepPtr compile(const NodePtr& n, Scope& scope) {
        auto s = std::make_unique<Step>();
        s->type = n->type; s->op = n->op; s->builtin = n->builtin; s->value = n->value;
        switch (n->type) {
        case Node::Type::Number: return s;
        case Node::Type::Imaginary: s->type = Node::Type::Number; s->value = {0, 1}; return s;
        case Node::Type::Variable: {
            for (size_t i = scope.names.size(); i-- > 0;)
                if (scope.names[i] == n->name) { s->slot = i; return s; }
            const auto it = constants_.find(n->name);
            s->type = Node::Type::Number;
            s->value = it == constants_.end() ? Value(NOT_A_NUMBER) : it->second;
            return s;
        }
        case Node::Type::Matrix: case Node::Type::Operation: case Node::Type::Reference: throw ExpressionError("A vector or a matrix cannot be used here");
        case Node::Type::Theorem: return compile(n->args[0], scope);
        case Node::Type::Derivative: case Node::Type::Antiderivative: case Node::Type::Transform: throw ExpressionError("A derivative or an integral of another line has an error");
        case Node::Type::Loop:
            if (n->op == 'L') throw ExpressionError(STEM_ERROR);
            s->args.push_back(compile(n->args[0], scope));
            s->args.push_back(compile(n->args[1], scope));
            if (n->op == 'S') remember(n, scope, *s);
            s->slot = scope.names.size();
            if (n->op != 'S') { s->node = n; s->names = scope.names; }
            scope.names.push_back(n->name);
            scope.size = std::max(scope.size, scope.names.size());
            s->args.push_back(compile(n->args[2], scope));
            if (n->op == 'S' && (isInfinite(n->args[0]) || isInfinite(n->args[1]))) {
                std::vector<NodePtr> waves;
                collectWaves(n->args[2], n->name, functions_, waves, 0);
                for (const NodePtr& w : waves) s->waves.push_back(compile(w, scope));
            }
            scope.names.pop_back();
            if (n->args.size() > 3) s->args.push_back(compile(n->args[3], scope));
            return s;
        case Node::Type::UserCall: {
            const auto f = functions_.find(n->name);
            if (f == functions_.end() || !f->second.body || f->second.params.size() != n->args.size()) {
                s->type = Node::Type::Number; s->value = NOT_A_NUMBER;
                return s;
            }
            const auto [it, isNew] = compiled_.try_emplace(n->name);
            s->function = &it->second;
            if (isNew) {
                it->second.names = f->second.params;
                it->second.size = f->second.params.size();
                it->second.body = compile(f->second.body, it->second);
            }
            break;
        }
        case Node::Type::Numeric: s->node = n; break;
        case Node::Type::Binary:
            if (n->op == '^' && n->args[0]->type == Node::Type::Number && n->args[0]->value == E) {
                s->type = Node::Type::Call; s->builtin = indexOf(findBuiltin("exp"));
                s->args.push_back(compile(n->args[1], scope));
                break;
            }
            break;
        default: break;
        }
        if (s->args.empty()) for (const NodePtr& a : n->args) s->args.push_back(compile(a, scope));
        // An operation between constants is done only once
        const bool constant = std::all_of(s->args.begin(), s->args.end(), [](const StepPtr& a) { return a->type == Node::Type::Number; });
        if (constant && s->type != Node::Type::UserCall) {
            s->value = run(*s, stack_.data());
            s->type = Node::Type::Number;
            s->args.clear();
        }
        return s;
    }

    Value run(const Step& s, Value* base) {
        if ((++steps_ & 1023) == 0) Background::spend(1024);
        switch (s.type) {
        case Node::Type::Variable: return base[s.slot];
        case Node::Type::Negate: {
            const Value a = run(*s.args[0], base);
            return a.complex ? Value(-a.re, -a.im) : Value(-a.re);
        }
        case Node::Type::Binary: {
            const Value a = run(*s.args[0], base);
            return arithmetic(s.op, a, run(*s.args[1], base));
        }
        case Node::Type::Call: {
            const Builtin& b = builtinAt(s.builtin);
            const Value a = run(*s.args[0], base);
            if (s.args.size() == 2) {
                const Value second = run(*s.args[1], base);
                const std::string error = b.name + std::string(" does not accept complex numbers");
                if (std::strcmp(b.name, "log") == 0) {
                    const Complex r = logarithm(toComplex(a)) / logarithm(toComplex(second));
                    return !a.complex && !second.complex && a.re >= 0 && second.re >= 0 ? twoValues(b.name, a.re, second.re) : fromComplex(r);
                }
                return twoValues(b.name, onlyReal(a, error), onlyReal(second, error));
            }
            if (!a.complex) {
                const double r = b.real(a.re);
                if (!std::isnan(r) || std::isnan(a.re) || !b.complex) return r;   // sqrt(-1) continues
            }
            if (!b.complex) return b.real(onlyReal(a, b.name + std::string(" does not accept complex numbers")));
            const Complex r = b.complex(toComplex(a));
            return b.realResult ? Value(r.real()) : fromComplex(r);
        }
        case Node::Type::UserCall: {
            // The names of the function go after the ones of the function that calls it
            const size_t before = size_;
            Value* const inner = base + before;
            if (inner + s.function->size + 1 > stack_.data() + stack_.size()) return NOT_A_NUMBER;
            Value values[8];
            if (s.args.size() > 8) throw ExpressionError("This function has too many variables");
            for (size_t i = 0; i < s.args.size(); i++) values[i] = run(*s.args[i], base);
            std::copy(values, values + s.args.size(), inner);
            size_ = s.function->size;
            const Value v = run(*s.function->body, inner);
            size_ = before;
            return v;
        }
        case Node::Type::Loop: return s.op == 'S' ? integral(s, base) : s.op == 'T' ? talbot(s, base) : s.op == 'R' ? residue(s, base) : std::strchr("bpm", s.op) ? approach(s, base) : sum(s, base);
        case Node::Type::Compare: {
            const Value a = run(*s.args[0], base), b = run(*s.args[1], base);
            if (s.op == '&') return a.re != 0 && b.re != 0;
            if ((a.complex && a.im != 0) || (b.complex && b.im != 0)) return 0;
            switch (s.op) {
            case '<': return a.re < b.re;
            case '>': return a.re > b.re;
            case 'L': return a.re <= b.re;
            case 'G': return a.re >= b.re;
            default: return a.re == b.re;
            }
        }
        case Node::Type::Choose: return run(*s.args[run(*s.args[0], base).re != 0 ? 1 : 2], base);
        case Node::Type::Numeric: return cell(s, base);
        default: return s.value;
        }
    }

    // One number of the result of an operation with a matrix. The next ones usually ask for the same matrix
    Value cell(const Step& s, Value* base) {
        std::vector<Value> cells(s.args.size());
        for (size_t i = 0; i < cells.size(); i++) cells[i] = run(*s.args[i], base);
        const auto same = [](const Value& a, const Value& b) { return std::memcmp(&a.re, &b.re, sizeof a.re) == 0 && std::memcmp(&a.im, &b.im, sizeof a.im) == 0; };
        for (Solved& known : solved_) if (known.name == s.node->name && known.cells.size() == cells.size() && std::equal(cells.begin(), cells.end(), known.cells.begin(), same)) return known.result[(size_t)s.node->value];
        std::istringstream words(s.node->name);
        std::string operation;
        int rows = 1;
        double extra = 0;
        words >> operation >> rows >> extra;
        Background::spend((long)(cells.size() * rows + 100));
        Solved& next = solved_[solvedNext_++ % 4];
        next = {s.node->name, cells, calculate(operation, {rows, (int)cells.size() / rows, cells}, extra).cells};
        return next.result[(size_t)s.node->value];
    }

    double limit(const Step& s, Value* base) {
        return onlyReal(run(s, base), LIMITS_ERROR);
    }

    // A limit without a formula. See limit.h
    Value approach(const Step& s, Value* base) {
        const double place = limit(*s.args[0], base);
        const auto side = [&](double sign) {
            return limitNumber([&](double h) { Background::spend(64); base[s.slot] = std::isinf(place) ? (place > 0 ? h : -h) : place + sign * h; return run(*s.args[2], base); }, std::isinf(place));
        };
        const NumberLimit a = side(s.op == 'm' ? -1 : 1);
        if (a.error > 1e-5) return NOT_A_NUMBER;
        if (s.op != 'b' || std::isinf(place)) return a.value;
        const NumberLimit b = side(-1);
        if (b.error > 1e-5) return NOT_A_NUMBER;
        const double size = std::max(1e-3, std::hypot(a.value.re, a.value.im));
        return a.value.re == b.value.re || std::hypot(a.value.re - b.value.re, a.value.im - b.value.im) < 1e-4 * size ? a.value : NOT_A_NUMBER;
    }
    // One without an end. See sums.h
    Value endless(const Step& s, Value* base, double first, double last) {
        const bool product = s.op == '*';
        const auto from = [&](double start, double step) { const NumberSum r = sumNumber([&](double k) { Background::spend(16); base[s.slot] = start + step * k; return run(*s.args[2], base); }, 0, product); return r.state > 0 && r.error > 1e-5 ? Value(NOT_A_NUMBER) : r.value; };
        if (std::isinf(first) && std::isinf(last)) {
            const Value a = from(0, 1), b = from(-1, -1);
            return arithmetic(s.op, a, b);
        }
        return std::isinf(last) ? from(first, 1) : from(last, -1);
    }

    Value sum(const Step& s, Value* base) {
        const double first = std::floor(limit(*s.args[0], base) + 0.5), last = std::floor(limit(*s.args[1], base) + 0.5);
        if (std::isnan(first) || std::isnan(last)) return NOT_A_NUMBER;
        if ((std::isinf(last) && last > 0 && first < last) || (std::isinf(first) && first < 0 && first < last)) return endless(s, base, first, last);
        if (std::isinf(first) || std::isinf(last)) return s.op == '+' ? 0 : 1;
        if (last - first >= 1e10) throw ExpressionError("This sum has too many terms");
        if (last - first >= 3000) { Value total; if (longSum(s, base, first, last - first + 1, total)) return total; }
        Value total = s.op == '+' ? 0 : 1;
        const bool reports = !reported_ && last - first >= 3000;      // the progress of the sum outside, not of the ones inside
        reported_ = reported_ || reports;
        for (double k = first; k <= last; k++) {
            base[s.slot] = k;
            total = arithmetic(s.op, total, run(*s.args[2], base));
            if (reports && std::fmod(k, 16) == 0) Background::progress((k - first) / (last - first));
        }
        if (reports) reported_ = false;
        return total;
    }

    // Many terms together, in blocks and with all the cores. False when some of them needs the normal way
    bool longSum(const Step& s, Value* base, double first, double count, Value& total) {
        std::vector<std::string> inputs;
        std::vector<double> around;
        std::set<std::string> own;
        collectVariables(s.node->args[2], own);
        for (size_t i = 0; i < s.names.size(); i++) {
            // A name can be repeated, and the last one is the valid one
            if (!own.count(s.names[i]) || s.names[i] == s.node->name || std::find(s.names.begin() + i + 1, s.names.end(), s.names[i]) != s.names.end()) continue;
            if (base[i].complex) return false;
            inputs.push_back(s.names[i]); around.push_back(base[i].re);
        }
        inputs.push_back(s.node->name);
        const std::shared_ptr<const Tape> tape = Tape::build(s.node->args[2], constants_, functions_, inputs);
        if (!tape) return false;
        const bool product = s.op == '*';
        const double blocks = std::ceil(count / Tape::BLOCK);
        const int parts = (int)std::clamp(blocks / 8, 1.0, 1024.0);
        std::vector<Complex> results(parts, product ? 1.0 : 0.0);
        std::atomic<bool> good{true};
        std::atomic<int> finished{0};
        parallelFor(parts, [&](int p) {
            std::vector<double> places(inputs.size() * Tape::BLOCK);
            std::vector<const double*> pointers;
            for (size_t i = 0; i < inputs.size(); i++) {
                pointers.push_back(&places[i * Tape::BLOCK]);
                if (i < around.size()) std::fill_n(&places[i * Tape::BLOCK], Tape::BLOCK, around[i]);
            }
            double* const index = &places[around.size() * Tape::BLOCK];
            double re[Tape::BLOCK], im[Tape::BLOCK] = {};
            const double to = std::floor(blocks * (p + 1) / parts);
            for (double b = std::floor(blocks * p / parts); b < to && good; b++) {
                Background::spend((long)tape->size() * Tape::BLOCK / 16);
                const int n = (int)std::min((double)Tape::BLOCK, count - b * Tape::BLOCK);
                for (int k = 0; k < n; k++) index[k] = first + b * Tape::BLOCK + k;
                if (!tape->run(pointers.data(), n, re, im)) { good = false; return; }
                double a = 0, c = 0;
                if (product) for (int k = 0; k < n; k++) results[p] *= Complex(re[k], im[k]);
                else { for (int k = 0; k < n; k++) { a += re[k]; c += im[k]; } results[p] += Complex(a, c); }
            }
            if (!reported_) Background::progress((double)++finished / parts);
        });
        if (!good) return false;
        Complex all = product ? 1.0 : 0.0;
        for (const Complex& r : results) if (product) all *= r; else all += r;
        total = tape->complex() ? Value(all.real(), all.imag()) : Value(all.real());
        return true;
    }

    std::shared_ptr<const Remembered::Nested> nestedOf(const NodePtr& n, std::vector<std::string> inputs) {
        auto all = std::make_shared<Remembered::Nested>();
        const Node* in = n.get();
        all->dimensions = 1;
        while (in->args[2]->type == Node::Type::Loop && in->args[2]->op == 'S' && in->args[2]->args.size() == 3) {
            in = in->args[2].get();
            if (++all->dimensions > 3 || std::count(inputs.begin(), inputs.end(), in->name)) return nullptr;
            for (const int i : {0, 1}) {
                all->limits.push_back(Tape::build(in->args[i], constants_, functions_, inputs));
                if (!all->limits.back() || all->limits.back()->complex()) return nullptr;
            }
            inputs.push_back(in->name);
        }
        if (all->dimensions < 2) return nullptr;
        all->body = Tape::build(in->args[2], constants_, functions_, inputs);
        return all->body && !all->body->complex() && !all->body->jumps() && !all->body->usesFormulas() ? all : nullptr;
    }

    // Gauss-Legendre in all the directions. Two rules must agree in 11 digits, and if not the adaptive one does it
    bool several(const Step& s, double from, double to, Value* base, Value& result) {
        const Remembered::Nested& nested = *s.known->nested;
        for (const size_t slot : s.locals) if (base[slot].complex) return false;
        const auto rule = [](int n) {
            std::vector<std::pair<double, double>> out(n);         // Newton on the polynomial of Legendre
            for (int i = 0; i < n; i++) {
                double x = std::cos(PI * (i + 0.75) / (n + 0.5)), d = 1;
                for (int step = 0; step < 8; step++) {
                    double p = 1, before = 0;
                    for (int k = 0; k < n; k++) { const double next = ((2 * k + 1) * x * p - k * before) / (k + 1); before = p; p = next; }
                    d = n * (x * p - before) / (x * x - 1);
                    x -= p / d;
                }
                out[i] = {x, 2 / ((1 - x * x) * d * d)};
            }
            return out;
        };
        const size_t known = s.locals.size();
        double size = 0;
        const auto sum = [&](int n, double& total) {
            const auto points = rule(n);
            std::vector<std::vector<double>> columns(known + 1);
            std::vector<double> weights;
            for (const auto& [x, w] : points) { columns[known].push_back(from + (to - from) * (x + 1) / 2); weights.push_back(w * (to - from) / 2); }
            const auto run = [&](const Tape& tape, size_t inputs, std::vector<double>& out) {
                const size_t count = weights.size();
                out.resize(count);
                for (size_t i = 0; i < known; i++) columns[i].assign(count, base[s.locals[i]].re);
                Background::spend((long)(tape.size() * count / 16) + 1);
                for (size_t at = 0; at < count; at += Tape::BLOCK) {
                    std::vector<const double*> places;
                    for (size_t i = 0; i < inputs; i++) places.push_back(columns[i].data() + at);
                    if (!tape.run(places.data(), (int)std::min<size_t>(Tape::BLOCK, count - at), out.data() + at, nullptr)) return false;
                }
                return true;
            };
            std::vector<double> low, high, values;
            for (size_t d = 1; d < nested.dimensions; d++) {
                if (!run(*nested.limits[2 * d - 2], known + d, low) || !run(*nested.limits[2 * d - 1], known + d, high)) return false;
                std::vector<std::vector<double>> next(known + d + 1);
                std::vector<double> newWeights;
                for (size_t k = 0; k < weights.size(); k++) {
                    if (!std::isfinite(low[k]) || !std::isfinite(high[k])) return false;
                    for (const auto& [x, w] : points) {
                        for (size_t i = known; i < known + d; i++) next[i].push_back(columns[i][k]);
                        next[known + d].push_back(low[k] + (high[k] - low[k]) * (x + 1) / 2);
                        newWeights.push_back(weights[k] * w * (high[k] - low[k]) / 2);
                    }
                }
                columns = std::move(next);
                weights = std::move(newWeights);
            }
            if (!run(*nested.body, known + nested.dimensions, values)) return false;
            total = size = 0;
            for (size_t k = 0; k < values.size(); k++) { total += weights[k] * values[k]; size += std::fabs(weights[k] * values[k]); }
            return std::isfinite(total) && size > 0;
        };
        double last = 0, now = 0;
        for (const int n : nested.dimensions == 2 ? std::vector<int>{12, 20, 40, 80} : std::vector<int>{9, 14, 22, 34}) {
            if (!sum(n, now)) return false;
            if (n > 9 && n != 12 && std::fabs(now - last) <= 1e-11 * size) { result = std::fabs(now) < 1e-14 * size ? 0.0 : now; return true; }
            last = now;
        }
        return false;
    }

    // The value of an integral depends on the local names that it uses, which are the key,
    // and on the constants and functions, which are in the description. So it is kept
    // between frames: moving N does not calculate the previous coefficients again.
    void remember(const NodePtr& n, const Scope& scope, Step& s) {
        static std::map<std::string, std::shared_ptr<Remembered>> all;
        static std::mutex mutex;
        std::set<std::string> own, locals;
        collectVariables(n, own);
        for (const std::string& name : own)
            for (size_t i = scope.names.size(); i-- > 0;)
                if (scope.names[i] == name) { s.locals.push_back(i); locals.insert(name); break; }
        std::string text = content(n, constants_, functions_, locals);
        for (const std::string& name : locals) text += ";local " + name;
        {
            std::lock_guard<std::mutex> lock(mutex);
            if (all.size() > 300) all.clear();
            std::shared_ptr<Remembered>& known = all[text];
            if (!known) known = std::make_shared<Remembered>();
            s.known = known;
        }
        std::lock_guard<std::mutex> lock(s.known->mutex);
        if (!s.known->compiled) {
            std::vector<std::string> inputs;
            for (const size_t slot : s.locals) inputs.push_back(scope.names[slot]);
            inputs.push_back(n->name);
            s.known->tape = Tape::build(n->args[2], constants_, functions_, inputs);
            if (!s.known->tape) s.known->nested = nestedOf(n, inputs);
            if (!isInfinite(n->args[0]) && !isInfinite(n->args[1])) s.known->coefficients = coefficientsOf(n, inputs);
            s.known->compiled = true;
        }
    }

    std::shared_ptr<Remembered::Coefficients> coefficientsOf(const NodePtr& n, const std::vector<std::string>& inputs) const {
        if (inputs.size() < 2) return nullptr;
        std::vector<NodePtr> factors;
        const std::function<void(const NodePtr&, bool)> split = [&](const NodePtr& f, bool below) {
            if (f->type == Node::Type::Binary && (f->op == '*' || f->op == '/')) { split(f->args[0], below); split(f->args[1], below != (f->op == '/')); }
            else if (f->type == Node::Type::Negate) { factors.push_back(makeNode(Node::Type::Number, "", {}, 0, -1)); split(f->args[0], below); }
            else factors.push_back(below ? makeNode(Node::Type::Binary, "", {makeNode(Node::Type::Number, "", {}, 0, 1), f}, '/') : f);
        };
        split(n->args[2], false);
        const auto letters = [&](const NodePtr& f) {
            std::set<std::string> all, out;
            collectVariables(f, all);
            for (size_t i = 0; i + 1 < inputs.size(); i++) if (all.count(inputs[i])) out.insert(inputs[i]);
            return out;
        };
        const auto out = std::make_shared<Remembered::Coefficients>();
        std::set<std::string> index;
        NodePtr phase, rest;
        for (const NodePtr& f : factors) {
            NodePtr inside;
            if (!phase && f->type == Node::Type::Call && (f->name == "sin" || f->name == "cos" || f->name == "exp")) inside = f->args[0];
            if (!phase && f->type == Node::Type::Binary && f->op == '^' && f->args[0]->type == Node::Type::Number && f->args[0]->value == E) inside = f->args[1];
            if (inside && !letters(inside).empty() && hasVariable(inside, n->name)) { phase = inside; index = letters(inside); out->wave = f->type == Node::Type::Call ? f->name[0] : 'e'; }
            else rest = rest ? makeNode(Node::Type::Binary, "", {rest, f}, '*') : f;
        }
        if (!phase || !rest) return nullptr;
        const std::set<std::string> fixed = letters(rest);
        for (const std::string& name : fixed) if (index.count(name)) return nullptr;
        for (size_t i = 0; i + 1 < inputs.size(); i++) if (fixed.count(inputs[i])) out->others.push_back(i);
        out->function = Tape::build(rest, constants_, functions_, inputs);
        out->phase = Tape::build(phase, constants_, functions_, inputs);
        return out->function && out->phase ? out : nullptr;
    }

    // Gauss with 16 points in each panel. A panel is divided until its polynomial also goes through the points of its halves,
    // so a corner only needs more points around it. The wave turns 16 radians or less in a panel, where the rule is exact
    bool coefficient(const Step& s, double from, double to, Value* base, Value& out) {
        Remembered::Coefficients& c = *s.known->coefficients;
        const size_t N = 16;
        struct Rule { double x[16], w[16], halves[32][16]; };
        static const Rule rule = [] {
            Rule r;
            const auto legendre = [](double x, double& slope) { double p = 1, q = x; for (int k = 1; k < 16; k++) { const double next = ((2 * k + 1) * x * q - k * p) / (k + 1); p = q; q = next; } slope = 16 * (x * q - p) / (x * x - 1); return q; };
            for (int i = 0; i < 16; i++) {
                double x = -std::cos(PI * (i + 0.75) / 16.5), slope = 1;
                for (int k = 0; k < 20; k++) x -= legendre(x, slope) / slope;
                legendre(x, slope);
                r.x[i] = x; r.w[i] = 2 / ((1 - x * x) * slope * slope);
            }
            for (int i = 0; i < 32; i++) for (int k = 0; k < 16; k++) {
                const double x = 0.5 * r.x[i % 16] + (i < 16 ? -0.5 : 0.5);
                double v = 1;
                for (int m = 0; m < 16; m++) if (m != k) v *= (x - r.x[m]) / (r.x[k] - r.x[m]);
                r.halves[i][k] = v;
            }
            return r;
        }();
        for (const size_t slot : s.locals) if (base[slot].complex) return false;
        const size_t letters = s.locals.size();
        std::vector<double> inputs((letters + 1) * Tape::BLOCK);
        std::vector<const double*> places;
        for (size_t i = 0; i <= letters; i++) {
            if (i < letters) std::fill_n(&inputs[i * Tape::BLOCK], Tape::BLOCK, base[s.locals[i]].re);
            places.push_back(&inputs[i * Tape::BLOCK]);
        }
        double* const where = &inputs[letters * Tape::BLOCK];
        double real[Tape::BLOCK], imag[Tape::BLOCK];
        const auto run_ = [&](const Tape& tape, int n) {
            if (!tape.run(places.data(), n, real, imag)) return false;
            if (!tape.complex()) std::fill_n(imag, n, 0.0);
            for (int i = 0; i < n; i++) if (!std::isfinite(real[i]) || !std::isfinite(imag[i])) return false;
            return true;
        };
        const double middle = 0.5 * (from + to), wide = std::fabs(to - from);
        where[0] = from; where[1] = middle; where[2] = to;
        if (!run_(*c.phase, 3)) return false;
        const double* u = c.wave == 'e' ? imag : real;
        const double* zero = c.wave == 'e' ? real : imag;
        const double turn = u[2] - u[0], center = u[1];
        if (std::fabs(0.5 * (u[0] + u[2]) - center) > 1e-12 * (1 + std::fabs(u[0]) + std::fabs(u[2])) || std::fabs(zero[0]) + std::fabs(zero[1]) + std::fabs(zero[2]) > 0) return false;
        const double speed = turn / (to - from);
        std::vector<double> key{from, to};
        for (const size_t i : c.others) key.push_back(base[s.locals[i]].re);
        std::shared_ptr<const Remembered::Coefficients::Samples> samples;
        {
            std::lock_guard<std::mutex> lock(s.known->mutex);
            if (const auto it = c.samples.find(key); it != c.samples.end()) samples = it->second;
        }
        if (!samples || (samples->good && samples->fastest < std::fabs(speed))) {
            const auto made = std::make_shared<Remembered::Coefficients::Samples>();
            made->fastest = std::max(2 * std::fabs(speed), 64 / wide);
            const int count = (int)std::ceil(made->fastest * wide / 16);
            made->good = count < 4000;
            struct Piece { double middle, half; int depth; };
            std::vector<Piece> waiting;
            if (made->good) for (int i = count; i-- > 0;) waiting.push_back({from + (to - from) * (i + 0.5) / count, 0.5 * (to - from) / count, 0});
            double most = 0;
            while (made->good && !waiting.empty()) {
                const Piece p = waiting.back();
                waiting.pop_back();
                for (size_t k = 0; k < N; k++) { where[k] = p.middle + p.half * rule.x[k]; for (int side = 0; side < 2; side++) where[N * (side + 1) + k] = p.middle + p.half * 0.5 * (rule.x[k] + (side ? 1 : -1)); }
                if (!run_(*c.function, 48)) { made->good = false; break; }
                Background::spend(3 * (long)c.function->size());
                double error = 0;
                for (int k = 0; k < 48; k++) most = std::max(most, std::hypot(real[k], imag[k]));
                for (size_t i = 0; i < 32; i++) {
                    double re = 0, im = 0;
                    for (size_t k = 0; k < N; k++) { re += rule.halves[i][k] * real[k]; im += rule.halves[i][k] * imag[k]; }
                    error = std::max(error, std::hypot(re - real[N + i], im - imag[N + i]));
                }
                if (error > 1e-12 * most && error * std::fabs(p.half) > 1e-15 * most * wide && p.depth < 45) {
                    for (const int side : {1, -1}) waiting.push_back({p.middle + side * 0.5 * p.half, 0.5 * p.half, p.depth + 1});
                    if (made->panels.size() + waiting.size() > 6000) made->good = false;
                    continue;
                }
                made->panels.push_back({p.middle, p.half, made->values.size()});
                for (size_t k = 0; k < N; k++) made->values.push_back(rule.w[k] * p.half * Complex(real[k], imag[k]));
            }
            std::lock_guard<std::mutex> lock(s.known->mutex);
            if (c.samples.size() > 50) c.samples.clear();
            samples = c.samples[key] = made;
        }
        if (!samples->good) return false;
        // e^(jwt) in a panel is the one of its middle by the one of each point, which is the same in all the panels of a size
        Complex cosine = 0, sine = 0;
        double half = 0, co[16], si[16];
        for (const auto& p : samples->panels) {
            if (p.half != half) { half = p.half; for (size_t k = 0; k < N; k++) { co[k] = std::cos(speed * half * rule.x[k]); si[k] = std::sin(speed * half * rule.x[k]); } }
            const Complex* v = &samples->values[p.first];
            double a = 0, b = 0, d = 0, e = 0;
            for (size_t k = 0; k < N; k++) { a += v[k].real() * co[k]; b += v[k].real() * si[k]; d += v[k].imag() * co[k]; e += v[k].imag() * si[k]; }
            const double angle = center + speed * (p.middle - middle), x = std::cos(angle), y = std::sin(angle);
            cosine += Complex(a * x - b * y, d * x - e * y); sine += Complex(a * y + b * x, d * y + e * x);
        }
        Background::spend((long)samples->values.size() / 4);
        const Complex r = c.wave == 's' ? sine : c.wave == 'c' ? cosine : cosine + Complex(0, 1) * sine;
        out = c.wave == 'e' || c.function->complex() ? fromComplex(r) : Value(r.real());
        return true;
    }

    // The body of a T or an R at a complex number
    Complex at(const Step& s, Value* base, Complex z) {
        base[s.slot] = Value(z.real(), z.imag());
        return toComplex(run(*s.args[2], base));
    }

    // c[0]/(s - p) + c[1]/(s - p)^2 + ...
    struct Pole {
        Complex place, c[6];
        Complex at(Complex z) const { Complex r = 0; for (int k = 5; k >= 0; k--) r = (r + c[k]) / (z - place); return r; }
        Complex wave(double t) const { Complex r = 0; double size = 1; for (int k = 0; k < 6; k++) { r += c[k] * size; size *= t / (k + 1); } return r * std::exp(place * t); }
    };
    struct Poles { bool good = false; std::vector<Pole> list; std::vector<Complex> others; };      // others: where there is a root or a logarithm
    // The ones of the transform, from its values over a vertical line. They are remembered, because many t need them
    Poles polesOf(const Step& s, Value* base) {
        struct Known { std::vector<double> key; Poles poles; };
        static std::vector<Known> all;
        static size_t next = 0;
        static std::mutex mutex;
        std::vector<double> key;
        for (const Complex z : {Complex(0.913, 0.217), Complex(0.417, 2.319), Complex(3.217, -0.713)}) { const Complex v = at(s, base, z); key.insert(key.end(), {v.real(), v.imag()}); }
        {
            std::lock_guard<std::mutex> lock(mutex);
            for (const Known& k : all) if (k.key == key) return k.poles;
        }
        std::vector<Complex> places, values, found;
        for (int i = 0; i <= 108; i++) for (const int side : {1, -1}) {
            const Complex z(0.7391, side * std::pow(10.0, -3 + i / 12.0)), v = at(s, base, z);
            if (std::isfinite(std::abs(v))) { places.push_back(z); values.push_back(v); }
        }
        Background::spend(20000);
        Poles poles;
        poles.good = polesFrom(places, values, found);
        // The coefficients are integrals around each place. With the same value in two circles there is nothing else near,
        // and a false pole gives 0. The ones of a double pole appear as two that are very near
        std::vector<char> used(found.size());
        for (size_t i = 0; i < found.size(); i++) {
            if (used[i]) continue;
            Complex center = found[i];
            const double scale = 0.02 * (std::abs(center) + 0.05);
            int count = 1;
            for (size_t k = i + 1; k < found.size(); k++) if (!used[k] && std::abs(found[k] - found[i]) < scale) { used[k] = 1; center = (center * (double)count + found[k]) / (count + 1.0); count++; }
            double usual = 0;
            const auto around = [&](Complex p, double r) {
                Pole out{p, {}};
                usual = 0;
                for (int k = 0; k < 48; k++) { const Complex turn = std::polar(r, 2 * PI * (k + 0.5) / 48); Complex v = at(s, base, p + turn) / 48.0; usual += std::abs(v); for (Complex& c : out.c) { v *= turn; c += v; } }
                return out;
            };
            bool known = false;
            for (double r = 4 * scale; r > scale / 20 && !known; r /= 3) {
                Pole a = around(center, r);
                const Pole b = around(center, r / 2);
                double size = 0, error = 0, weight = 1;
                for (int k = 0; k < 6; k++, weight /= r) { size = std::max(size, std::abs(b.c[k]) * weight); error = std::max(error, std::abs(a.c[k] - b.c[k]) * weight); }
                if (known = size * 2 / r < 1e-9 * usual; known) break;
                if (!(error <= 1e-9 * size)) continue;
                known = true;
                if (std::abs(b.c[0]) > 0 && std::abs(b.c[1]) < 1e-3 * r * std::abs(b.c[0])) a = around(center + b.c[1] / b.c[0], r);        // a simple one is at its center
                double most = 0;
                weight = 1;
                for (int k = 0; k < 6; k++, weight /= r) most = std::max(most, std::abs(a.c[k]) * weight);
                weight = 1;
                for (int k = 0; k < 6; k++, weight /= r) if (std::abs(a.c[k]) * weight < 1e-12 * most) a.c[k] = 0;
                poles.list.push_back(a);
            }
            if (!known) poles.others.push_back(center);
        }
        std::lock_guard<std::mutex> lock(mutex);
        if (all.size() < 32) all.push_back({key, poles}); else all[next++ % 32] = {key, poles};
        return poles;
    }

    // The inverse transform of Laplace. The integral of Bromwich goes around the singularities with the contour of Talbot
    // that Weideman made better: the error is divided by 3.89 with each point. L. N. Trefethen, J. A. C. Weideman and
    // T. Schmelzer, "Talbot quadratures and rational approximations", BIT 46, 2006.
    // The poles of a fast wave, or of something that grows, stay out of the contour and nothing in the result shows it.
    // So these ones are taken out first: c/(s - p) is c e^(pt).
    // With jumps the contour does not work, and the integral over a straight line does. J. Abate and W. Whitt,
    // "Numerical inversion of Laplace transforms of probability distributions", ORSA J. Computing 7, 1995
    Value talbot(const Step& s, Value* base) {
        const Value when = run(*s.args[0], base);
        const double t = when.re;
        if (std::isnan(t) || (when.complex && std::fabs(when.im) > 1e-12)) return NOT_A_NUMBER;
        if (t <= 0) return 0.0;
        const Complex test = at(s, base, Complex(1.3, 0.7) / t), mirror = at(s, base, Complex(1.3, -0.7) / t);
        const bool real = std::abs(std::conj(test) - mirror) <= 1e-12 * std::abs(test);
        const Poles poles = polesOf(s, base);
        std::vector<Pole> out;
        Complex waves = 0;
        const auto far = [&](Complex p) { return std::fabs(p.imag()) * t > 3 || p.real() * t > 0.5; };       // from the inside of the contour
        for (const Pole& p : poles.list) if (far(p.place)) { out.push_back(p); waves += p.wave(t); }
        double size = 0;
        const auto contour = [&](int n) {
            Complex sum = 0;
            size = 0;
            for (int k = 0; k < n; k++) {
                const double angle = (2 * k + 1 - n) * PI / n;
                if (real && angle < 0) continue;
                const double d = std::sin(0.6407 * angle), c = std::cos(0.6407 * angle) / d;
                const Complex z = (double)n * Complex(0.5017 * angle * c - 0.6122, 0.2645 * angle);
                const Complex slope = (double)n * Complex(0.5017 * c - 0.5017 * 0.6407 * angle / (d * d), 0.2645);
                Complex f = at(s, base, z / t);
                for (const Pole& p : out) f -= p.at(z / t);
                const Complex term = std::exp(z) * slope * f;
                sum += term; size += std::abs(term);
            }
            sum /= Complex(0, n * t); size /= n * t;
            return (real ? Complex(2 * sum.real()) : sum) + (real ? Complex(waves.real()) : waves);
        };
        const auto answer = [&](Complex v) { return real ? Value(v.real()) : fromComplex(v); };
        Background::spend(100);
        const Complex v = contour(40), other = contour(28);
        const bool good = poles.good && std::none_of(poles.others.begin(), poles.others.end(), far) && std::abs(v - other) <= 1e-7 * std::abs(v) + 1e-9 * std::min(size, 1.0);
        // Almost 0 is also what a contour gives when it leaves out all of a function, so this one needs the other way
        const bool nothing = std::abs(v) < 1e-6 * size;
        if (good && !nothing) return answer(v);
        // F over a line at the right of everything
        double right = 0;
        for (const Pole& p : poles.list) right = std::max(right, p.place.real());
        const auto line = [&](int terms) {             // e^(A/2)/(2t) (F(A/2t) + 2 sum of (-1)^k re F((A + 2 pi j k)/2t)), and the means of the last sums
            const double A = 18.4;
            const auto f = [&](double k) { return at(s, base, right + Complex(A, 2 * PI * k) / (2 * t)); };
            const auto part = [&](int k) { return real ? Complex(2 * f(k).real()) : f(k) + f(-k); };
            Complex sum = f(0), mean = 0;
            for (int k = 1; k <= terms; k++) sum += (k % 2 ? -1.0 : 1.0) * part(k);
            double weight = 1.0 / 2048;
            for (int k = 0; k <= 11; k++) {
                mean += weight * sum;
                weight *= (11.0 - k) / (k + 1);
                sum += ((terms + k + 1) % 2 ? -1.0 : 1.0) * part(terms + k + 1);
            }
            return std::exp(A / 2 + right * t) / (2 * t) * mean;
        };
        Background::spend(1500);
        const Complex first = line(300), second = line(500);
        if (good && std::abs(second) < 1e-6 * size) return answer(v);
        // The line has six digits. A contour with more points has more, when the line says that nothing was left out of it
        Background::spend(200);
        const Complex wide = contour(80), narrow = contour(60);
        if (std::abs(wide - narrow) <= 1e-8 * std::abs(wide) && std::abs(wide - second) <= 1e-5 * std::abs(second) + 2 * std::abs(first - second)) return answer(wide);
        return std::abs(first - second) <= 1e-3 * (std::abs(second) + 1e-3) ? answer(second) : Value(NOT_A_NUMBER);
    }

    // The integral around a point, with a smaller circle each time until two of them give the same: no other pole is between them.
    // The trapezoidal rule converges as fast as a power here. L. N. Trefethen and J. A. C. Weideman, SIAM Review 56, 2014
    Value residue(const Step& s, Value* base) {
        const Complex center = toComplex(run(*s.args[0], base));
        if (std::isnan(center.real())) return NOT_A_NUMBER;
        const auto circle = [&](double r) {
            Complex sum = 0;
            for (int k = 0; k < 64; k++) { const Complex turn = std::polar(r, 2 * PI * (k + 0.5) / 64); sum += at(s, base, center + turn) * turn; }
            return sum / 64.0;
        };
        Background::spend(500);
        Complex before = circle(1.0);
        for (double r = 0.6; r > 0.004; r *= 0.6) {
            const Complex now = circle(r);
            if (std::abs(now - before) <= 1e-10 * (1 + std::abs(now))) return std::fabs(now.imag()) < 1e-13 * (1 + std::abs(now)) ? Value(now.real()) : fromComplex(now);
            before = now;
        }
        return NOT_A_NUMBER;
    }

    Value integral(const Step& s, Value* base) {
        if (s.args.size() > 3) {                   // the formula, except where it is 0/0
            const Value v = run(*s.args[3], base);
            if (std::isfinite(v.re) && std::isfinite(v.im)) return v;
        }
        const double from = limit(*s.args[0], base), to = limit(*s.args[1], base);
        std::vector<double> key{from, to};
        bool many = false;                         // other coefficients of the same series were calculated
        for (const size_t slot : s.locals) key.insert(key.end(), {base[slot].re, base[slot].im, (double)base[slot].complex});
        {
            std::lock_guard<std::mutex> lock(s.known->mutex);
            const auto it = s.known->values.find(key);
            if (it != s.known->values.end()) return it->second;
            many = s.known->coefficients && s.known->values.size() >= 3 && std::isfinite(from) && std::isfinite(to) && from != to;
        }
        Value v;
        if (!many || !coefficient(s, from, to, base, v)) v = integrate(s, from, to, base);
        std::lock_guard<std::mutex> lock(s.known->mutex);
        if (s.known->values.size() > 20000) s.known->values.clear();
        return s.known->values[key] = v;
    }

    Value integrate(const Step& s, double from, double to, Value* base) {
        if (std::isnan(from) || std::isnan(to)) return NOT_A_NUMBER;
        if (Value v; s.known->nested && std::isfinite(from) && std::isfinite(to) && several(s, from, to, base, v)) return v;
        if (std::isfinite(from) && std::isfinite(to)) return pieces(s, from, to, base, 0);
        if (from == to) return 0.0;
        if (from > to) return arithmetic('-', 0.0, integrate(s, to, from, base));
        // First with a change of variable that brings infinity here. In the end, t f(t) must go to 0
        bool good = false;
        const auto ends = [&](double size) {
            const auto largest = [&](int side, double far) {
                double most = 0;
                for (const double t : {far, 1.3 * far, 1.7 * far}) {
                    base[s.slot] = side * t;
                    const Value v = run(*s.args[2], base);
                    most = std::max(most, std::hypot(v.re, v.im) * t);
                }
                return most;
            };
            for (const int side : {1, -1}) {
                if (std::isfinite(side > 0 ? to : from)) continue;
                const double end = largest(side, 1e12);
                if (end > 1e-5 * size && end > 0.1 * largest(side, 1e6)) return false;
            }
            return true;
        };
        const auto finish = [&](const Value& v) { return ends(std::hypot(v.re, v.im)); };
        const Value direct = pieces(s, from, to, base, 120, &good);
        if (good && finish(direct)) return direct;
        // A wave that decreases slowly, such as sin(t)/t: the integrals of its halves are a sequence that changes its
        // sign, and Wynn's epsilon algorithm finds where it goes. See Weniger, "Nonlinear sequence transformations", 1989
        double speed = 0;
        bool straight = true;
        for (const StepPtr& w : s.waves) {
            double at[3];
            for (int i = 0; i < 3; i++) { base[s.slot] = 1.0 + i; at[i] = run(*w, base).re; }
            const double slope = std::fabs(at[1] - at[0]);
            if (std::isfinite(at[2]) && std::fabs(at[2] - 2 * at[1] + at[0]) < 1e-9 * (1 + slope)) speed += slope;
            else straight = false;
        }
        const bool bent = !straight && s.waves.size() == 1;        // cos(t^2): each half is shorter than the one before it
        if (speed < 1e-6 && !bent) { const Value v = pieces(s, from, to, base, 0, &good); return good && finish(v) ? v : NOT_A_NUMBER; }
        const double middle = std::isfinite(from) ? from : std::isfinite(to) ? to : 0;
        Complex total = 0;
        bool complex = false;
        for (const int side : {1, -1}) {
            if (std::isfinite(side > 0 ? to : from)) continue;
            Complex sum = 0, best = 0;
            std::vector<Complex> table;                // the last diagonal of the algorithm
            double change = INFINITY, size = 0;
            int calm = 0;
            const double h = PI / speed;
            std::vector<double> halves;
            double reached = middle, step = 1;
            const auto phase = [&](double t) { base[s.slot] = t; return run(*s.waves[0], base).re; };
            for (int k = 0; k < 80 && calm < 2; k++) {
                const double a = reached;
                double b = middle + side * (k + 1) * h;
                if (bent) {
                    const double start = phase(a);
                    double low = 0, high = step;
                    for (int i = 0; i < 60 && !(std::fabs(phase(a + side * high) - start) >= PI); i++) { low = high; high *= 2; }
                    for (int i = 0; i < 50; i++) { const double m = 0.5 * (low + high); (std::fabs(phase(a + side * m) - start) >= PI ? high : low) = m; }
                    b = a + side * high;
                    step = high;
                }
                reached = b;
                const Value piece = pieces(s, std::min(a, b), std::max(a, b), base, 0);
                if (!std::isfinite(piece.re) || !std::isfinite(piece.im)) return NOT_A_NUMBER;
                complex = complex || piece.complex;
                halves.push_back(std::hypot(piece.re, piece.im));
                sum += toComplex(piece);
                size = std::max(size, std::abs(sum));
                std::vector<Complex> next{sum};
                for (size_t i = 0; i < table.size(); i++) {
                    const Complex d = next[i] - table[i];
                    if (std::abs(d) < 1e-300) break;
                    next.push_back((i ? table[i - 1] : 0.0) + 1.0 / d);
                }
                if (next.size() < table.size() + 1 && next.size() % 2 == 0) next.pop_back();
                const Complex now = next[(next.size() - 1) / 2 * 2];
                change = std::abs(now - best);
                best = now;
                calm = k > 3 && change <= 1e-11 * (size + 1e-300) ? calm + 1 : 0;
                table = std::move(next);
            }
            // The halves of a wave that does not decrease, such as sin(t), have no integral
            const auto half = halves.begin() + halves.size() / 2;
            const double before = *std::max_element(halves.begin(), half), after = *std::max_element(half, halves.end());
            if (after > 1e-9 * size && after > 0.99 * before) return NOT_A_NUMBER;
            if (!(change <= 1e-7 * size) && size > 0) {
                // sin(t)^2/t^2 has always the same sign. The sums up to 1, 2, 4... whole periods are the sequence
                if (bent) return NOT_A_NUMBER;
                sum = best = 0;
                table.clear();
                change = INFINITY;
                double a = middle;
                for (int k = 0; k < 11 && !(change <= 1e-9 * std::abs(best)); k++) {
                    const double b = middle + side * 2 * h * std::pow(2.0, k);
                    const Value piece = pieces(s, std::min(a, b), std::max(a, b), base, 0);
                    a = b;
                    sum += toComplex(piece);
                    std::vector<Complex> next{sum};
                    for (size_t i = 0; i < table.size(); i++) next.push_back((i ? table[i - 1] : 0.0) + 1.0 / (next[i] - table[i]));
                    const Complex now = next[(next.size() - 1) / 2 * 2];
                    change = std::abs(now - best);
                    best = now;
                    table = std::move(next);
                }
                if (!(change <= 1e-6 * std::abs(best)) || !ends(std::abs(best))) return NOT_A_NUMBER;
            }
            total += best;
        }
        return complex ? Value(total.real(), total.imag()) : Value(total.real());
    }

    // Adaptive Gauss-Kronrod: divides the pieces with the largest error, such as those with a jump.
    // most: number of pieces, or 0. good: the error is small
    Value pieces(const Step& s, double from, double to, Value* base, size_t most, bool* good = nullptr) {
        // u goes from 0 to 1, or from -1 to 1, when a limit is infinite
        const int mode = std::isfinite(from) ? (std::isfinite(to) ? 0 : 1) : std::isfinite(to) ? 2 : 3;
        const double corner = mode == 1 ? from : to;
        if (mode) { from = mode == 3 ? -1 : 0; to = 1; }
        const auto place = [&](double u, double& weight) {
            if (mode == 0) { weight = 1; return u; }
            if (mode == 3) { const double d = (1 - u) * (1 + u); weight = (1 + u * u) / (d * d); return u / d; }
            weight = 1 / ((1 - u) * (1 - u));
            return mode == 1 ? corner + u / (1 - u) : corner - u / (1 - u);
        };
        static const double X[8] = {0.9914553711208126, 0.9491079123427585, 0.8648644233597691, 0.7415311855993944,
                                    0.5860872354676911, 0.4058451513773972, 0.2077849550078985, 0};
        static const double K[8] = {0.0229353220105292, 0.0630920926299786, 0.1047900103222502, 0.1406532597155259,
                                    0.1690047266392679, 0.1903505780647854, 0.2044329400752989, 0.2094821410847278};
        static const double G[4] = {0.1294849661688697, 0.2797053914892767, 0.3818300505051189, 0.4179591836734694};
        struct Part {
            double a, b, error, size; Complex value;
            bool operator<(const Part& other) const { return error < other.error; }
        };
        bool complex = false;
        const Tape* tape = s.known->tape.get();
        for (const size_t slot : s.locals) if (base[slot].complex) tape = nullptr;
        std::vector<double> inputs(tape ? (s.locals.size() + 1) * Tape::BLOCK : 0);
        std::vector<const double*> places;
        if (tape) for (size_t i = 0; i <= s.locals.size(); i++) {
            if (i < s.locals.size()) std::fill_n(&inputs[i * Tape::BLOCK], Tape::BLOCK, base[s.locals[i]].re);
            places.push_back(&inputs[i * Tape::BLOCK]);
        }
        double real[Tape::BLOCK], imag[Tape::BLOCK];
        // Several pieces together, 15 points in each one
        auto calculate = [&](Part* list, int count) {
            double where[Tape::BLOCK], weight[Tape::BLOCK];
            for (int p = 0, i = 0; p < count; p++) {
                const double c = 0.5 * (list[p].a + list[p].b), h = 0.5 * (list[p].b - list[p].a);
                for (int k = 0; k < 15; k++, i++) where[i] = place(k < 8 ? c - h * X[k] : c + h * X[14 - k], weight[i]);
            }
            bool fast = tape != nullptr;
            if (fast) {
                std::copy(where, where + 15 * count, &inputs[s.locals.size() * Tape::BLOCK]);
                fast = tape->run(places.data(), 15 * count, real, imag);
                if (fast) { complex = complex || tape->complex(); Background::spend(count * (long)tape->size() + 1); }
                else tape = nullptr;               // it left its domain, and that needs complex numbers
            }
            for (int p = 0; p < count; p++) {
                Part& part = list[p];
                const double h = 0.5 * (part.b - part.a);
                Complex kronrod = 0, gauss = 0;
                double size = 0;
                for (int k = 0; k < 15; k++) {
                    const int i = k < 8 ? k : 14 - k;
                    Complex v;
                    const double t = where[15 * p + k];
                    if (fast) v = {real[15 * p + k], tape->complex() ? imag[15 * p + k] : 0};
                    if (!fast || (tape->usesFormulas() && !(std::isfinite(v.real()) && std::isfinite(v.imag())))) {
                        base[s.slot] = t;
                        const Value one = run(*s.args[2], base);
                        complex = complex || one.complex;
                        v = toComplex(one);
                    }
                    if (mode) {                        // far away, infinity by 0 is 0
                        v *= weight[15 * p + k];
                        if (std::fabs(t) > 300 && !(std::isfinite(v.real()) && std::isfinite(v.imag()))) v = 0;
                    }
                    kronrod += K[i] * v;
                    if (i % 2) gauss += G[i / 2] * v;
                    size += K[i] * std::abs(v);
                }
                // Difference between both rules, corrected as in QUADPACK because Kronrod is much better
                double error = std::abs(kronrod - gauss);
                if (size > 0) error = std::min(error, size * std::pow(200 * error / size, 1.5));
                part.error = error * std::fabs(h); part.size = std::fabs(size * h); part.value = kronrod * h;
            }
        };
        std::priority_queue<Part> parts;
        Complex total = 0;
        double error = 0, size = 0;
        auto add = [&](const Part& p, double sign) { total += sign * p.value; error += sign * p.error; size += sign * p.size; };
        const int START = 16;
        Part first[START];
        for (int i = 0; i < START; i++) first[i] = {from + (to - from) * i / START, from + (to - from) * (i + 1) / START, 0, 0, 0};
        calculate(first, START);
        for (const Part& p : first) { add(p, 1); parts.push(p); }
        while (error > 1e-9 * size && parts.size() < (most ? most : 600)) {
            const Part p = parts.top();
            const double middle = 0.5 * (p.a + p.b);
            if (middle == p.a || middle == p.b) break;
            parts.pop();
            add(p, -1);
            Part halves[2] = {{p.a, middle, 0, 0, 0}, {middle, p.b, 0, 0, 0}};
            calculate(halves, 2);
            for (const Part& half : halves) { add(half, 1); parts.push(half); }
        }
        if (good) *good = error <= 1e-7 * size && std::isfinite(size);
        // What is left after two halves cancel is rounding: without this, arg(0) would be random
        double re = total.real(), im = total.imag();
        if (std::fabs(re) < 1e-9 * size) re = 0;
        if (std::fabs(im) < 1e-9 * size) im = 0;
        return complex ? Value(re, im) : Value(re);
    }
};

} // namespace

Value compute(const NodePtr& node, const Values& values, const Functions& functions) {
    return Evaluator(values, functions).eval(node);
}

void computeMany(const NodePtr& node, const std::string& name, const double* values, int count, const Values& constants, const Functions& functions, Value* results) {
    Evaluator evaluator(constants, functions);
    for (int i = 0; i < count; i++) results[i] = evaluator.eval(node, name, values[i]);
}

void computeMany(const NodePtr& node, const std::vector<std::string>& names, const double* const* inputs, int count, const Values& constants, const Functions& functions, Value* results) {
    Evaluator evaluator(constants, functions);
    std::vector<double> point(names.size());
    for (int i = 0; i < count; i++) {
        for (size_t k = 0; k < names.size(); k++) point[k] = inputs[k][i];
        results[i] = evaluator.eval(node, names, point.data());
    }
}

std::string contentOf(const NodePtr& node, const Values& constants, const Functions& functions) { return content(node, constants, functions, {}) + (factsNow() ? factsNow()->text : ""); }

double evaluate(const NodePtr& node, const Values& values, const Functions& functions) {
    try {
        const Value v = compute(node, values, functions);
        return onlyReal(v, "");
    } catch (const ExpressionError&) {
        return NOT_A_NUMBER;
    } catch (const TooHeavy&) {
        return NOT_A_NUMBER;
    }
}


// For the translator, that needs the values of the coefficients of a sum
struct language::ManyValues::Inside {
    Evaluator evaluator;
    Inside(const Values& constants, const Functions& functions) : evaluator(constants, functions) {}
};
language::ManyValues::ManyValues(const Values& constants, const Functions& functions) : inside_(std::make_unique<Inside>(constants, functions)) {}
language::ManyValues::~ManyValues() = default;
Value language::ManyValues::eval(const NodePtr& n, const std::string& name, double value) { return inside_->evaluator.eval(n, name, value); }
Value language::ManyValues::eval(const NodePtr& n, const std::vector<std::string>& names, const double* values) { return inside_->evaluator.eval(n, names, values); }
double language::ManyValues::limit(const NodePtr& n) { return inside_->evaluator.limit(n); }
