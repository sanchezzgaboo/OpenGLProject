#include "tape.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstring>
#include <map>
#include <tuple>

#if defined(_MSC_VER)
#include <intrin.h>
#elif defined(__x86_64__)
#include <emmintrin.h>
#endif

bool kernelBasic(int op, const double* a, const double* b, double* r, int n);
#ifdef HAVE_AVX2_KERNELS
bool kernelAvx2(int op, const double* a, const double* b, double* r, int n);
#endif

double (*builtinFunction(const std::string& name))(double);   // in expression.cpp
double (*builtinOfTwo(const std::string& name))(double, double);

bool processorHasAvx2() {
#ifdef HAVE_AVX2_KERNELS
#if defined(_MSC_VER)
    int info[4];
    __cpuid(info, 0);
    if (info[0] < 7) return false;
    __cpuid(info, 1);
    const bool system = (info[2] & (1 << 27)) && (_xgetbv(0) & 6) == 6;   // it keeps the large registers
    __cpuidex(info, 7, 0);
    return system && (info[1] & (1 << 5));
#else
    return __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
#endif
#else
    return false;
#endif
}

namespace {

const int MOST_OPERATIONS = 20000;
const double LONG_SUM = 300;                     // terms that are not written out in a LongFunction

using Kernel = bool (*)(int, const double*, const double*, double*, int);

const Kernel kernel = [] {
#ifdef HAVE_AVX2_KERNELS
    if (processorHasAvx2()) return kernelAvx2;
#endif
    return kernelBasic;
}();

struct Unsupported {};

} // namespace

class TapeBuilder {
public:
    using Op = Tape::Op;
    struct Pair { int re = 0, im = -1; };        // im = -1: real
    using Names = std::map<std::string, Pair>;

    const Values& constants;
    const Functions& functions;
    std::vector<Tape::Instruction> code;
    std::map<std::tuple<int, int, int, unsigned long long, void*>, int> known;
    int depth = 0;
    bool formulas = false;

    TapeBuilder(const Values& c, const Functions& f) : constants(c), functions(f) {}

    // Only in a LongFunction. In the main tape, the long sums. In the tape of a sum, the parts that need Evaluator
    std::vector<LongFunction::Sum>* sums = nullptr;
    std::vector<NodePtr>* tables = nullptr;
    std::vector<std::string> coordinates;
    std::vector<bool> varies;                    // inputs that change between the calls of Tape::finish

    int input(int position) {
        Tape::Instruction i;
        i.op = Op::Input; i.input = position;
        code.push_back(i);
        return (int)code.size() - 1;
    }
    bool usesCoordinates(const NodePtr& n) const {
        std::set<std::string> v;
        collectVariables(n, v, &functions);
        for (const std::string& c : coordinates) if (v.count(c)) return true;
        return false;
    }
    Pair compile(const NodePtr& n, const Names& names) {
        if (coordinates.empty() || (n->type != Node::Type::Loop && n->type != Node::Type::Call && n->type != Node::Type::Binary)) return translate(n, names);
        const int before = depth;
        try { return translate(n, names); }
        catch (const Unsupported&) {
            depth = before;
            if ((int)code.size() >= MOST_OPERATIONS || usesCoordinates(n)) throw;
        }
        if (tables) {                            // of the index
            tables->push_back(n);
            const int at = (int)coordinates.size() + 1 + 2 * ((int)tables->size() - 1);
            const int re = input(at);
            return {re, input(at + 1)};
        }
        std::set<std::string> v;
        collectVariables(n, v, &functions);
        for (const auto& [name, place] : names) if (v.count(name)) throw Unsupported{};
        const Value value = compute(n, constants, functions);
        return value.complex && value.im != 0 ? Pair{number(value.re), number(value.im)} : Pair{number(value.re)};
    }

    Pair longSum(const NodePtr& n, const Names& names, double first, double count) {
        LongFunction::Sum sum;
        sum.index = n->name; sum.first = first; sum.count = count; sum.product = n->op == '*';
        Values known = constants;
        Names inner;
        TapeBuilder b(known, functions);
        for (const auto& [name, place] : names) {
            const auto c = std::find(coordinates.begin(), coordinates.end(), name);
            if (c != coordinates.end()) continue;
            if (!constant(place.re) || (place.im >= 0 && !constant(place.im))) throw Unsupported{};
            known[name] = place.im < 0 ? Value(code[place.re].value) : Value(code[place.re].value, code[place.im].value);
        }
        b.coordinates = coordinates;
        b.tables = &sum.tables;
        for (size_t i = 0; i < coordinates.size(); i++) inner[coordinates[i]] = {b.input((int)i)};
        inner[n->name] = {b.input((int)coordinates.size())};
        const Pair result = b.compile(n->args[2], inner);
        b.varies.assign(coordinates.size() + 1 + 2 * sum.tables.size(), false);
        std::fill_n(b.varies.begin(), coordinates.size(), true);
        auto tape = std::make_shared<Tape>();
        b.finish(*tape, result);
        sum.body = tape;
        // The names of the short sums around are not known later
        for (NodePtr& t : sum.tables) {
            for (const auto& [name, place] : names) {
                std::set<std::string> v;
                collectVariables(t, v);
                if (v.count(name)) throw Unsupported{};
            }
        }
        sums->push_back(sum);
        const int at = (int)coordinates.size() + 2 * ((int)sums->size() - 1), re = input(at);
        return {re, result.im < 0 ? -1 : input(at + 1)};
    }

    int push(Op op, int a = -1, int b = -1, double value = 0, double (*function)(double) = nullptr) {
        unsigned long long bits;
        std::memcpy(&bits, &value, sizeof bits);
        if ((op == Op::Add || op == Op::Mul) && a > b) std::swap(a, b);
        const auto [it, isNew] = known.try_emplace({(int)op, a, b, bits, (void*)function}, (int)code.size());
        if (!isNew) return it->second;
        if ((int)code.size() >= MOST_OPERATIONS) throw Unsupported{};
        Tape::Instruction i;
        i.op = op; i.a = a; i.b = b; i.value = value; i.function = function;
        code.push_back(i);
        return it->second;
    }
    int number(double v) { return push(Op::Constant, -1, -1, v + 0.0); }
    bool constant(int i) const { return code[i].op == Op::Constant; }
    bool is(int i, double v) const { return constant(i) && code[i].value == v; }

    int operation(Op op, int a, int b = -1, double (*function)(double) = nullptr) {
        if (op == Op::When) {
            if (constant(a)) return code[a].value != 0 ? b : number(0);
        } else for (const int i : {a, b})
            if (i >= 0 && constant(i) && std::isnan(code[i].value)) return i;      // undefined, see Choose
        if (constant(a) && (b < 0 || constant(b))) {
            double r = 0;
            if (op == Op::Call) r = function(code[a].value);
            else kernelBasic((int)op, &code[a].value, b < 0 ? nullptr : &code[b].value, &r, 1);
            // Outside its domain the result can be complex
            if (std::isnan(r)) throw Unsupported{};
            return number(r);
        }
        switch (op) {
        case Op::Add: if (is(a, 0)) return b; if (is(b, 0)) return a; break;
        case Op::Sub: if (is(b, 0)) return a; if (is(a, 0)) return operation(Op::Neg, b); break;
        case Op::Mul:
            if (is(a, 1)) return b;
            if (is(b, 1)) return a;
            if (is(a, 0) || is(b, 0)) return number(0);
            break;
        case Op::Div: if (is(b, 1)) return a; break;
        default: break;
        }
        return push(op, a, b, 0, function);
    }
    int add(int a, int b) { return operation(Op::Add, a, b); }
    int sub(int a, int b) { return operation(Op::Sub, a, b); }
    int mul(int a, int b) { return operation(Op::Mul, a, b); }
    int div(int a, int b) { return operation(Op::Div, a, b); }
    int one(Op op, int a) { return operation(op, a); }
    int imaginary(const Pair& a) { return a.im < 0 ? number(0) : a.im; }

    Pair times(const Pair& a, const Pair& b) {
        if (a.im < 0 && b.im < 0) return {mul(a.re, b.re)};
        if (a.im < 0) return {mul(a.re, b.re), mul(a.re, b.im)};
        if (b.im < 0) return {mul(a.re, b.re), mul(a.im, b.re)};
        return {sub(mul(a.re, b.re), mul(a.im, b.im)), add(mul(a.re, b.im), mul(a.im, b.re))};
    }
    Pair over(const Pair& a, const Pair& b) {
        if (b.im < 0) return a.im < 0 ? Pair{div(a.re, b.re)} : Pair{div(a.re, b.re), div(a.im, b.re)};
        const int size = add(mul(b.re, b.re), mul(b.im, b.im)), ai = imaginary(a);
        return {div(add(mul(a.re, b.re), mul(ai, b.im)), size), div(sub(mul(ai, b.re), mul(a.re, b.im)), size)};
    }
    Pair exponential(const Pair& a) {
        if (a.im < 0) return {one(Op::Exp, a.re)};
        const int size = one(Op::Exp, a.re);
        return {mul(size, one(Op::Cos, a.im)), mul(size, one(Op::Sin, a.im))};
    }
    Pair power(const Pair& a, const Pair& b) {
        if (b.im < 0 && constant(b.re)) {
            const double n = code[b.re].value;
            if (n == std::floor(n) && std::fabs(n) <= 8 && (a.im >= 0 || std::fabs(n) <= 4) && n != 0) {
                Pair r = a;
                for (int i = 1; i < (int)std::fabs(n); i++) r = times(r, a);
                return n < 0 ? over({number(1)}, r) : r;
            }
            if (a.im < 0 && n == 0.5) return {one(Op::Sqrt, a.re)};
        }
        if (a.im >= 0 || b.im >= 0) throw Unsupported{};
        return {operation(Op::Pow, a.re, b.re)};
    }

    Pair translate(const NodePtr& n, const Names& names) {
        switch (n->type) {
        case Node::Type::Number: return {number(n->value)};
        case Node::Type::Imaginary: return {number(0), number(1)};
        case Node::Type::Variable: {
            const auto local = names.find(n->name);
            if (local != names.end()) return local->second;
            const auto it = constants.find(n->name);
            if (it == constants.end()) throw Unsupported{};
            return it->second.complex ? Pair{number(it->second.re), number(it->second.im)} : Pair{number(it->second.re)};
        }
        case Node::Type::Negate: {
            const Pair a = compile(n->args[0], names);
            return {one(Op::Neg, a.re), a.im < 0 ? -1 : one(Op::Neg, a.im)};
        }
        case Node::Type::Binary: {
            const NodePtr& base = n->args[0];
            const Pair b = compile(n->args[1], names);
            if (n->op == '^' && base->type == Node::Type::Number && base->value == 2.71828182845904523536) return exponential(b);
            const Pair a = compile(base, names);
            const bool complex = a.im >= 0 || b.im >= 0;
            switch (n->op) {
            case '+': return {add(a.re, b.re), complex ? add(imaginary(a), imaginary(b)) : -1};
            case '-': return {sub(a.re, b.re), complex ? sub(imaginary(a), imaginary(b)) : -1};
            case '*': return times(a, b);
            case '/': return over(a, b);
            default: return power(a, b);
            }
        }
        case Node::Type::Call: return call(*n, names);
        case Node::Type::Theorem: return compile(n->args[0], names);
        case Node::Type::Compare: {
            const Pair a = compile(n->args[0], names), b = compile(n->args[1], names);
            if (a.im >= 0 || b.im >= 0) throw Unsupported{};
            switch (n->op) {
            case '&': return {mul(a.re, b.re)};
            case '<': return {operation(Op::Less, a.re, b.re)};
            case '>': return {operation(Op::Less, b.re, a.re)};
            case 'L': return {operation(Op::LessEqual, a.re, b.re)};
            case 'G': return {operation(Op::LessEqual, b.re, a.re)};
            default: return {operation(Op::Equal, a.re, b.re)};
            }
        }
        case Node::Type::Choose: {
            const Pair c = compile(n->args[0], names), a = compile(n->args[1], names), b = compile(n->args[2], names);
            const int other = sub(number(1), c.re);
            auto choose = [&](int x, int y) { return add(operation(Op::When, c.re, x), operation(Op::When, other, y)); };
            return {choose(a.re, b.re), a.im < 0 && b.im < 0 ? -1 : choose(imaginary(a), imaginary(b))};
        }
        case Node::Type::UserCall: {
            const auto f = functions.find(n->name);
            if (f == functions.end() || !f->second.body || f->second.params.size() != n->args.size() || depth > 50) throw Unsupported{};
            Names inner;
            for (size_t i = 0; i < n->args.size(); i++) inner[f->second.params[i]] = compile(n->args[i], names);
            depth++;
            const Pair r = compile(f->second.body, inner);
            depth--;
            return r;
        }
        case Node::Type::Loop: {
            if (n->op == 'S' && n->args.size() > 3) { formulas = true; return compile(n->args[3], names); }
            if (n->op != '+' && n->op != '*') throw Unsupported{};
            const Pair first = compile(n->args[0], names), last = compile(n->args[1], names);
            if (first.im >= 0 || last.im >= 0 || !constant(first.re) || !constant(last.re)) throw Unsupported{};
            const double from = std::floor(code[first.re].value + 0.5), to = std::floor(code[last.re].value + 0.5);
            if (sums && to - from >= LONG_SUM) return longSum(n, names, from, to - from + 1);
            if (!(to - from < 5000)) throw Unsupported{};
            Pair total{number(n->op == '*')};
            Names inner = names;
            for (double k = from; k <= to; k++) {
                inner[n->name] = {number(k)};
                const Pair term = compile(n->args[2], inner);
                if (n->op == '*') total = times(total, term);
                else total = {add(total.re, term.re), total.im < 0 && term.im < 0 ? -1 : add(imaginary(total), imaginary(term))};
            }
            return total;
        }
        }
        throw Unsupported{};
    }

    Pair call(const Node& n, const Names& names) {
        const std::string& f = n.name;
        const Pair a = compile(n.args[0], names);
        if (n.args.size() == 2) {
            const Pair b = compile(n.args[1], names);
            if (a.im >= 0 || b.im >= 0) throw Unsupported{};
            if (f == "log") return {div(one(Op::Ln, a.re), one(Op::Ln, b.re))};
            const Op op = f == "min" ? Op::Min : f == "max" ? Op::Max : f == "mod" ? Op::Mod : f == "atan" || f == "arctan" ? Op::Atan2 : Op::Call;
            if (op == Op::Call) {
                const auto two = builtinOfTwo(f);
                if (!two) throw Unsupported{};
                if (constant(a.re) && constant(b.re)) {
                    const double r = two(code[a.re].value, code[b.re].value);
                    if (std::isnan(r)) throw Unsupported{};
                    return {number(r)};
                }
                const int i = push(op, a.re, b.re, 0, (double (*)(double))two);
                code[i].function = nullptr; code[i].two = two;
                return {i};
            }
            return {operation(op, a.re, b.re)};
        }
        const bool real = a.im < 0;
        if (f == "exp") return exponential(a);
        if (f == "re" || f == "real") return {a.re};
        if (f == "im" || f == "imag") return {imaginary(a)};
        if (f == "conj") return {a.re, real ? -1 : one(Op::Neg, a.im)};
        if (f == "abs") return {real ? one(Op::Abs, a.re) : operation(Op::Hypot, a.re, a.im)};
        if (f == "arg") return {operation(Op::Atan2, imaginary(a), a.re)};
        if (!real) {
            if (f == "sin") return {mul(one(Op::Sin, a.re), one(Op::Cosh, a.im)), mul(one(Op::Cos, a.re), one(Op::Sinh, a.im))};
            if (f == "cos") return {mul(one(Op::Cos, a.re), one(Op::Cosh, a.im)), one(Op::Neg, mul(one(Op::Sin, a.re), one(Op::Sinh, a.im)))};
            throw Unsupported{};
        }
        static const std::map<std::string, Op> table = {
            {"sin", Op::Sin}, {"cos", Op::Cos}, {"tan", Op::Tan}, {"sinh", Op::Sinh}, {"cosh", Op::Cosh}, {"tanh", Op::Tanh},
            {"ln", Op::Ln}, {"sqrt", Op::Sqrt}, {"cbrt", Op::Cbrt}, {"asin", Op::Asin}, {"arcsin", Op::Asin}, {"acos", Op::Acos},
            {"arccos", Op::Acos}, {"atan", Op::Atan}, {"arctan", Op::Atan}, {"floor", Op::Floor}, {"ceil", Op::Ceil},
            {"round", Op::Round}, {"sign", Op::Sign}};
        const auto it = table.find(f);
        if (it != table.end()) return {one(it->second, a.re)};
        if (f == "sec") return {div(number(1), one(Op::Cos, a.re))};
        if (f == "csc") return {div(number(1), one(Op::Sin, a.re))};
        if (f == "cot") return {div(one(Op::Cos, a.re), one(Op::Sin, a.re))};
        if (f == "log") return {div(one(Op::Ln, a.re), number(std::log(10.0)))};
        double (*const function)(double) = builtinFunction(f);
        if (!function) throw Unsupported{};
        return {operation(Op::Call, a.re, -1, function)};
    }

    // Removes what is not used, and gives the registers that are free to the next operations
    void finish(Tape& tape, Pair result) {
        // First what does not depend on the inputs that vary, and it keeps its registers
        int fixed = -1;
        if (!varies.empty()) {
            std::vector<bool> late(code.size());
            std::vector<int> moved(code.size());
            std::vector<Tape::Instruction> sorted;
            for (size_t i = 0; i < code.size(); i++) {
                const Tape::Instruction& x = code[i];
                late[i] = (x.op == Op::Input && varies[x.input]) || (x.a >= 0 && late[x.a]) || (x.b >= 0 && late[x.b]);
            }
            for (const bool second : {false, true}) {
                if (second) fixed = (int)sorted.size();
                for (size_t i = 0; i < code.size(); i++) {
                    if (late[i] != second) continue;
                    moved[i] = (int)sorted.size();
                    sorted.push_back(code[i]);
                    if (code[i].a >= 0) sorted.back().a = moved[code[i].a];
                    if (code[i].b >= 0) sorted.back().b = moved[code[i].b];
                }
            }
            code = sorted;
            result.re = moved[result.re];
            if (result.im >= 0) result.im = moved[result.im];
        }
        std::vector<int> last(code.size(), -1);
        const int end = (int)code.size();
        last[result.re] = end;
        if (result.im >= 0) last[result.im] = end;
        for (int i = end; i-- > 0;) {
            if (last[i] < 0) continue;
            for (const int x : {code[i].a, code[i].b}) if (x >= 0) last[x] = std::max(last[x], i);
        }
        std::vector<int> place(code.size(), -1), available;
        int count = 0;
        for (int i = 0; i < end; i++)
            if (last[i] >= 0 && constant(i)) { place[i] = count++; tape.code_.push_back(code[i]); tape.code_.back().out = place[i]; }
        tape.constants_ = count;
        for (int i = 0; i < end; i++) {
            if (i == fixed) tape.split_ = tape.code_.size();
            if (last[i] < 0 || constant(i)) continue;
            // The result cannot use the place of its operands, which the kernels read at the same time
            if (available.empty()) place[i] = count++;
            else { place[i] = available.back(); available.pop_back(); }
            Tape::Instruction x = code[i];
            const int a = x.a, b = x.b;
            x.out = place[i];
            if (a >= 0) x.a = place[a];
            if (b >= 0) x.b = place[b];
            tape.code_.push_back(x);
            if (a >= 0 && last[a] == i && !constant(a) && (a >= fixed || i < fixed)) available.push_back(place[a]);
            if (b >= 0 && b != a && last[b] == i && !constant(b) && (b >= fixed || i < fixed)) available.push_back(place[b]);
        }
        if (fixed >= end) tape.split_ = tape.code_.size();
        tape.registers_ = count;
        for (const Tape::Instruction& x : tape.code_)
            switch (x.op) {
            case Op::Div: { bool fixed = false; for (const Tape::Instruction& y : tape.code_) if (y.op == Op::Constant && y.out == x.b) fixed = true; if (!fixed) tape.jumps_ = true; break; }
            case Op::Pow: case Op::Mod: case Op::Atan2: case Op::Tan: case Op::Ln: case Op::Floor: case Op::Ceil: case Op::Round: case Op::Sign:
            case Op::Call: case Op::When: tape.jumps_ = true; break;
            default: break;
            }
        tape.formulas_ = formulas;
        tape.re_ = place[result.re];
        tape.im_ = result.im < 0 ? -1 : place[result.im];
    }
};

std::shared_ptr<const Tape> Tape::build(const NodePtr& node, const Values& constants, const Functions& functions,
                                        const std::vector<std::string>& inputs) {
    try {
        TapeBuilder b(constants, functions);
        TapeBuilder::Names names;
        for (size_t i = 0; i < inputs.size(); i++) {
            Instruction x;
            x.op = Op::Input; x.input = (int)i;
            names[inputs[i]] = {(int)b.code.size()};
            b.code.push_back(x);
        }
        const TapeBuilder::Pair result = b.compile(node, names);
        auto tape = std::make_shared<Tape>();
        b.finish(*tape, result);
        return tape;
    } catch (const Unsupported&) {
        return nullptr;
    }
}

static thread_local std::vector<double> memory;

double Tape::cost() const {
    double total = 0;
    for (const Instruction& x : code_) switch (x.op) {
    case Op::Constant: case Op::Input: break;
    case Op::Call: total += 70; break;
    case Op::Pow: total += 12; break;
    case Op::Sin: case Op::Cos: case Op::Tan: case Op::Sinh: case Op::Cosh: case Op::Tanh: case Op::Exp: case Op::Ln: case Op::Atan2: case Op::Cbrt:
    case Op::Asin: case Op::Acos: case Op::Atan: total += 6; break;
    case Op::Div: case Op::Sqrt: case Op::Hypot: total += 3; break;
    default: total++;
    }
    return total;
}

bool Tape::execute(size_t from, size_t to, const double* const* inputs, int n, bool single) const {
    if (memory.size() < (size_t)registers_ * BLOCK) memory.resize((size_t)registers_ * BLOCK);
    double* const base = memory.data();
    auto at = [&](int r) { return base + (size_t)r * BLOCK; };
    for (size_t i = from; i < to; i++) {
        const Instruction& x = code_[i];
        double* const out = at(x.out);
        switch (x.op) {
        case Op::Constant: std::fill(out, out + n, x.value); break;
        case Op::Input: std::copy(inputs[x.input], inputs[x.input] + n, out); break;
        case Op::Call:
            if (x.two) for (int i = 0; i < n; i++) out[i] = x.two(at(x.a)[i], at(x.b)[i]);
            else for (int i = 0; i < n; i++) out[i] = x.function(at(x.a)[i]);
            break;
        default: kernel((int)x.op, at(x.a), x.b < 0 ? nullptr : at(x.b), out, n);
        }
        if (x.op == Op::Pow || x.op == Op::Ln || x.op == Op::Sqrt || x.op == Op::Asin || x.op == Op::Acos)
            for (int i = 0; i < n; i++) if (std::isnan(out[i])) return false;
        if (single) for (int i = 0; i < n; i++) out[i] = (float)out[i];
    }
    return true;
}

bool Tape::finish(const double* const* inputs, int n, double* re, double* im) const {
    if (!execute(split_, code_.size(), inputs, n)) return false;
    auto copy = [&](int r, double* out) { const double* p = memory.data() + (size_t)r * BLOCK; std::copy(p, p + n, out); };
    copy(re_, re);
    if (im && im_ >= 0) copy(im_, im);
    return true;
}

bool Tape::run(const double* const* inputs, int n, double* re, double* im) const {
    return execute(0, split_, inputs, n) && finish(inputs, n, re, im);
}

bool Tape::runSingle(const double* const* inputs, int n, double* re, double* im) const {
    if (!execute(0, code_.size(), inputs, n, true)) return false;
    auto copy = [&](int r, double* out) { const double* p = memory.data() + (size_t)r * BLOCK; std::copy(p, p + n, out); };
    copy(re_, re);
    if (im && im_ >= 0) copy(im_, im);
    return true;
}

Interval Tape::run(const Interval* inputs) const {
    std::vector<const Interval*> places;
    for (int i = 0; i < 3; i++) places.push_back(inputs + i);
    for (const Instruction& x : code_) if (x.op == Op::Input) while ((int)places.size() <= x.input) places.push_back(inputs + places.size());
    Interval r;
    run(places.data(), 1, &r);
    return r;
}

namespace {

// Two numbers at a time. The compiler does not do it alone with comparisons
#if defined(_M_X64) || defined(__x86_64__)
using Two = __m128d;
Two load(const double* p) { return _mm_loadu_pd(p); }
void store(double* p, Two v) { _mm_storeu_pd(p, v); }
Two both(double v) { return _mm_set1_pd(v); }
Two smaller(Two a, Two b) { return _mm_min_pd(a, b); }
Two larger(Two a, Two b) { return _mm_max_pd(a, b); }
Two times(Two a, Two b) { return _mm_mul_pd(a, b); }
Two plus(Two a, Two b) { return _mm_add_pd(a, b); }
Two absolute(Two a) { return _mm_andnot_pd(_mm_set1_pd(-0.0), a); }
Two number(Two a) { return _mm_cmpord_pd(a, a); }                          // all ones where a is not NaN
Two positive(Two a) { return _mm_cmpge_pd(a, _mm_setzero_pd()); }
Two choose(Two mask, Two a, Two b) { return _mm_or_pd(_mm_and_pd(mask, a), _mm_andnot_pd(mask, b)); }
Two also(Two a, Two b) { return _mm_and_pd(a, b); }
const int STEP = 2;
#else
using Two = double;
Two load(const double* p) { return *p; }
void store(double* p, Two v) { *p = v; }
Two both(double v) { return v; }
Two smaller(Two a, Two b) { return a < b ? a : b; }
Two larger(Two a, Two b) { return a > b ? a : b; }
Two times(Two a, Two b) { return a * b; }
Two plus(Two a, Two b) { return a + b; }
Two absolute(Two a) { return std::fabs(a); }
Two number(Two a) { return a == a; }
Two positive(Two a) { return a >= 0; }
Two choose(Two mask, Two a, Two b) { return mask != 0 ? a : b; }
Two also(Two a, Two b) { return a != 0 && b != 0; }
const int STEP = 1;
#endif

} // namespace

// Each register has the n lowest values and then the n highest ones, so the same kernels are used
void Tape::run(const Interval* const* inputs, int count, Interval* results) const {
    const int n = count + count % 2;
    const double INF = std::numeric_limits<double>::infinity();
    thread_local std::vector<double> memory;
    const size_t stride = 2 * (size_t)n;
    if (memory.size() < (registers_ + 2) * stride) memory.resize((registers_ + 2) * stride);
    double* const base = memory.data();
    double* const extra = base + registers_ * stride;             // for the steps of an operation
    double* const extra2 = extra + stride;
    double scale[BLOCK + 1] = {};                                 // of the numbers in the last sum, for the final margin

    for (const Instruction& x : code_) {
        double *const low = base + x.out * stride, *const high = low + n;
        const double *const al = x.a < 0 ? nullptr : base + x.a * stride, *const ah = al + (al ? n : 0);
        const double *const bl = x.b < 0 ? nullptr : base + x.b * stride, *const bh = bl + (bl ? n : 0);
        // The function only grows, so the ends give the ends
        auto growing = [&] { kernel((int)x.op, al, nullptr, low, 2 * n); };
        // Smallest and largest of f(low) and f(high), which are in extra
        auto order = [&] {
            for (int i = 0; i < n; i += STEP) {
                const Two u = load(extra + i), v = load(extra + n + i);
                store(low + i, smaller(u, v)); store(high + i, larger(u, v));
            }
        };
        auto unknown = [&](int i) { low[i] = -INF; high[i] = INF; };
        auto wave = [&](double maximum) {                         // sin and cos
            const double PERIOD = 6.283185307179586;
            kernel((int)x.op, al, nullptr, extra, 2 * n);
            order();
            // Periods until each end, counted from a maximum: a change means that it is inside
            for (int i = 0; i < 2 * n; i++) extra[i] = (al[i] - maximum) * (1 / PERIOD) + (i < n ? -1e-9 : 1e-9);
            for (int i = 0; i < 2 * n; i++) extra2[i] = extra[i] + 0.5;
            kernel((int)Op::Floor, extra, nullptr, extra, 2 * n);
            kernel((int)Op::Floor, extra2, nullptr, extra2, 2 * n);
            for (int i = 0; i < n; i++) {
                const bool wide = !(ah[i] - al[i] < PERIOD) || !(al[i] > -1e9) || !(ah[i] < 1e9);
                if (wide || extra[i] != extra[n + i]) high[i] = 1;
                if (wide || extra2[i] != extra2[n + i]) low[i] = -1;
            }
        };
        bool exact = false;                                       // the result needs no margin
        switch (x.op) {
        case Op::Constant: std::fill(low, low + 2 * n, x.value); exact = true; break;
        case Op::Input: for (int i = 0; i < n; i++) { const Interval& v = inputs[x.input][std::min(i, count - 1)]; low[i] = v.low; high[i] = v.high; } exact = true; break;
        case Op::Neg: for (int i = 0; i < n; i++) { const double l = -ah[i], h = -al[i]; low[i] = l; high[i] = h; } exact = true; break;
        case Op::Add: for (int i = 0; i < n; i++) { low[i] = al[i] + bl[i]; high[i] = ah[i] + bh[i]; } break;
        case Op::Sub:
            if (x.a == x.b) { std::fill(low, low + 2 * n, 0.0); break; }
            for (int i = 0; i < n; i++) { low[i] = al[i] - bh[i]; high[i] = ah[i] - bl[i]; }
            break;
        case Op::Mul:
            if (x.a == x.b) {
                for (int i = 0; i < n; i += STEP) {
                    const Two l = load(al + i), h = load(ah + i), u = times(l, l), v = times(h, h);
                    store(high + i, larger(u, v));
                    store(low + i, choose(also(positive(h), positive(times(l, both(-1)))), both(0), smaller(u, v)));
                }
                break;
            }
            for (int i = 0; i < n; i += STEP) {
                const Two l = load(al + i), h = load(ah + i), L = load(bl + i), H = load(bh + i);
                Two p[4] = {times(l, L), times(l, H), times(h, L), times(h, H)};
                for (Two& v : p) v = choose(number(v), v, both(0));    // 0 by infinity is 0
                store(low + i, smaller(smaller(p[0], p[1]), smaller(p[2], p[3])));
                store(high + i, larger(larger(p[0], p[1]), larger(p[2], p[3])));
            }
            break;
        case Op::Div:
            for (int i = 0; i < n; i++) {
                if (!(bl[i] > 0 || bh[i] < 0)) { unknown(i); continue; }
                const double u = 1 / bh[i], v = 1 / bl[i];
                double p = al[i] * u, q = al[i] * v, r = ah[i] * u, s = ah[i] * v;
                p = p == p ? p : 0; q = q == q ? q : 0; r = r == r ? r : 0; s = s == s ? s : 0;
                low[i] = std::min(std::min(p, q), std::min(r, s)); high[i] = std::max(std::max(p, q), std::max(r, s));
            }
            break;
        case Op::Pow:
            for (int i = 0; i < n; i++) {
                const double p[4] = {std::pow(al[i], bl[i]), std::pow(al[i], bh[i]), std::pow(ah[i], bl[i]), std::pow(ah[i], bh[i])};
                if (al[i] > 0 && std::none_of(p, p + 4, [](double v) { return std::isnan(v); })) {
                    low[i] = *std::min_element(p, p + 4); high[i] = *std::max_element(p, p + 4);
                } else unknown(i);
            }
            break;
        case Op::Min: case Op::Max: kernel((int)x.op, al, bl, low, 2 * n); break;
        case Op::Atan2: for (int i = 0; i < n; i++) { low[i] = -3.1415926535897936; high[i] = 3.1415926535897936; } break;
        case Op::Hypot:
            for (int i = 0; i < n; i++) {
                const double a = std::fabs(al[i]), A = std::fabs(ah[i]), b = std::fabs(bl[i]), B = std::fabs(bh[i]);
                low[i] = std::hypot(al[i] <= 0 && ah[i] >= 0 ? 0 : std::min(a, A), bl[i] <= 0 && bh[i] >= 0 ? 0 : std::min(b, B));
                high[i] = std::hypot(std::max(a, A), std::max(b, B));
            }
            break;
        case Op::Sin: wave(1.5707963267948966); break;
        case Op::Cos: wave(0); break;
        case Op::Tan:
            growing();
            for (int i = 0; i < n; i++) {                         // without a pole inside
                const double PI = 3.141592653589793;
                if (!(ah[i] - al[i] < 3.14) || !(std::fabs(al[i]) < 1e9) || low[i] > high[i] ||
                    std::floor(al[i] / PI + 0.5) != std::floor(ah[i] / PI + 0.5)) unknown(i);
            }
            break;
        case Op::Cosh:
            kernel((int)x.op, al, nullptr, extra, 2 * n);
            order();
            for (int i = 0; i < n; i++) if (al[i] <= 0 && ah[i] >= 0) low[i] = 1;
            break;
        case Op::Abs:
            kernel((int)x.op, al, nullptr, extra, 2 * n);
            order();
            for (int i = 0; i < n; i++) if (al[i] <= 0 && ah[i] >= 0) low[i] = 0;
            exact = true;
            break;
        // Outside the domain the value is complex, and it can become real again later
        case Op::Ln: growing(); for (int i = 0; i < n; i++) if (!(al[i] > 0)) unknown(i); break;
        case Op::Sqrt: growing(); for (int i = 0; i < n; i++) if (!(al[i] >= 0)) unknown(i); break;
        case Op::Asin: growing(); for (int i = 0; i < n; i++) if (!(al[i] >= -1 && ah[i] <= 1)) unknown(i); break;
        case Op::Acos:
            kernel((int)x.op, al, nullptr, extra, 2 * n);
            for (int i = 0; i < n; i++) { low[i] = extra[n + i]; high[i] = extra[i]; if (!(al[i] >= -1 && ah[i] <= 1)) unknown(i); }
            break;
        case Op::Sinh: case Op::Tanh: case Op::Exp: case Op::Cbrt: case Op::Atan: growing(); break;
        case Op::Floor: case Op::Ceil: case Op::Round: case Op::Sign: growing(); exact = true; break;
        case Op::Mod: for (int i = 0; i < n; i++) if (bl[i] > 0) { low[i] = 0; high[i] = bh[i]; } else if (bh[i] < 0) { low[i] = bl[i]; high[i] = 0; } else unknown(i); break;
        case Op::Call: for (int i = 0; i < n; i++) unknown(i); break;
        case Op::Less: for (int i = 0; i < n; i++) { low[i] = ah[i] < bl[i]; high[i] = !(al[i] >= bh[i]); } exact = true; break;
        case Op::LessEqual: for (int i = 0; i < n; i++) { low[i] = ah[i] <= bl[i]; high[i] = !(al[i] > bh[i]); } exact = true; break;
        case Op::Equal: for (int i = 0; i < n; i++) { low[i] = al[i] == bh[i] && ah[i] == bl[i]; high[i] = !(al[i] > bh[i] || ah[i] < bl[i]); } exact = true; break;
        case Op::When:
            for (int i = 0; i < n; i++) {
                const bool never = al[i] == 0 && ah[i] == 0, always = al[i] > 0 || ah[i] < 0;
                if (never) low[i] = high[i] = 0;
                else if (std::isnan(bl[i])) unknown(i);
                else { const double l = bl[i], h = bh[i]; low[i] = always ? l : std::min(l, 0.0); high[i] = always ? h : std::max(h, 0.0); }
            }
            break;
        }
        if (!exact)
            for (int i = 0; i < n; i += STEP) {
                Two l = load(low + i), h = load(high + i);
                l = plus(l, times(absolute(l), both(-1e-14))); h = plus(h, times(absolute(h), both(1e-14)));
                const Two good = also(number(l), number(h));
                store(low + i, choose(good, l, both(-INF))); store(high + i, choose(good, h, both(INF)));
            }
        if (&x != &code_.back()) continue;
        if (x.op == Op::Add || x.op == Op::Sub)
            for (int i = 0; i < n; i++) scale[i] = std::max(std::max(std::fabs(al[i]), std::fabs(ah[i])), std::max(std::fabs(bl[i]), std::fabs(bh[i])));
        else
            for (int i = 0; i < n; i++) scale[i] = std::max(std::fabs(low[i]), std::fabs(high[i]));
    }
    const double *const low = base + re_ * stride, *const high = low + n;
    for (int i = 0; i < count; i++) {
        const double margin = std::isfinite(scale[i]) ? 2e-6 * scale[i] : 0;   // numbers of 7 digits
        results[i] = {low[i] - margin, high[i] + margin};
    }
}

// ------------------------------------------------------------ Long sums

namespace {

// The functions of the user are replaced by their body, so inside a sum there are only coordinates,
// constants and indices. Each index gets a new name, to not mix it with others
NodePtr writeOut(const NodePtr& n, const std::map<std::string, NodePtr>& names, const Functions& functions, int& count, int depth) {
    if (++count > 50000 || depth > 50) throw Unsupported{};
    if (n->type == Node::Type::Variable) {
        const auto it = names.find(n->name);
        return it == names.end() ? n : it->second;
    }
    if (n->args.empty()) return n;
    if (n->type == Node::Type::UserCall) {
        const auto f = functions.find(n->name);
        if (f == functions.end() || !f->second.body || f->second.params.size() != n->args.size()) throw Unsupported{};
        std::map<std::string, NodePtr> inner;
        for (size_t i = 0; i < n->args.size(); i++) inner[f->second.params[i]] = writeOut(n->args[i], names, functions, count, depth);
        return writeOut(f->second.body, inner, functions, count, depth + 1);
    }
    auto copy = std::make_shared<Node>(*n);
    if (n->type != Node::Type::Loop) {
        for (NodePtr& a : copy->args) a = writeOut(a, names, functions, count, depth);
        return copy;
    }
    auto index = std::make_shared<Node>();
    index->type = Node::Type::Variable;
    index->name = copy->name = "#" + std::to_string(count);
    std::map<std::string, NodePtr> inner = names;
    inner[n->name] = index;
    for (size_t i = 0; i < n->args.size(); i++) copy->args[i] = writeOut(n->args[i], i == 2 ? inner : names, functions, count, depth);
    return copy;
}

double part(double re, double im, int which) {
    return which == 0 ? re : which == 1 ? im : which == 2 ? std::hypot(re, im) : std::atan2(im + 0.0, re);
}

} // namespace

std::shared_ptr<const LongFunction> LongFunction::build(const NodePtr& node, const Values& constants, const Functions& functions,
                                                        const std::vector<std::string>& inputs, int complexAs) {
    auto f = std::make_shared<LongFunction>();
    f->node_ = node; f->constants_ = constants; f->functions_ = functions; f->names_ = inputs; f->complexAs_ = complexAs;
    try {
        int count = 0;
        const NodePtr plain = writeOut(node, {}, functions, count, 0);
        TapeBuilder b(f->constants_, f->functions_);
        b.sums = &f->sums_;
        b.coordinates = inputs;
        TapeBuilder::Names names;
        for (size_t i = 0; i < inputs.size(); i++) names[inputs[i]] = {b.input((int)i)};
        const TapeBuilder::Pair result = b.compile(plain, names);
        auto tape = std::make_shared<Tape>();
        b.finish(*tape, result);
        f->tape_ = tape;
        f->formulas_ = tape->usesFormulas();
        f->complex_ = tape->complex();
        for (const Sum& s : f->sums_) f->terms_ += s.count;
    } catch (const Unsupported&) {
        f->tape_ = nullptr;
        f->sums_.clear();
    }
    return f;
}

// Adds the terms of a sum at many points. False when some term left its domain
bool LongFunction::add(const Sum& sum, const double* const* inputs, size_t count, double* re, double* im, const std::function<void(double)>& progress) const {
    static constexpr int BLOCK = Tape::BLOCK, GROUP = 256;
    const bool complex = sum.body->complex();
    const double blocks = std::ceil(sum.count / BLOCK);
    const int parts = (int)std::clamp(blocks / 8, 1.0, 64.0), groups = (int)((count + GROUP - 1) / GROUP);
    std::vector<double> partRe((size_t)parts * count, sum.product), partIm(complex ? partRe.size() : 0, 0.0);
    std::atomic<bool> good{true};
    std::atomic<int> finished{0};
    const size_t fixed = names_.size();
    parallelFor(parts * groups, [&](int task) {
        const int p = task / groups;
        const size_t start = (size_t)(task % groups) * GROUP, end = std::min(count, start + GROUP);
        double index[BLOCK], r[BLOCK], i[BLOCK];
        std::vector<double> places((fixed + 2 * sum.tables.size()) * BLOCK);
        std::vector<const double*> pointers(fixed + 1 + 2 * sum.tables.size());
        for (size_t k = 0; k < fixed; k++) pointers[k] = &places[k * BLOCK];
        pointers[fixed] = index;
        for (size_t k = 0; k < 2 * sum.tables.size(); k++) pointers[fixed + 1 + k] = &places[(fixed + k) * BLOCK];
        double* const totalRe = &partRe[(size_t)p * count];
        double* const totalIm = complex ? &partIm[(size_t)p * count] : nullptr;
        const double from = std::floor(blocks * p / parts), to = std::floor(blocks * (p + 1) / parts);
        for (double block = from; block < to && good; block++) {
            Background::spend((long)(end - start) * BLOCK / 8);
            const int n = (int)std::min((double)BLOCK, sum.count - block * BLOCK);
            for (int k = 0; k < n; k++) index[k] = sum.first + block * BLOCK + k;
            for (size_t t = 0; t < sum.tables.size(); t++) {
                std::vector<Value> values(n);
                computeMany(sum.tables[t], sum.index, index, n, constants_, functions_, values.data());
                double* const place = &places[(fixed + 2 * t) * BLOCK];
                for (int k = 0; k < n; k++) { place[k] = values[k].re; place[BLOCK + k] = values[k].im; }
            }
            if (!sum.body->start(pointers.data(), n)) { good = false; return; }
            for (size_t x = start; x < end; x++) {
                for (size_t k = 0; k < fixed; k++) std::fill_n(&places[k * BLOCK], n, inputs[k][x]);
                if (!sum.body->finish(pointers.data(), n, r, i)) { good = false; return; }
                if (!sum.product) {
                    double four[4] = {};                 // the compiler can use vectors
                    int k = 0;
                    for (; k + 4 <= n; k += 4) for (int j = 0; j < 4; j++) four[j] += r[k + j];
                    double total = (four[0] + four[1]) + (four[2] + four[3]);
                    for (; k < n; k++) total += r[k];
                    totalRe[x] += total;
                    if (complex) for (k = 0; k < n; k++) totalIm[x] += i[k];
                } else if (!complex) for (int k = 0; k < n; k++) totalRe[x] *= r[k];
                else for (int k = 0; k < n; k++) {
                    const double a = totalRe[x], b = totalIm[x];
                    totalRe[x] = a * r[k] - b * i[k]; totalIm[x] = a * i[k] + b * r[k];
                }
            }
        }
        progress((double)++finished / (parts * groups));
    });
    if (!good) return false;
    for (size_t x = 0; x < count; x++) {
        double a = sum.product, b = 0;
        for (int p = 0; p < parts; p++) {
            const double c = partRe[p * count + x], d = complex ? partIm[p * count + x] : 0;
            if (!sum.product) { a += c; b += d; }
            else { const double e = a * c - b * d; b = a * d + b * c; a = e; }
        }
        re[x] = a; im[x] = b;
    }
    return true;
}

void LongFunction::run(const double* const* inputs, size_t count, double* results, double from, double share) const {
    const double NONE = std::numeric_limits<double>::quiet_NaN();
    const size_t fixed = names_.size(), BLOCK = Tape::BLOCK, STEP = 16384;
    bool fast = tape_ != nullptr;
    for (size_t first = 0; first < count && fast; first += STEP) {     // so the memory has a limit
        const size_t n = std::min(STEP, count - first);
        std::vector<const double*> places(fixed + 2 * sums_.size());
        for (size_t k = 0; k < fixed; k++) places[k] = inputs[k] + first;
        std::vector<std::vector<double>> totals(2 * sums_.size(), std::vector<double>(n));
        double before = 0;
        for (size_t s = 0; s < sums_.size() && fast; s++) {
            const double weight = sums_[s].count / std::max(terms_, 1.0);
            fast = add(sums_[s], places.data(), n, totals[2 * s].data(), totals[2 * s + 1].data(), [&](double done) {
                Background::progress(from + share * (first + n * (before + weight * done)) / count);
            });
            before += weight;
            places[fixed + 2 * s] = totals[2 * s].data(); places[fixed + 2 * s + 1] = totals[2 * s + 1].data();
        }
        if (!fast) break;
        auto block = [&](int g) {
            Background::spend((long)(tape_->size() * BLOCK / 16));
            const size_t start = g * BLOCK, end = std::min(n, start + BLOCK);
            std::vector<const double*> p(places);
            for (const double*& x : p) x += start;
            double re[Tape::BLOCK], im[Tape::BLOCK];
            const bool all = tape_->run(p.data(), (int)(end - start), re, im);
            for (size_t i = start; i < end; i++) {
                bool ok = all;
                if (!all) {
                    std::vector<const double*> one(places);
                    for (const double*& x : one) x += i;
                    ok = tape_->run(one.data(), 1, &re[i - start], &im[i - start]);
                }
                results[first + i] = !ok ? NONE : complex_ ? (complexAs_ < 0 ? NONE : part(re[i - start], im[i - start], complexAs_)) : re[i - start];
            }
        };
        const int blocks = (int)((n + BLOCK - 1) / BLOCK);
        if (n * tape_->size() < 20000) for (int g = 0; g < blocks; g++) block(g); else parallelFor(blocks, block);
    }
    if (!fast) { slow(inputs, count, results, from, share); return; }
    if (!formulas_) return;
    // The places where a formula is 0/0
    std::vector<size_t> bad;
    for (size_t i = 0; i < count; i++) if (!std::isfinite(results[i])) bad.push_back(i);
    if (bad.empty()) return;
    std::vector<std::vector<double>> places(fixed, std::vector<double>(bad.size()));
    std::vector<const double*> pointers;
    for (size_t k = 0; k < fixed; k++) { for (size_t i = 0; i < bad.size(); i++) places[k][i] = inputs[k][bad[i]]; pointers.push_back(places[k].data()); }
    std::vector<double> values(bad.size());
    slow(pointers.data(), bad.size(), values.data(), from + share, 0);
    for (size_t i = 0; i < bad.size(); i++) results[bad[i]] = values[i];
}

// One point after another with Evaluator, for what has other operations or complex numbers in the middle
void LongFunction::slow(const double* const* inputs, size_t count, double* results, double from, double share) const {
    const double NONE = std::numeric_limits<double>::quiet_NaN();
    const size_t GROUP = 16;
    std::atomic<size_t> finished{0};
    parallelFor((int)((count + GROUP - 1) / GROUP), [&](int g) {
        const size_t start = g * GROUP, end = std::min(count, start + GROUP);
        const int n = (int)(end - start);
        std::vector<const double*> places(inputs, inputs + names_.size());
        for (const double*& p : places) p += start;
        std::vector<Value> values(n);
        try { computeMany(node_, names_, places.data(), n, constants_, functions_, values.data()); }
        catch (const ExpressionError&) { values.assign(n, NONE); }
        for (int k = 0; k < n; k++) results[start + k] = !values[k].complex || std::fabs(values[k].im) <= 1e-12 * std::fabs(values[k].re) || values[k].im == 0
                ? values[k].re : !complex_ || complexAs_ < 0 ? NONE : part(values[k].re, values[k].im, complexAs_);
        Background::progress(from + share * (finished += end - start) / count);
    });
}
