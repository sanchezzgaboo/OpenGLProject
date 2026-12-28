// A list of steps instead of a tree: many points at the same time, and intervals. Also the sums with many terms. See tape.h
#include "language/tape.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstring>
#include <map>
#include <set>
#include <tuple>

#if defined(_MSC_VER)
#include <intrin.h>
#elif defined(__x86_64__)
#include <emmintrin.h>
#endif

bool kernelBasic(int op, const double* a, const double* b, double* r, int n);
void powersBasic(const double* cr, const double* ci, int terms, const double* zr, const double* zi, double* re, double* im, int n);
#ifdef HAVE_AVX2_KERNELS
bool kernelAvx2(int op, const double* a, const double* b, double* r, int n);
void powersAvx2(const double* cr, const double* ci, int terms, const double* zr, const double* zi, double* re, double* im, int n);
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
const double WAVES = 24;                         // the same when they are waves, see LongFunction::Wave

using Kernel = bool (*)(int, const double*, const double*, double*, int);

const Kernel kernel = [] {
#ifdef HAVE_AVX2_KERNELS
    if (processorHasAvx2()) return kernelAvx2;
#endif
    return kernelBasic;
}();
const auto powers = [] {
#ifdef HAVE_AVX2_KERNELS
    if (processorHasAvx2()) return powersAvx2;
#endif
    return powersBasic;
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

    bool waves(LongFunction::Sum& sum, const NodePtr& body, const Values& known) const;     // false when they are not waves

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
        if (!sum.product && waves(sum, n->args[2], known)) {
            sums->push_back(sum);
            const int at = (int)coordinates.size() + 2 * ((int)sums->size() - 1), re = input(at);
            return {re, sum.complex ? input(at + 1) : -1};
        }
        if (count < LONG_SUM) throw Unsupported{};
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
            if ((n->op != '+' && n->op != '*') || isEndless(n->args[0]) || isEndless(n->args[1])) throw Unsupported{};
            const Pair first = compile(n->args[0], names), last = compile(n->args[1], names);
            if (first.im >= 0 || last.im >= 0 || !constant(first.re) || !constant(last.re)) throw Unsupported{};
            const double from = std::floor(code[first.re].value + 0.5), to = std::floor(code[last.re].value + 0.5);
            if (sums && to - from >= LONG_SUM) return longSum(n, names, from, to - from + 1);
            if (sums && n->op == '+' && to - from >= WAVES && usesCoordinates(n->args[2])) try { return longSum(n, names, from, to - from + 1); } catch (const Unsupported&) {}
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
        // These two are written with a root and a logarithm, which find where the result is complex
        if (f == "acosh" || f == "arccosh") return {one(Op::Ln, add(a.re, mul(one(Op::Sqrt, sub(a.re, number(1))), one(Op::Sqrt, add(a.re, number(1))))))};
        if (f == "atanh" || f == "arctanh") return {mul(number(0.5), one(Op::Ln, div(add(number(1), a.re), sub(number(1), a.re))))};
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

// Writes a term as a sum of factor(n) cos(n A + B + phase(n)) and factor(n) e^(n A + B + phase(n))
class WaveFinder {
public:
    struct Term { NodePtr factor, slope, shift, phase; char kind; };       // c: cosine, e: exponential, 1: only the factor. A null is 0
    struct NotWaves {};

    WaveFinder(const std::string& index, const std::vector<std::string>& coordinates) : index_(index), coordinates_(coordinates.begin(), coordinates.end()) {}

    std::vector<Term> split(const NodePtr& n) {
        if (++steps_ > 3000) throw NotWaves{};
        if (!moves(n)) return {{n, nullptr, nullptr, nullptr, '1'}};
        std::vector<Term> out;
        const auto scaled = [](std::vector<Term> t, const auto& change) { for (Term& x : t) x.factor = change(x.factor); return t; };
        switch (n->type) {
        case Node::Type::Theorem: return split(n->args[0]);
        case Node::Type::Negate: return scaled(split(n->args[0]), [&](const NodePtr& f) { return negative(f); });
        case Node::Type::Binary: {
            const NodePtr &a = n->args[0], &b = n->args[1];
            if (n->op == '+' || n->op == '-') {
                out = split(a);
                std::vector<Term> more = split(b);
                if (n->op == '-') more = scaled(more, [&](const NodePtr& f) { return negative(f); });
                out.insert(out.end(), more.begin(), more.end());
                if (out.size() > 16) throw NotWaves{};
                return out;
            }
            if (n->op == '*' && !moves(a)) return scaled(split(b), [&](const NodePtr& f) { return binary('*', a, f); });
            if (n->op == '*' && !moves(b)) return scaled(split(a), [&](const NodePtr& f) { return binary('*', f, b); });
            if (n->op == '/' && !moves(b)) return scaled(split(a), [&](const NodePtr& f) { return binary('/', f, b); });
            if (n->op == '^' && a->type == Node::Type::Number && a->value == 2.71828182845904523536) return {wave(b, 'e')};
            throw NotWaves{};
        }
        case Node::Type::Call:
            if (n->args.size() != 1) throw NotWaves{};
            if (n->name == "exp") return {wave(n->args[0], 'e')};
            if (n->name == "cos") return {wave(n->args[0], 'c')};
            if (n->name == "sin") { Term t = wave(n->args[0], 'c'); t.phase = join('-', t.phase, number(1.5707963267948966)); return {t}; }
            throw NotWaves{};
        case Node::Type::Choose: {                               // {n = 0: a, b cos(n x)}
            if (moves(n->args[0])) throw NotWaves{};
            for (const int side : {1, 2}) for (Term& t : split(n->args[side])) {
                t.factor = makeNode(Node::Type::Choose, "", {n->args[0], side == 1 ? t.factor : number(0), side == 1 ? number(0) : t.factor}, n->op);
                out.push_back(t);
            }
            return out;
        }
        default: throw NotWaves{};
        }
    }

private:
    const std::string index_;
    const std::set<std::string> coordinates_;
    int steps_ = 0;

    static NodePtr number(double v) { return makeNode(Node::Type::Number, "", {}, 0, v); }
    static NodePtr binary(char op, const NodePtr& a, const NodePtr& b) { return makeNode(Node::Type::Binary, "", {a, b}, op); }
    static NodePtr negative(const NodePtr& a) { return a ? makeNode(Node::Type::Negate, "", {a}) : a; }
    static NodePtr join(char op, const NodePtr& a, const NodePtr& b) { return !b ? a : a ? binary(op, a, b) : op == '-' ? negative(b) : b; }
    static NodePtr scaled(char op, const NodePtr& a, const NodePtr& by) { return a ? binary(op, a, by) : a; }
    static std::set<std::string> names(const NodePtr& n) { std::set<std::string> v; collectVariables(n, v); return v; }
    bool moves(const NodePtr& n) const { const std::set<std::string> v = names(n); return std::any_of(coordinates_.begin(), coordinates_.end(), [&](const std::string& c) { return v.count(c) != 0; }); }
    bool counts(const NodePtr& n) const { return names(n).count(index_) != 0; }

    Term wave(const NodePtr& angle, char kind) {
        Term t = linear(angle);
        t.factor = number(1); t.kind = kind;
        return t;
    }
    // n = slope * index + shift + phase, where the phase does not depend on the coordinates and the others do not depend on the index
    Term linear(const NodePtr& n) {
        if (++steps_ > 3000) throw NotWaves{};
        if (!moves(n)) return {nullptr, nullptr, nullptr, n, 0};
        if (!counts(n)) return {nullptr, nullptr, n, nullptr, 0};
        const auto each = [](const Term& a, const auto& change) { return Term{nullptr, change(a.slope), change(a.shift), change(a.phase), 0}; };
        if (n->type == Node::Type::Negate) return each(linear(n->args[0]), [&](const NodePtr& x) { return negative(x); });
        if (n->type != Node::Type::Binary) throw NotWaves{};
        const NodePtr &a = n->args[0], &b = n->args[1];
        if (n->op == '+' || n->op == '-') { const Term p = linear(a), q = linear(b); return {nullptr, join(n->op, p.slope, q.slope), join(n->op, p.shift, q.shift), join(n->op, p.phase, q.phase), 0}; }
        if (n->op == '/' && !moves(b) && !counts(b)) return each(linear(a), [&](const NodePtr& x) { return scaled('/', x, b); });
        if (n->op != '*') throw NotWaves{};
        for (const auto& [u, v] : {std::pair{a, b}, std::pair{b, a}}) {
            if (moves(u)) continue;
            if (!counts(u)) return each(linear(v), [&, u = u](const NodePtr& x) { return scaled('*', x, u); });
            if (counts(v)) continue;
            const auto [slope, start] = line(u);                 // (2n - 1) x
            return {nullptr, scaled('*', slope, v), scaled('*', start, v), nullptr, 0};
        }
        throw NotWaves{};
    }
    // n = first * index + second
    std::pair<NodePtr, NodePtr> line(const NodePtr& n) {
        if (++steps_ > 3000) throw NotWaves{};
        if (!counts(n)) return {nullptr, n};
        if (n->type == Node::Type::Variable) return {number(1), nullptr};
        if (n->type == Node::Type::Negate) { const auto [p, q] = line(n->args[0]); return {negative(p), negative(q)}; }
        if (n->type != Node::Type::Binary) throw NotWaves{};
        const NodePtr &a = n->args[0], &b = n->args[1];
        if (n->op == '+' || n->op == '-') { const auto p = line(a), q = line(b); return {join(n->op, p.first, q.first), join(n->op, p.second, q.second)}; }
        if (n->op == '/' && !counts(b)) { const auto [p, q] = line(a); return {scaled('/', p, b), scaled('/', q, b)}; }
        if (n->op == '*' && !counts(a)) { const auto [p, q] = line(b); return {scaled('*', p, a), scaled('*', q, a)}; }
        if (n->op == '*' && !counts(b)) { const auto [p, q] = line(a); return {scaled('*', p, b), scaled('*', q, b)}; }
        throw NotWaves{};
    }
};

bool TapeBuilder::waves(LongFunction::Sum& sum, const NodePtr& body, const Values& known) const {
    using Complex = std::complex<double>;
    if (sum.count > 2e6 || coordinates.empty()) return false;
    try {
        const int count = (int)sum.count, BLOCK = Tape::BLOCK;
        // The values of a formula for all the terms. The Evaluator does the ones that a Tape cannot
        const auto values = [&](const NodePtr& f) {
            std::vector<Complex> out(count);
            const std::shared_ptr<const Tape> tape = Tape::build(f, known, functions, {sum.index});
            const auto block = [&](int g) {
                const int start = g * BLOCK, n = std::min(BLOCK, count - start);
                double index[Tape::BLOCK], re[Tape::BLOCK], im[Tape::BLOCK] = {};
                for (int k = 0; k < n; k++) index[k] = sum.first + start + k;
                const double* input = index;
                const bool all = tape && tape->run(&input, n, re, im);
                Background::spend(tape ? (long)(tape->size() * n / 16) : 1);
                for (int k = 0; k < n; k++) out[start + k] = all ? Complex(re[k], im[k]) : Complex(NAN, NAN);
                std::vector<double> bad;
                for (int k = 0; k < n; k++) if (!std::isfinite(out[start + k].real()) || !std::isfinite(out[start + k].imag())) bad.push_back(index[k]);
                if (bad.empty()) return;
                std::vector<Value> exact(bad.size());
                computeMany(f, sum.index, bad.data(), (int)bad.size(), known, functions, exact.data());
                for (size_t k = 0; k < bad.size(); k++) out[(size_t)(bad[k] - sum.first)] = Complex(exact[k].re, exact[k].complex ? exact[k].im : 0.0);
            };
            const int blocks = (count + BLOCK - 1) / BLOCK;
            if (blocks < 4) for (int g = 0; g < blocks; g++) block(g); else parallelFor(blocks, block);
            return out;
        };
        const auto place = [&](const NodePtr& f, bool real) -> std::shared_ptr<const Tape> {
            if (!f) return nullptr;
            const auto tape = Tape::build(f, known, functions, coordinates);
            if (!tape || (real && tape->complex())) throw WaveFinder::NotWaves{};
            return tape;
        };
        std::vector<LongFunction::Wave> waves;
        std::vector<char> own;                   // of each wave: its values are complex
        const auto store = [&](const std::shared_ptr<const Tape>& slope, const std::shared_ptr<const Tape>& shift, const std::vector<Complex>& c, bool real) {
            auto re = std::make_shared<std::vector<double>>(count), im = std::make_shared<std::vector<double>>(count);
            for (int k = 0; k < count; k++) { (*re)[k] = c[k].real(); (*im)[k] = c[k].imag(); }
            waves.push_back({slope, shift, re, im, real});
        };
        for (const WaveFinder::Term& t : WaveFinder(sum.index, coordinates).split(body)) {
            std::vector<Complex> c = values(t.factor);
            const bool real = std::all_of(c.begin(), c.end(), [](const Complex& x) { return !(x.imag() != 0); });
            if (t.kind == '1') { store(nullptr, nullptr, c, real); sum.complex = sum.complex || !real; continue; }
            std::vector<Complex> phase = t.phase ? values(t.phase) : std::vector<Complex>(count);
            if (t.kind == 'e') {
                for (int k = 0; k < count; k++) c[k] *= std::exp(phase[k]);
                store(place(t.slope, false), place(t.shift, false), c, false);
                const LongFunction::Wave& w = waves.back();
                // Everything is real: e^(-n x)
                if (real && std::all_of(phase.begin(), phase.end(), [](const Complex& x) { return !(x.imag() != 0); }) && (!w.slope || !w.slope->complex()) && (!w.shift || !w.shift->complex())) waves.back().real = true;
                else sum.complex = true;
                continue;
            }
            // A cosine, with the angle multiplied by j
            for (const Complex& x : phase) if (x.imag() != 0) return false;
            const NodePtr j = makeNode(Node::Type::Imaginary, "", {});
            const auto turned = [&](const NodePtr& f, bool back) { place(f, true); NodePtr r = f ? makeNode(Node::Type::Binary, "", {j, f}, '*') : f; return place(back && r ? makeNode(Node::Type::Negate, "", {r}) : r, false); };
            std::vector<Complex> d(count);
            for (int k = 0; k < count; k++) { d[k] = c[k] * std::polar(1.0, -phase[k].real()); c[k] *= std::polar(1.0, phase[k].real()); }
            if (real) { store(turned(t.slope, false), turned(t.shift, false), c, true); continue; }
            for (int k = 0; k < count; k++) { c[k] /= 2; d[k] /= 2; }
            store(turned(t.slope, false), turned(t.shift, false), c, false);
            store(turned(t.slope, true), turned(t.shift, true), d, false);
            sum.complex = true;
        }
        sum.waves = std::move(waves);
        return true;
    } catch (const WaveFinder::NotWaves&) { return false; }
    catch (const Unsupported&) { return false; }
    catch (const ExpressionError&) { return false; }
}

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

// 1 where n has a value and 0 where a restriction leaves it without one. Null when it always has a value
NodePtr definedPart(const NodePtr& n) {
    const auto number = [](double v) { return makeNode(Node::Type::Number, "", {}, 0, v); };
    if (n->type == Node::Type::Number) return std::isnan(n->value) ? number(0) : nullptr;
    if (n->type == Node::Type::Loop || n->type == Node::Type::Variable) return nullptr;
    if (n->type == Node::Type::Choose) {
        const NodePtr a = definedPart(n->args[1]), b = definedPart(n->args[2]);
        return a || b ? makeNode(Node::Type::Choose, "", {n->args[0], a ? a : number(1), b ? b : number(1)}, n->op) : nullptr;
    }
    NodePtr all;
    for (const NodePtr& x : n->args) if (const NodePtr d = definedPart(x)) all = all ? makeNode(Node::Type::Binary, "", {all, d}, '*') : d;
    return all;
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
        if (f->formulas_) if (const NodePtr defined = definedPart(plain)) f->defined_ = Tape::build(defined, f->constants_, f->functions_, inputs);
    } catch (const Unsupported&) {
        f->tape_ = nullptr;
        f->sums_.clear();
    }
    return f;
}

double LongFunction::steps() const {
    if (!tape_) return 1000 * std::max(terms_, 1.0);
    double total = tape_->cost() / 40;
    for (const Sum& s : sums_) total += s.waves.empty() ? s.count * s.body->cost() / 40 : 2 + s.count * (double)s.waves.size() / 40;
    return total;
}

bool LongFunction::addWaves(const Sum& sum, const double* const* inputs, size_t count, double* re, double* im, const std::function<void(double)>& progress) const {
    static constexpr int GROUP = 240, PIECE = 1024;                       // points and terms of each task. GROUP is a multiple of 12, see kernels.cpp
    const int total = (int)sum.count, pieces = (total + PIECE - 1) / PIECE, groups = (int)((count + GROUP - 1) / GROUP);
    std::fill_n(re, count, 0.0); std::fill_n(im, count, 0.0);
    std::atomic<bool> good{true};
    std::atomic<int> finished{0};
    const auto group = [&](int g) {
        const size_t start = (size_t)g * GROUP;
        const int n = (int)std::min((size_t)GROUP, count - start);
        std::vector<const double*> places(inputs, inputs + names_.size());
        for (const double*& p : places) p += start;
        double ar[GROUP], ai[GROUP], br[GROUP], bi[GROUP], zr[GROUP], zi[GROUP], r[GROUP], i[GROUP];
        for (const Wave& w : sum.waves) {
            const auto values = [&](const std::shared_ptr<const Tape>& t, double* a, double* b) {
                std::fill_n(a, n, 0.0); std::fill_n(b, n, 0.0);
                if (t && !t->run(places.data(), n, a, b)) good = false;
            };
            values(w.slope, ar, ai); values(w.shift, br, bi);
            for (int k = 0; k < n; k++) {
                if (ar[k] * (ar[k] > 0 ? sum.first + total : sum.first) + br[k] > 690) good = false;      // too large, although their product with c(n) can be small
                const double size = std::exp(ar[k]);
                zr[k] = size * std::cos(ai[k]); zi[k] = size * std::sin(ai[k]);
            }
            if (!good) return;
            for (int piece = 0; piece < pieces; piece++) {
                const int from = piece * PIECE, terms = std::min(PIECE, total - from);
                Background::spend((long)terms * n / 40 + 1);
                powers(w.re->data() + from, w.im->data() + from, terms, zr, zi, r, i, n);
                const double index = sum.first + from;          // each piece starts with an exact angle, so the errors do not grow
                for (int k = 0; k < n; k++) {
                    const double size = std::exp(ar[k] * index + br[k]), angle = ai[k] * index + bi[k], c = size * std::cos(angle), s = size * std::sin(angle);
                    re[start + k] += r[k] * c - i[k] * s;
                    if (!w.real) im[start + k] += r[k] * s + i[k] * c;
                }
            }
        }
        progress((double)++finished / groups);
    };
    if ((double)count * total * sum.waves.size() < 300000) for (int g = 0; g < groups && good; g++) group(g); else parallelFor(groups, group);
    return good;
}

// Adds the terms of a sum at many points. False when some term left its domain
bool LongFunction::add(const Sum& sum, const double* const* inputs, size_t count, double* re, double* im, const std::function<void(double)>& progress) const {
    if (!sum.waves.empty()) return addWaves(sum, inputs, count, re, im, progress);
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
    // The places where a formula is 0/0, which are not the ones that a restriction leaves without a value
    std::vector<size_t> bad;
    for (size_t i = 0; i < count; i++) if (!std::isfinite(results[i])) bad.push_back(i);
    std::vector<std::vector<double>> places(fixed);
    std::vector<const double*> pointers(fixed);
    const auto gather = [&](const std::vector<size_t>& which) { for (size_t k = 0; k < fixed; k++) { places[k].resize(which.size()); for (size_t i = 0; i < which.size(); i++) places[k][i] = inputs[k][which[i]]; pointers[k] = places[k].data(); } };
    if (!bad.empty() && defined_) {
        gather(bad);
        std::vector<size_t> kept;
        for (size_t start = 0; start < bad.size(); start += BLOCK) {
            const int n = (int)std::min(BLOCK, bad.size() - start);
            std::vector<const double*> p(pointers);
            for (const double*& x : p) x += start;
            double value[Tape::BLOCK];
            const bool all = defined_->run(p.data(), n, value, nullptr);
            for (int i = 0; i < n; i++) if (!all || value[i] != 0) kept.push_back(bad[start + i]);
        }
        bad = std::move(kept);
    }
    if (bad.empty()) return;
    // A 0/0 is a point. In a long row of them the function has no value, such as sqrt(x) for x < 0, and some of them tell it
    std::vector<size_t> tried;
    std::vector<std::pair<size_t, size_t>> rows;               // first and last position in bad
    for (size_t i = 0; i < bad.size(); i++) if (i && bad[i] == bad[i - 1] + 1) rows.back().second = i; else rows.push_back({i, i});
    const auto fill = [&](const std::vector<size_t>& which, double weight) {
        gather(which);
        std::vector<double> values(which.size());
        slow(pointers.data(), which.size(), values.data(), from + share, weight);
        for (size_t i = 0; i < which.size(); i++) results[which[i]] = values[i];
    };
    for (const auto& [a, b] : rows) for (size_t i = a; i <= b; i++) if (b - a < 24 || (i - a) % ((b - a) / 8) == 0 || i == b) tried.push_back(bad[i]);
    fill(tried, 0);
    std::vector<size_t> rest;
    for (const auto& [a, b] : rows) {
        if (b - a < 24) continue;
        bool some = false;
        for (size_t i = a; i <= b && !some; i++) some = std::isfinite(results[bad[i]]);
        if (some) for (size_t i = a; i <= b; i++) if (!std::isfinite(results[bad[i]])) rest.push_back(bad[i]);
    }
    if (!rest.empty()) fill(rest, 0);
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
