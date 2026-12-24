#include "tape.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <condition_variable>
#include <cstring>
#include <map>
#include <mutex>
#include <thread>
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

namespace {

const int MOST_OPERATIONS = 20000;

using Kernel = bool (*)(int, const double*, const double*, double*, int);

Kernel chooseKernel() {
#ifdef HAVE_AVX2_KERNELS
#if defined(_MSC_VER)
    int info[4];
    __cpuid(info, 0);
    if (info[0] >= 7) {
        __cpuid(info, 1);
        const bool system = (info[2] & (1 << 27)) && (_xgetbv(0) & 6) == 6;   // it keeps the large registers
        __cpuidex(info, 7, 0);
        if (system && (info[1] & (1 << 5))) return kernelAvx2;
    }
#else
    if (__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma")) return kernelAvx2;
#endif
#endif
    return kernelBasic;
}
const Kernel kernel = chooseKernel();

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

    TapeBuilder(const Values& c, const Functions& f) : constants(c), functions(f) {}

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

    Pair compile(const NodePtr& n, const Names& names) {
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
            if (n->op != '+' && n->op != '*') throw Unsupported{};
            const Pair first = compile(n->args[0], names), last = compile(n->args[1], names);
            if (first.im >= 0 || last.im >= 0 || !constant(first.re) || !constant(last.re)) throw Unsupported{};
            const double from = std::floor(code[first.re].value + 0.5), to = std::floor(code[last.re].value + 0.5);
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
            if (op == Op::Call) throw Unsupported{};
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
    void finish(Tape& tape, const Pair& result) {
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
            if (a >= 0 && last[a] == i && !constant(a)) available.push_back(place[a]);
            if (b >= 0 && b != a && last[b] == i && !constant(b)) available.push_back(place[b]);
        }
        tape.registers_ = count;
        for (const Tape::Instruction& x : tape.code_)
            switch (x.op) {
            case Op::Div: { bool fixed = false; for (const Tape::Instruction& y : tape.code_) if (y.op == Op::Constant && y.out == x.b) fixed = true; if (!fixed) tape.jumps_ = true; break; }
            case Op::Pow: case Op::Mod: case Op::Atan2: case Op::Tan: case Op::Ln: case Op::Floor: case Op::Ceil: case Op::Round: case Op::Sign:
            case Op::Call: case Op::When: tape.jumps_ = true; break;
            default: break;
            }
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

bool Tape::run(const double* const* inputs, int n, double* re, double* im) const {
    thread_local std::vector<double> memory;
    if (memory.size() < (size_t)registers_ * BLOCK) memory.resize((size_t)registers_ * BLOCK);
    double* const base = memory.data();
    auto at = [&](int r) { return base + (size_t)r * BLOCK; };
    for (const Instruction& x : code_) {
        double* const out = at(x.out);
        switch (x.op) {
        case Op::Constant: std::fill(out, out + n, x.value); break;
        case Op::Input: std::copy(inputs[x.input], inputs[x.input] + n, out); break;
        case Op::Call: for (int i = 0; i < n; i++) out[i] = x.function(at(x.a)[i]); break;
        default: kernel((int)x.op, at(x.a), x.b < 0 ? nullptr : at(x.b), out, n);
        }
        if (x.op == Op::Pow || x.op == Op::Ln || x.op == Op::Sqrt || x.op == Op::Asin || x.op == Op::Acos)
            for (int i = 0; i < n; i++) if (std::isnan(out[i])) return false;
    }
    std::copy(at(re_), at(re_) + n, re);
    if (im && im_ >= 0) std::copy(at(im_), at(im_) + n, im);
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

// ------------------------------------------------------------ Threads

namespace {

// Threads that wait for work, because starting them takes longer than many of the works
class Pool {
public:
    Pool() {
        const int count = std::max(1, (int)std::thread::hardware_concurrency()) - 1;
        for (int i = 0; i < count; i++) threads_.emplace_back([this] { wait(); });
    }
    ~Pool() {
        { std::lock_guard<std::mutex> lock(mutex_); stop_ = true; }
        start_.notify_all();
        for (std::thread& t : threads_) t.join();
    }
    void run(int count, const std::function<void(int)>& work) {
        if (count <= 1 || threads_.empty() || busy_.exchange(true)) { for (int i = 0; i < count; i++) work(i); return; }
        {
            std::lock_guard<std::mutex> lock(mutex_);
            work_ = &work; count_ = count; next_ = 0; active_ = (int)threads_.size(); round_++;
        }
        start_.notify_all();
        take();
        std::unique_lock<std::mutex> lock(mutex_);
        finished_.wait(lock, [this] { return active_ == 0; });
        busy_ = false;
        if (error_) { std::exception_ptr e = error_; error_ = nullptr; std::rethrow_exception(e); }
    }

private:
    std::vector<std::thread> threads_;
    std::mutex mutex_;
    std::condition_variable start_, finished_;
    const std::function<void(int)>* work_ = nullptr;
    std::atomic<int> next_{0};
    std::atomic<bool> busy_{false};
    std::exception_ptr error_;
    int count_ = 0, active_ = 0;
    long round_ = 0;
    bool stop_ = false;

    void take() {
        for (int i; (i = next_++) < count_;) {
            try { (*work_)(i); }
            catch (...) { std::lock_guard<std::mutex> lock(mutex_); if (!error_) error_ = std::current_exception(); }
        }
    }
    void wait() {
        long seen = 0;
        while (true) {
            {
                std::unique_lock<std::mutex> lock(mutex_);
                start_.wait(lock, [&] { return stop_ || round_ != seen; });
                if (stop_) return;
                seen = round_;
            }
            take();
            std::lock_guard<std::mutex> lock(mutex_);
            if (--active_ == 0) finished_.notify_one();
        }
    }
};

} // namespace

void parallelFor(int count, const std::function<void(int)>& work) {
    static Pool pool;
    pool.run(count, work);
}
