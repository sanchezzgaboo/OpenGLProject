#include "language/expression.h"

#include <algorithm>
#include <cmath>
#include <complex>

// Finds the period of functions such as a Fourier series. A graph far from the origin can then be
// calculated in the period near 0, where the numbers of the graphics card have more digits.

namespace {

struct Unknown {};

// How an expression changes with the variable
struct Shape {
    enum Kind { Constant, Linear, Periodic } kind = Constant;
    std::complex<double> slope;                       // Linear
    std::set<double> frequencies;                     // Periodic: turns for each unit. The period of the sum fits them all
};

class PeriodFinder {
public:
    PeriodFinder(const std::string& variable, const Functions& functions) : variable_(variable), functions_(functions) {}

    using Shapes = std::map<std::string, Shape>;

    // values: constants, and the names around with a known value. shapes: the other names around
    Shape look(const NodePtr& n, const Values& values, const Shapes& shapes) {
        if (++steps_ > 200000) throw Unknown{};
        auto inside = [&](size_t i) { return look(n->args[i], values, shapes); };
        switch (n->type) {
        case Node::Type::Number: case Node::Type::Imaginary: return {};
        case Node::Type::Variable: {
            const auto it = shapes.find(n->name);
            return it == shapes.end() ? Shape{} : it->second;
        }
        case Node::Type::Negate: { Shape a = inside(0); a.slope = -a.slope; return a; }
        case Node::Type::Binary: return arithmetic(*n, inside(0), inside(1), values);
        case Node::Type::Call: {
            Shape a = inside(0);
            if (n->args.size() == 2) {
                const Shape b = inside(1);
                if (n->name == "mod" && a.kind == Shape::Linear && b.kind == Shape::Constant) return wave(real(a.slope) / value(n->args[1], values));
                return merge(a, b);
            }
            if (a.kind != Shape::Linear) return a;
            if (n->name == "exp") return exponential(a);
            for (const char* name : {"sin", "cos", "tan", "sec", "csc", "cot"}) if (n->name == name) return wave(real(a.slope) / TURN);
            throw Unknown{};
        }
        case Node::Type::UserCall: {
            const auto f = functions_.find(n->name);
            if (f == functions_.end() || !f->second.body || ++depth_ > 30) throw Unknown{};
            Values known = values;
            Shapes others;
            for (size_t i = 0; i < n->args.size(); i++) {
                const Shape a = inside(i);
                if (a.kind == Shape::Constant) known[f->second.params[i]] = compute(n->args[i], values, functions_);
                else { known.erase(f->second.params[i]); others[f->second.params[i]] = a; }
            }
            const Shape r = others.empty() ? Shape{} : look(f->second.body, known, others);
            depth_--;
            return r;
        }
        case Node::Type::Loop: {
            if (!std::strchr("+*", n->op) || isEndless(n->args[0]) || isEndless(n->args[1])) {   // the integral of sin(x t) is not periodic
                std::set<std::string> names;
                collectVariables(n, names, &functions_);
                for (const auto& [name, shape] : shapes) if (names.count(name)) throw Unknown{};
                return {};
            }
            if (inside(0).kind != Shape::Constant || inside(1).kind != Shape::Constant) throw Unknown{};
            Values known = values;
            Shapes others = shapes;
            others.erase(n->name);
            const double first = value(n->args[0], values), last = value(n->args[1], values);
            Shape all;
            for (double k = std::floor(first + 0.5); k <= std::floor(last + 0.5); k++) {
                known[n->name] = k;
                all = merge(std::move(all), look(n->args[2], known, others));
            }
            return all;
        }
        case Node::Type::Compare: return merge(inside(0), inside(1));
        case Node::Type::Choose: return merge(merge(inside(0), inside(1)), inside(2));
        }
        throw Unknown{};
    }

private:
    static constexpr double TURN = 6.283185307179586;
    const std::string variable_;
    const Functions& functions_;
    int steps_ = 0, depth_ = 0;

    double value(const NodePtr& n, const Values& values) { return evaluate(n, values, functions_); }

    static double real(const std::complex<double>& v) {
        if (v.imag() != 0) throw Unknown{};
        return v.real();
    }
    static Shape wave(double frequency) {
        if (!std::isfinite(frequency)) throw Unknown{};
        Shape s;
        if (frequency == 0) return s;
        s.kind = Shape::Periodic;
        s.frequencies = {std::fabs(frequency)};
        return s;
    }
    static Shape exponential(const Shape& a) {
        if (a.slope.real() != 0) throw Unknown{};
        return wave(a.slope.imag() / TURN);
    }
    static Shape merge(Shape a, const Shape& b) {
        if (a.kind == Shape::Linear || b.kind == Shape::Linear) throw Unknown{};
        a.frequencies.insert(b.frequencies.begin(), b.frequencies.end());
        if (a.frequencies.size() > 5000) throw Unknown{};
        if (!a.frequencies.empty()) a.kind = Shape::Periodic;
        return a;
    }

    Shape arithmetic(const Node& n, Shape a, Shape b, const Values& values) {
        if (n.op == '^' && b.kind == Shape::Linear && a.kind == Shape::Constant) {      // e^(j w x)
            const Value base = compute(n.args[0], values, functions_);
            b.slope *= std::log(std::complex<double>(base.re, base.im));
            return exponential(b);
        }
        if (a.kind != Shape::Linear && b.kind != Shape::Linear) return merge(a, b);
        auto number = [&](int i) { const Value v = compute(n.args[i], values, functions_); return std::complex<double>(v.re, v.im); };
        auto linear = [](std::complex<double> slope) { Shape s; if (slope != 0.0) { s.kind = Shape::Linear; s.slope = slope; } return s; };
        if (a.kind == Shape::Periodic || b.kind == Shape::Periodic) throw Unknown{};
        if (n.op == '+') return linear(a.slope + b.slope);
        if (n.op == '-') return linear(a.slope - b.slope);
        if (n.op == '*' && a.kind == Shape::Constant) return linear(number(0) * b.slope);
        if (n.op == '*' && b.kind == Shape::Constant) return linear(a.slope * number(1));
        if (n.op == '/' && b.kind == Shape::Constant) return linear(a.slope / number(1));
        throw Unknown{};
    }
};

} // namespace

double findPeriod(const NodePtr& node, const std::string& variable, const Values& values, const Functions& functions) {
    try {
        Shape x;
        x.kind = Shape::Linear; x.slope = 1;
        const Shape s = PeriodFinder(variable, functions).look(node, values, {{variable, x}});
        if (s.kind != Shape::Periodic) return 0;
        // The largest frequency that fits a whole number of times in all of them
        const double largest = *s.frequencies.rbegin();
        double common = 0;
        for (double f : s.frequencies) {
            while (f > 1e-9 * largest) { const double rest = std::fmod(common, f); common = f; f = rest > f * (1 - 1e-7) ? 0 : rest; }
            if (common < 1e-5 * largest) return 0;
        }
        const double turns = std::floor(largest / common + 0.5);        // again from the exact number
        for (const double f : s.frequencies) if (std::fabs(f * turns / largest - std::floor(f * turns / largest + 0.5)) > 1e-9) return 0;
        return turns / largest;
    } catch (const Unknown&) {
    } catch (const ExpressionError&) {}
    return 0;
}
