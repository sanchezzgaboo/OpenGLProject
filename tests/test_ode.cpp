// dsolve: each answer is put back in its equation, and it is also compared with the equation solved in small steps of time
#include "document/graph.h"
#include "algebra/answers.h"

#include <chrono>
#include <cmath>
#include <cstdio>

static int passed = 0, total = 0;
static double slowest = 0;
static std::string slow;
static void result(bool good, const std::string& text) {
    total++;
    if (good) passed++; else std::printf("FAILED: %s\n", text.c_str());
}

static Expression line(const std::string& text, const std::vector<std::string>& before = {}, Values* values = nullptr, Functions* functions = nullptr) {
    Graph g;
    for (const std::string& b : before) g.add(b);
    g.add(text);
    const auto start = std::chrono::steady_clock::now();
    g.analyze(); g.wait();
    const double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    if (t > slowest) { slowest = t; slow = text; }
    if (values) *values = g.constants;
    if (functions) *functions = g.functions;
    return g.expressions.back();
}
static std::string textOf(const Expression& e) { std::string t; for (const Row& r : e.found) t += "\n      " + r.label + "  " + r.latex; return t + (e.error.empty() ? "" : "   " + e.error); }

// text: what the first row must be, or empty
static void formula(const std::string& equation, const std::string& text, const std::vector<std::string>& before = {}) {
    const Expression e = line("dsolve(" + equation + ")", before);
    const std::string first = e.found.empty() ? "" : e.found[0].latex;
    result(e.error.empty() && first == text, equation + ": " + first + ", expected " + text + "  " + e.error);
}

// The slopes with all of the state: y, y', y''... against the answer at many times, with the steps of Runge and Kutta of order 4
using State = std::vector<double>;
static void numbers(const std::string& equation, State start, double from, double to, const std::function<State(double, const State&)>& slope, std::vector<int> which = {0}) {
    Graph g;
    g.add("f(t) = dsolve(" + equation + ")");
    if (which.size() > 1) g.expressions.back().text = "dsolve(" + equation + ")";
    g.analyze(); g.wait();
    const Expression e = g.expressions.back();
    double worst = 0, at = from;
    std::string why = e.error;
    State y = start;
    const int N = 4000, shown = 40;
    const double h = (to - from) / N;
    int count = 0;
    std::vector<NodePtr> f;
    if (which.size() == 1) f.push_back(makeNode(Node::Type::UserCall, "f", {makeNode(Node::Type::Variable, "t", {})}));
    else {
        std::vector<OdeStart> starts;
        for (const Row& r : e.found) if (r.label.empty() && r.latex.find("=") != std::string::npos) f.push_back(parseStatement(r.latex.substr(r.latex.find('=') + 1), {}).lhs);
    }
    if (f.size() < which.size()) why += " no formula" + textOf(e);
    for (int i = 0; i <= N && why.empty(); i++) {
        const double t = from + i * h;
        if (i % (N / shown) == 0) for (size_t k = 0; k < which.size(); k++) {
            Values v = g.constants;
            v["t"] = t + (i == 0 ? 1e-9 : 0);
            try {
                const Value r = compute(f[k], v, g.functions);
                const double error = std::hypot(r.re - y[which[k]], r.im) / (1e-3 + std::fabs(y[which[k]]) + 0.1 * std::fabs(start[which[k]]));
                if (!(error <= worst)) { worst = error; at = t; }
                count++;
            } catch (const ExpressionError& x) { why = x.what(); }
        }
        const auto plus = [&](const State& a, const State& b, double c) { State r = a; for (size_t k = 0; k < r.size(); k++) r[k] += c * b[k]; return r; };
        const State a = slope(t, y), b = slope(t + h / 2, plus(y, a, h / 2)), c = slope(t + h / 2, plus(y, b, h / 2)), d = slope(t + h, plus(y, c, h));
        for (size_t k = 0; k < y.size(); k++) y[k] += h / 6 * (a[k] + 2 * b[k] + 2 * c[k] + d[k]);
    }
    result(why.empty() && worst < 2e-5 && count > 20, equation + ": the difference with the steps is " + std::to_string(worst) + " at t = " + std::to_string(at) + "  " + why + textOf(e));
}
static void fails(const std::string& equation, const std::string& word) {
    const Expression e = line("dsolve(" + equation + ")");
    result(e.error.find(word) != std::string::npos, equation + " should say \"" + word + "\" and says " + e.error + textOf(e));
}

int main() {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    // Known ones
    formula("y' = y", "y\\left(t\\right)=C_{1}e^{t}");
    formula("y' = -k y, y(0) = A", "y\\left(t\\right)=Ae^{-kt}");
    formula("y'' + y = 0, y(0) = 1, y'(0) = 0", "y\\left(t\\right)=\\cos\\left(t\\right)");
    formula("y'' + y = 0", "y\\left(t\\right)=C_{1}\\cos\\left(t\\right)+C_{2}\\sin\\left(t\\right)");
    formula("y'' - y = 0", "y\\left(t\\right)=C_{1}e^{t}+C_{2}e^{-t}");
    formula("y'' + 2y' + y = 0, y(0) = 1, y'(0) = 0", "y\\left(t\\right)=\\left(t+1\\right)e^{-t}");
    formula("dy/dt = 2 t y, y(0) = 1", "y\\left(t\\right)=e^{t^{2}}");
    formula("\\frac{d}{dx} y = y^2, y(0) = 1", "y\\left(x\\right)=\\frac{1}{1-x}");
    formula("y' = x, x", "y\\left(x\\right)=\\frac{x^{2}}{2}+C_{1}");
    // The steps of time
    const double pi = 3.14159265358979;
    numbers("y'' + 2y' + 5y = 0, y(0) = 1, y'(0) = 0", {1, 0}, 0, 5, [](double, const State& s) { return State{s[1], -2 * s[1] - 5 * s[0]}; });
    numbers("y'' + 2y' + 5y = sin(t), y(0) = 1, y'(0) = -2", {1, -2}, 0, 8, [](double t, const State& s) { return State{s[1], std::sin(t) - 2 * s[1] - 5 * s[0]}; });
    numbers("y'' + 4y = cos(2t), y(0) = 0, y'(0) = 0", {0, 0}, 0, 8, [](double t, const State& s) { return State{s[1], std::cos(2 * t) - 4 * s[0]}; });       // resonance
    numbers("y'' + 3y' + 2y = t^2 + 1, y(0) = 1, y'(0) = 1", {1, 1}, 0, 5, [](double t, const State& s) { return State{s[1], t * t + 1 - 3 * s[1] - 2 * s[0]}; });
    numbers("y'' + 2y' + y = t e^(-t), y(0) = 0, y'(0) = 1", {0, 1}, 0, 8, [](double t, const State& s) { return State{s[1], t * std::exp(-t) - 2 * s[1] - s[0]}; });
    numbers("y'' + y = sin(3t + 1), y(1) = 2, y'(1) = 0", {2, 0}, 1, 8, [](double t, const State& s) { return State{s[1], std::sin(3 * t + 1) - s[0]}; });
    numbers("y'' + y = sin(t)^2, y(0) = 0, y'(0) = 0", {0, 0}, 0, 8, [](double t, const State& s) { return State{s[1], std::pow(std::sin(t), 2) - s[0]}; });
    numbers("y'' + y = 1/cos(t), y(0) = 1, y'(0) = 0", {1, 0}, 0, 1.4, [](double t, const State& s) { return State{s[1], 1 / std::cos(t) - s[0]}; });
    numbers("y''' - y' = 1, y(0) = 0, y'(0) = 1, y''(0) = 0", {0, 1, 0}, 0, 3, [](double, const State& s) { return State{s[1], s[2], 1 + s[1]}; });
    numbers("y'''' - y = 0, y(0) = 1, y'(0) = 0, y''(0) = 0, y'''(0) = 0", {1, 0, 0, 0}, 0, 4, [](double, const State& s) { return State{s[1], s[2], s[3], s[0]}; });
    numbers("y''' + 6y'' + 11y' + 6y = e^(-t), y(0) = 1, y'(0) = 0, y''(0) = 2", {1, 0, 2}, 0, 5, [](double t, const State& s) { return State{s[1], s[2], std::exp(-t) - 6 * s[2] - 11 * s[1] - 6 * s[0]}; });
    // Switches
    numbers("y' + y = step(t - 1), y(0) = 0", {0}, 0, 0.99, [](double, const State& s) { return State{-s[0]}; });
    numbers("y'' + 4y = step(t - 2), y(0) = 1, y'(0) = 0", {1, 0}, 0, 1.99, [](double, const State& s) { return State{s[1], -4 * s[0]}; });
    { const double c = std::cos(4.0), d = -2 * std::sin(4.0); numbers("y'' + 4y = step(t - 2), y(0) = 1, y'(0) = 0", {c, d}, 2, 6, [](double, const State& s) { return State{s[1], 1 - 4 * s[0]}; }); }
    // First order
    numbers("y' + y/t = t, y(1) = 2", {2}, 1, 4, [](double t, const State& s) { return State{t - s[0] / t}; });
    numbers("y' = 2t - 3y, y(0) = 1", {1}, 0, 4, [](double t, const State& s) { return State{2 * t - 3 * s[0]}; });
    numbers("y' + y tan(t) = cos(t)^2, y(0) = 1", {1}, 0, 1.4, [](double t, const State& s) { return State{std::pow(std::cos(t), 2) - s[0] * std::tan(t)}; });
    numbers("y' = t/y, y(0) = 2", {2}, 0, 4, [](double t, const State& s) { return State{t / s[0]}; });
    numbers("y' = -t/y, y(0) = -2", {-2}, 0, 1.9, [](double t, const State& s) { return State{-t / s[0]}; });
    numbers("y' = y (1 - y), y(0) = 1/10", {0.1}, 0, 8, [](double, const State& s) { return State{s[0] * (1 - s[0])}; });
    numbers("y' = 1 + y^2, y(0) = 0", {0}, 0, 1.4, [](double, const State& s) { return State{1 + s[0] * s[0]}; });
    numbers("y' = e^(t - y), y(0) = 1", {1}, 0, 4, [](double t, const State& s) { return State{std::exp(t - s[0])}; });
    numbers("y' = sqrt(y), y(0) = 1", {1}, 0, 4, [](double, const State& s) { return State{std::sqrt(s[0])}; });
    numbers("y' + y = t y^2, y(0) = 1/2", {0.5}, 0, 3, [](double t, const State& s) { return State{t * s[0] * s[0] - s[0]}; });
    numbers("y' = (y + t)/t, y(1) = 1", {1}, 1, 4, [](double t, const State& s) { return State{(s[0] + t) / t}; });
    numbers("y' = (t^2 + y^2)/(t y), y(1) = 2", {2}, 1, 4, [](double t, const State& s) { return State{(t * t + s[0] * s[0]) / (t * s[0])}; });
    // Of Euler and of Bessel
    numbers("t^2 y'' + 3 t y' + y = 0, y(1) = 1, y'(1) = 0", {1, 0}, 1, 5, [](double t, const State& s) { return State{s[1], (-3 * t * s[1] - s[0]) / t / t}; });
    numbers("t^2 y'' + t y' + 4 y = 0, y(1) = 1, y'(1) = 1", {1, 1}, 1, 5, [](double t, const State& s) { return State{s[1], (-t * s[1] - 4 * s[0]) / t / t}; });
    numbers("t^2 y'' + t y' + (t^2 - 1) y = 0, y(1) = 1, y'(1) = 0", {1, 0}, 1, 8, [](double t, const State& s) { return State{s[1], (-t * s[1] - (t * t - 1) * s[0]) / t / t}; });
    // Without y
    numbers("y'' = 1 + y'^2, y(0) = 1, y'(0) = 0", {1, 0}, 0, 1.4, [](double, const State& s) { return State{s[1], 1 + s[1] * s[1]}; });
    numbers("y'' = -9.8 - y', y(0) = 2, y'(0) = 3", {2, 3}, 0, 1, [](double, const State& s) { return State{s[1], -9.8 - s[1]}; });
    // Systems
    numbers("x' = y, y' = -x, x(0) = 1, y(0) = 0", {1, 0}, 0, 8, [](double, const State& s) { return State{s[1], -s[0]}; }, {0, 1});
    numbers("x' = x + 2y, y' = 3x + 2y, x(0) = 1, y(0) = 0", {1, 0}, 0, 1, [](double, const State& s) { return State{s[0] + 2 * s[1], 3 * s[0] + 2 * s[1]}; }, {0, 1});
    numbers("x'' = -2x + y, y'' = x - 2y, x(0) = 1, x'(0) = 0, y(0) = 0, y'(0) = 0", {1, 0, 0, 0}, 0, 6, [](double, const State& s) { return State{s[1], -2 * s[0] + s[2], s[3], s[0] - 2 * s[2]}; }, {0, 2});
    numbers("x' = -x + sin(t), y' = x - 2y, x(0) = 0, y(0) = 1", {0, 1}, 0, 6, [](double t, const State& s) { return State{-s[0] + std::sin(t), s[0] - 2 * s[1]}; }, {0, 1});
    (void)pi;

    // Circuits with letters: L q'' + R q' + q/C = V
    formula("R C v' + v = V, v(0) = 0", "v\\left(t\\right)=V-Ve^{-\\frac{t}{CR}}", {"assume(R > 0, C > 0)"});
    formula("L i' + R i = V, i(0) = 0", "i\\left(t\\right)=\\frac{V}{R}-\\frac{Ve^{-\\frac{Rt}{L}}}{R}", {"assume(R > 0, L > 0)"});
    formula("m x'' + k x = 0, x(0) = A, x'(0) = 0", "x\\left(t\\right)=A\\cos\\left(\\frac{t\\sqrt{k}}{\\sqrt{m}}\\right)", {"assume(k > 0, m > 0)"});
    formula("x'' + 2 z w x' + w^2 x = 0, x(0) = 1, x'(0) = 0", "x\\left(t\\right)=e^{-wtz}\\cos\\left(t\\sqrt{w^{2}-w^{2}z^{2}}\\right)+\\frac{wze^{-wtz}\\sin\\left(t\\sqrt{w^{2}-w^{2}z^{2}}\\right)}{\\sqrt{w^{2}-w^{2}z^{2}}}", {"assume(0 < z < 1, w > 0)"});

    // In the list
    Expression e = line("dsolve(y'' + y = 0, y(0) = 0, y'(0) = 1)");
    result(e.kind == Kind::CurveY && e.found.size() > 1, "the answer is drawn" + textOf(e));
    e = line("dsolve(x' = y, y' = -x, x(0) = 1, y(0) = 0)");
    result(e.kind == Kind::Curve, "a system of two is drawn as a curve: " + std::to_string((int)e.kind) + textOf(e));
    e = line("dsolve(y' = -y)", {"C_1 = 2"});
    result(e.kind == Kind::CurveY, "with a slider for the constant: " + std::to_string((int)e.kind) + textOf(e));
    e = line("dsolve(y' = -y)");
    result(e.kind == Kind::Answers && e.error.empty(), "without a value for the constant" + textOf(e));
    e = line("f(3)", {"f(x) = dsolve(y'' + y = 0, y(0) = 0, y'(0) = 1)"});
    result(std::fabs(e.value.re - std::sin(3.0)) < 1e-12, "as a function: " + std::to_string(e.value.re) + e.error);
    e = line("dsolve(m x'' + b x' + k x = 0, x(0) = 1, x'(0) = 0)", {"m = 1", "b = 0.5", "k = 4"});
    result(e.kind == Kind::CurveY && e.error.empty(), "with sliders" + textOf(e));
    e = line("dsolve(y' = (y^2 + 1)/(y^4 + 1), y(0) = 0)");
    result(!e.error.empty() || !e.found.empty(), "a difficult one" + textOf(e));

    fails("y = 3", "derivative");
    fails("y' = y, y(0) = 1, y'(0) = 2", "only 1");
    fails("y'' = -sin(y)", "no formula");
    fails("y' = y^2 + t^2", "no formula");
    fails("x' = y, y(0) = 1", "one equation for each");
    std::printf("%d/%d passed. The slowest took %.2f s: %s\n", passed, total, slowest, slow.c_str());
    return passed != total;
}
