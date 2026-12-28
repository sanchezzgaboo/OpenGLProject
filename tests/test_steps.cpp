// steps: the derivative of each line of an integral, with the integrals that are still open, must be the function.
// It is calculated with numbers at many places, and each integral must be done with the rules
#include "algebra/answers.h"
#include "algebra/facts.h"
#include "document/graph.h"
#include "algebra/steps.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>

static int passed = 0, total = 0, lines = 0;
static double slowest = 0;
static std::string slow;
static bool show = false;

static void result(bool good, const std::string& text) {
    total++;
    if (good) passed++; else std::printf("FAILED: %s\n", text.c_str());
}

// rule: a word that must be in some line. by: 0 when the rules of a first course are not enough
static void integral(const std::string& f, const std::string& rule, bool taught = true) {
    if (show) std::printf("%s ...\n", f.c_str());
    const auto start = std::chrono::steady_clock::now();
    std::string text, why;
    bool good = true, has = rule.empty();
    int here = 0;
    try {
        const NodePtr n = parseStatement(f, {}).lhs;
        Algebra algebra;
        const IntegralSteps s = stepsOf(fromNode(n, {}, nullptr), "x");
        std::set<std::string> names;
        collectVariables(n, names);
        names.insert("x");
        for (const IntegralSteps::Line& l : s.lines) {
            here++; lines++;
            text += "\n      " + l.rule + "\n         = " + l.latex;
            has = has || l.rule.find(rule) != std::string::npos;
            int count = 0;
            for (int i = 0; i < 24; i++) {
                Values v;
                double u = 0.083 + 0.0617 * i;
                for (const std::string& name : names) { v[name] = name == "x" ? (i % 2 ? 1 : i % 4 ? 0.11 : 2.3) * u : 0.4 + std::fmod(u * 7.3 + name[0] * 0.37, 1.9); }
                Value a, b;
                try { a = compute(n, v, {}); b = compute(l.slope, v, {}); } catch (const ExpressionError&) { continue; }
                if (!std::isfinite(a.re) || !std::isfinite(b.re) || std::fabs(a.im) > 1e-12 || std::fabs(b.im) > 1e-9) continue;
                count++;
                if (std::fabs(a.re - b.re) > 1e-7 * (1 + std::fabs(a.re))) { good = false; why = "  line " + std::to_string(here) + " at x = " + std::to_string(v["x"].re) + ": " + std::to_string(b.re) + " and not " + std::to_string(a.re); }
            }
            if (count < 3) { good = false; why = "  line " + std::to_string(here) + " was not checked"; }
        }
        if (!s.answer || here == 0) { good = false; why = "  no answer"; }
        if (s.known != taught) { good = false; why += taught ? "  not with the rules" : "  with the rules"; }
        if (s.answer && !s.lines.empty() && s.lines.back().latex.find("\\int") != std::string::npos) { good = false; why += "  the last line is open"; }
    } catch (const std::exception& e) { good = false; why = e.what(); }
    if (!has) why += "  without the rule " + rule;
    const double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    if (t > slowest) { slowest = t; slow = f; }
    if (show) std::printf("%s   %.2f s%s\n", f.c_str(), t, text.c_str());
    result(good && has, f + why + text);
}

static Expression line(const std::string& text, std::vector<std::string> before = {}) {
    Graph g;
    for (const std::string& b : before) g.add(b);
    g.add(text);
    g.analyze(); g.wait();
    return g.expressions.back();
}
static void whole(const std::string& text, double expected, size_t least = 3) {
    const Expression e = line(text);
    result(e.error.empty() && e.found.size() >= least && std::fabs(e.value.re - expected) < 1e-9 * (1 + std::fabs(expected)), text + " = " + std::to_string(e.value.re) + ", expected " + std::to_string(expected) + ", in " + std::to_string(e.found.size()) + " lines  " + e.error);
}

int main(int count, char** args) {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    show = count > 1 && !std::strcmp(args[1], "show");
    if (count > 2) { integral(args[2], ""); return passed != total; }
    // The table
    integral("x^3", "Power");
    integral("5", "constant");
    integral("1/x", "logarithm");
    integral("sqrt(x)", "Power");
    integral("e^(3x)", "exponential");
    integral("2^x", "another base");
    integral("cos(2x+1)", "slope");
    integral("1/(1+x^2)", "arctan");
    integral("1/(4+9x^2)", "arctan");
    integral("1/sqrt(1-x^2)", "arcsin");
    integral("1/cos(x)^2", "sec^2");
    integral("tan(x)", "tan");
    // Sums and products
    integral("3x^2-4x+7", "sum");
    integral("2sin(x)+e^x-1/x", "sum");
    integral("(x+1)(x-2)", "Multiply");
    integral("(x^2+1)/x", "Multiply");
    integral("x(x+sqrt(x))", "Multiply");
    // A new variable
    integral("2x e^(x^2)", "u = x^2");
    integral("x cos(x^2)", "u = x^2");
    integral("(2x+1)^7", "Power");
    integral("x/(x^2+1)", "u = x^2");
    integral("x sqrt(x^2+1)", "Substitution");
    integral("sin(x)^3 cos(x)", "u = sin(x)");
    integral("ln(x)/x", "u = ln(x)");
    integral("1/(x ln(x))", "u = ln(x)");
    integral("e^x/(1+e^x)", "Substitution");
    integral("e^(sqrt(x))/sqrt(x)", "u = sqrt(x)");
    integral("x sqrt(x+1)", "parts");
    integral("arctan(x)/(1+x^2)", "u = arctan(x)");
    integral("sin(x)^3", "u = cos(x)");
    integral("sin(x)^2 cos(x)^3", "u = sin(x)");
    integral("x^3/sqrt(1+x^2)", "Substitution");
    integral("1/(1+sqrt(x))", "u = ");
    integral("e^(2x)/(1+e^x)", "Substitution");
    integral("cos(ln(x))/x", "u = ln(x)");
    integral("x/(1+x^4)", "u = x^2");
    integral("1/(e^x+e^(-x))", "u = e^x");
    // Parts
    integral("x e^x", "parts");
    integral("x sin(x)", "parts");
    integral("x^2 e^(-x)", "parts");
    integral("x^2 cos(3x)", "parts");
    integral("ln(x)", "parts");
    integral("x ln(x)", "parts");
    integral("ln(x)^2", "parts");
    integral("arctan(x)", "parts");
    integral("arcsin(x)", "parts");
    integral("x arctan(x)", "parts");
    integral("ln(x)/x^2", "parts");
    integral("x/cos(x)^2", "parts");
    integral("e^x sin(x)", "both sides");
    integral("e^(-2x) cos(3x)", "both sides");
    integral("x^3 e^(x^2)", "parts");
    // Waves
    integral("sin(x)^2", "double angle");
    integral("cos(x)^4", "double angle");
    integral("sin(x)^2 cos(x)^2", "double angle");
    integral("sin(3x) cos(5x)", "sum of waves");
    integral("cos(x) cos(2x)", "sum of waves");
    integral("tan(x)^2", "sec^2");
    integral("tan(x)^3", "sec^2");
    integral("x sin(x)^2", "double angle");
    integral("tan(x)/cos(x)^2", "Substitution");
    // Fractions
    integral("1/(x^2-1)", "Partial");
    integral("(3x+5)/(x^2+4x+3)", "Partial");
    integral("x^2/(x+1)", "");
    integral("(x^3+1)/(x^2-4)", "Divide");
    integral("1/(x^2 (x+1))", "Partial");
    integral("1/(x (x^2+1))", "Partial");
    integral("1/(x^2+2x+5)", "Complete the square");
    integral("(2x+5)/(x^2+2x+5)", "slope of the denominator");
    integral("(x+1)/(x^2+4)", "slope of the denominator");
    integral("1/(x^3+1)", "Partial");
    integral("1/(x+1)^3", "Power");
    // Roots
    integral("sqrt(1-x^2)", "sin(t)");
    integral("sqrt(9-4x^2)", "sin(t)");
    integral("sqrt(x^2+1)", "sinh(t)");
    integral("x^2/sqrt(1-x^2)", "sin(t)");
    integral("1/sqrt(x^2+2x+5)", "Complete the square");
    integral("sqrt(4x-x^2)", "Complete the square");
    // With letters
    integral("a x^n", "Power");
    integral("e^(-a x)", "exponential");
    integral("x e^(-a x)", "parts");
    integral("sin(w x)^2", "double angle");
    integral("e^(-a x) sin(w x)", "both sides");
    integral("1/(a^2+x^2)", "arctan");
    // Without a formula of the usual functions
    integral("e^(-x^2)", "erf");
    integral("sin(x)/x", "Si");
    integral("e^x/x", "Ei");
    integral("x^2 e^(-x^2)", "erf");
    integral("1/ln(x)", "Ei");

    whole("steps(int_0^1 x e^x dx)", 1);
    whole("steps(int_0^pi sin(x)^2 dx)", 1.5707963267948966);
    whole("steps(int_1^infinity 1/x^2 dx)", 1);
    whole("steps(int_0^infinity x e^(-x) dx)", 1);
    whole("steps(int_0^1 ln(x) dx)", -1);
    whole("steps(int_0^2 sqrt(4-x^2) dx)", 3.141592653589793);
    Expression e = line("steps(int x^2 dx)");
    result(e.kind == Kind::CurveY && !e.found.empty() && e.found.back().latex == "=\\frac{x^{3}}{3}+C", "the answer is drawn: " + e.error + (e.found.empty() ? "" : e.found.back().latex));
    e = line("steps(x cos(x))");
    result(e.error.empty() && e.found.size() > 1, "without the sign of the integral: " + e.error);
    e = line("steps(int_(-1)^1 1/x^2 dx)");
    result(!e.error.empty(), "an integral that does not exist: " + e.error + std::to_string(e.value.re));
    e = line("steps(int f(x) dx)", {"f(x) = x sin(x)"});
    result(e.error.empty() && e.found.size() > 1, "with a function of another line: " + e.error);
    e = line("steps(d/dx x^2)");
    result(e.error.find("explains integrals") != std::string::npos, "a derivative: " + e.error);
    std::printf("%d/%d passed, %d lines. The slowest took %.2f s: %s\n", passed, total, lines, slowest, slow.c_str());
    return passed != total;
}
