// Limits, and sums and products without an end or with letters in their ends: the exact answer, its value, and whether they converge
#include "document/graph.h"
#include "algebra/limit.h"
#include "algebra/sums.h"
#include "base/background.h"

#include <chrono>
#include <cmath>
#include <cstdio>

static const double PI = 3.14159265358979323846, E = 2.71828182845904523536, GAMMA = 0.57721566490153286061;
static int passed = 0, total = 0;
static double slowest = 0;
static std::string slow;

static void result(bool good, const std::string& text) {
    total++;
    if (good) passed++; else std::printf("FAILED: %s\n", text.c_str());
}

// What the program shows for these lines. The last one is the answer
static Expression last(std::vector<std::string> lines) {
    Graph g;
    for (const std::string& l : lines) g.add(l);
    const auto start = std::chrono::steady_clock::now();
    g.analyze();
    g.wait();
    const double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    if (t > slowest) { slowest = t; slow = lines.back(); }
    Expression e = g.expressions[lines.size() - 1];
    for (const std::string r : {"\\left", "\\right"}) for (size_t p; (p = e.solution.find(r)) != std::string::npos;) e.solution.erase(p, r.size());
    return e;
}

// formula: false when only its value is known
static void value(const std::string& text, double expected, bool formula = true) {
    const Expression e = last({text});
    const double v = e.value.re, error = std::isinf(expected) ? (v == expected ? 0 : 1) : std::fabs(v - expected) / std::max(1e-9, std::fabs(expected));
    const bool good = e.error.empty() && (std::isinf(expected) ? v == expected : expected == 0 ? std::fabs(v) < 1e-9 : error < (formula ? 1e-10 : 1e-6)) && (!formula || !e.solution.empty());
    result(good, text + " = " + std::to_string(v) + ", expected " + std::to_string(expected) + "   " + e.solution + "   " + e.error + (e.unsolved ? "   without a formula" : "") + "   " + e.note);
}
static void answer(std::vector<std::string> lines, const std::string& latex) {
    const Expression e = last(lines);
    result(e.solution == latex, lines.back() + " = " + e.solution + ", expected " + latex + "   " + e.error + "   " + e.note);
}
static void refused(const std::string& text, const std::string& part) {
    const Expression e = last({text});
    result((e.error.find(part) != std::string::npos || e.note.find(part) != std::string::npos) && !(e.error.empty() && std::isfinite(e.value.re)), text + " should say \"" + part + "\" and says: " + e.error + "   " + e.solution + "  value " + std::to_string(e.value.re) + "   " + e.note);
}

static void limits() {
    // Of the first course
    value("lim_(x->0) sin(x)/x", 1);
    value("lim_(x->0) (1-cos(x))/x^2", 0.5);
    value("lim_(x->2) (x^2-4)/(x-2)", 4);
    value("lim_(x->infty) (3x^2+1)/(5x^2-x)", 0.6);
    value("lim_(x->infty) (1+1/x)^x", E);
    value("lim_(x->infty) (1+3/x)^(2x)", std::exp(6));
    value("lim_(x->0^+) x ln(x)", 0);
    value("lim_(x->0^+) x^x", 1);
    value("lim_(x->0) (e^x-1)/x", 1);
    value("lim_(x->0) (tan(x)-sin(x))/x^3", 0.5);
    value("lim_(x->0) (e^x-1-x-x^2/2)/x^3", 1.0 / 6);
    value("lim_(x->infty) x^50/e^x", 0);
    value("lim_(x->infty) ln(x)/x^0.1", 0);
    value("lim_(x->infty) sqrt(x^2+x)-x", 0.5);
    value("lim_(x->-infty) sqrt(x^2+x)+x", -0.5);
    value("lim_(x->pi/2) (1-sin(x))/(x-pi/2)^2", 0.5);
    value("lim_(x->1) ln(x)/(x-1)", 1);
    value("lim_(x->4) (sqrt(x)-2)/(x-4)", 0.25);
    value("lim_(x->infty) x sin(1/x)", 1);
    value("lim_(x->infty) arctan(x)", PI / 2);
    value("lim_(x->-infty) arctan(x)", -PI / 2);
    value("lim_(x->infty) tanh(x)", 1);
    value("lim_(x->0) cos(x)^(1/x^2)", std::exp(-0.5));
    value("lim_(x->0) (sin(x)/x)^(1/x^2)", std::exp(-1.0 / 6));
    value("lim_(x->0) x^2 sin(1/x)", 0);                       // squeezed
    value("lim_(x->infty) sin(x)/x", 0);
    value("lim_(x->3) x^2+1", 10);
    // From one side, and infinite ones
    value("lim_(x->0^+) 1/x", INFINITY);
    value("lim_(x->0^-) 1/x", -INFINITY);
    value("lim_(x->0) 1/x^2", INFINITY);
    value("lim_(x->0^+) ln(x)", -INFINITY);
    value("lim_(x->0^+) abs(x)/x", 1);
    value("lim_(x->0^-) abs(x)/x", -1);
    value("lim_(x->0^+) e^(1/x)", INFINITY);
    value("lim_(x->0^-) e^(1/x)", 0);
    value("lim_(x->0^+) 1/(1+e^(1/x))", 0);
    value("lim_(x->0^-) 1/(1+e^(1/x))", 1);
    value("lim_(x->2^-) floor(x)", 1);
    value("lim_(x->2^+) floor(x)", 2);
    value("lim_(x->pi/2^-) tan(x)", INFINITY);
    value("lim_(x->0+) sqrt(x)", 0);
    refused("lim_(x->0) 1/x", "From the left it goes to -infinity and from the right to infinity");
    refused("lim_(x->0) abs(x)/x", "From the left it goes to -1 and from the right to 1");
    refused("lim_(x->2) floor(x)", "From the left it goes to 1 and from the right to 2");
    refused("lim_(x->0) sin(1/x)", "");
    refused("lim_(x->infty) sin(x)", "");
    refused("lim_(x->infty) x cos(x)", "");
    // Of the thesis of Gruntz and other tests of computer algebra
    value("lim_(x->infty) e^x (e^(1/x-e^(-x))-e^(1/x))", -1);
    value("lim_(x->infty) x/ln(x^(ln(x^(ln(2)/ln(x)))))", INFINITY);
    value("lim_(x->infty) e^(e^(e^x/(1-1/x)))/e^(e^(e^x))", INFINITY);
    value("lim_(x->infty) (3^x+5^x)^(1/x)", 5);
    value("lim_(x->infty) e^(e^(2 ln(x^5+x) ln(ln(x))))/e^(e^(10 ln(x) ln(ln(x))))", INFINITY);
    value("lim_(x->infty) x (ln(x+1)-ln(x))", 1);
    value("lim_(x->0) (1/x^2-1/sin(x)^2)", -1.0 / 3);
    value("lim_(x->0) ((1+x)^(1/x)-e)/x", -E / 2);
    value("lim_(x->infty) (x!)^(1/x)/x", 1 / E);                // Stirling
    value("lim_(x->infty) x! e^x/(x^x sqrt(x))", std::sqrt(2 * PI));
    value("lim_(x->infty) harmonic(x)-ln(x)", GAMMA);
    value("lim_(x->infty) erf(x)", 1);
    value("lim_(x->infty) x e^(x^2) (1-erf(x))", 1 / std::sqrt(PI));
    value("lim_(x->infty) Si(x)", PI / 2);
    value("lim_(x->0) (besselJ(0,x)-1)/x^2", -0.25);
    // With letters
    answer({"lim_(x->0) sin(a x)/x", "a = 2"}, "");
    answer({"a = 2", "lim_(x->0) sin(a x)/x"}, "a");
    answer({"lim_(h->0) ((x+h)^3-x^3)/h"}, "3x^{2}");
    answer({"lim_(h->0) (sin(x+h)-sin(x))/h"}, "\\cos(x)");
    answer({"lim_(n->infty) (1+x/n)^n"}, "e^{x}");
    // Other ways of writing them
    value("\\lim_{x\\to 0}\\frac{\\sin(x)}{x}", 1);
    value("\\lim_{x\\to 0^{+}}\\frac{1}{x}", INFINITY);
    value("lim(x->0, sin(3x)/x)", 3);
    value("2 lim_(x->0) sin(x)/x + 1", 3);
    refused("1 + lim_(x->0^+) 1/x", "infinite");
    refused("lim_x x", "Write below where the letter goes");
    refused("lim_(x->) x", "");
    // Without a formula: only numbers
    value("lim_(x->0) besselJ(1,x)/x", 0.5, false);
}

static void sums() {
    // Geometric, and of a course
    value("sum_(n=0)^infty 1/2^n", 2);
    value("sum_(n=1)^infty 1/n^2", PI * PI / 6);
    value("sum_(n=1)^infty 1/n^4", std::pow(PI, 4) / 90);
    value("sum_(n=1)^infty 1/n^3", 1.2020569031595942);
    value("sum_(n=1)^infty (-1)^(n+1)/n", std::log(2));
    value("sum_(n=0)^infty (-1)^n/(2n+1)", PI / 4);
    value("sum_(n=0)^infty 1/n!", E);
    value("sum_(n=1)^infty 1/(n(n+1))", 1);
    value("sum_(n=1)^infty 1/(n(n+2))", 0.75);
    value("sum_(n=1)^infty n/2^n", 2);
    value("sum_(n=1)^infty n^2/3^n", 1.5);
    value("sum_(n=0)^infty 1/(n^2+1)", 0.5 + PI / 2 / std::tanh(PI));
    value("sum_(n=1)^infty 1/(4n^2-1)", 0.5);
    value("sum_(n=1)^infty (-1)^n/n^2", -PI * PI / 12);
    value("sum_(n=0)^infty (-1)^n/(2n)!", std::cos(1));
    value("sum_(n=1)^infty 1/(n 2^n)", std::log(2));
    value("sum_(n=0)^infty 1/(2n+1)^2", PI * PI / 8);
    value("sum_(n=-infty)^infty 1/(n^2+4)", PI / 2 / std::tanh(2 * PI));
    value("sum_(n=0)^infty 1/((3n+1)(3n+2))", PI / (3 * std::sqrt(3)));
    value("sum_(n=1)^infty (1/n-ln(1+1/n))", GAMMA, false);
    value("sum_(n=1)^infty sin(n)/n", (PI - 1) / 2);
    value("sum_(n=1)^infty cos(n)/n^2", PI * PI / 6 - PI / 2 + 0.25);
    value("sum_(n=1)^infty 1/n^1.5", 2.6123753486854883);
    value("sum_(n=2)^infty 1/(n ln(n)^2)", 2.10974280123689, false);
    // They diverge, and why
    value("sum_(n=1)^infty 1/n", INFINITY);
    value("sum_(n=1)^infty 1/sqrt(n)", INFINITY);
    value("sum_(n=1)^infty n", INFINITY);
    value("sum_(n=1)^infty 2^n/n^3", INFINITY);
    value("sum_(n=2)^infty 1/(n ln(n))", INFINITY);
    refused("sum_(n=0)^infty (-1)^n", "does not converge");
    refused("sum_(n=1)^infty cos(n)", "does not converge");
    refused("sum_(n=1)^infty (-1)^n n/(n+1)", "does not converge");
    refused("1 + sum_(n=1)^infty 1/n", "infinite");
    // Products
    value("prod_(n=2)^infty (1-1/n^2)", 0.5);
    value("prod_(n=1)^infty (1+1/n^2)", std::sinh(PI) / PI);
    value("prod_(n=1)^infty (1-1/(4n^2))", 2 / PI);
    value("prod_(n=1)^infty (1+1/2^n)", 2.3842310290313717, false);
    value("prod_(n=1)^infty (1+1/n)", INFINITY);
    value("prod_(n=1)^infty (1-1/(n+1))", 0);
    // Functions of x, only where they converge
    answer({"sum_(n=0)^infty x^n/n!"}, "e^{x}");
    answer({"sum_(n=0)^infty (-1)^n x^(2n+1)/(2n+1)!"}, "\\sin(x)");
    for (const auto& [text, at, expected] : std::vector<std::tuple<std::string, double, double>>{
             {"sum_(n=0)^infty x^n", 0.3, 1 / 0.7}, {"sum_(n=1)^infty x^n/n", 0.3, -std::log(0.7)}, {"sum_(n=0)^infty x^n", 1.3, NAN}, {"sum_(n=1)^infty n x^n", -0.4, -0.4 / 1.96},
             {"sum_(n=1)^infty sin(n x)/n", 1, (PI - 1) / 2}, {"sum_(n=1)^infty sin(n x)/n", 1 + 2 * PI, (PI - 1) / 2}, {"sum_(n=0)^infty sin((2n+1) x)/(2n+1)", 2, PI / 4},
             {"sum_(n=0)^infty (-1)^n (x/2)^(2n)/(n!)^2", 3, -0.26005195490193345}, {"sum_(n=1)^infty 1/(n^2+x^2)", 2, PI / 4 / std::tanh(2 * PI) - 0.125}}) {
        Expression e = last({text});
        double v = NAN;
        if (e.function) v = evaluate(e.function, {{"x", at}}, {});
        result(e.error.empty() && (std::isnan(expected) ? std::isnan(v) : std::fabs(v - expected) < 1e-7), text + " at " + std::to_string(at) + " = " + std::to_string(v) + ", expected " + std::to_string(expected) + "   " + e.solution + "   " + e.error);
    }
    // zeta is a function only before a bracket, and a letter when the list gives it a value
    value("zeta(2)", PI * PI / 6, false);
    answer({"zeta = 0.5", "d/dx e^(-zeta x)"}, "-\\zeta e^{-\\zeta x}");
    result(std::fabs(last({"zeta = 0.5", "zeta(2 + 4)"}).value.re - 3) < 1e-12, "zeta(2 + 4) with zeta = 0.5 is a product");
    // With letters in the ends
    answer({"N = 9", "sum_(n=1)^N n"}, "\\frac{N(N+1)}{2}");
    for (const auto& [text, expected] : std::vector<std::pair<std::string, double>>{
             {"sum_(n=1)^N n^2", 285}, {"sum_(n=0)^N 2^n", 1023}, {"sum_(n=1)^N 1/(n(n+1))", 0.9}, {"sum_(n=1)^N n n!", 3628799}, {"sum_(n=1)^N n^3", 2025},
             {"sum_(n=1)^N 1/n", 2.8289682539682538}, {"prod_(n=1)^N n", 362880}, {"sum_(n=1)^N n 2^n", 8194}}) {
        const Expression e = last({"N = 9", text});
        result(e.error.empty() && std::fabs(e.value.re - expected) < 1e-9 * expected && !e.solution.empty(), text + " = " + std::to_string(e.value.re) + "   " + e.solution + "   " + e.error);
    }
}

// The formula at many values, and the functions by themselves
static void functions() {
    for (const auto& [value, expected, name] : std::vector<std::tuple<double, double, const char*>>{
             {zetaOf(2, 1), PI * PI / 6, "zeta(2)"}, {zetaOf(-1, 1), -1.0 / 12, "zeta(-1)"}, {zetaOf(0.5, 1), -1.4603545088095868, "zeta(1/2)"}, {zetaOf(2, 0.25), 17.197329154507109, "zeta(2, 1/4)"},
             {zetaOf(-7.5, 1), 0.003269039572600226, "zeta(-7.5)"}, {harmonicOf(0.5), 2 - 2 * std::log(2), "harmonic(1/2)"}, {harmonicOf(10), 2.9289682539682538, "harmonic(10)"}, {harmonicOf(-0.5), -2 * std::log(2), "harmonic(-1/2)"},
             {polylogOf(2, 0.5), PI * PI / 12 - std::log(2) * std::log(2) / 2, "polylog(2, 1/2)"}, {polylogOf(2, -1), -PI * PI / 12, "polylog(2, -1)"}, {polylogOf(3, 0.9), 1.0496589501864399, "polylog(3, 0.9)"},
             {polylogOf(2, -5), -2.749279126060809, "polylog(2, -5)"}})
        result(std::fabs(value - expected) < 1e-11 * std::fabs(expected), std::string(name) + " = " + std::to_string(value) + ", expected " + std::to_string(expected));
}

int main(int argc, char** argv) {
    if (argc > 1) {                                    // to look at some of them
        const Expression e = last({argv + 1, argv + argc});
        std::printf("value %.15g   formula %s\nerror: %s\nnote: %s\nunsolved %d, %.3f s\n", e.value.re, e.solution.c_str(), e.error.c_str(), e.note.c_str(), e.unsolved, slowest);
        return 0;
    }
    limits();
    sums();
    functions();
    std::printf("%d of %d. The slowest: %.2f s, %s\n", passed, total, slowest, slow.c_str());
    return passed == total ? 0 : 1;
}
