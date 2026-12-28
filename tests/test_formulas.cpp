// What the program knows of the letters: assume(n, integer), simplify, and the formulas that need them.
// Every formula is also compared with its numbers, with random letters that obey
#include "algebra/answers.h"
#include "algebra/facts.h"
#include "document/graph.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <tuple>

static int passed = 0, total = 0;
static void result(bool good, const std::string& text) {
    total++;
    if (good) passed++; else std::printf("FAILED: %s\n", text.c_str());
}
static std::string rowsOf(const std::vector<Row>& rows) { std::string s; for (const Row& r : rows) s += (s.empty() ? "" : "  or  ") + r.label + r.latex; return s; }

static Expression last(const std::vector<std::string>& lines) {
    Graph g;
    for (const std::string& l : lines) g.add(l);
    g.analyze(); g.wait();
    return g.expressions.back();
}

// Both expressions are equal with random letters that obey the facts
static bool same(const NodePtr& a, const NodePtr& b, std::string& why) {
    std::set<std::string> names;
    collectVariables(a, names); collectVariables(b, names);
    double u = 0.271;
    for (int i = 0; i < 12; i++) {
        Values v;
        for (const std::string& n : names) { u = std::fmod(u * 53.7 + 0.19, 1); v[n] = 4 * u - 2; }
        obey(v, names);
        const Value x = compute(a, v, {}), y = compute(b, v, {});
        if (std::hypot(x.re - y.re, x.im - y.im) > 1e-9 * (1 + std::hypot(x.re, x.im)) && std::isfinite(x.re)) {
            why = "different at";
            for (const auto& [n, value] : v) why += " " + n + "=" + std::to_string(value.re);
            why += ": " + std::to_string(x.re) + " and " + std::to_string(y.re);
            return false;
        }
    }
    return true;
}
// With these facts, simplify(expression) is this
static void shorter(const std::vector<std::string>& facts, const std::string& expression, const std::string& expected) {
    std::vector<std::string> lines = facts;
    lines.push_back("simplify(" + expression + ")");
    const Expression e = last(lines);
    std::string found = e.found.empty() ? "" : e.found[0].latex, why, all;
    if (const size_t p = found.find("\\approx"); p != std::string::npos) found.resize(p);
    for (const std::string& f : facts) all += f + "; ";
    bool good = found == "=" + expected;
    try {
        auto f = std::make_shared<Facts>();
        for (const std::string& line : facts) if (isAssumption(line)) readFacts(line, *f, {});
        const UseFacts use(f);
        const NodePtr n = parseStatement(expression, {}).lhs;
        if (!hasCalculus(n, {})) good = same(n, simplifyAnswer(n, {}, {})->cells[0], why) && good;
    } catch (const std::exception& x) { good = false; why = x.what(); }
    result(good, all + expression + "  " + found + "   expected " + expected + "  " + why + "  " + e.error + e.note);
}
static void refused(const std::vector<std::string>& lines, const std::string& part) {
    const Expression e = last(lines);
    result(e.error.find(part) != std::string::npos, lines.back() + " should say \"" + part + "\" and says: " + e.error);
}

static void assumptions() {
    shorter({}, "sqrt(a^2)", "\\left|a\\right|");
    shorter({"assume(a > 0)"}, "sqrt(a^2)", "a");
    shorter({"assume(a < 0)"}, "sqrt(a^2)", "-a");
    shorter({"assume(a, positive)"}, "sqrt(a^2 b^2)", "a\\left|b\\right|");
    shorter({"assume(a, b, positive)"}, "sqrt(a^2 b^2)", "ab");
    shorter({"assume(a > 0, b < 0)"}, "abs(a b)", "-ab");
    shorter({"assume(a > b)"}, "abs(a - b)", "a-b");
    shorter({"assume(a > b)"}, "abs(b - a)", "a-b");
    shorter({"assume(a > b)"}, "abs(2b - 2a)", "2a-2b");
    shorter({"assume(0 < a < 1)"}, "abs(a - 1)", "1-a");
    shorter({"assume(0 < a < 1)"}, "abs(a^2 - 1)", "1-a^{2}");
    shorter({"assume(a > 2)"}, "abs(a^2 - 4)", "a^{2}-4");
    shorter({"assume(a > b, b > 0)"}, "abs(a)", "a");
    shorter({"assume(a > b)", "assume(b > 0)"}, "sqrt(a^2)", "a");
    shorter({"assume(a >= 1)"}, "abs(ln(a))", "\\ln\\left(a\\right)");
    shorter({"assume(a > 0)"}, "max(a, -a)", "a");
    shorter({"assume(a > 0)"}, "sign(a) + sign(-a^3)", "0");
    shorter({"assume(a > 0)"}, "abs(a^2 + 3a + 1)", "a^{2}+3a+1");
    shorter({"assume(n, integer)"}, "sin(pi n)", "0");
    shorter({"assume(n, integer)"}, "cos(pi n)", "\\left(-1\\right)^{n}");
    shorter({"assume(n, integer)"}, "cos(2 pi n)", "1");
    shorter({"assume(n, integer)"}, "cos(pi (n + 1))", "-\\left(-1\\right)^{n}");
    shorter({"assume(n, integer)"}, "sin(x + pi n)", "\\left(-1\\right)^{n}\\sin\\left(x\\right)");
    shorter({"assume(n, integer)"}, "tan(x + pi n)", "\\tan\\left(x\\right)");
    shorter({"assume(n, integer)"}, "sin(pi (n + 1/2))", "\\left(-1\\right)^{n}");
    shorter({"assume(n, integer)"}, "((-1)^n)^2", "1");
    shorter({"assume(n, integer)"}, "abs((-1)^n)", "1");
    shorter({"assume(n, integer)"}, "e^(2 pi j n)", "1");
    shorter({"assume(n, integer)"}, "e^(j pi n)", "\\left(-1\\right)^{n}");
    shorter({"assume(n, integer)"}, "floor(n) + ceil(n) - 2 round(n)", "0");
    shorter({"assume(n, integer)"}, "mod(n, 1)", "0");
    shorter({"assume(n, even)"}, "(-1)^n", "1");
    shorter({"assume(n, odd)"}, "cos(pi n)", "-1");
    shorter({"assume(n, integer)"}, "(-1)^(n (n + 1))", "1");
    shorter({"assume(n, m, integer)"}, "sin(pi (n - m))", "0");
    shorter({"assume(n, m, integer)"}, "cos(pi (n + 2m))", "\\left(-1\\right)^{n}");
    shorter({"assume(n, integer)"}, "(x^2)^n", "x^{2n}");
    shorter({"assume(n, natural)"}, "abs(n)", "n");
    shorter({"assume(n, integer)", "assume(n > 0)"}, "abs(n - 1/2)", "n-\\frac{1}{2}");       // n > 0 is n >= 1
    shorter({"assume(n, integer, n > 0)"}, "abs(n)", "n");
    // Integrals and limits
    shorter({"assume(n, integer)"}, "int_0^pi sin(n x)^2 dx", "\\frac{\\pi}{2}");
    shorter({"assume(n, integer)"}, "int_0^(2 pi) x sin(n x) dx", "-\\frac{2\\pi}{n}");
    shorter({"assume(a > 0)"}, "lim_(x->infinity) e^(-a x)", "0");
    shorter({"assume(a < 0)"}, "lim_(x->infinity) e^(a x)", "0");
    shorter({"assume(a > 0)"}, "lim_(x->0+) x^a", "0");
    shorter({"assume(a > 1)"}, "lim_(x->infinity) a^(-x)", "0");
    shorter({"assume(0 < a < 1)"}, "lim_(x->infinity) a^x", "0");
    shorter({"assume(a > 0)"}, "int_0^infinity e^(-a x) dx", "\\frac{1}{a}");
    shorter({"assume(a < 0)"}, "int_0^infinity e^(a x) dx", "-\\frac{1}{a}");
    shorter({"assume(a > b, b > 0)"}, "int_0^infinity (e^(-b x) - e^(-a x)) dx", "\\frac{1}{b}-\\frac{1}{a}");
    shorter({"assume(0 < r < 1)"}, "sum_(n=0)^infinity r^n", "\\frac{1}{1-r}");

    Expression e = last({"assume(a > 0)", "int_0^infinity e^(-a x^2) dx"});
    result(e.error.empty() && e.missing.empty() && e.kind == Kind::Answers && e.solution.find("\\sqrt") != std::string::npos, "an integral with a letter that has no value: " + e.solution + " " + e.error);
    e = last({"a = 3", "assume(a > 0)", "int_0^infinity e^(-a x) dx"});
    result(e.error.empty() && std::fabs(e.value.re - 1.0 / 3) < 1e-12, "the same with a slider: " + e.error);
    e = last({"assume(n, integer)"});
    result(e.kind == Kind::Answers && rowsOf(e.found) == "n is a whole number", "what a line says: " + rowsOf(e.found) + e.error);
    e = last({"\\operatorname{assume}\\left(\\alpha,\\operatorname{integer}\\right)", "simplify(sin(pi alpha))"});
    result(rowsOf(e.found) == "=0", "the text of the editor: " + rowsOf(e.found) + e.error);
    e = last({"assume(a > 0)", "simplify(sqrt(a^2) + b)"});
    result(e.error.empty() && rowsOf(e.found) == "=a+b", "a letter that nobody knows: " + rowsOf(e.found) + e.error);
    e = last({"a = -2", "assume(a > 0)"});
    result(e.error.find("a = -2 does not obey") == 0, "a slider that does not obey: " + e.error);
    e = last({"a = -2", "assume(a > 0)", "simplify(sqrt(a^2))"});
    result(rowsOf(e.found).find("=\\left|a\\right|") == 0, "and then it is not used: " + rowsOf(e.found) + e.error);
    e = last({"assume(a > 0)", "solve(x^2 = a^2, x)"});
    result(e.found.size() == 2 && e.found[1].latex == "x=a", "in solve: " + rowsOf(e.found) + e.error);
    e = last({"assume(k > 0)", "solve(x^2 = -k, x)"});
    result(e.found.size() == 2 && e.found[1].latex.find("j") != std::string::npos, "in solve, without real answers: " + rowsOf(e.found) + e.error);
    refused({"assume(a)"}, "Say what a is");
    refused({"assume(integer)"}, "Say first which letter");
    refused({"assume(a = 2)"}, "needs < or >");
    refused({"assume(n, even, n, odd)"}, "even and odd");
    refused({"assume(a > 0, a < 0)"}, "No number was found");
    refused({"assume(n, integer, 0 < n < 1)"}, "No number was found");
    refused({"3 + assume(a > 0)"}, "alone in its line");
}

// The terms, and the distance until where they converge: a number, or 0 when it always does, or -1 when it says nothing
static void series(const std::string& inside, const std::string& expected, double radius = -2, const Values& known = {}) {
    std::vector<std::string> lines;
    for (const auto& [n, v] : known) lines.push_back(n + " = " + std::to_string(v.re));
    lines.push_back("series(" + inside + ")");
    const Expression e = last(lines);
    std::string found = e.found.empty() ? "" : e.found[0].latex, why;
    double r = -1;
    for (const Row& row : e.found) {
        if (row.label.find("for every") != std::string::npos) r = 0;
        if (row.label == "It converges for") {
            std::string t = row.latex.substr(row.latex.rfind('<') + 1);
            if (t.find("\\approx") == 0) t = t.substr(7);
            try { r = compute(parseStatement(t, {}).lhs, {}, {}).re; } catch (const std::exception&) { r = -3; }
        }
    }
    bool good = found == "=" + expected && (radius == -2 || std::fabs(r - radius) < 1e-5 * (1 + radius));
    // The part that is left out must be the next term, near the point
    try {
        const NodePtr n = parseStatement("series(" + inside + ")", {}).lhs, f = n->args[0];
        double at = 0;
        std::string x = "x";
        for (const NodePtr& a : n->args) if (a->type == Node::Type::Compare) { x = a->args[0]->name; at = compute(a->args[1], known, {}).re; }
        if (std::isfinite(at) && known.size() + 1 >= [&] { std::set<std::string> names; collectVariables(f, names); return names.size(); }() && inside.find("abs") == std::string::npos) {
            const int count = n->args.back()->type == Node::Type::Number ? (int)n->args.back()->value : 5;
            const AnswerPtr a = seriesAnswer(f, x, [&] { for (const NodePtr& c : n->args) if (c->type == Node::Type::Compare) return c->args[1]; return makeNode(Node::Type::Number, "", {}); }(), count, {}, known);
            double before = 0;
            for (const double h : {0.08, 0.04}) {      // half of the distance is at least 2^(n + 1/2) times less
                Values v = known;
                v[x] = at + h;
                const double size = std::fabs(compute(f, v, {}).re), d = std::fabs(compute(f, v, {}).re - compute(a->cells[0], v, {}).re);
                if (before > 0 && d > before * std::pow(2, -count - 0.4) && d > 2e-13 * (1 + size)) { good = false; why = "the error goes from " + std::to_string(before * 1e9) + "e-9 to " + std::to_string(d * 1e9) + "e-9"; }
                before = d;
            }
        }
    } catch (const std::exception& x) { good = false; why = x.what(); }
    result(good, "series(" + inside + ") " + found + "   radius " + std::to_string(r) + "   expected " + expected + "   radius " + std::to_string(radius) + "   " + e.error + e.note + "  " + why);
}
static void allSeries() {
    const double PI = 3.14159265358979323846;
    series("sin(x), x = 0, 5", "x-\\frac{x^{3}}{6}+\\frac{x^{5}}{120}+O\\left(x^{7}\\right)", 0);
    series("e^x, x = 0, 3", "1+x+\\frac{x^{2}}{2}+\\frac{x^{3}}{6}+O\\left(x^{4}\\right)", 0);
    series("1/(1-x), x = 0, 3", "1+x+x^{2}+x^{3}+O\\left(x^{4}\\right)", 1);
    series("ln(1+x), x = 0, 3", "x-\\frac{x^{2}}{2}+\\frac{x^{3}}{3}+O\\left(x^{4}\\right)", 1);
    series("arctan(x), x = 0, 5", "x-\\frac{x^{3}}{3}+\\frac{x^{5}}{5}+O\\left(x^{7}\\right)", 1);
    series("tan(x), x = 0, 5", "x+\\frac{x^{3}}{3}+\\frac{2x^{5}}{15}+O\\left(x^{7}\\right)", PI / 2);
    series("sqrt(1+x), x = 0, 3", "1+\\frac{x}{2}-\\frac{x^{2}}{8}+\\frac{x^{3}}{16}+O\\left(x^{4}\\right)", 1);
    series("arcsin(x), x = 0, 5", "x+\\frac{x^{3}}{6}+\\frac{3x^{5}}{40}+O\\left(x^{7}\\right)", 1);
    series("ln(x), x = 1, 3", "\\left(x-1\\right)-\\frac{\\left(x-1\\right)^{2}}{2}+\\frac{\\left(x-1\\right)^{3}}{3}+O\\left(\\left(x-1\\right)^{4}\\right)", 1);
    series("1/x, x = 2, 2", "\\frac{1}{2}-\\frac{\\left(x-2\\right)}{4}+\\frac{\\left(x-2\\right)^{2}}{8}+O\\left(\\left(x-2\\right)^{3}\\right)", 2);
    series("1/(1+x^2), x = 1, 1", "\\frac{1}{2}-\\frac{\\left(x-1\\right)}{2}+O\\left(\\left(x-1\\right)^{2}\\right)", std::sqrt(2));     // the places are j and -j
    series("x/(e^x-1), x = 0, 4", "1-\\frac{x}{2}+\\frac{x^{2}}{12}-\\frac{x^{4}}{720}+O\\left(x^{6}\\right)", 2 * PI);      // the numbers of Bernoulli
    series("sin(x)/x, x = 0, 4", "1-\\frac{x^{2}}{6}+\\frac{x^{4}}{120}+O\\left(x^{6}\\right)", 0);
    series("(1-cos(x))/x^2, x = 0, 2", "\\frac{1}{2}-\\frac{x^{2}}{24}+O\\left(x^{4}\\right)", 0);
    series("e^(-x^2), x = 0, 4", "1-x^{2}+\\frac{x^{4}}{2}+O\\left(x^{6}\\right)", 0);
    series("erf(x), x = 0, 3", "\\frac{2x}{\\sqrt{\\pi}}-\\frac{2x^{3}}{3\\sqrt{\\pi}}+O\\left(x^{5}\\right)", 0);
    series("besselJ(0, x), x = 0, 4", "1-\\frac{x^{2}}{4}+\\frac{x^{4}}{64}+O\\left(x^{6}\\right)");
    series("ellipK(x), x = 0, 2", "\\frac{\\pi}{2}+\\frac{\\pi x^{2}}{8}+O\\left(x^{4}\\right)");
    series("lambertw(x), x = 0, 3", "x-x^{2}+\\frac{3x^{3}}{2}+O\\left(x^{4}\\right)");
    series("cosh(x) cos(x), x = 0, 4", "1-\\frac{x^{4}}{6}+O\\left(x^{8}\\right)", 0);
    series("x^3 - 2x + 1, x = 1, 3", "\\left(x-1\\right)+3\\left(x-1\\right)^{2}+\\left(x-1\\right)^{3}", 0);
    // Laurent
    series("1/sin(x), x = 0, 1", "\\frac{1}{x}+\\frac{x}{6}+O\\left(x^{3}\\right)", PI);
    series("cos(x)/x^2, x = 0, 2", "\\frac{1}{x^{2}}-\\frac{1}{2}+\\frac{x^{2}}{24}+O\\left(x^{4}\\right)", 0);
    series("1/(x (x-1)), x = 0, 1", "-\\frac{1}{x}-1-x+O\\left(x^{2}\\right)", 1);
    series("1/(x (x-1)), x = 1, 1", "\\frac{1}{\\left(x-1\\right)}-1+\\left(x-1\\right)+O\\left(\\left(x-1\\right)^{2}\\right)", 1);
    series("1/(e^x-1), x = 0, 1", "\\frac{1}{x}-\\frac{1}{2}+\\frac{x}{12}+O\\left(x^{3}\\right)", 2 * PI);
    // Roots, logarithms and infinity
    series("sqrt(x) cos(x), x = 0, 3", "\\sqrt{x}-\\frac{x^{\\frac{5}{2}}}{2}+O\\left(x^{\\frac{9}{2}}\\right)");
    series("ln(sin(x)), x = 0, 2", "\\ln\\left(x\\right)-\\frac{x^{2}}{6}+O\\left(x^{4}\\right)");
    series("sqrt(x^2+1), x = infinity, 1", "x+\\frac{1}{2x}+O\\left(\\frac{1}{x^{3}}\\right)");
    series("x/(x+1), x = infinity, 2", "1-\\frac{1}{x}+\\frac{1}{x^{2}}+O\\left(\\frac{1}{x^{3}}\\right)");
    // Letters
    series("e^(a x), x = 0, 2", "1+ax+\\frac{a^{2}x^{2}}{2}+O\\left(x^{3}\\right)");
    series("sin(x), x = a, 1", "\\sin\\left(a\\right)+\\left(x-a\\right)\\cos\\left(a\\right)+O\\left(\\left(x-a\\right)^{2}\\right)");
    series("1/(1+k x), x = 0, 2", "1-kx+k^{2}x^{2}+O\\left(x^{3}\\right)", 0.5, {{"k", 2}});
    series("int_0^x e^(-t^3) dt, x = 0, 4", "x-\\frac{x^{4}}{4}+O\\left(x^{7}\\right)");
    series("sin(t), t = 0, 1", "t+O\\left(t^{3}\\right)", 0);
    series("sin(x)", "x-\\frac{x^{3}}{6}+\\frac{x^{5}}{120}+O\\left(x^{7}\\right)", 0);
    series("cos(x), 2", "1-\\frac{x^{2}}{2}+O\\left(x^{4}\\right)", 0);
    refused({"series(abs(x), x = 0, 3)"}, "changes at once");
    refused({"series(e^(1/x), x = 0, 3)"}, "infinite");
    refused({"series(floor(x), x = 2, 3)"}, "jumps");
    refused({"series(sin(x), x = 0, 2.5)"}, "whole number");
    // The residue is the one that residue(...) gives
    for (const auto& [f, at] : std::vector<std::pair<std::string, std::string>>{{"1/sin(x)", "0"}, {"e^x/x^3", "0"}, {"1/(x^2+1)", "j"}, {"x^2/((x-1)^2 (x+2))", "1"}, {"cos(x)/(e^x-1)", "0"}, {"tan(x)", "pi/2"}}) {
        const Expression s = last({"series(" + f + ", x = " + at + ", 1)"}), r = last({"residue(" + f + ", x = " + at + ")"});
        std::string one = "none", two = r.solution.empty() ? r.result ? "number" : "" : r.solution;
        for (const Row& row : s.found) if (row.label == "Residue") one = row.latex;
        double a = NAN, b = r.value.re, c = 0, d = r.value.im;
        try { const Value v = compute(parseStatement(one, {}).lhs, {}, {}); a = v.re; c = v.im; } catch (const std::exception&) {}
        result(std::fabs(a - b) < 1e-9 && std::fabs(c - d) < 1e-9, "the residue of " + f + ": " + one + " and " + two + " " + std::to_string(b) + "  " + s.error + r.error);
    }
    Expression e = last({"series(sin(x), x = 0, 5)"});
    result(e.kind == Kind::CurveY && e.drawn(), "a series is drawn: " + std::to_string((int)e.kind) + e.error);
    e = last({"p(x) = series(cos(x), x = 0, 4)", "p(1)"});
    result(std::fabs(e.value.re - (1 - 0.5 + 1.0 / 24)) < 1e-12, "a series with a name: " + e.error + std::to_string(e.value.re));
}

// ------------------------------------------------------------------ Sums with binomials, and limits of several letters

static void sum(const std::string& text, const std::string& expected) {
    const Expression e = last({"simplify(" + text + ")"});
    const std::string got = e.found.empty() ? "" : e.found[0].latex;
    result(got == "=" + expected, text + " " + got + ", expected " + expected + "  " + e.error);
}
static void allSums() {
    sum("sum_(k=0)^n binom(n, k)", "2^{n}");
    sum("sum_(k=0)^n k binom(n, k)", "2^{n-1}n");
    sum("sum_(k=0)^n k^2 binom(n, k)", "\\frac{2^{n-1}n\\left(n+1\\right)}{2}");
    sum("sum_(k=0)^n binom(n, k)^2", "\\operatorname{binom}\\left(2n,n\\right)");
    sum("sum_(k=0)^n binom(n, k) x^k", "\\left(x+1\\right)^{n}");
    sum("sum_(k=0)^n binom(n, k) a^k b^(n-k)", "\\left(a+b\\right)^{n}");
    sum("sum_(k=0)^n binom(n, k) p^k (1-p)^(n-k)", "1");
    sum("sum_(k=0)^n k binom(n, k) p^k (1-p)^(n-k)", "np");
    sum("sum_(k=0)^n (-1)^k binom(n, k)/(k+1)", "\\frac{1}{n+1}");
    sum("sum_(k=0)^r binom(m, k) binom(n, r-k)", "\\operatorname{binom}\\left(m+n,r\\right)");
    sum("sum_(k=0)^(2n) (-1)^k binom(2n, k)^2", "\\left(-1\\right)^{n}\\operatorname{binom}\\left(2n,n\\right)");
    sum("sum_(k=0)^n binom(n, k) binom(m, k)", "\\operatorname{binom}\\left(m+n,m\\right)");
    sum("sum_(k=0)^n binom(m+k, k)", "\\operatorname{binom}\\left(m+n+1,n\\right)");
    sum("sum_(k=0)^n k k!", "\\left(n+1\\right)!-1");
    // With numbers, each one against its sum
    for (const auto& [n, k, v] : std::vector<std::tuple<std::string, std::string, double>>{{"5", "2", 10}, {"10", "5", 252}, {"60", "30", 118264581564861424.0}, {"0.5", "3", 0.0625}, {"-2", "3", -4}, {"5", "7", 0}, {"5", "-1", 0}, {"4.5", "2.5", 7.875}, {"200", "3", 1313400}}) {
        const Expression e = last({"binom(" + n + ", " + k + ")"});
        result(std::fabs(e.value.re - v) <= 1e-12 * std::fabs(v), "binom(" + n + ", " + k + ") = " + std::to_string(e.value.re) + e.error);
    }
    const Expression e = last({"\\binom{6}{2}"});
    result(e.value.re == 15, "\\binom{6}{2} = " + std::to_string(e.value.re) + e.error);
}

// expected: empty when there is no limit
static void many(const std::string& text, const std::string& expected) {
    const Expression e = last({"lim_" + text});
    std::string got = e.found.empty() ? "" : e.found[0].latex;
    if (const size_t p = got.find("\\approx"); p != std::string::npos) got.resize(p);
    const bool none = !e.found.empty() && e.found[0].label == "It has no limit";
    std::string rows;
    for (const Row& r : e.found) rows += "\n      " + r.label + "  " + r.latex + "   (" + r.help + ")";
    result(expected.empty() ? none && e.found.size() > 1 : got == "=" + expected, "lim_" + text + " should be " + (expected.empty() ? "nothing" : expected) + "  " + e.error + rows);
}
static void allLimits() {
    many("((x,y)->(0,0)) (x^2 y)/(x^2+y^2)", "0");
    many("((x,y)->(0,0)) (x y)/(x^2+y^2)", "");
    many("((x,y)->(0,0)) (x^2-y^2)/(x^2+y^2)", "");
    many("((x,y)->(0,0)) (x^2 y)/(x^4+y^2)", "");
    many("((x,y)->(0,0)) (x y^2)/(x^2+y^4)", "");
    many("((x,y)->(0,0)) (x^3 y)/(x^6+y^2)", "");
    many("((x,y)->(0,0)) (x^3+y^3)/(x^2+y^2)", "0");
    many("((x,y)->(0,0)) (x^2 y^2)/(x^4+y^2)", "0");
    many("((x,y)->(0,0)) (sin(x y)/(x y))", "1");
    many("((x,y)->(0,0)) (1-cos(x y))/(x^2 y^2)", "\\frac{1}{2}");
    many("((x,y)->(0,0)) sin(x^2+y^2)/(x^2+y^2)", "1");
    many("((x,y)->(0,0)) (x^2+y^2) ln(x^2+y^2)", "0");
    many("((x,y)->(0,0)) (x^2+y^2)/(sqrt(x^2+y^2+1)-1)", "2");
    many("((x,y)->(0,0)) 1/(x^2+y^2)", "\\infty");
    many("((x,y)->(0,0)) 1/(x+y)", "");
    many("((x,y)->(0,0)) (x y)/sqrt(x^2+y^2)", "0");
    many("((x,y)->(1,2)) (x^2+y)", "3");
    many("((x,y)->(1,2)) ((x-1)(y-2))/((x-1)^2+(y-2)^2)", "");
    many("((x,y)->(0,0)) sin(a (x^2+y^2))/(x^2+y^2)", "a");
    many("((x,y,z)->(0,0,0)) (x y z)/(x^2+y^2+z^2)", "0");
    many("((x,y,z)->(0,0,0)) (x y+y z)/(x^2+y^2+z^2)", "");
    const Expression e = last({"lim((x, y) -> (0, 0), x y/(x^2+y^2))"});
    result(!e.found.empty() && e.found[0].label == "It has no limit", "written with commas: " + e.error);
}

int main(int count, char** args) {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    if (count > 1) {                                   // the answer of these lines
        const Expression e = last({args + 1, args + count});
        std::printf("kind %d  value %.17g  %s\n%s\n%s\n", (int)e.kind, e.value.re, e.error.c_str(), e.solution.c_str(), e.note.c_str());
        for (const Row& r : e.found) std::printf("   %s   %s   (%s)\n", r.label.c_str(), r.latex.c_str(), r.help.c_str());
        return 0;
    }
    assumptions();
    allSeries();
    allSums();
    allLimits();
    std::printf("%d/%d passed\n", passed, total);
    return passed != total;
}
