// Calculus with several variables: the integral as it is, and the same one with the theorems of Green, Gauss and Stokes, or
// the one of the gradient. Each one with numbers and with its formula. Then the derivatives, and the matrices.
// cmake --build build --target benchmarks_vectors. A word after the name of the program shows only one part:
// integrals, derivatives, matrices or transforms
#include "base/background.h"
#include "numeric/matrices.h"
#include "language/tape.h"
#include "algebra/vectors.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>

using Clock = std::chrono::steady_clock;
static double microseconds(Clock::time_point since) { return std::chrono::duration<double, std::micro>(Clock::now() - since).count(); }

// The time of one call, repeated for some milliseconds
template <class F> static double timeOf(const F& work, double least = 15000) {
    int times = 0;
    const auto start = Clock::now();
    do { work(times); times++; } while (microseconds(start) < least);
    return microseconds(start) / times;
}

static std::string timeText(double us) {
    char text[40];
    if (us < 0) return "none";
    std::snprintf(text, sizeof text, us < 1000 ? "%.2f us" : us < 1e6 ? "%.1f ms" : "%.1f s ", us < 1000 ? us : us < 1e6 ? us / 1000 : us / 1e6);
    return text;
}

static std::shared_ptr<Node> parsed(const std::string& text) {
    const Statement s = parseStatement(text, {});
    return std::make_shared<Node>(s.point.empty() ? *s.lhs : *makeNode(Node::Type::Matrix, "", s.point, 'v', (double)s.point.size()));
}

// k is a slider that is almost 1, so no value is remembered from the last time
struct Problem { const char* name; bool space; std::vector<std::pair<const char*, const char*>> lines; const char* integral; };
static const Problem PROBLEMS[] = {
    {"Green: circulation in a circle", false, {{"C", "(2cos(t),2sin(t))"}}, "\\oint_C (-k y^3,x^3) dr"},
    {"Green: circulation in an ellipse", false, {{"C", "(3cos(t),2sin(t))"}}, "\\oint_C (e^x-k y,x+sin(y)) dr"},
    {"Green: flux out of a circle", false, {{"C", "(2cos(t),2sin(t))"}}, "\\oint_C (k x^3,y^3) dn"},
    {"Green: area of a cardioid", false, {{"C", "((1+cos(t))cos(t),(1+cos(t))sin(t))"}}, "\\oint_C (0,k x) dr"},
    {"Gradient: work along a helix", true, {{"C", "(cos(t),sin(t),t)"}}, "\\int_C (k y z,k x z,k x y) dr"},
    {"Gradient: work along a difficult curve", true, {{"C", "(t cos(t^2),e^(t/9)sin(t),t^3/50)"}}, "\\int_C (2x k,z,y) dr"},
    {"Gauss: flux out of a sphere", true, {{"S", "(2sin(v)cos(u),2sin(v)sin(u),2cos(v))"}}, "\\oiint_S (k x,y,z) dS"},
    {"Gauss: the same, with cubes", true, {{"S", "(2sin(v)cos(u),2sin(v)sin(u),2cos(v))"}}, "\\oiint_S (k x^3,y^3,z^3) dS"},
    {"Gauss: flux out of a torus", true, {{"S", "((3+cos(v))cos(u),(3+cos(v))sin(u),sin(v))"}}, "\\oiint_S (k x,y,z) dS"},
    {"Gauss: flux out of a cylinder", true, {{"V", "{x^2+y^2<4,0<z<3}"}}, "\\oiint_V (k x^3,y^3,z) dS"},
    {"Gauss: flux out of a cube", true, {{"V", "{0<x<1,0<y<1,0<z<1}"}}, "\\oiint_V (k x^2 y,y^2 z,z^2 x) dS"},
    {"Gauss: field with difficult parts", true, {{"S", "(2sin(v)cos(u),2sin(v)sin(u),2cos(v))"}}, "\\oiint_S (k x+e^(y z),y+sin(x z),z+cos(x y)) dS"},
    {"Stokes: curl through half a sphere", true, {{"F", "(-k y,x,z)"}, {"S", "(2sin(v)cos(u),2sin(v)sin(u),2cos(v)) {0<v<pi/2}"}}, "\\iint_S curl(F) dS"},
    {"Stokes: curl through a paraboloid", true, {{"F", "(-k y^3,x^3,z^3)"}, {"S", "(u cos(v),u sin(v),4-u^2) {0<u<2,0<v<2pi}"}}, "\\iint_S curl(F) dS"},
    {"Double: Gaussian in a circle", false, {{"D", "{x^2+y^2<4}"}}, "\\iint_D k e^(-x^2-y^2) dA"},
    {"Double: under a parabola", false, {}, "\\iint_{0<y<1-x^2} k (x^2+y^2) dA"},
    {"Double: without a formula", false, {}, "\\iint_{0<x<1,0<y<1} sin(k x^2 y^2) dA"},
    {"Triple: moment of a ball", true, {{"V", "{x^2+y^2+z^2<4}"}}, "\\iiint_V k (x^2+y^2) dV"},
    {"Triple: tetrahedron", true, {{"V", "{x>0,y>0,z>0,x+y+z<1}"}}, "\\iiint_V k x y z dV"},
    {"Surface: area of a paraboloid", true, {{"S", "(u cos(v),u sin(v),u^2) {0<u<2,0<v<2pi}"}}, "\\iint_S k dS"},
};

static void integrals() {
    std::printf("%-40s %-9s %11s %11s %11s %9s\n", "INTEGRALS", "way", "find", "formula", "numbers", "error");
    double sums[4] = {};
    for (const Problem& p : PROBLEMS) {
        std::map<std::string, Definition> definitions;
        for (const auto& [name, text] : p.lines) definitions[name].node = parsed(text);
        // k is a number of the list, but its value is not known here
        definitions["k"].node = makeNode(Node::Type::Number, "", {}, 0, 1);
        const auto begin = Clock::now();
        NodePtr node;
        try { node = Vectors(definitions, {}, p.space, {}).lower(parsed(p.integral)).cells[0]; }
        catch (const ExpressionError& e) { std::printf("%-40s %s\n", p.name, e.what()); continue; }
        const double writing = microseconds(begin);
        std::vector<NodePtr> ways{node};
        std::vector<std::string> names{"direct"};
        if (node->type == Node::Type::Theorem) { ways = node->args; std::string word; for (const char c : node->name + "|") if (c == '|') { names.push_back(word); word.clear(); } else word += c; }
        Values one{{"k", 1.0}};
        double exact = NAN;
        struct Row { double find, formula, numbers, value; };
        std::vector<Row> rows;
        for (const NodePtr& way : ways) {
            Row r{};
            Assumptions assumptions;
            const auto start = Clock::now();
            const NodePtr formula = withFormulas(way, {}, one, assumptions);
            r.find = microseconds(start);
            const auto value = [&](const NodePtr& n, int i) -> double { try { return compute(n, {{"k", 1 + 1e-9 * i}}, {}).re; } catch (const ExpressionError&) { return NAN; } };
            // Whole: no part of it needs numbers
            std::function<bool(const NodePtr&)> open = [&](const NodePtr& n) { if (n->type == Node::Type::Loop && n->op == 'S') return n->args.size() == 3; return std::any_of(n->args.begin(), n->args.end(), open); };
            r.formula = open(formula) ? -1 : timeOf([&](int i) { value(formula, i); });
            if (r.formula >= 0 && std::isnan(exact)) exact = value(formula, 0);
            r.value = value(way, 0);
            r.numbers = timeOf([&](int i) { value(way, i + 1); });
            rows.push_back(r);
        }
        if (std::isnan(exact)) exact = rows[0].value;
        for (size_t i = 0; i < rows.size(); i++)
            std::printf("%-40s %-9s %11s %11s %11s %9.0e\n", i ? "" : p.name, i < names.size() ? names[i].c_str() : "", timeText(rows[i].find).c_str(), timeText(rows[i].formula).c_str(), timeText(rows[i].numbers).c_str(), std::fabs(rows[i].value - exact) / (1 + std::fabs(exact)));
        sums[0] += writing;
    }
    std::printf("Writing all of them as normal integrals: %s\n\n", timeText(sums[0]).c_str());
}

// Exact derivatives against differences of values, in many points at the same time
static void derivatives() {
    std::printf("%-40s %11s %11s %11s %9s\n", "DERIVATIVES, for each point", "find", "formula", "numbers", "error");
    static const std::pair<const char*, const char*> fields[] = {
        {"Gradient of a polynomial", "x^2 y+y^2 z+z^3"}, {"Gradient of the potential of a charge", "1/sqrt(x^2+y^2+z^2)"}, {"Gradient of waves", "sin(x y) cos(z)+e^(-x^2) sin(5y)"},
        {"Gradient of a long formula", "ln(1+x^2+y^2+z^2) atan(x y z)/(2+sin(x)+cos(y))"}};
    const std::vector<std::string> names = {"x", "y", "z"};
    const int count = 4096;
    std::vector<std::vector<double>> places(3, std::vector<double>(count));
    unsigned seed = 7;
    for (auto& c : places) for (double& x : c) { seed = seed * 1664525u + 1013904223u; x = 0.3 + 2 * (seed / 4294967296.0); }
    for (const auto& [name, text] : fields) {
        const NodePtr f = parseStatement(text, {}).lhs;
        const auto start = Clock::now();
        std::vector<std::shared_ptr<const LongFunction>> slopes;
        for (const std::string& n : names) slopes.push_back(LongFunction::build(derivativeOf(f, n, {}), {}, {}, names, -1));
        const double find = microseconds(start);
        const auto value = LongFunction::build(f, {}, {}, names, -1);
        std::vector<double> exact(count * 3), numbers(count * 3), up(count), down(count);
        const double formula = timeOf([&](int) { const double* in[] = {places[0].data(), places[1].data(), places[2].data()}; for (int i = 0; i < 3; i++) slopes[i]->run(in, count, &exact[i * count]); }) / count;
        const double h = 6e-6;                                     // where both errors are similar
        const double differences = timeOf([&](int) {
            for (int i = 0; i < 3; i++) {
                std::vector<double> moved = places[i];
                const double* in[] = {places[0].data(), places[1].data(), places[2].data()};
                in[i] = moved.data();
                for (double& x : moved) x += h;
                value->run(in, count, up.data());
                for (double& x : moved) x -= 2 * h;
                value->run(in, count, down.data());
                for (int k = 0; k < count; k++) numbers[i * count + k] = (up[k] - down[k]) / (2 * h);
            }
        }) / count;
        double error = 0;
        for (size_t i = 0; i < exact.size(); i++) error = std::max(error, std::fabs(exact[i] - numbers[i]) / (1 + std::fabs(exact[i])));
        std::printf("%-40s %11s %8.1f ns %8.1f ns %9.0e\n", name, timeText(find).c_str(), formula * 1000, differences * 1000, error);
    }
    std::printf("\n");
}

// The usual loops, without any trick
static std::vector<double> simpleInverse(std::vector<double> a, int n) {
    std::vector<double> b(n * n);
    for (int i = 0; i < n; i++) b[i * n + i] = 1;
    for (int c = 0; c < n; c++) {
        int p = c;
        for (int r = c + 1; r < n; r++) if (std::fabs(a[r * n + c]) > std::fabs(a[p * n + c])) p = r;
        for (int k = 0; k < n; k++) { std::swap(a[c * n + k], a[p * n + k]); std::swap(b[c * n + k], b[p * n + k]); }
        const double d = 1 / a[c * n + c];
        for (int k = 0; k < n; k++) { a[c * n + k] *= d; b[c * n + k] *= d; }
        for (int r = 0; r < n; r++) if (r != c) { const double f = a[r * n + c]; for (int k = 0; k < n; k++) { a[r * n + k] -= f * a[c * n + k]; b[r * n + k] -= f * b[c * n + k]; } }
    }
    return b;
}

static void matrices() {
    std::printf("%-10s %14s %14s %14s %14s %14s\n", "MATRICES", "inv, formula", "inv, loops", "inv, Eigen", "inv, complex", "eigenvalues");
    for (const int n : {2, 3, 4, 6, 10, 20, 50, 100, 200, 400}) {
        NumberMatrix m{n, n, {}}, c{n, n, {}};
        unsigned seed = 5;
        std::vector<double> plain;
        for (int i = 0; i < n * n; i++) {
            seed = seed * 1664525u + 1013904223u;
            const double x = std::round(20 * (seed / 4294967296.0) - 10) + (i % (n + 1) == 0 ? 3 * n : 0);
            plain.push_back(x);
            m.cells.push_back(Value(x));
            c.cells.push_back(Value(x, (double)(seed >> 8 & 7)));
        }
        double formula = -1;
        if (n <= 6) {                                              // with letters, as when a matrix has a slider. The time to write it
            std::string text = "inv([";
            for (int i = 0; i < n * n; i++) text += (i ? i % n ? "," : ";" : "") + std::string("x+") + std::to_string((int)plain[i]);
            const NodePtr node = parsed(text + "])");
            try { Vectors v({}, {}, false, {}); const Tensor t = v.lower(node); if (t.cells[0]->type != Node::Type::Numeric) formula = timeOf([&](int) { Vectors w({}, {}, false, {}); w.lower(node); }); } catch (const ExpressionError&) {}
        }
        const double loops = timeOf([&](int) { simpleInverse(plain, n); }), real = timeOf([&](int) { calculate("inv", m); }), complex = timeOf([&](int) { calculate("inv", c); });
        const double values = n <= 200 ? timeOf([&](int) { calculate("eigenvalues", m); }) : -1;
        const std::vector<double> a = simpleInverse(plain, n);
        const NumberMatrix b = calculate("inv", m);
        double error = 0;
        for (int i = 0; i < n * n; i++) error = std::max(error, std::fabs(a[i] - b.cells[i].re));
        std::printf("%-10s %14s %14s %14s %14s %14s   %.0e\n", (std::to_string(n) + " x " + std::to_string(n)).c_str(), timeText(formula).c_str(), timeText(loops).c_str(), timeText(real).c_str(), timeText(complex).c_str(), timeText(values).c_str(), error);
    }
}

// A transform with its formula, and with numbers. t is a little different each time
static void transforms() {
    std::printf("\n%-34s %12s %12s %12s %10s\n", "Transform", "To find it", "Formula", "Numbers", "Difference");
    struct Case { const char* text; const char* name; double at; const char* numbers; };
    for (const Case& c : std::initializer_list<Case>{
             {"laplace(t^2 e^(-3t) sin(2t),t,k)", "Laplace, t^2 e^(-3t) sin(2t)", 1.3, "int_0^infty t^2 e^(-3t) sin(2t) e^(-k t) dt"},
             {"laplace(|sin(t)|,t,k)", "Laplace, |sin(t)|", 1.3, "int_0^infty |sin(t)| e^(-k t) dt"},
             {"laplace(step(t-1) t,t,k)", "Laplace, t step(t - 1)", 1.3, "int_0^infty step(t-1) t e^(-k t) dt"},
             {"fourier(sin(t)^3/t^3,t,k)", "Fourier, sin(t)^3/t^3", 0.7, "int_-infty^infty sin(t)^3/t^3 e^(-j k t) dt"},
             {"fourier(e^(-|t|) cos(3t),t,k)", "Fourier, e^(-|t|) cos(3t)", 0.7, "int_-infty^infty e^(-|t|) cos(3t) e^(-j k t) dt"},
             {"invlaplace(1/(s(s^2+2s+10)),s,k)", "Inverse, 1/(s(s^2 + 2s + 10))", 1.3, "1/(s(s^2+2s+10))"},
             {"invlaplace(s/(s^2+4)^2,s,k)", "Inverse, s/(s^2 + 4)^2", 1.3, "s/(s^2+4)^2"},
             {"invlaplace((s+1)/(s^4+s+1),s,k)", "Inverse, (s + 1)/(s^4 + s + 1)", 1.3, "(s+1)/(s^4+s+1)"},
             {"invlaplace(1/((s+1)^2 (s^2+s+3)^2),s,k)", "Inverse, 1/((s + 1)(s^2 + s + 3))^2", 1.3, "1/((s+1)^2 (s^2+s+3)^2)"},
             {"invlaplace(e^(-sqrt(s))/s,s,k)", "Inverse, e^(-sqrt(s))/s", 1.3, "e^(-sqrt(s))/s"},
             {"residue(cos(z)/(e^z-1)^2,z=0 k)", "Residue, cos(z)/(e^z - 1)^2", 1, "cos(z)/(e^z-1)^2"}}) {
        const NodePtr node = parsed(c.text);
        const NodePtr k = parsed("k");
        const NodePtr numbers = std::strncmp(c.text, "inv", 3) == 0 ? makeNode(Node::Type::Loop, "s", {k, k, parsed(c.numbers)}, 'T')
                              : std::strncmp(c.text, "res", 3) == 0 ? makeNode(Node::Type::Loop, "z", {parsed("0k"), parsed("0k"), parsed(c.numbers)}, 'R') : parsed(c.numbers);
        NodePtr formula;
        const double find = timeOf([&](int) { Assumptions a; formula = withoutCalculus(node, {}, {}, a); });
        const auto each = [&](const NodePtr& n) { return timeOf([&](int i) { compute(n, {{"k", c.at + 1e-7 * i}}, {}); }); };
        const Value a = compute(formula, {{"k", c.at}}, {}), b = compute(numbers, {{"k", c.at}}, {});
        std::printf("%-34s %12s %12s %12s %10.1e\n", c.name, timeText(find).c_str(), timeText(each(formula)).c_str(), timeText(each(numbers)).c_str(), std::hypot(a.re - b.re, a.im - b.im));
    }
    // 500 coefficients of a series of Fourier without formula
    for (const char* f : {"e^(sin(t))", "|sin(t^2)|"}) {
        const NodePtr series = parsed(std::string("sum_(n=1)^500 (int_-pi^pi ") + f + " cos(n t) dt) cos(n k)");
        const auto start = Clock::now();
        compute(series, {{"k", 0.3}}, {});
        std::printf("500 coefficients of %-14s %27s %12s\n", f, "", timeText(microseconds(start)).c_str());
    }
}

int main(int count, char** words) {
    const auto wanted = [&](const char* part) { return count < 2 || !std::strcmp(words[1], part); };
    if (wanted("integrals")) integrals();
    if (wanted("derivatives")) derivatives();
    if (wanted("matrices")) matrices();
    if (wanted("transforms")) transforms();
}
