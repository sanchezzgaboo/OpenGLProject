// Tests of the vectors, the matrices and calculus with several variables.
// With the name of a file it shows the results of its lines instead: "3d" starts a list in 3D, and an empty line a new one.
#include "document/graph.h"
#include "drawing/intersections.h"

#include <algorithm>
#include <cmath>

#include <chrono>
#include <cmath>
#include <fstream>
#include <iostream>

static int failures = 0, checks = 0;
static void expect(bool ok, const std::string& what) {
    checks++;
    if (!ok) { failures++; std::cout << "FAILED: " << what << '\n'; }
}

static Graph graphOf(const std::vector<std::string>& texts, bool is3D) {
    Graph g;
    g.is3D = is3D;
    for (const std::string& t : texts) g.add(t);
    g.analyze();
    g.wait();
    return g;
}

static void show(const std::vector<std::string>& texts, bool is3D) {
    const auto start = std::chrono::steady_clock::now();
    const Graph g = graphOf(texts, is3D);
    const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
    static const char* const kinds[] = {"Empty", "Error", "Definition", "Slider", "Constant", "Color", "CurveY", "CurveX", "Implicit", "Stem", "Point", "Curve", "Surface", "Implicit3D", "Patch", "Field", "Matrix", "Extremes", "Loading"};
    for (const Expression& e : g.expressions) {
        std::cout << e.text << "\n      " << kinds[(int)e.kind];
        if (e.kind == Kind::Constant) { std::cout.precision(13); std::cout << " " << e.value.re; if (e.value.complex) std::cout << " + " << e.value.im << "j"; }
        if (e.kind == Kind::Point) std::cout << " " << e.place.x << " " << e.place.y << " " << e.place.z;
        if (!e.error.empty()) std::cout << " ERROR " << e.error;
        if (!e.solution.empty()) std::cout << "  = " << e.solution;
        for (const auto& [place, area] : e.impulses) std::cout << "  arrow " << place << " -> " << area;
        if (!e.numbers.empty()) std::cout << "  -> " << e.numbers;
        if (!e.note.empty()) std::cout << "  (" << e.note << ")";
        std::cout << '\n';
        static const char* const types[] = {"max", "min", "saddle", "?"};
        for (const auto& x : e.extremes) std::cout << "         " << types[x.type] << (x.singular ? "*" : "") << "  " << x.text << "   " << x.multipliers << '\n';
    }
    std::cout << "      " << (int)ms << " ms\n";
}

static std::string joined(const std::vector<std::string>& t) { std::string s; for (const std::string& x : t) s += (s.empty() ? "" : "  |  ") + x; return s; }
static bool passed(bool good, const std::vector<std::string>& texts, const std::string& got) {
    checks++;
    if (!good) { failures++; std::cout << "FAILED: " << joined(texts) << "\n   " << got << '\n'; }
    return good;
}
// The last line of each list is the one that is checked
static void number(const std::vector<std::string>& texts, double value, bool is3D = false, double error = 1e-10) {
    const Graph g = graphOf(texts, is3D);
    const Expression& e = g.expressions.back();
    passed(e.kind == Kind::Constant && std::fabs(e.value.re - value) <= error * (1 + std::fabs(value)) && std::fabs(e.value.im) < 1e-9, texts, e.error + " " + std::to_string(e.value.re) + ", expected " + std::to_string(value));
}
static void cells(const std::vector<std::string>& texts, const std::vector<Value>& values, bool is3D = false) {
    const Graph g = graphOf(texts, is3D);
    const Expression& e = g.expressions.back();
    std::vector<Value> found = e.cells;
    if (e.kind == Kind::Point) for (int i = 0; i < (int)values.size(); i++) found.push_back(e.place[i]);
    bool good = found.size() == values.size();
    for (size_t i = 0; good && i < values.size(); i++) good = std::hypot(found[i].re - values[i].re, found[i].im - values[i].im) < 1e-9;
    passed(good, texts, e.error + " " + e.numbers);
}
// Two lists whose last lines have the same value
static void near(const std::vector<std::string>& texts, const std::vector<std::string>& others, double error) {
    const Graph g = graphOf(texts, false), h = graphOf(others, false);
    const Value a = g.expressions.back().value, b = h.expressions.back().value;
    const bool good = g.expressions.back().kind == Kind::Constant && h.expressions.back().kind == Kind::Constant;
    passed(good && std::hypot(a.re - b.re, a.im - b.im) <= error * (1e-3 + std::hypot(b.re, b.im)), texts, g.expressions.back().error + h.expressions.back().error + " " + std::to_string(a.re) + " + " + std::to_string(a.im) + "j, expected " + std::to_string(b.re) + " + " + std::to_string(b.im) + "j");
}
static void text(const std::vector<std::string>& texts, const std::string& solution, bool is3D = false) { const Graph g = graphOf(texts, is3D); passed(g.expressions.back().solution == solution, texts, g.expressions.back().error + " " + g.expressions.back().solution); }
static void kind(const std::vector<std::string>& texts, Kind k, bool is3D = false) { const Graph g = graphOf(texts, is3D); passed(g.expressions.back().kind == k, texts, "kind " + std::to_string((int)g.expressions.back().kind) + " " + g.expressions.back().error); }
static void error(const std::vector<std::string>& texts, bool is3D = false, int line = -1) { const Graph g = graphOf(texts, is3D); const Expression& e = line < 0 ? g.expressions.back() : g.expressions[line]; passed(e.kind == Kind::Error, texts, "it has no error"); }

static void arrows(const std::vector<std::string>& texts, const std::vector<std::pair<double, double>>& known, const std::string& solution = "") {
    const Graph g = graphOf(texts, false);
    const Expression& e = g.expressions.back();
    bool good = e.error.empty() && e.impulses.size() == known.size() && (solution.empty() || e.solution == solution);
    for (size_t i = 0; good && i < known.size(); i++) good = std::fabs(e.impulses[i].first - known[i].first) + std::fabs(e.impulses[i].second - known[i].second) < 1e-9;
    std::string got = e.error + " " + e.solution;
    for (const auto& [place, area] : e.impulses) got += " (" + std::to_string(place) + ", " + std::to_string(area) + ")";
    passed(good, texts, got);
}

struct Known { double value; int type; glm::dvec3 place; int local = -1; };       // local: 1 when there are better values in other places. -1: not checked
// which: the line, or the last one with -1, and with -2 there can also be other extremes
static void extremes(const std::vector<std::string>& texts, const std::vector<Known>& known, bool is3D = false, int which = -1) {
    const Graph g = graphOf(texts, is3D);
    const Expression& e = which < 0 ? g.expressions.back() : g.expressions[which];
    bool good = e.kind == Kind::Extremes && (which == -2 ? e.extremes.size() >= known.size() : e.extremes.size() == known.size());
    std::string got = e.error;
    for (const auto& x : e.extremes) got += " [" + x.name() + " " + x.text + "]";
    for (const Known& k : known) good = good && std::any_of(e.extremes.begin(), e.extremes.end(), [&](const auto& x) { return x.type == k.type && (k.local < 0 || x.local == (k.local == 1)) && std::fabs(x.value - k.value) < 1e-9 * (1 + std::fabs(k.value)) && glm::distance(x.place, k.place) < 1e-7; });
    passed(good, texts, got);
}

// The multipliers of the point at a place
static void multipliers(const std::vector<std::string>& texts, glm::dvec3 place, const std::string& expected) {
    const Graph g = graphOf(texts, false);
    std::string got = "no point";
    for (const auto& x : g.expressions.back().extremes) if (glm::distance(x.place, place) < 1e-7) got = x.multipliers;
    passed(got == expected, texts, got);
}

// length: of all the curves, 0 when it is not known, or -1 when there is no curve
static void crossing(const std::string& first, const std::string& second, double length) {
    const Graph g = graphOf({first, second}, true);
    CrossingSurface s[2];
    for (int i = 0; i < 2; i++) {
        const Expression& e = g.expressions[i];
        if (e.kind == Kind::Patch) s[i].shape = e.shape;
        else if (e.kind == Kind::Surface) s[i].height = LongFunction::build(e.function, g.constants, g.functions, {"x", "y"}, 0);
        else s[i].level = LongFunction::build(e.function, g.constants, g.functions, {"x", "y", "z"}, -1);
    }
    for (const bool swap : {false, true}) {
        double total = 0, worst = 0;
        for (const Path& p : crossingCurves(s[swap], s[!swap], 5)) for (size_t i = 0; i < p.size(); i++) {
            if (i) total += glm::distance(p[i], p[i - 1]);
            if (i && i + 1 < p.size()) for (const CrossingSurface& one : s) if (!one.shape) {      // the ends are cut by the box
                const double* place[] = {&p[i].x, &p[i].y, &p[i].z};
                double v;
                (one.height ? one.height : one.level)->run(place, 1, &v);
                worst = std::max(worst, std::fabs(one.height ? v - p[i].z : v));
            }
        }
        passed((length < 0 ? total == 0 : length == 0 ? total > 1 : std::fabs(total - length) < 0.002 * length) && worst < 1e-6, {first, second}, "length " + std::to_string(total) + ", expected " + std::to_string(length) + ", error " + std::to_string(worst));
    }
}

// f(x, y) = g(x, y): the line where both surfaces cross
static void equal(const std::vector<std::string>& texts, double length) {
    const Graph g = graphOf(texts, true);
    const Expression& e = g.expressions.back();
    if (e.kind != Kind::Crossing) { passed(false, texts, "not a line " + e.error); return; }
    const auto build = [&](const NodePtr& n) { CrossingSurface s; s.height = LongFunction::build(n, g.constants, g.functions, {"x", "y"}, 0); return s; };
    const CrossingSurface s[2] = {build(e.sides.first), build(e.sides.second)};
    double total = 0, worst = 0;
    for (const Path& p : crossingCurves(s[0], s[1], 5)) for (size_t i = 0; i < p.size(); i++) {
        if (i) total += glm::distance(p[i], p[i - 1]);
        if (i && i + 1 < p.size()) for (const CrossingSurface& one : s) {
            const double* place[] = {&p[i].x, &p[i].y, &p[i].z};
            double v;
            one.height->run(place, 1, &v);
            worst = std::max(worst, std::fabs(v - p[i].z));
        }
    }
    passed((length ? std::fabs(total - length) < 0.002 * length : total > 1) && worst < 1e-6, texts, "length " + std::to_string(total) + ", error " + std::to_string(worst));
}

int main(int count, char** arguments) {
    if (count > 1) {
        std::ifstream file(arguments[1]);
        std::vector<std::string> texts;
        bool is3D = false;
        const auto finish = [&] { if (!texts.empty()) show(texts, is3D); texts.clear(); is3D = false; };
        for (std::string line; std::getline(file, line);) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (line.empty()) finish(); else if (line == "3d") is3D = true; else texts.push_back(line);
        }
        finish();
        return 0;
    }
    using List = std::vector<std::string>;
    const double PI = 3.14159265358979323846;
    equal({"x^2 + y^2 = 2x"}, 10.540735);                        // an ellipse on the plane z = 2x
    equal({"a = 8.5", "2x = (x^2-y^2)/a"}, 0);
    equal({"f(x,y) = 2x", "g(x,y) = x^2+y^2", "f(x,y) = g(x,y)"}, 10.540735);
    // Vectors
    number({"dot((1,2,3),(4,5,6))"}, 32); number({"(1,2)*(3,4)"}, 11); number({"a=(1,2,2)", "norm(a)"}, 3); number({"a=(1,2,2)", "|a|"}, 3); number({"a=(3,4)", "a.x a.y"}, 12);
    cells({"cross((1,2,3),(4,5,6))"}, {-3, 6, -3}, true); cells({"(1,0,0)\\times(0,1,0)"}, {0, 0, 1}, true); cells({"unit((3,4))"}, {0.6, 0.8}); cells({"a=(1,2)", "b=(3,5)", "2a-b"}, {-1, -1});
    error({"(1,2)+(1,2,3)"}); error({"cross((1,2),3)"}); error({"a=(1,2)", "a+1"});
    // Matrices
    number({"det([1,2;3,4])"}, -2); number({"A=[2,0,1;1,3,2;1,1,4]", "det(A)"}, 18); number({"trace([1,2;3,4])"}, 5); number({"rank([1,2;2,4])"}, 1); number({"A=[1,2;3,4]", "A_{2,1}"}, 3);
    number({"f(M)=det(M)+1", "f([1,2;3,4])"}, -1);
    cells({"inv([1,2;3,4])"}, {-2, 1, 1.5, -0.5}); cells({"[1,2;3,4]^{-1}"}, {-2, 1, 1.5, -0.5}); cells({"[1,2;3,4]*[0,1;1,0]"}, {2, 1, 4, 3}); cells({"[1,2;3,4]^2"}, {7, 10, 15, 22});
    cells({"A=[1,2;3,4]", "A*(1,1)"}, {3, 7}); cells({"[1,2;3,4]^T"}, {1, 3, 2, 4}); cells({"eigenvalues([2,1;1,2])"}, {1, 3}); cells({"solve([2,1;1,3],(3,5))"}, {0.8, 1.4});
    cells({"rref([1,2,3;4,5,6])"}, {1, 0, -1, 0, 1, 2}); cells({"singular([3,0;0,4])"}, {4, 3}); cells({"expm([0,1;0,0])"}, {1, 1, 0, 1}); cells({"identity(2)"}, {1, 0, 0, 1});
    cells({"inv([1,2,3,4;2,1,5,3;1,1,1,7;3,2,1,1])*[1,2,3,4;2,1,5,3;1,1,1,7;3,2,1,1]"}, {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1});
    cells({"[1,j;-j,1]*[j,0;0,1]"}, {{0, 1}, {0, 1}, {1, 0}, {1, 0}}); cells({"[1,j;2,3]'"}, {{1, 0}, {2, 0}, {0, -1}, {3, 0}}); cells({"inv([1,j;j,1])"}, {{0.5, 0}, {0, -0.5}, {0, -0.5}, {0.5, 0}});
    cells({"eigenvalues([0,-1;1,0])"}, {{0, -1}, {0, 1}});
    error({"inv([1,2,3;4,5,6])"}); error({"[1,2;3,4]*(1,2,3)"}); error({"det(3)"}); error({"A=[1,2;3,4]", "y=A x"}); error({"f(x)=x^2", "f'"});
    // Gradient, divergence, curl and laplacian
    text({"grad(x^2 y)"}, "\\begin{bmatrix}2xy\\\\x^{2}\\end{bmatrix}"); text({"\\nabla\\cdot(x^2,y^2)"}, "2x+2y"); text({"curl((-y,x))"}, "2"); text({"laplacian(x^2+y^2)"}, "4"); text({"laplacian(1/sqrt(x^2+y^2+z^2))"}, "0", true);
    text({"div(curl((x y z,sin(x) z,e^(x y))))"}, "0", true); text({"curl(grad(x^2 y+z^3 x))"}, "\\begin{bmatrix}0\\\\0\\\\0\\end{bmatrix}", true); cells({"grad(x^2 y)(1,2)"}, {4, 1}); number({"f(x,y)=x^2 y", "\\nabla^2 f(3,5)"}, 10); cells({"f(x,y)=x^2 y", "\\nabla f(3,5)"}, {30, 9}); text({"f(x,y)=x^2 y", "\\nabla f(x,y)"}, "\\begin{bmatrix}2xy\\\\x^{2}\\end{bmatrix}");
    kind({"(-y,x)"}, Kind::Field); kind({"F(x,y)=(-y,x)"}, Kind::Field); kind({"grad(x y)"}, Kind::Field); kind({"(x,y,z)"}, Kind::Field, true); kind({"(x,y,z)"}, Kind::Error);
    // Integrals in one, two and three dimensions. The theorems must give the same as the direct integral
    number({"int_0^1 int_0^x x y dy dx"}, 1 / 8.0); number({"\\iint_{x^2+y^2<4} 1 dA"}, 4 * PI); number({"\\iint_{0<y<1-x^2} (x^2+y^2) dA"}, 4 / 7.0); number({"D={x^2+y^2<4}", "\\iint_D e^(-x^2-y^2) dA"}, PI * (1 - std::exp(-4.0)));
    number({"\\iint_{0<x<1,0<y<1} sin(x^2 y^2) dA"}, 1 / 9.0 - 1 / 294.0 + 1 / 14520.0 - 1 / 1134000.0 + 1 / (362880 * 361.0), false, 1e-9);
    number({"\\iiint_{x^2+y^2+z^2<4} 1 dV"}, 32 * PI / 3, true); number({"\\iiint_{x>0,y>0,z>0,x+y+z<1} x y z dV"}, 1 / 720.0, true); number({"\\iiint_{x^2+y^2<1,x^2+z^2<1} 1 dV"}, 16 / 3.0, true);
    number({"C=(2cos(t),2sin(t))", "\\oint_C (-y,x) dr"}, 8 * PI); number({"C=(2cos(t),2sin(t))", "\\oint_C (x,y) dn"}, 8 * PI); number({"C=(cos(t),sin(t),t)", "\\int_C 1 ds"}, 2 * PI * std::sqrt(2.0), true); number({"C=(t,t^2) {0<t<2}", "\\int_C (y,x) dr"}, 8);
    number({"C=(cos(t),sin(t),t)", "\\int_C (y z,x z,x y) dr"}, 0, true); number({"C=((1+cos(t))cos(t),(1+cos(t))sin(t))", "1/2 \\oint_C (-y,x) dr"}, 1.5 * PI);
    const char* const ball = "S=(2sin(v)cos(u),2sin(v)sin(u),2cos(v))", *half = "S=(2sin(v)cos(u),2sin(v)sin(u),2cos(v)) {0<v<pi/2}";
    number({ball, "\\oiint_S (x,y,z) dS"}, 32 * PI, true); number({ball, "\\oiint_S (x^3,y^3,z^3) dS"}, 384 * PI / 5, true); number({ball, "\\iint_S 1 dS"}, 16 * PI, true);
    number({"V={x^2+y^2+z^2<4}", "\\oiint_V (x,y,z) dS"}, 32 * PI, true); number({"\\oiint_{x^2+y^2<4,0<z<3} (x,y,z) dS"}, 36 * PI, true); number({"\\oiint_{0<x<1,0<y<1,0<z<1} (x^2 y,y^2 z,z^2 x) dS"}, 1.5, true);
    number({ball, "\\oiint_S (x,y,z)/(x^2+y^2+z^2)^(3/2) dS"}, 4 * PI, true);       // Gauss is not valid: there is a charge inside
    number({"F=(-y,x,z)", half, "\\iint_S curl(F) dS"}, -8 * PI, true); number({"S=((3+cos(v))cos(u),(3+cos(v))sin(u),sin(v))", "\\iint_S 1 dS"}, 12 * PI * PI, true);
    number({"S=(u cos(v),u sin(v),u^2) {0<u<2,0<v<2pi}", "\\iint_S 1 dS"}, PI / 6 * (17 * std::sqrt(17.0) - 1), true); number({"S=(u cos(v),u sin(v),u^2) {0<u<2}{0<v<2pi}", "\\iint_S 1 dS"}, PI / 6 * (17 * std::sqrt(17.0) - 1), true);
    text({"int_0^(2pi) int_0^2 sqrt(u^2+4u^4) du dv"}, "\\frac{\\pi\\left(17\\sqrt{17}-1\\right)}{6}");
    // Integrands that the fast rule cannot do: a corner, a narrow peak and a singular one
    number({"int_0^1 int_0^1 sqrt(|x-y|+0) dy dx"}, 8 / 15.0, false, 1e-7); number({"int_0^1 int_0^1 e^(-4000((x-0.37)^2+(y-0.61)^2)) dy dx"}, PI / 4000, false, 1e-9); number({"int_0^1 int_0^1 ln(x+y^2) dy dx"}, 4 / 3.0 * std::log(2.0) - 21 / 9.0 + PI / 3, false, 1e-8);
    // The delta of Dirac. An integral has the value of the function at its place, and its area is 1
    number({"int_-infty^infty delta(t) dt"}, 1); number({"int_-infty^infty cos(t) delta(t-pi) dt"}, -1); number({"int_2^5 delta(t) dt"}, 0); number({"int_5^-5 delta(t) dt"}, -1);
    number({"int_0^infty delta(t) e^(-3t) dt"}, 1); number({"int_0^1 delta(t-1) dt"}, 0); number({"int_-1^3 t^2 delta(2t-1) dt"}, 0.125); number({"int_-1^3 t^2 delta(1-2t) dt"}, 0.125);
    number({"int_-5^5 e^t delta(t^2-1) dt"}, std::cosh(1.0)); number({"int_-5^5 delta(t^2+1) dt"}, 0); number({"a=-2", "int_-infty^infty (t^2+1) delta(a t-4) dt"}, 2.5);
    number({"int_-infty^infty (delta(t-1)+e^(-t^2)) dt"}, 1 + std::sqrt(PI)); number({"int_0^1 int_0^1 delta(x-y) dy dx"}, 1); number({"int_0^4 sum_(n=0)^10 n delta(t-n) dt"}, 6);
    number({"N=30", "int_-infty^infty t sum_(n=1)^N delta(t-n) dt"}, 465); number({"f(t)=t^3", "g(t)=delta(t-2)", "int_-infty^infty f(t) g(t) dt"}, 8);
    for (const char* a : {"1", "3"}) number({std::string("a=") + a, "int_0^2 delta(t-a) dt"}, *a == '1');
    text({"y=int_-infty^x delta(t-1) dt"}, "\\operatorname{step}\\left(x-1\\right)"); text({"y=int delta(x-2) dx"}, "\\operatorname{step}\\left(x-2\\right)+C"); text({"F(w)=int_-infty^infty delta(t-2) e^(-j w t) dt"}, "e^{-2jw}");
    arrows({"y=2delta(x-1)+sin(x)-delta(x+2)"}, {{-2, -1}, {1, 2}}); arrows({"f(t)=delta(2t)"}, {{0, 0.5}}); arrows({"a=2", "y=x^2 delta(x-a)"}, {{2, 4}}); arrows({"x=delta(y-1)"}, {{1, 1}});
    arrows({"y=d/dx step(x-1)"}, {{1, 1}}); arrows({"y=d/dx rect(x)"}, {{-0.5, 1}, {0.5, -1}}); arrows({"y=d/dx sign(x)"}, {{0, 2}}); arrows({"y=d^2/dx^2 |x|"}, {{0, 2}}); arrows({"y=d/dx sin(x)"}, {});
    arrows({"y=sum_(n=-1)^1 delta(x-n)"}, {{-1, 1}, {0, 1}, {1, 1}}); arrows({"N=20", "y=sum_(n=1)^N delta(x-n) - sum_(n=3)^N delta(x-n)"}, [] { std::vector<std::pair<double, double>> v{{1, 1}, {2, 1}}; return v; }());
    arrows({"F(w)=int_-infty^infty cos(3t) e^(-j w t) dt"}, {{-3, PI}, {3, PI}}, "\\pi\\delta\\left(w-3\\right)+\\pi\\delta\\left(w+3\\right)"); arrows({"F(w)=int_-infty^infty e^(-j w t) dt"}, {{0, 2 * PI}});
    arrows({"F(f)=int_-infty^infty cos(6pi t) e^(-j 2pi f t) dt"}, {{-3, 0.5}, {3, 0.5}}); arrows({"F(w)=int_-infty^infty sin(3t) e^(-j w t) dt", "y=|F(x)|"}, {{-3, PI}, {3, PI}}); arrows({"F(w)=int_-infty^infty cos(t)^2 e^(-j w t) dt"}, {{-2, PI / 2}, {0, PI}, {2, PI / 2}});
    arrows({"F(w)=int_-infty^infty step(t) e^(-j w t) dt"}, {{0, PI}}); number({"F(w)=int_-infty^infty step(t-1) e^(-j w t) dt", "re(F(2))"}, -std::sin(2.0) / 2); number({"F(w)=int_-infty^infty step(t-1) e^(-j w t) dt", "im(F(2))"}, -std::cos(2.0) / 2);
    number({"F(w)=int_-infty^infty cos(3t) e^(-j w t) dt", "g(t)=1/(2pi) int_-infty^infty F(w) e^(j w t) dw", "g(0.2)"}, std::cos(0.6)); number({"F(w)=int_-infty^infty (1-|t|) rect(t/2) e^(-j w t) dt", "F(1)"}, 2 - 2 * std::cos(1.0));
    number({"delta[0]"}, 1); number({"delta[2]"}, 0); number({"sum_(n=-10)^10 n^2 delta[n-3]"}, 9); number({"\\delta\\begin{bmatrix}0\\end{bmatrix}"}, 1); number({"delta=3", "delta(2+1)"}, 9);
    error({"int_-1^1 delta(t)^2 dt"}); error({"int_-1^1 delta(sin(t)) dt"}); error({"int_-1^1 delta(t) delta(t) dt"}); error({"int_-1^1 delta(t)/t dt"}); error({"y=d/dx delta(x)"}); error({"stem_(n=-5)^5 delta(n)"}); error({"z=delta(x)"}, true); error({"y=sin(delta(x))"});
    // Laplace. Its values are the ones of the integral, and the inverse gives the function again
    for (const char* f : {"1", "t^3", "sqrt(t)", "1/sqrt(t)", "e^(-2t)", "sin(3t)", "cos(3t+1)", "t^2 e^(-3t) sin(2t)", "t cos(2t)", "cosh(t/2) sin(t)", "sinh(t) cosh(t/3)", "sin(t)^2 cos(t)", "step(t-1) t", "step(2-t) e^t", "{0<t<1: t, 0}",
                          "{t<1: t, t<2: 2-t, 0}", "rect(t-2)", "|t-2|", "sign(t-1)", "sin(t)/t", "(e^(-t)-e^(-3t))/t", "(1-cos(2t))/t", "e^(-t) sin(2t)/t", "|sin(t)|", "sign(sin(t))", "mod(t,1)", "floor(2t)", "t mod(t,1)", "|sin(t)| e^(-t)",
                          "besselJ(0,2t)", "besselJ(2,t)", "t besselJ(0,t)", "erf(t)", "erf(sqrt(t))", "Si(t)", "e^(-t^2)", "1/(1+t)", "sin(t^2)", "int_0^t sin(u) e^(u-t) du", "int_0^t cos(u^2) du", "sum_(n=1)^5 sin(n t)/n", "2^(-t)", "ln(t)"}) {
        const std::string text = f;
        near({"laplace(" + text + ",t,2.3)"}, {"int_0^40 (" + text + ") e^(-2.3t) dt"}, 1e-7);
    }
    for (const char* f : {"1/s^3", "1/s^2.5", "(s+3)/((s+1)(s+2))", "1/(s^2+2s+5)", "s/(s^2+4)^2", "1/(s^2+1)^3", "1/(s(s+1)^3)", "1/(s^2-2)", "1/(s^3+s+1)", "(s+1)/(s^4+s+1)", "1/((s^2+1)(s^3+2s+5))", "1/(s^4+3s^2+1)", "1/sqrt(s)", "1/sqrt(s+2)", "1/(s sqrt(s+2))",
                          "1/sqrt(s^2+2s+5)", "(s^2+1)^(-3/2)", "s (s^2+1)^(-3/2)", "e^(-sqrt(s))", "e^(-2sqrt(s))/s", "e^(-sqrt(s))/sqrt(s)", "ln((s+1)/(s+2))", "ln(1+1/s^2)", "atan(1/s)", "1/(s^2+sqrt(s)+1)", "1/((s+1)^2 (s^2+s+3)^2)", "s^2/(s^3+6s^2+11s+6)"})
        for (const double t : {0.4, 2.5, 9.0, 60.0}) {        // the formula against the contour of Talbot
            const NodePtr when = makeNode(Node::Type::Number, "", {}, 0, t);
            const Value numbers = compute(makeNode(Node::Type::Loop, "s", {when, when, parseStatement(f, {}).lhs}, 'T'), {}, {}), formula = graphOf({std::string("invlaplace(") + f + ",s," + std::to_string(t) + ")"}, false).expressions.back().value;
            passed(std::fabs(numbers.re - formula.re) <= 3e-7 * std::fabs(formula.re) + 1e-9, {f, std::to_string(t)}, std::to_string(formula.re) + ", with numbers " + std::to_string(numbers.re) + ", difference " + std::to_string(1e9 * (numbers.re / formula.re - 1)) + "e-9");
        }
    for (const char* f : {"t^2 e^(-t)", "sin(2t)+3cos(t)", "e^(-t) cos(3t)+t", "t sin(t)", "step(t-1) sin(t-1)", "rect(t-1)", "mod(t,1)", "sign(sin(t))", "|sin(t)|", "cosh(t) cos(t)"})
        for (const char* t : {"0.3", "1.7", "4.4"}) near({std::string("f(t)=") + f, "F(s)=laplace(f)", std::string("invlaplace(F,s,") + t + ")"}, {std::string("f(t)=") + f, std::string("f(") + t + ")"}, 1e-9);
    text({"F(s)=laplace(sin(t))"}, "\\frac{1}{s^{2}+1}"); text({"laplace(t e^(-2t))"}, "\\frac{1}{\\left(s+2\\right)^{2}}"); text({"y=laplace(1)"}, "\\frac{1}{x}"); text({"F(s)=laplace(delta(t-2)+3delta(t))"}, "3+e^{-2s}"); text({"f(t)=t^3", "F(p)=laplace(f)"}, "\\frac{6}{p^{4}}");
    text({"invlaplace(1/(s+1))"}, "e^{-t}\\operatorname{step}\\left(t\\right)"); text({"f(t)=invlaplace(e^(-2s)/s^2)"}, "\\left(t-2\\right)\\operatorname{step}\\left(t-2\\right)"); arrows({"f(t)=invlaplace(s/(s+1))"}, {{0, 1}}); arrows({"f(t)=invlaplace(e^(-3s))"}, {{3, 1}});
    number({"R=2", "L=1", "C=0.1", "f(t)=invlaplace(1/(s (L C s^2+R C s+1)))", "f(1)"}, 1 - std::exp(-1.0) * (std::cos(3.0) + std::sin(3.0) / 3)); number({"R=20", "L=1", "C=0.1", "f(t)=invlaplace(1/(s (L C s^2+R C s+1)))", "f(1)"}, 1 - (std::exp((-10 + std::sqrt(90.0))) * (10 + std::sqrt(90.0)) - std::exp(-10 - std::sqrt(90.0)) * (10 - std::sqrt(90.0))) / (2 * std::sqrt(90.0)));
    for (const char* a : {"1", "2", "3"}) near({std::string("a=") + a, "f(t)=invlaplace(1/((s+a)(s+2)))", "f(0.8)"}, {std::string("int_0^0.8 e^(-") + a + "u) e^(-2(0.8-u)) du"}, 1e-10);
    error({"f(t)=invlaplace(s^2)"}); error({"f(t)=invlaplace(e^s/s)"}); error({"laplace()"}); error({"residue(1/z)"});
    // Fourier
    for (const char* f : {"sin(t)^3/t^3", "sin(t)^2/t^2 e^(j t/3)", "t e^(-t^2)", "e^(-2t) step(t)", "t e^(-|t|)", "cos(5t) e^(-t^2)", "rect(t) t", "t^2 e^(-3t) step(t)"})
        for (const char* w : {"0.4", "2.2"}) near({std::string("fourier(") + f + ",t," + w + ")"}, {std::string("int_-60^60 (") + f + ") e^(-j " + w + " t) dt"}, 6e-3);
    for (const char* f : {"e^(-2t) step(t)", "e^(-|t|)", "t e^(-t^2)", "e^(-t) sin(3t) step(t)", "rect(t/3)", "sin(t)/t", "cos(2t)", "step(t-1) e^(-t)"})
        for (const char* t : {"-0.7", "0.6", "1.2"}) near({std::string("f(t)=") + f, "F(w)=fourier(f)", std::string("invfourier(F,w,") + t + ")"}, {std::string("f(t)=") + f, std::string("f(") + t + ")"}, 1e-9);
    text({"f(t)=invfourier(1/(2+j w))"}, "e^{-2t}\\operatorname{step}\\left(t\\right)"); number({"fourier(sin(t)/t,t,1)"}, PI / 2); arrows({"F(w)=fourier(cos(3t))"}, {{-3, PI}, {3, PI}});
    // e^(u^2) (1 - erf(u)) is a very large number by almost 0. The values come from another program
    number({"F(s) = laplace(erf(t))", "F(14)"}, 0.00570000388065); number({"F(s) = laplace(erf(t))", "F(60)"}, 0.000313264814357); number({"F(s) = laplace(e^(-t^2))", "F(14)"}, 0.0707209567991); number({"F(s) = laplace(e^(-t^2))", "F(70)"}, 0.0142798905073);
    number({"F(s) = laplace(1/sqrt(t+1))", "F(1000)"}, 0.000999500748131); number({"F(s) = laplace(erf(2t+1))", "F(40)"}, 0.0215373073401); number({"F(s) = laplace(t e^(-2t^2-t))", "F(70)"}, 0.000197902978045);
    number({"f(x) = int_0^infty e^(-t^2-x t) dt", "f(14)"}, 0.0707209567991); number({"f(x) = d/dx erfcx(x)", "f(1)"}, 2*0.42758357615580701-1.1283791670955126); number({"erfcx(30)"}, 0.018795888861416751); number({"erfcx(-1)"}, 5.0089800807622835);
    // 500 coefficients without a formula, which share the points of their function. The values come from another program
    number({"sum_(n=1)^500 (int_-pi^pi e^(sin(t)) cos(n t) dt) cos(0.3n)"}, -0.6976882483916, false, 1e-11); number({"sum_(n=1)^500 (int_-1^1 cos(t^3) cos(n pi t) dt) cos(0.3n pi)"}, 0.0679300610245, false, 1e-11);
    near({"sum_(n=1)^60 (int_-1^3 |sin(t^2)| e^(-j n t) dt) e^(j n/3)"}, {"sum_(n=1)^60 int_-1^3 |sin(t^2)| e^(-j n t) e^(j n/3) dt"}, 1e-8); near({"sum_(n=1)^40 (int_0^4 mod(t,1) sin(n t+1) dt)/n"}, {"int_0^4 mod(t,1) (sum_(n=1)^40 sin(n t+1)/n) dt"}, 1e-8);
    // Roots by sines, and transforms without a formula, whose inverse is the function inside their integral
    number({"F(s)=laplace(sin(3t) sqrt(t) e^(-2t))", "F(1.5)"}, 0.07824059906080123); number({"F(s)=laplace(sin(3t) sqrt(t) e^(-2t))", "f(t)=invlaplace(F)", "f(2.3)"}, 0.008817946139428231, false, 1e-8);
    number({"F(s)=laplace(cos(t) sqrt(t))", "f(t)=invlaplace(F)", "f(2)"}, std::cos(2.0) * std::sqrt(2.0), false, 1e-8);
    number({"F(s)=laplace(sqrt(t) e^(-t) step(t-1))", "f(t)=invlaplace(F)", "f(2)"}, std::sqrt(2.0) * std::exp(-2.0), false, 1e-7);
    number({"f(t)=invlaplace(laplace(cos(20t) sqrt(t)))", "f(2)"}, std::cos(40.0) * std::sqrt(2.0), false, 1e-7); number({"f(x)=invfourier(fourier(e^(-t^2)))", "f(0.7)"}, std::exp(-0.49), false, 1e-8);
    // A power whose exponent has j: (e^a)^b is not always e^(a b)
    near({"(e^(3+4j))^(0.5+j)"}, {"e^((0.5+j) (3+(4-2pi) j))"}, 1e-10); near({"((-2)^2)^(j)"}, {"e^(j ln(4))"}, 1e-10);
    // Residues and integrals of complex variable
    number({"residue(e^z/z^3,z=0)"}, 0.5); number({"residue(1/sin(z),z=pi)"}, -1); number({"residue(cos(z)/(e^z-1)^2,z=0)"}, -1); number({"residue(e^(1/z),z=0)"}, 1); number({"residue(z^2 e^(1/z),z=0)"}, 1 / 6.0); number({"residue(1/(z (z-2)^2),z=2)"}, -0.25); number({"residue(tan(z),z=pi/2)"}, -1);
    number({"im(residue(1/(z^2+1),z=j))"}, -0.5); number({"residue(1/z^2,z=1)"}, 0); number({"residue(1/(z^2 sin(z)),z=0)"}, 1 / 6.0); number({"residue(e^(2z)/(z-1)^4,z,1)"}, 4 / 3.0 * std::exp(2.0)); number({"residue(z/((1-cos(z)) (z-1)),z=0)"}, -2);
    const auto circle = [&](const std::string& f, const char* path, double turns, double tolerance = 1e-9) { number({"im(\\oint_(" + std::string(path) + ") " + f + " dz)/(2pi)"}, turns, false, tolerance); };
    circle("1/(z^2+1)", "|z-j|=1", 0); circle("z/(z^2+1)", "|z|=2", 1); circle("e^z/z^3", "|z|=2", 0.5); circle("1/(z (z-2))", "|z|=1", -0.5); circle("1/sin(z)", "|z|=5", -1); circle("tan(z)", "|z|=2", -2); circle("1/(e^z-1)", "|z|=7", 3); circle("e^(1/z)", "|z|=1", 1); circle("conj(z)", "|z|=2", 4); circle("re(z)", "|z|=1", 0.5);
    circle("1/(z^3+z+1)", "|z|=3", 0); circle("(z^2+1)/(z^3+z+1)", "|z|=3", 1); circle("z^2 e^(1/z)", "|2z-1|=4", 1 / 6.0); number({"C=(3cos(t),2sin(t))", "im(\\oint_C 1/z dz)"}, 2 * PI); number({"C=(t,t^2) {0<t<1}", "im(\\int_C z^2 dz)"}, 2 / 3.0);
    text({"\\oint_(|z|=2) e^z/z^3 dz"}, "\\pi j"); error({"\\oint_(|z|=1) 1/(z-1) dz"}); error({"\\oint_(x^2+y^2<1) 1/z dz"}); number({"a=2", "im(\\oint_(|z|=3) 1/(z-a) dz)"}, 2 * PI); number({"a=4", "im(\\oint_(|z|=3) 1/(z-a) dz)"}, 0);
    // Lagrange
    extremes({"lagrange(x y, x^2+y^2=8)"}, {{4, 0, {2, 2, 0}}, {4, 0, {-2, -2, 0}}, {-4, 1, {2, -2, 0}}, {-4, 1, {-2, 2, 0}}});
    extremes({"lagrange(x+2y+2z, x^2+y^2+z^2=9)"}, {{9, 0, {1, 2, 2}}, {-9, 1, {-1, -2, -2}}}, true);
    extremes({"lagrange(x+y+z, x^2+y^2=2, x+z=1)"}, {{1 + std::sqrt(2.0), 0, {0, std::sqrt(2.0), 1}}, {1 - std::sqrt(2.0), 1, {0, -std::sqrt(2.0), 1}}}, true);
    extremes({"extrema(x^3-3x)"}, {{2, 0, {-1, 2, 0}}, {-2, 1, {1, -2, 0}}}); extremes({"f(x,y)=x^4+y^4-4x y+1", "extrema(f)"}, {{1, 2, {0, 0, 0}}, {-1, 1, {1, 1, 0}}, {-1, 1, {-1, -1, 0}}});
    extremes({"lagrange(x^2+2y^2, x^2+y^2<=1)"}, {{2, 0, {0, 1, 0}}, {2, 0, {0, -1, 0}}, {1, 2, {1, 0, 0}}, {1, 2, {-1, 0, 0}}, {0, 1, {0, 0, 0}}}); extremes({"extrema(x^2+y^2, x^2+y^2<1)"}, {{0, 1, {0, 0, 0}}});
    extremes({"lagrange(x, y^2=x^3)"}, {{0, 1, {0, 0, 0}}}); extremes({"extrema(x^4+y^4)"}, {{0, 1, {0, 0, 0}}}); extremes({"extrema(x^3-3x y^2)"}, {{0, 2, {0, 0, 0}}}); extremes({"lagrange(e^(x y), x^3+y^3=16)"}, {{std::exp(4.0), 0, {2, 2, 0}}});
    // The largest and the smallest value of all the solutions, and the ones that are only better than the places near them
    extremes({"lagrange(z, x^2+y^2=4, x+z=1)"}, {{3, 0, {-2, 0, 3}, 0}, {-1, 1, {2, 0, -1}, 0}}, true);
    extremes({"lagrange(a x+b y+z, x^2+y^2=4, x+z=1)", "a=1", "b=1"}, {{3, 0, {0, 2, 1}, 0}, {-1, 1, {0, -2, 1}, 0}}, true, 0);
    extremes({"lagrange((x-1)^2+y^2, x^2/9+y^2/4=1)"}, {{16, 0, {-3, 0, 0}, 0}, {4, 0, {3, 0, 0}, 1}, {3.2, 1, {1.8, 1.6, 0}, 0}, {3.2, 1, {1.8, -1.6, 0}, 0}});
    extremes({"extrema(x^3-3x)"}, {{2, 0, {-1, 2, 0}, 1}, {-2, 1, {1, -2, 0}, 1}});                                  // it has no largest value
    extremes({"lagrange(x+y, x y=1)"}, {{2, 1, {1, 1, 0}, 1}, {-2, 0, {-1, -1, 0}, 1}});                              // the maximum is smaller than the minimum
    extremes({"extrema(x^4-2x^2+x/4)"}, {{-1.2537912372204691, 1, {-1.0298959850506604, -1.2537912372204691, 0}, 0}}, false, -2);
    extremes({"extrema(e^(-x^2))"}, {{1, 0, {0, 1, 0}, 0}}); extremes({"extrema(sin(x), x>=0, x<=20)"}, {{1, 0, {PI / 2, 1, 0}, 0}, {-1, 1, {3 * PI / 2, -1, 0}, 0}}, false, -2);
    extremes({"lagrange(x^2+2y^2, x^2+y^2<=1)"}, {{2, 0, {0, 1, 0}, 0}, {0, 1, {0, 0, 0}, 0}}, false, -2);
    // Inside of a region, at its border and at its corners
    extremes({"lagrange((x-1)^2+y^2, x^2+y^2=4)"}, {{9, 0, {-2, 0, 0}, 0}, {1, 1, {2, 0, 0}, 0}}); extremes({"lagrange((x-1)^2+y^2, x^2+y^2<=4)"}, {{9, 0, {-2, 0, 0}, 0}, {1, 2, {2, 0, 0}, 0}, {0, 1, {1, 0, 0}, 0}});
    extremes({"lagrange((x-1)^2+(y-1)^2, x>=0, y>=0, x+y<=4)"}, {{10, 0, {4, 0, 0}, 0}, {10, 0, {0, 4, 0}, 0}, {2, 0, {0, 0, 0}, 1}, {0, 1, {1, 1, 0}, 0}}, false, -2);
    extremes({"lagrange(x^2+2y^2-x, x^2+y^2<=1)"}, {{2.25, 0, {-0.5, std::sqrt(0.75), 0}, 0}, {2.25, 0, {-0.5, -std::sqrt(0.75), 0}, 0}, {-0.25, 1, {0.5, 0, 0}, 0}}, false, -2);
    extremes({"lagrange(x+y+z, x^2+y^2+z^2<=3, x>=-5)"}, {{3, 0, {1, 1, 1}, 0}, {-3, 1, {-1, -1, -1}, 0}}, true);
    multipliers({"lagrange((x-1)^2+y^2, x^2+y^2<=4)"}, {1, 0, 0}, "\\lambda=0"); multipliers({"lagrange((x-1)^2+y^2, x^2+y^2<=4)"}, {-2, 0, 0}, "\\lambda=\\frac{3}{2}");
    multipliers({"lagrange((x-1)^2+(y-1)^2, x>=0, y>=0, x+y<=4)"}, {1, 1, 0}, "\\lambda_{1}=0,\\lambda_{2}=0,\\lambda_{3}=0");
    multipliers({"lagrange((x-1)^2+(y-1)^2, x>=0, y>=0, x+y<=4)"}, {4, 0, 0}, "\\lambda_{1}=0,\\lambda_{2}=8,\\lambda_{3}=6");
    extremes({"lagrange(x, x^2=-1)"}, {}); extremes({"a=3", "lagrange(x+y, x^2/a^2+y^2=1)"}, {{std::sqrt(10.0), 0, {9 / std::sqrt(10.0), 1 / std::sqrt(10.0), 0}}, {-std::sqrt(10.0), 1, {-9 / std::sqrt(10.0), -1 / std::sqrt(10.0), 0}}});
    error({"lagrange((1,2), x=1)"}); error({"L=lagrange(x y, x^2+y^2=8)"}); error({"lagrange(x y, C)", "C=(cos(t),sin(t))"}, false, 0); error({"lagrange(z, x^2+z^2=1)"});
    // Intersections: all the points are on both surfaces, and the length is the known one
    crossing("x^2+y^2+z^2=9", "z=x/2", 6 * PI); crossing("x^2+y^2+z^2=9", "x^2+y^2=4", 8 * PI); crossing("x^2+y^2=4", "y^2+z^2=4", 0); crossing("z=x^2-y^2", "z=1-x", 0); crossing("z=x", "z=x", -1); crossing("z=9", "x^2+y^2=1", -1);
    crossing("(3sin(v)cos(u),3sin(v)sin(u),3cos(v))", "z=1", 2 * PI * std::sqrt(8.0)); crossing("(3sin(v)cos(u),3sin(v)sin(u),3cos(v))", "x^2+y^2=4", 8 * PI);
    crossing("((3+cos(v))cos(u),(3+cos(v))sin(u),sin(v))", "(3sin(v)cos(u)+2,3sin(v)sin(u),3cos(v))", 0);
    crossing("z=1/x", "z=0", -1);                              // a jump is not a crossing
    std::cout << checks - failures << " of " << checks << " checks passed\n";
    return failures ? 1 : 0;
}
