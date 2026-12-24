// Tests of the vectors, the matrices and calculus with several variables.
// With the name of a file it shows the results of its lines instead: "3d" starts a list in 3D, and an empty line a new one.
#include "graph.h"
#include "intersections.h"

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

struct Known { double value; int type; glm::dvec3 place; };
static void extremes(const std::vector<std::string>& texts, const std::vector<Known>& known, bool is3D = false) {
    const Graph g = graphOf(texts, is3D);
    const Expression& e = g.expressions.back();
    bool good = e.kind == Kind::Extremes && e.extremes.size() == known.size();
    std::string got = e.error;
    for (const auto& x : e.extremes) got += " [" + std::to_string(x.type) + " " + x.text + "]";
    for (const Known& k : known) good = good && std::any_of(e.extremes.begin(), e.extremes.end(), [&](const auto& x) { return x.type == k.type && glm::distance(x.place, k.place) < 1e-7; });
    passed(good, texts, got);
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
    // Lagrange
    extremes({"lagrange(x y, x^2+y^2=8)"}, {{4, 0, {2, 2, 0}}, {4, 0, {-2, -2, 0}}, {-4, 1, {2, -2, 0}}, {-4, 1, {-2, 2, 0}}});
    extremes({"lagrange(x+2y+2z, x^2+y^2+z^2=9)"}, {{9, 0, {1, 2, 2}}, {-9, 1, {-1, -2, -2}}}, true);
    extremes({"lagrange(x+y+z, x^2+y^2=2, x+z=1)"}, {{1 + std::sqrt(2.0), 0, {0, std::sqrt(2.0), 1}}, {1 - std::sqrt(2.0), 1, {0, -std::sqrt(2.0), 1}}}, true);
    extremes({"extrema(x^3-3x)"}, {{2, 0, {-1, 2, 0}}, {-2, 1, {1, -2, 0}}}); extremes({"f(x,y)=x^4+y^4-4x y+1", "extrema(f)"}, {{1, 2, {0, 0, 0}}, {-1, 1, {1, 1, 0}}, {-1, 1, {-1, -1, 0}}});
    extremes({"lagrange(x^2+2y^2, x^2+y^2<=1)"}, {{2, 0, {0, 1, 0}}, {2, 0, {0, -1, 0}}, {1, 2, {1, 0, 0}}, {1, 2, {-1, 0, 0}}, {0, 1, {0, 0, 0}}}); extremes({"extrema(x^2+y^2, x^2+y^2<1)"}, {{0, 1, {0, 0, 0}}});
    extremes({"lagrange(x, y^2=x^3)"}, {{0, 1, {0, 0, 0}}}); extremes({"extrema(x^4+y^4)"}, {{0, 1, {0, 0, 0}}}); extremes({"extrema(x^3-3x y^2)"}, {{0, 2, {0, 0, 0}}}); extremes({"lagrange(e^(x y), x^3+y^3=16)"}, {{std::exp(4.0), 0, {2, 2, 0}}});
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
