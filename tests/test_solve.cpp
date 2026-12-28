// solve: the answers of equations, systems and inequalities. Each answer is put back in its equation, with random letters,
// and the number of answers and their values are compared with the ones that are known
#include "algebra/answers.h"
#include "document/graph.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>

using C = std::complex<double>;
static const double PI = 3.14159265358979323846, E = 2.71828182845904523536;
static int passed = 0, total = 0;
static double slowest = 0;
static std::string slow;

static void result(bool good, const std::string& text) {
    total++;
    if (good) passed++; else std::printf("FAILED: %s\n", text.c_str());
}
static std::string rowsOf(const std::vector<Row>& rows) { std::string s; for (const Row& r : rows) s += (s.empty() ? "" : "  or  ") + r.label + r.latex; return s; }

static NodePtr solving(const std::string& text) { return parseStatement(text, {}).lhs; }
struct Given { std::vector<NodePtr> equations; std::vector<std::string> unknowns; };
static Given read(const std::string& text) {
    const NodePtr n = solving(text);
    Given g;
    for (const NodePtr& a : n->args) if (a->type == Node::Type::Variable && !g.equations.empty()) g.unknowns.push_back(a->name); else g.equations.push_back(a);
    return g;
}
static AnswerPtr answer(const std::string& text, const Values& known, std::string& error) {
    const auto start = std::chrono::steady_clock::now();
    AnswerPtr r;
    try { const Given g = read(text); r = solveAnswer(g.equations, g.unknowns, {}, known); }
    catch (const std::exception& e) { error = e.what(); }
    const double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    if (t > slowest) { slowest = t; slow = text; }
    return r;
}
static Value side(const NodePtr& n, const Values& v) { try { return compute(n, v, {}); } catch (const ExpressionError&) { return NAN; } }

// Every answer in every equation, with random letters
static bool putBack(const std::string& text, const AnswerPtr& r, const Values& known, std::string& why) {
    const Given g = read(text);
    const std::vector<std::string> unknowns = g.unknowns.empty() ? std::vector<std::string>{"x"} : g.unknowns;
    std::set<std::string> letters;
    for (const NodePtr& e : g.equations) collectVariables(e, letters);
    double u = 0.4142;
    int good = 0;
    for (size_t k = 0; k + unknowns.size() <= r->cells.size(); k += unknowns.size()) {
        int here = 0;
        for (int i = 0; i < 6; i++) {
            Values v = known;
            for (const std::string& n : letters) if (!v.count(n)) { u = std::fmod(u * 7.7 + 0.31, 2); v[n] = 0.3 + u; }
            Values full = v;
            for (size_t j = 0; j < unknowns.size(); j++) full[unknowns[j]] = side(r->cells[k + j], v);
            bool fit = true;
            for (const NodePtr& e : g.equations) {
                const bool equation = e->type == Node::Type::Compare;
                const Value a = side(equation ? e->args[0] : e, full), b = equation ? side(e->args[1], full) : Value(0);
                const double size = 1 + std::hypot(a.re, a.im) + std::hypot(b.re, b.im);
                fit = fit && std::hypot(a.re - b.re, a.im - b.im) < 1e-7 * size;
            }
            here += fit;
        }
        if (!here) { why = "answer " + std::to_string(k / unknowns.size() + 1) + " does not fit"; return false; }
        good++;
    }
    return good > 0 || r->cells.empty();
}

// The answers of an equation with only one letter
static void roots(const std::string& equation, std::vector<C> expected, bool formula = true) {
    std::string error, why;
    const std::string text = "solve(" + equation + ", x)";
    const AnswerPtr r = answer(text, {}, error);
    if (!r) { result(false, text + ": " + error); return; }
    std::vector<C> found;
    for (const NodePtr& c : r->cells) { const Value v = side(c, {}); found.push_back({v.re, v.im}); }
    bool good = found.size() == expected.size() && putBack(text, r, {}, why);
    for (const C& e : expected) good = good && std::any_of(found.begin(), found.end(), [&](const C& f) { return std::abs(e - f) < 1e-8 * (1 + std::abs(e)); });
    const bool exact = std::none_of(r->rows.begin(), r->rows.end(), [](const Row& o) { return o.latex.find("\\approx") != std::string::npos; });
    std::string values;
    for (const C& f : found) { char t[80]; std::snprintf(t, sizeof t, " (%.9g, %.9g)", f.real(), f.imag()); values += t; }
    result(good && exact == formula, text + ": " + rowsOf(r->rows) + "  values" + values + "  " + why + "  " + r->note + (exact == formula ? "" : "   not the kind of answer that was expected"));
}
// With letters: how many, and each one is put back
static void letters(const std::string& text, size_t count, const std::string& first = "", const Values& known = {}) {
    std::string error, why;
    const AnswerPtr r = answer(text, known, error);
    if (!r) { result(false, text + ": " + error); return; }
    const size_t here = r->cells.empty() ? 0 : r->rows.size();
    const bool good = here == count && putBack(text, r, known, why) && (first.empty() || r->rows[0].latex == first);
    result(good, text + ": " + std::to_string(here) + " answers, expected " + std::to_string(count) + ":  " + rowsOf(r->rows) + "  " + why + "  " + r->note);
}
static void ranges(const std::string& condition, const std::string& expected, const Values& known = {}) {
    std::string error;
    const std::string text = "solve(" + condition + ", x)";
    const AnswerPtr r = answer(text, known, error);
    result(r && rowsOf(r->rows) == expected, text + ": " + (r ? rowsOf(r->rows) + "   " + r->note : error) + "   expected " + expected);
}
static void refused(const std::string& text, const std::string& part) {
    std::string error;
    const AnswerPtr r = answer(text, {}, error);
    result((!r && error.find(part) != std::string::npos) || (r && r->cells.empty() && r->note.find(part) != std::string::npos), text + " should say \"" + part + "\" and says: " + error + (r ? r->note + rowsOf(r->rows) : ""));
}

static void polynomials() {
    const double s2 = std::sqrt(2), s3 = std::sqrt(3), s5 = std::sqrt(5);
    roots("2x+3=11", {4});
    roots("x^2=4", {-2, 2});
    roots("x^2-2x-1=0", {1 - s2, 1 + s2});
    roots("x^2+1=0", {C(0, 1), C(0, -1)});
    roots("x^2+2x+5=0", {C(-1, 2), C(-1, -2)});
    roots("x^3-6x^2+11x-6=0", {1, 2, 3});
    roots("x^3=8", {2, C(-1, s3), C(-1, -s3)});
    roots("x^3-3x+1=0", {2 * std::cos(2 * PI / 9), 2 * std::cos(4 * PI / 9), 2 * std::cos(8 * PI / 9)});
    roots("x^3+x+1=0", {-0.68232780382801932737, C(0.34116390191400966368, 1.1615413999972519361), C(0.34116390191400966368, -1.1615413999972519361)});
    roots("x^4-5x^2+4=0", {-2, -1, 1, 2});
    roots("x^4-10x^2+1=0", {s2 + s3, s2 - s3, s3 - s2, -s2 - s3});
    roots("x^4=1", {1, -1, C(0, 1), C(0, -1)});
    roots("x^4+1=0", {C(s2 / 2, s2 / 2), C(-s2 / 2, s2 / 2), C(s2 / 2, -s2 / 2), C(-s2 / 2, -s2 / 2)});
    roots("x^4+x^2+1=0", {C(0.5, s3 / 2), C(-0.5, s3 / 2), C(0.5, -s3 / 2), C(-0.5, -s3 / 2)});
    roots("x^4-4x^3+3x^2+2x-1=0", {(1 - s5) / 2 , (1 + s5) / 2, (3 + s5) / 2, (3 - s5) / 2});
    roots("x^4+x^3+x^2+x+1=0", {std::polar(1.0, 2 * PI / 5), std::polar(1.0, 4 * PI / 5), std::polar(1.0, -2 * PI / 5), std::polar(1.0, -4 * PI / 5)});
    roots("x^5-x-1=0", {1.1673039782614186843, C(-0.76488443360058472603, 0.35247154603172624932), C(-0.76488443360058472603, -0.35247154603172624932), C(0.18123244446987538390, 1.0839541013177106684), C(0.18123244446987538390, -1.0839541013177106684)}, false);
    roots("x^6-9x^3+8=0", {1, 2, C(-0.5, s3 / 2), C(-0.5, -s3 / 2), C(-1, s3), C(-1, -s3)});
    roots("(x-1)^3(x+2)=0", {1, -2});
    roots("x^2=2x", {0, 2});
    roots("1/x+1/(x+1)=3/2", {1, -2.0 / 3});
    roots("(x^2-1)/(x-1)=0", {-1});                             // 1 would divide by 0
    roots("x/(x-3)=3/(x-3)+2", {});
    roots("0.5x^2-0.02=0", {-0.2, 0.2});
    roots("x^2-6x+9=0", {3});
}

static void functions() {
    roots("e^x=5", {std::log(5)});
    roots("e^(2x)-3e^x+2=0", {0, std::log(2)});
    roots("4^x-6*2^x+8=0", {1, 2});
    roots("2^(x+1)=3^x", {std::log(2) / (std::log(3) - std::log(2))});
    roots("ln(x)=2", {E * E});
    roots("ln(x)+ln(x-3)=ln(10)", {5});                        // -2 has no logarithm
    roots("log(x)=3", {1000});
    roots("ln(x)^2-3ln(x)+2=0", {E, E * E});
    roots("e^x+e^(-x)=4", {std::log(2 + std::sqrt(3)), std::log(2 - std::sqrt(3))});
    roots("cosh(x)=2", {std::acosh(2), -std::acosh(2)});
    roots("sinh(x)=1", {std::asinh(1)});
    roots("tanh(x)=0.5", {std::atanh(0.5)});
    roots("sqrt(x+1)=x-1", {3});                               // 0 is an invented answer
    roots("sqrt(x)+sqrt(x-5)=5", {9});
    roots("x-5sqrt(x)+6=0", {4, 9});
    roots("sqrt(2x+3)-sqrt(x+1)=1", {3, -1});
    roots("x^(2/3)=4", {8});
    roots("\\sqrt[3]{x}=-2", {-8});
    roots("abs(x-2)=3", {-1, 5});
    roots("abs(x)=2x-3", {3});
    roots("abs(x^2-4)=3", {-1, 1, std::sqrt(7), -std::sqrt(7)});
    roots("sin(x)=1/2", {PI / 6, 5 * PI / 6});
    roots("cos(x)=0", {PI / 2});
    roots("tan(x)=1", {PI / 4});
    roots("2sin(x)^2-3sin(x)+1=0", {PI / 6, 5 * PI / 6, PI / 2});
    roots("sin(x)=cos(x)", {PI / 4});
    roots("sin(2x)=sin(x)", {0, PI / 3, -PI / 3});
    roots("cos(2x)=cos(x)", {0, 2 * PI / 3, -2 * PI / 3});
    roots("sin(x)=2", {});
    roots("arcsin(x)=pi/6", {0.5});
    roots("arctan(x)=1", {std::tan(1)});
    roots("x e^x=1", {0.56714329040978387300});
    roots("x+e^x=2", {0.44285440100238858314});
    roots("x ln(x)=1", {1.7632228343518967102});
    roots("x^x=2", {1.5596104694623693985});
    roots("x e^(-x)=0.2", {0.25917110181907374506, 2.5426413577735264243});
    roots("x^2=2^x", {2, 4, -0.76666469596212309311});
    roots("x=cos(x)", {0.73908513321516064166}, false);
    roots("e^x=x^2+2", {1.3190736768573652741}, false);
    // 3 sin x + 4 cos x = 5 touches its largest value
    roots("3sin(x)+4cos(x)=5", {2 * std::atan(1.0 / 3)});
    roots("sin(x)+cos(x)=1", {0, PI / 2});
}

static void withLetters() {
    letters("solve(a x+b=c, x)", 1, "x=\\frac{c-b}{a}");
    letters("solve(a x^2+b x+c=0, x)", 2);
    letters("solve(x^2=a, x)", 2, "x=-\\sqrt{a}");
    letters("solve(x^2-(a+b)x+a b=0, x)", 2);
    letters("solve(x^3-(a+b+c)x^2+(a b+b c+a c)x-a b c=0, x)", 3);
    letters("solve(V=I R, R)", 1, "R=\\frac{V}{I}");
    letters("solve(1/R=1/a+1/b, R)", 1);
    letters("solve(E=m v^2/2, v)", 2);
    letters("solve(y=A e^(-t/T), t)", 1);
    letters("solve(w=1/sqrt(L C), C)", 1);
    letters("solve(T=2pi sqrt(l/g), l)", 1);
    letters("solve(y=(a x+b)/(c x+d), x)", 1);
    letters("solve(a=b^x, x)", 1);
    letters("solve(I=k(e^(V/n)-1), V)", 1);
    letters("solve(V=R I+n ln(I/k), I)", 1);                    // a diode with a resistor needs the function of Lambert
    letters("solve(x^4-2a x^2+a^2=0, x)", 2);
    letters("solve(a^2 x^2-b^2=0, x)", 2);
    letters("solve(x^2=a, x)", 2, "", {{"a", 5}});
    letters("solve(x^2=a, x)", 2, "", {{"a", -5}});
    letters("solve(a x^2+b x+c=0, x)", 1, "", {{"a", 0}, {"b", 2}, {"c", 3}});         // with a = 0 it is a line
    letters("solve(x^5+a x+1=0, x)", 5, "", {{"a", 2}});
    letters("solve(sin(w x)=a, x)", 2, "", {{"w", 3}, {"a", 0.3}});
}

static void systems() {
    letters("solve(x+y=3, x-y=1, x, y)", 1, "x=2,\\,y=1");
    letters("solve(2x+3y-z=1, x-y+z=4, 3x+y+2z=10, x, y, z)", 1);
    letters("solve(a x+b y=c, d x+f y=g, x, y)", 1);
    letters("solve(x^2+y^2=25, x+y=7, x, y)", 2, "x=3,\\,y=4");
    letters("solve(x^2+y^2=25, x y=12, x, y)", 4);
    letters("solve(y=x^2, y=x+2, x, y)", 2);
    letters("solve(x^2+y^2=4, x^2-y^2=1, x, y)", 4);
    letters("solve(x y=2, x+y=3, x, y)", 2);
    letters("solve(x^2+y=3, y^2+x=5, x, y)", 4);
    letters("solve(x+y+z=6, x y+y z+z x=11, x y z=6, x, y, z)", 6);
    letters("solve(e^x y=2, x+ln(y)=ln(2), y=1, x, y)", 1);
    letters("solve(I_1=I_2+I_3, 10-2I_1-3I_2=0, 3I_2-6I_3=0, I_1, I_2, I_3)", 1);         // a circuit with two meshes
    letters("solve(2k x=l, 2k y=l, x+y=10, x, y, l)", 1);
    letters("solve(sin(x)+y=1, x-y=0.5, x, y)", 1);
    letters("solve(x^2+y^2=1, y=e^x, x, y)", 2);
    refused("solve(x+y=1, x+y=2, x, y)", "There is no answer");
    refused("solve(x^2+y^2=1, x+y=5, x+2y=0, x, y)", "There is no answer");
    std::string error;
    const AnswerPtr r = answer("solve(x+y=2, 2x+2y=4, x, y)", {}, error);
    result(r && r->note.find("any value") != std::string::npos, "a system with a free letter: " + (r ? r->note + rowsOf(r->rows) : error));
}

static void inequalities() {
    ranges("x^2<4", "-2<x<2");
    ranges("x^2>=4", "x\\le -2  or  x\\ge 2");
    ranges("2x+1>5", "x>2");
    ranges("(x-1)(x-2)(x-3)>0", "1<x<2  or  x>3");
    ranges("1/x>1", "0<x<1");
    ranges("(x+1)/(x-2)<=0", "-1\\le x<2");
    ranges("x^2+1>0", "Any value of x");
    ranges("x^2<0", "");
    ranges("x^2<=0", "x=0");
    ranges("sqrt(x)<3", "0\\le x<9");
    ranges("ln(x)<1", "0<x<e");
    ranges("abs(x-3)<2", "1<x<5");
    ranges("1<x^2<=9", "-3\\le x<-1  or  1<x\\le 3");
    ranges("e^x>5", "x>\\ln\\left(5\\right)");
    ranges("sin(x)>1/2", "2\\pi n+\\frac{\\pi}{6}<x<2\\pi n+\\frac{5\\pi}{6}");
    ranges("cos(x)>=0", "2\\pi n-\\frac{\\pi}{2}\\le x\\le 2\\pi n+\\frac{\\pi}{2}");
    ranges("tan(x)>1", "\\pi n+\\frac{\\pi}{4}<x<\\pi n+\\frac{\\pi}{2}");
    ranges("sin(x)<=1", "Any value of x");
    ranges("x^2<a", "-\\sqrt{a}<x<\\sqrt{a}", {{"a", 5}});
    refused("solve(x^2<a, x)", "needs a value for a");
}

// What the program shows, with the names of other lines
static Expression line(std::vector<std::string> lines, size_t which) {
    Graph g;
    for (const std::string& l : lines) g.add(l);
    g.analyze(); g.wait();
    return g.expressions[which];
}
static void inTheList() {
    Expression e = line({"a = 2", "solve(x^2 = a, x)"}, 1);
    result(e.kind == Kind::Answers && e.found.size() == 2 && e.found[1].latex == "x=\\sqrt{a}\\approx 1.41421" && e.places.size() == 2 && std::fabs(e.places[1].x - std::sqrt(2)) < 1e-12 && std::fabs(e.places[1].y - 2) < 1e-12, "answers with a slider: " + e.error + rowsOf(e.found));
    e = line({"s = solve(x^2 = 9, x)", "s_1 + 10 s_2"}, 1);
    result(std::fabs(e.value.re - 27) < 1e-12, "the answers in another line: " + e.error + std::to_string(e.value.re));
    e = line({"s = solve(3x = 12, x)", "s^2"}, 1);
    result(std::fabs(e.value.re - 16) < 1e-12, "only one answer is a number: " + e.error);
    e = line({"P = solve(x + y = 3, x - y = 1, x, y)"}, 0);
    result(e.kind == Kind::Point && e.place.x == 2 && e.place.y == 1, "one answer of a system is a point: " + e.error);
    e = line({"f(x) = x^3 - 3x", "solve(f'(x) = 0, x)"}, 1);
    result(e.found.size() == 2 && e.found[0].latex == "x=-1" && e.found[1].latex == "x=1", "with a derivative: " + e.error + rowsOf(e.found));
    e = line({"f(x) = x^2", "g(x) = x + 2", "solve(f(x) = g(x))"}, 2);
    result(e.places.size() == 2 && e.places[0].x == -1 && e.places[0].y == 1 && e.places[1].x == 2 && e.places[1].y == 4, "where two curves meet: " + e.error + rowsOf(e.found));
    e = line({"solve(a x = b, x)"}, 0);
    result(e.error.empty() && e.found.size() == 1 && e.found[0].latex == "x=\\frac{b}{a}", "letters without a value: " + e.error + rowsOf(e.found));
    e = line({"A = [2, 1; 1, 3]", "b = [3; 5]", "solve(A, b)"}, 2);
    result(e.error.empty() && e.kind == Kind::Point && std::fabs(e.place.x - 0.8) < 1e-12, "the one of a matrix is still there: " + e.error);
    e = line({"solve(int_0^x t dt = 8, x)"}, 0);
    result(e.found.size() == 2 && e.found[1].latex == "x=4", "with an integral: " + e.error + rowsOf(e.found));
    e = line({"solve(sin(x) = 1/2, x)"}, 0);
    result(e.places.size() > 20, "waves are drawn many times: " + e.error + std::to_string(e.places.size()));
    e = line({"solve(x^2 < 4, x)"}, 0);
    result(e.error.empty() && e.found.size() == 1 && e.found[0].latex == "-2<x<2", "a range: " + e.error + rowsOf(e.found));
}

int main() {
    polynomials();
    functions();
    withLetters();
    systems();
    inequalities();
    inTheList();
    std::printf("%d/%d passed. The slowest took %.3f s: %s\n", passed, total, slowest, slow.c_str());
    return passed != total;
}
