// Tests of the parser and of the analysis of the list. They do not open a window.
#include "graph.h"

#include <cmath>
#include <iostream>

static int failures = 0, checks = 0;

static void expect(bool ok, const std::string& what) {
    checks++;
    if (!ok) { failures++; std::cout << "FAILED: " << what << '\n'; }
}

static double value(const std::string& text, double x = 0, double y = 0) {
    try { return evaluate(parseStatement(text, {}).lhs, {{"x", x}, {"y", y}, {"a", 3}, {"a_1", 5}}, {}); }
    catch (const ExpressionError& e) { std::cout << text << ": " << e.what() << '\n'; return 1e99; }
}
static void equal(const std::string& text, double expected, double x = 0, double y = 0) {
    const double v = value(text, x, y);
    expect(std::fabs(v - expected) < 1e-9 * (1 + std::fabs(expected)), text + " = " + std::to_string(v));
}
static void rejected(const std::string& text) {
    try { parseStatement(text, {}); expect(false, "must be rejected: " + text); }
    catch (const ExpressionError&) { expect(true, text); }
}
static Expression line(std::vector<std::string> texts, bool is3D = false, size_t which = 0) {
    Graph g;
    g.is3D = is3D;
    for (const std::string& t : texts) g.add(t);
    g.analyze();
    return g.expressions[which];
}
static void kind(std::vector<std::string> texts, Kind k, bool is3D = false, size_t which = 0) {
    const Expression e = line(texts, is3D, which);
    expect(e.kind == k, texts[which] + " has kind " + std::to_string((int)e.kind) + " " + e.error);
}

int main() {
    const double pi = std::acos(-1.0);
    // Precedence and products without a sign
    equal("2+3*4", 14);        equal("2^3^2", 512);       equal("-x^2", -9, 3);
    equal("2^-1", 0.5);        equal("8/4/2", 1);         equal("1-2-3", -4);
    equal("2x", 6, 3);         equal("2x^2", 18, 3);      equal("xy", 6, 2, 3);
    equal("2(x+1)", 8, 3);     equal("(x+1)(x-1)", 8, 3); equal("x(x+1)", 12, 3);
    equal("3x*2", 12, 2);      equal("ax", 6, 2);         equal("a_1x", 10, 2);
    equal("2pi", 2 * pi);      equal("2e^x", 2 * std::exp(1.0), 1);
    equal(".5x", 1, 2);        equal("x-1", 2, 3);        equal("--x", 3, 3);
    // Functions
    equal("sin(pi/2)", 1);     equal("sin x", std::sin(0.7), 0.7);
    equal("sin 2x", std::sin(1.4), 0.7);                  equal("sin(x)^2", std::pow(std::sin(0.7), 2), 0.7);
    equal("sin^2(x)+cos^2(x)", 1, 0.7);                   equal("sin^-1(1)", pi / 2);
    equal("sinxcosx", std::sin(0.7) * std::cos(0.7), 0.7); equal("2sin(x)cos(x)", std::sin(1.4), 0.7);
    equal("arctan(1)", pi / 4); equal("atan(1,-1)", 3 * pi / 4); equal("ln(e)", 1);
    equal("log(1000)", 3);     equal("log(8,2)", 3);      equal("cbrt(-8)", -2);
    equal("mod(-1,3)", 2);     equal("min(2,max(1,5))", 2); equal("exp(0)", 1);
    equal("|x|", 3, -3);       equal("|x-1|+|x+1|", 6, 3); equal("2|x|", 6, -3);
    equal("|(|x|)-5|", 2, 3);
    // Characters pasted from other programs
    equal("x\xC2\xB2", 9, 3);  equal("2\xCF\x80", 2 * pi); equal("\xE2\x88\x9A(9)", 3); equal("3\xC2\xB7" "4", 12);
    expect(std::isnan(value("sqrt(-1)")), "sqrt(-1)");
    // Errors must be reported, never crash
    for (const char* t : {"2+", "(x", "x)", "sin", "sin()", "2**3", "|x", "x = = 2", "x $ 2", "min(1)", "=", ")", "^2", "x = 1 = 2", "sin(1,2)"})
        rejected(t);
    rejected(std::string(100000, '('));
    rejected(std::string(100000, '-') + "x");

    // Meaning in 2D and 3D
    kind({""}, Kind::Empty);              kind({"x^2"}, Kind::CurveY);        kind({"y = x^2"}, Kind::CurveY);
    kind({"x = y^2"}, Kind::CurveX);      kind({"x^2 + y^2 = 9"}, Kind::Implicit);
    kind({"a = 2"}, Kind::Slider);        kind({"a = -2"}, Kind::Slider);     kind({"2+3"}, Kind::Constant);
    kind({"b = 2a", "a = 3"}, Kind::Constant);
    kind({"z = x+y"}, Kind::Error);       kind({"z = x+y"}, Kind::Surface, true);
    kind({"x*y"}, Kind::Error);           kind({"x*y"}, Kind::Surface, true);
    kind({"x^2+y^2+z^2=9"}, Kind::Implicit3D, true);      kind({"y = x^2"}, Kind::Implicit3D, true);
    kind({"f(x) = x^2"}, Kind::CurveY);   kind({"f(x,y) = xy"}, Kind::Surface, true);
    kind({"f(x,y) = xy"}, Kind::Definition);
    kind({"y = f(x)+1", "f(t) = t^2"}, Kind::CurveY);
    kind({"y = f(g(x))", "f(x) = x^2", "g(x) = a x", "a = 2"}, Kind::CurveY);
    expect(line({"y < x"}).inequality == -1, "y < x");
    expect(line({"x > y"}).inequality == -1 && line({"x > y"}).kind == Kind::CurveY, "x > y");
    expect(line({"x^2+y^2 >= 4"}).inequality == 1, "x^2+y^2 >= 4");
    expect(line({"b = 2a", "a = 3"}).value == 6, "b = 2a");
    expect(line({"f(3)", "f(x) = x^2+a", "a = 1"}).value == 10, "f(3)");

    // Mistakes in the list
    kind({"y = a x"}, Kind::Error);
    expect(line({"y = a x + b"}).missing.size() == 2, "a and b are missing");
    kind({"a = b", "b = a"}, Kind::Error); kind({"f(x) = f(x)+1"}, Kind::Error);
    kind({"f(x) = g(x)", "g(x) = f(x)"}, Kind::Error);
    kind({"a = 1", "a = 2"}, Kind::Error, false, 1);
    kind({"f(x) = x y"}, Kind::Error);    kind({"a = x"}, Kind::Error);       kind({"f(1,2)", "f(x) = x"}, Kind::Error);
    kind({"y = f(x)", "f(x) = x +"}, Kind::Error);        kind({"y = f"  , "f(x) = x"}, Kind::Error);

    // The GPU code has no unknown names
    const Expression e = line({"y = f(x) + a", "f(t) = t^2 + c", "a = 2", "c = 1"});
    expect(e.uniforms.size() == 2, "two constants");
    expect(e.glsl.find("float f_f(float v_t) { return (m_pow2(v_t) + u_c); }") != std::string::npos, e.glsl);

    // Sliders and files
    Graph g;
    g.add("a = 2"); g.add("y = a x"); g.analyze();
    g.setSlider(g.expressions[0], 3.14159); g.analyze();
    expect(g.expressions[0].text == "a = 3.1", g.expressions[0].text);
    expect(g.constants["a"] == 3.1, "slider value");
    g.is3D = g.dark = true;
    expect(g.save("test_session.txt"), "save");
    Graph h;
    expect(h.load("test_session.txt") && h.is3D && h.dark && h.expressions.size() == 2 && h.expressions[1].text == "y = a x", "load");
    std::remove("test_session.txt");
    expect(!h.load("no such file"), "missing file");

    std::cout << checks - failures << " of " << checks << " checks passed\n";
    return failures != 0;
}
