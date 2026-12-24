// Tests of the parser and of the analysis of the list. They do not open a window.
#include "graph.h"
#include "regions.h"

#include "points.h"
#include <chrono>
#include <thread>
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
    g.wait();
    return g.expressions[which];
}
static void kind(std::vector<std::string> texts, Kind k, bool is3D = false, size_t which = 0) {
    const Expression e = line(texts, is3D, which);
    expect(e.kind == k, texts[which] + " has kind " + std::to_string((int)e.kind) + " " + e.error);
}

static Value number(const std::string& text, MathOptions options = {}) {
    try { return compute(parseStatement(text, {}, options).lhs, {{"N", 4}, {"w", Value(3, 4)}}, {}); }
    catch (const ExpressionError& e) { std::cout << text << ": " << e.what() << '\n'; return 1e99; }
}
static void near(const std::string& text, Value expected, double tolerance = 1e-9, MathOptions options = {}) {
    const Value v = number(text, options);
    expect(v.complex == expected.complex && std::hypot(v.re - expected.re, v.im - expected.im) < tolerance * (1 + std::hypot(expected.re, expected.im)),
           text + " = " + std::to_string(v.re) + (v.complex ? " + " + std::to_string(v.im) + "i" : ""));
}
// Lines around a formula, and the value of the last one
static Value last(std::vector<std::string> texts) {
    const Expression e = line(texts, false, texts.size() - 1);
    expect(e.error.empty(), texts.back() + ": " + e.error);
    return e.value;
}

// The fast versions must give the same as the normal calculation
static void testTape() {
    const char* const texts[] = {"x^2 + y^2 - 9", "sin(x y) + cos(x) - sin(y)", "sum_(n=1)^20 sin(n x)/n - y", "tan(x) - y", "1/x - y", "|x| - floor(y)",
        "x^3 - 3x y + y^3", "e^(-x^2) cosh(y) - 1", "mod(x, 2) - y", "sqrt(x^2 + 1) - y", "sqrt(x) - y", "ln(x) + y", "x^y - 2", "max(x, y) - min(x, 1)",
        "|x + j y| - 2", "re((x + j y)^3)", "arctan(x) + round(y)", "sec(x) - y", "|e^(j x) + y| - 1", "cbrt(x) - sinh(y)", "prod_(n=1)^4 (x - n) - y",
        "sign(x) y - 1", "arcsin(x) - y", "|sqrt(x)| - y", "(x - y)^2", "erf(x) - y", "tanh(x y) - x/(y^2 + 1)", "arctan(y, x)", "arg(x + j y) - 1",
        "x{0<x<3} - y", "{x < 0: -x, x < 2: y, 3}", "x^2 + y^2 - 9{y > x}", "{y > 1: x + j y, 2}", "sin(x){x^2 <= y} + {x = 1}", "1/x{x<y<2} + 1"};
    unsigned int seed = 1;
    auto random = [&](double a, double b) { seed = seed * 1664525u + 1013904223u; return a + (b - a) * (seed / 4294967296.0); };
    int empty = 0;
    for (const char* text : texts) {
        const NodePtr node = parseStatement(text, {}).lhs;
        const auto tape = Tape::build(node, {}, {}, {"x", "y"});
        expect(tape != nullptr && (tape->complex() == (std::string(text) == "{y > 1: x + j y, 2}")), std::string("tape of ") + text);
        if (!tape || tape->complex()) continue;
        bool same = true, inside = true;
        for (int t = 0; t < 300; t++) {
            const double size = std::pow(10.0, random(-3, 0.7)), x = random(-6, 6), y = random(-6, 6);
            const Interval box[2] = {{x, x + size}, {y, y + size}};
            const Interval all = tape->run(box);
            empty += all.low > 0 || all.high < 0;
            double xs[16], ys[16], out[16];
            for (int i = 0; i < 16; i++) { xs[i] = random(x, x + size); ys[i] = random(y, y + size); }
            const double* const inputs[2] = {xs, ys};
            const bool ran = tape->run(inputs, 16, out, nullptr);
            for (int i = 0; i < 16; i++) {
                const double v = evaluate(node, {{"x", xs[i]}, {"y", ys[i]}}, {});
                if (ran && std::isnan(v) && !std::isnan(out[i])) same = false;
                if (ran && std::isfinite(v) && std::fabs(out[i] - v) > 1e-10 * (1 + std::fabs(v))) same = false;
                if (!std::isnan(v) && !(v >= all.low && v <= all.high)) inside = false;
            }
        }
        expect(same, std::string("the tape gives another value: ") + text);
        expect(inside, std::string("a value is outside its interval: ") + text);
    }
    expect(empty > 1500, "the intervals find empty regions: " + std::to_string(empty));
}

// The expected values were read from the Desmos calculator
static void testConditions() {
    const double none = std::nan("");
    const std::pair<const char*, double> table[] = {
        {"3{1<2<3}", 3}, {"1{2<1}", none}, {"{2>1}", 1}, {"{2<1}", none}, {"{2>1:5,7}", 5}, {"{2<1:5,7}", 7}, {"{2<1:5,3>2:9,7}", 9}, {"{2<1:5}", none},
        {"{3<2:5,2<1:6}", none}, {"3{1<2,3<2}", 3}, {"3{3<2,1<2}", 3}, {"{3<2,5}", 5}, {"{1<2,5}", 1}, {"3{1<2}{3<2}", none}, {"{2=2:4,1}", 4}, {"{2=2}", 1},
        {"2+3{2<1}", none}, {"\\{\\}", 1}, {"{2>1:5,3}+1", 6}, {"4{3>1:5,3}", 20}, {"2^{ {1<2:3} }", 8}, {"2^2{1<2}", 4}, {"sin(1){1<2}", std::sin(1)},
        {"sum_(n=1)^9 {n>5:n,0}", 30}, {"sum_(n=1)^9 n{n>5}", none}, {"{1<2<=2}", 1}, {"{j^2=-1:5}", 5}, {"{j<2:5,3}", 3}, {"-2{1<2}", -2}, {"|-3{1<2}|", 3},
        {"3\\left\\{1\\le2\\right\\}", 3}, {"\\frac{\\left\\{1<2:6\\right\\}}{2}", 3}, {"\\sum_{n=1}^{3}n", 6}, {"{ {1<2:3} > 2: {2<1: 4, 8}, 9}", 8}, {"1/2{1<2}", 0.5},
        {"{(1+1)*2 = 4: 7}", 7}, {"max({1<2:3}, 2)", 3}};
    for (const auto& [text, expected] : table) {
        const double v = value(text);
        expect(std::isnan(expected) ? std::isnan(v) : std::fabs(v - expected) < 1e-9, std::string(text) + " = " + std::to_string(v));
    }
    for (const char* t : {"2\\{x\\}", "{1<2:5,}", "{1<2", "{1<2:}", "{1<2:3:4}", "{3,1<2}", "2}", "{1<}"}) rejected(t);
    kind({"y = x{0<x<5}"}, Kind::CurveY);        kind({"y = x^2{1<y<5}"}, Kind::CurveY);      kind({"f(x) = x{x>1}"}, Kind::CurveY);
    kind({"x^2+y^2 = 9{x>0}"}, Kind::Implicit);  kind({"y < x{0<x<4}"}, Kind::CurveY);      kind({"y = {x<0:-x,0<x<2:3}"}, Kind::CurveY);
    kind({"x = 2{1<y<3}"}, Kind::CurveX);        kind({"{x>1}"}, Kind::CurveY);               kind({"m = 7{2<1}"}, Kind::Constant);
    kind({"z = x y{x^2+y^2<9}"}, Kind::Surface, true); kind({"z = x^2{z<4}"}, Kind::Surface, true);
    kind({"y = sqrt(x){x>1}"}, Kind::CurveY);    kind({"y = {x>1: j x, 2}"}, Kind::CurveY);
    const Expression cut = line({"y = x^2{1<y<5}"});
    expect(std::isnan(evaluate(cut.function, {{"x", 0.5}}, {})) && evaluate(cut.function, {{"x", 2}}, {}) == 4 && std::isnan(evaluate(cut.function, {{"x", 3}}, {})), "limits of y");

    // Sliders
    const Expression s = line({"a = 2{0<=a<=b}", "b = 5"});
    expect(s.kind == Kind::Slider && s.limited && s.sliderMin == 0 && s.sliderMax == 5 && s.value.re == 2, "limits of a slider " + s.error);
    expect(line({"a = -2{-pi<a<2pi}"}).kind == Kind::Slider && std::fabs(line({"a = -2{-pi<a<2pi}"}).sliderMax - 2 * std::acos(-1.0)) < 1e-12, "negative slider");
    expect(line({"k = 3{k>5}"}).value.re == 5 && !line({"k = 3{k>5}"}).note.empty(), "outside of its limits");
    kind({"a = 2{5<a<1}"}, Kind::Error);         kind({"a = 2{0<a<q}"}, Kind::Error);
    Graph g;
    g.add("a_{max} = 2 \\left\\{0\\le a_{max}\\le10^{1}\\right\\}"); g.analyze();
    g.setSlider(g.expressions[0], 25); g.analyze();
    expect(g.expressions[0].value.re == 10 && g.expressions[0].text.find("\\left\\{0\\le a_{max}") != std::string::npos, g.expressions[0].text + g.expressions[0].error);
    expect(g.setLimits(g.expressions[0], "-1", "2pi", "0.25"), "new limits");
    g.analyze();
    g.setSlider(g.expressions[0], 3.1); g.analyze();
    expect(g.expressions[0].value.re == 3 && std::fabs(g.expressions[0].sliderMax - 6.283185307) < 1e-8, "step " + g.expressions[0].text + g.expressions[0].error);
    expect(!g.setLimits(g.expressions[0], "3", "1", "") && !g.setLimits(g.expressions[0], "0", "q", "") && !g.setLimits(g.expressions[0], "0", "1", "-1"), "wrong limits");
    expect(g.save("test_step.txt"), "save");
    Graph h;
    expect(h.load("test_step.txt") && h.expressions[0].step == 0.25 && h.expressions[0].text == g.expressions[0].text, "load the step");
    std::remove("test_step.txt");
}

static void testPeriods() {
    auto prepared = [](const std::vector<std::string>& lines) {
        Graph g;
        for (const std::string& t : lines) g.add(t);
        g.analyze();
        g.prepareExact(g.expressions[0]);
        return g.expressions[0];
    };
    auto period = [&](const std::vector<std::string>& lines) { return prepared(lines).period; };
    const double pi = std::acos(-1.0);
    const std::pair<std::vector<std::string>, double> table[] = {
        {{"y = sin(x)"}, 2 * pi}, {{"y = sin(2 pi x) + cos(3 pi x)"}, 2}, {{"y = tan(x)"}, 2 * pi}, {{"y = x"}, 0}, {{"y = x + sin(x)"}, 0}, {{"y = sin(x^2)"}, 0},
        {{"y = sin(x) + sin(sqrt(2) x)"}, 0}, {{"y = mod(x, 3)"}, 3}, {{"y = 5"}, 0}, {{"y = e^(sin(4x))"}, pi / 2}, {{"y = f(3x + 1)", "f(t) = sin(t)^2"}, 2 * pi / 3},
        {{"y = 1/2 + sum_(n=1)^500 2|a(n)| cos(2 pi n x + arg(a(n)))", "a(n) = sin(n pi/2)/(n pi)"}, 1},
        {{"y = sum_(n=-20)^20 c(n) e^(j 2 pi n x/T)", "c(n) = 1/(n^2 + 1)", "T = 0.7"}, 0.7}, {{"y = sin(x){x>0}"}, 0}, {{"y = {sin(x) > 0: 1, -1}"}, 2 * pi},
        {{"y = int_0^x sin(t) dt"}, 0}, {{"y = sin(x) int_0^1 t dt"}, 2 * pi}, {{"y = sin(0.1x) + sin(0.3x) + cos(0.7x)"}, 20 * pi}, {{"y = sin(x) x"}, 0}, {{"y = e^x"}, 0},
        {{"y = sin(j x)"}, 0}, {{"y = floor(x)"}, 0}, {{"y = sin(x + 2)/cos(2x)"}, 2 * pi}};
    for (const auto& [lines, expected] : table) {
        const double p = period(lines);
        // A whole number of periods is also correct
        const double turns = expected > 0 ? p / expected : 0;
        expect(expected == 0 ? p == 0 : std::fabs(turns - 1) < 1e-9 || (lines[0] == "y = tan(x)" && std::fabs(turns - 0.5) < 1e-9), "period of " + lines[0] + " is " + std::to_string(p));
    }

    // Samples of the processor
    const Expression e = prepared({"y = floor(x) + x/3"});
    const std::vector<float> v = sampleCurve(*e.exact, 1e6 + 0.5, 0.01, 200, 1e6, 0.01);
    int jumps = 0; bool right = true;
    for (int i = 0; i < 200; i++) {
        const double x = 1e6 + 0.5 + (i - 100) * 0.01;
        if (v[2 * i + 1] > 0) jumps++;
        else if (std::fabs(v[2 * i] - (std::floor(x) + x / 3 - 1e6)) > 0.02 * 1.01) right = false;
    }
    expect(right && jumps >= 2 && jumps <= 3, "samples far from the origin " + std::to_string(jumps));
}

static void testElliptic() {
    // Values of the NIST Digital Library and of Abramowitz and Stegun, and symmetric relations
    equal("ellipK(0)", std::acos(-1.0) / 2);   equal("ellipE(0)", std::acos(-1.0) / 2);   equal("ellipE(1)", 1);
    equal("ellipK(1/sqrt(2))", 1.8540746773013719); equal("ellipE(1/sqrt(2))", 1.3506438810476755);
    equal("erf(1)", 0.8427007929497149);       equal("ellipPi(0, 0.5)", 1.6857503548125961);
    for (const std::string k : {"0.1", "0.5", "0.9", "0.99"}) {
        // Relation of Legendre between the integrals of k and its complement
        const std::string c = "sqrt(1-" + k + "^2)";
        equal("ellipE(" + k + ") ellipK(" + c + ") + ellipE(" + c + ") ellipK(" + k + ") - ellipK(" + k + ") ellipK(" + c + ")", std::acos(-1.0) / 2);
        for (const std::string phi : {"0.3", "1.2", "pi/2", "2.5", "-4"}) {
            auto same = [&](const std::string& a, const std::string& b) {
                const double u = value(a), v = value(b);
                expect(std::fabs(u - v) < 1e-9 * (1 + std::fabs(v)), a + " = " + std::to_string(u) + ", not " + std::to_string(v));
            };
            same("ellipF(" + phi + "," + k + ")", "int_0^(" + phi + ") 1/sqrt(1 - (" + k + " sin(t))^2) dt");
            same("ellipE(" + phi + "," + k + ")", "int_0^(" + phi + ") sqrt(1 - (" + k + " sin(t))^2) dt");
        }
        for (const std::string n : {"-3", "0.2", "0.8"}) {
            const double u = value("ellipPi(" + n + "," + k + ")"), v = value("int_0^(pi/2) 1/((1 - " + n + " sin(t)^2) sqrt(1 - (" + k + " sin(t))^2)) dt");
            expect(std::fabs(u - v) < 1e-9 * v, "ellipPi(" + n + "," + k + ") = " + std::to_string(u) + ", not " + std::to_string(v));
        }
    }
    expect(std::isnan(value("ellipK(1.5)")), "ellipK(1.5)");
}

// The table of an integral up to x, read as the graphics card does
static void testAntiderivative() {
    struct Case { const char* text; const char* same; bool table; } cases[] = {
        {"int_0^x cos(t) dt", "sin(x)", true}, {"int_1^x 1/t dt", "ln(x)", true}, {"int_0^x sign(sin(3t)) dt", "arccos(cos(3x))/3", true},
        {"int_0^x e^(-t^2) dt", "erf(x) sqrt(pi)/2", true}, {"int_x^(2x) 2t dt", "3x^2", true}, {"int_0^x t x dt", "x^3/2", false}};
    for (const Case& c : cases) {
        const NodePtr node = parseStatement(c.text, {}).lhs, same = parseStatement(c.same, {}).lhs;
        const ShaderCode code = toGLSL(node, {}, {}, {}, "re", 8);
        expect((code.tables.size() == 1) == c.table && code.usesReach == c.table, std::string("table of ") + c.text);
        if (!c.table || code.tables.empty()) continue;
        const std::vector<float>& t = code.tables[0];
        auto read = [&](double x) {
            const double u = (x - t[0]) * t[1];
            const int i = std::min((int)u, 4095);
            const double f = u - i, a = t[2 + 2 * i], b = t[4 + 2 * i], p = t[3 + 2 * i], q = t[5 + 2 * i];
            return a + f * f * (3 - 2 * f) * (b - a) + f * (1 - f) * ((1 - f) * p - f * q) / t[1];
        };
        double worst = 0;
        for (double x = 0.0137; x < 8; x += 0.0931) {
            const bool both = std::string(c.text).find("2x") != std::string::npos;
            const double v = both ? read(2 * x) - read(x) : read(x) - read(std::string(c.text).find("_1") != std::string::npos ? 1 : 0);
            worst = std::max(worst, std::fabs(v - evaluate(same, {{"x", x}}, {})));
        }
        // Beside a jump or a pole the cubic is less exact, but much less than a pixel (0.01 here)
        const bool rough = std::string(c.text).find("sign") != std::string::npos || std::string(c.text).find("1/t") != std::string::npos;
        expect(worst < (rough ? 5e-4 : 2e-5), c.text + (" has an error of " + std::to_string(worst)));
    }
}

static void testComplexAndSums() {
    const double pi = std::acos(-1.0);
    near("j^2", {-1, 0}, 1e-15);      near("(1+2j)(3-j)", {5, 5});     near("(1+2j)/(3-4j)", {-0.2, 0.4});
    near("|3+4j|", 5);                near("abs(3+4j)", 5);            near("arg(-1+0j)", pi);  near("arg(-2)", pi);
    near("arg(1+j)", pi / 4);         near("re(3+4j)", 3);             near("im(3+4j)", 4);     near("imag(5)", 0);
    near("conj(3+4j)", {3, -4});      near("e^(j pi)", {-1, 0});       near("exp(2j)", {std::cos(2.0), std::sin(2.0)});
    near("sqrt(-4+0j)", {0, 2});      near("ln(-1+0j)", {0, pi});      near("j^j", {std::exp(-pi / 2), 0}); near("|w|", 5);
    near("sin(j)", {0, std::sinh(1.0)}); near("2^(1+j)", {2 * std::cos(std::log(2.0)), 2 * std::sin(std::log(2.0))});
    expect(std::isnan(number("im x").re), "im without ( is i times m times x, and m has no value");
    MathOptions both; both.alsoI = true; near("i^2 + j^2", {-2, 0}, 1e-9, both);
    MathOptions degrees; degrees.degrees = true;
    near("sin(90)", 1, 1e-9, degrees); near("arg(j)", 90, 1e-9, degrees); near("atan(1)", 45, 1e-9, degrees); near("e^(j pi)", {-1, 0}, 1e-9, degrees);

    near("sum(n=1, 10, n)", 55);      near("sum(n, 1, 10, n^2)", 385); near("sum_(n=1)^10 n", 55);
    near("sum_(n=1)^N n + 100", 110); near("sum_(n=1)^(2N) n", 36);    near("sum_(n=-2)^2 n^2", 10);
    near("\\sum_{n=1}^{10} n", 55);   near("\xCE\xA3_(n=1)^10 n", 55); near("2sum_(n=1)^3 2n", 24);
    near("prod_(n=1)^5 n", 120);      near("sum_(n=1)^3 sum_(k=1)^n k", 10); near("sum_(n=5)^1 n", 0);
    near("sum_(i=1)^3 i", 6);         near("sum_(n=0)^3 j^n", {0, 0});  near("sum_(n=1)^3 (-1)^n n", -2);
    near("int_0^1 t^2 dt", 1.0 / 3);  near("int_0^pi sin(t) dt", 2);   near("int(t=0, 1, t^2)", 1.0 / 3); near("int_(t=0)^1 t^2", 1.0 / 3);
    near("int_0^1 t + 1 dt", 1.5);    near("int_1^0 t dt", -0.5);      near("int_-1^1 |t| dt", 1);
    near("int_0^1 int_0^2 x y dx dy", 1); near("int_0^3 floor(t) dt", 3, 1e-8); near("int_0^1 e^(2 pi j t) dt", {0, 0});
    near("int_0^10 sign(t - 3.3) dt", 3.4, 1e-8);
    // Complex numbers appear by themselves. The values are the ones of Desmos
    near("sqrt(-1)", {0, 1}, 1e-15);  near("sqrt(-4)+1", {1, 2});      near("(-8)^(1/3)", {1, std::sqrt(3.0)}); near("cbrt(-8)", -2);
    near("ln(-1)", {0, pi});          near("arcsin(2)", {1.5707963267948966, -1.3169578969248166}); near("arccos(-2)", {pi, -1.3169578969248166});
    near("log(-10)", {1, 1.3643763538418412}); near("sqrt(-1)^2", {-1, 0}, 1e-15); near("arctan(1+j)", {1.0172219678978514, 0.40235947810852507});
    near("arcsin(1+j)", {0.6662394324925153, 1.0612750619050357}); near("sec(1+j)", {0.4983370305551869, 0.5910838417210451});
    near("floor(sqrt(-4)^2)", -4);    near("5!", 120);                 near("0.5!", 0.8862269254527579);   near("-3!", -6);
    near("int_0^1 sqrt(t-1) dt", {0, 2.0 / 3}, 1e-7);
    kind({"y = sqrt(x)"}, Kind::CurveY); expect(line({"y = sqrt(x)"}).note.empty(), "sqrt(x) is drawn where it is real");
    kind({"y = floor(sqrt(x))"}, Kind::CurveY); kind({"y = abs(sqrt(x))"}, Kind::CurveY);
    expect(line({"y = sqrt(x^2 + 1)"}).glsl.find("c_sqrt") == std::string::npos, "a root that is always real");
    expect(line({"y = sum_(n=1)^3 (-1)^n x"}).glsl.find("vec2 total") == std::string::npos, "integer powers are real");
    expect(line({"a = -4", "b = sqrt(a)", "y = b x"}, false, 1).value.im == 2, "sqrt of a slider");
    // LaTeX
    near("\\frac{1}{2}", 0.5);        near("\\sqrt[3]{-8}", -2);       near("\\sqrt[4]{16}", 2);        near("\\sqrt{-4}", {0, 2});
    near("\\left|3+4j\\right|^{2}", 25); near("\\log_{2}8", 3);        near("\\sin^{2}\\left(1\\right)", std::pow(std::sin(1.0), 2));
    near("\\sin^{-1}\\left(1\\right)", pi / 2); near("2\\cdot\\pi", 2 * pi); near("\\operatorname{abs}\\left(-2\\right)", 2);
    near("\\int_{0}^{1}t^{2}dt", 1.0 / 3); near("\\sum_{n=1}^{5}n^{2}+1", 56); near("2^{-1}4", 2); near("\\sin2\\cdot3", std::sin(6.0));
    expect(last({"x_{12} = 4", "\\omega_{0} = 3", "x_{12}\\omega_{0}"}).re == 12, "long subscripts and greek letters");
    for (const char* t : {"\\frac{1}{ }", "\\sum_{n=}^{ }", "\\sqrt{ }", "x^{ }", "\\frac{1}", "[1,2]"}) rejected(t);

    for (const char* t : {"sum", "sum(n)", "sum_(n=1)", "sum_(n=1)^3", "sum_(2=1)^3 n", "sum_1^3 n", "int_0^1 t^2", "int_0^1", "stem", "sum(n=1,3,n", "sum_(e=1)^3 e", "a_(2)", "sum_(n=1)^\xE2\x88\x9E n"})
        rejected(t);

    // Fourier coefficients of a square wave: 2/(i pi n) for odd n, and zero for even n
    const std::vector<std::string> square = {"f(x) = sign(sin(x))", "c(n) = 1/(2pi) int_-pi^pi f(t) e^(-j n t) dt"};
    auto with = [&](std::vector<std::string> more) { std::vector<std::string> all = square; all.insert(all.end(), more.begin(), more.end()); return last(all); };
    for (int n = -9; n <= 9; n += 2) {
        const Value c = with({"c(" + std::to_string(n) + ")"});
        expect(c.complex && std::fabs(c.re) < 1e-8 && std::fabs(c.im + 2 / (pi * n)) < 1e-8, "c(" + std::to_string(n) + ") = " + std::to_string(c.re) + " " + std::to_string(c.im));
    }
    expect(std::fabs(with({"|c(4)|"}).re) < 1e-8, "c(4) of a square wave");
    expect(std::fabs(with({"arg(c(3))"}).re + pi / 2) < 1e-7, "argument of c(3)");
    // The complex reconstruction is the same as the series of sines
    const Value g = with({"N = 7", "g(x) = sum_(n=-N)^N c(n) e^(j n x)", "g(1.3)"});
    double sines = 0;
    for (int n = 1; n <= 7; n += 2) sines += 4 / (pi * n) * std::sin(n * 1.3);
    expect(std::fabs(g.re - sines) < 1e-8 && std::fabs(g.im) < 1e-8, "g(1.3) = " + std::to_string(g.re) + " and not " + std::to_string(sines));
    // Sawtooth of any period, with the limits in other lines
    expect(std::fabs(last({"T = 3", "s(x) = mod(x, T)", "a(n) = 1/T int_0^T s(t) e^(-2 pi j n t/T) dt", "im(a(2))"}).re - 3 / (4 * pi)) < 1e-8, "sawtooth");

    // Drawing: the coefficients are calculated once and saved in a table
    std::vector<std::string> list = square;
    list.insert(list.end(), {"N = 7", "g(x) = sum_(n=-N)^N c(n) e^(j n x)", "stem_(n=-3)^3 |c(n)|"});
    Expression e = line(list, false, 3);
    expect(e.kind == Kind::CurveY && !e.note.empty() && e.tables.size() == 1 && e.tables[0].size() == 32, "table of coefficients " + e.error);
    expect(std::fabs(e.tables[0][0] + 7) < 1e-6 && std::fabs(e.tables[0][2 * 8 + 3] + 2 / pi) < 1e-6, "values of the table");
    expect(e.glsl.find("G_X[j]") == std::string::npos, "no integral in the graphics card");
    e = line(list, false, 4);
    expect(e.kind == Kind::Stem && e.points.size() == 7 && std::fabs(e.points[4].second - 2 / pi) < 1e-8, "stems " + e.error);
    expect(line(list, false, 1).kind == Kind::Definition, "c(n) is not drawn");
    expect(line(list, false, 2).integer && line(list, false, 2).sliderMin == 0, "N is an integer");

    // Names of functions, sums and arguments do not mix
    expect(last({"f(x) = sum_(n=1)^3 g(n + x) + x", "g(n) = n + sum_(x=1)^2 x n", "f(10)"}).re == 154, "nested names");
    expect(last({"h(a, b) = a - b", "k(a, b) = h(b, h(a, b))", "k(5, 3)"}).re == 1, "arguments");
    kind({"y = int_0^x sin(t) dt"}, Kind::CurveY);       kind({"y = sum_(n=1)^5 sin(n x)/n"}, Kind::CurveY);
    kind({"|x + j y| = 2"}, Kind::Implicit);             kind({"x + j y = 2"}, Kind::Error);
    kind({"z = |sin(x + j y)|"}, Kind::Surface, true);   kind({"y = floor(j x)"}, Kind::Error);
    kind({"y = sum_(n=1)^M x^n"}, Kind::Error);          kind({"y = sum_(n=1)^5000 x^n"}, Kind::CurveY);
    kind({"j = 2"}, Kind::Error);                        kind({"y = 2 + stem_(n=1)^3 n"}, Kind::Error);
    kind({"sum_(n=1)^3 sum_(k=1)^400 sin(k x + y) = 0"}, Kind::Implicit);
    kind({"z = sum_(n=1)^50000 sin(n x y)/n"}, Kind::Surface, true); kind({"sum_(n=1)^2000 sin(n x + y + z) = 0"}, Kind::Error, true);
    kind({"stem_(n=1)^3 x n"}, Kind::Error);             kind({"y = sum_(n=1)^3 h(n x)", "h(x) = x + j"}, Kind::CurveY);
    kind({"y = sum_(n=1)^j n x"}, Kind::Error);          kind({"sum_(n=1)^100000000000 1/n"}, Kind::Error);
}

// Calculations that are too long for one frame
static std::vector<double> longValues(const std::vector<std::string>& texts, const std::vector<double>& x) {
    const Expression e = line(texts);
    std::vector<double> v(x.size(), 1e99);
    const double* input = x.data();
    expect(e.slow != nullptr, texts[0] + " is calculated by the processor " + e.error);
    if (e.slow) e.slow->run(&input, x.size(), v.data());
    return v;
}
static void testLong() {
    const double pi = std::acos(-1.0);
    auto close = [](double a, double b, double tolerance, const std::string& what) { expect(std::fabs(a - b) <= tolerance, what + " " + std::to_string(a) + " and " + std::to_string(b)); };
    // sum sin(n x)/n = (pi - x)/2
    const std::vector<double> x = {0.5, 1, 2, 3, 6, -1};
    std::vector<double> v = longValues({"y = sum_(n=1)^500000 sin(n x)/n"}, x);
    for (size_t i = 0; i < x.size(); i++) close(v[i], x[i] > 0 ? (pi - x[i]) / 2 : -(pi + x[i]) / 2, 1e-5, "500000 sines");
    // Constants, functions, two sums, a sum inside another, complex terms, products
    v = longValues({"y = a s(x) + sum_(k=1)^2 k", "s(t) = sum_(n=1)^M cos(n t)/n^2", "a = 2", "M = 100000"}, x);
    for (size_t i = 0; i < x.size(); i++) { const double t = std::fabs(x[i]); close(v[i], 3 + 2 * (pi * pi / 6 - pi * t / 2 + t * t / 4), 1e-4, "function with a long sum"); }
    v = longValues({"y = sum_(n=1)^300 sum_(k=1)^1000 x/(n k)"}, {1});
    double a = 0, b = 0;
    for (int n = 1; n <= 300; n++) a += 1.0 / n;
    for (int k = 1; k <= 1000; k++) b += 1.0 / k;
    close(v[0], a * b, 1e-9, "two sums");
    v = longValues({"y = sum_(n=-6000)^6000 e^(j n x)/(n^2+1)"}, {1});
    close(v[0], pi * std::cosh(pi - 1) / std::sinh(pi), 1e-3, "complex terms");
    v = longValues({"y = prod_(n=1)^20000 (1 - x^2/(n pi)^2)"}, {1});
    close(v[0], std::sin(1.0), 1e-4, "long product");
    v = longValues({"y = sum_(n=1)^2000 sqrt(x - n + 2000)/n^2"}, {0, -5});
    expect(std::isfinite(v[0]) && std::isnan(v[1]), "some term does not exist");
    v = longValues({"y = sum_(n=1)^900 c(n) sin(n x)", "c(n) = 1/pi int_-pi^pi t/2 sin(n t) dt"}, {1});
    close(v[0], 0.5, 2e-3, "coefficients that are integrals");
    near("sum_(n=1)^200000 1/n^2", pi * pi / 6 - 1 / 200000.0, 1e-9);
    near("sum_(n=1)^4000 e^(j n pi)/n", Value(-std::log(2.0), 0), 1e-3);

    // It does not stop the program
    Graph g;
    g.add("sum_(n=1)^300000000 sin(n)/n"); g.add("y = x^2"); g.add("b = 3"); g.add("y = c x"); g.add("c = sum_(n=1)^300000000 1/n^2");
    const auto start = std::chrono::steady_clock::now();
    g.analyze();
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    expect(seconds < 0.5, "analysis in " + std::to_string(seconds) + " s");
    expect(g.expressions[0].kind == Kind::Loading && g.expressions[0].job && g.expressions[1].kind == Kind::CurveY && g.expressions[2].kind == Kind::Slider, "only one line waits");
    expect(g.expressions[3].kind == Kind::Loading && g.expressions[4].kind == Kind::Loading && g.loading(), "a line that needs it also waits");
    const JobPtr old = g.expressions[0].job;
    g.expressions[0].text = "2"; g.analyze();
    expect(old->cancelled() && g.expressions[0].value.re == 2, "a calculation that nobody needs is cancelled");
    g.wait();
    expect(g.expressions[3].kind == Kind::CurveY && std::fabs(g.expressions[4].value.re - pi * pi / 6) < 1e-7, "the value arrives " + g.expressions[4].error);
    g.analyze();
    expect(g.expressions[4].kind == Kind::Constant, "and it is kept");
}

// Every expected point must be there, and no other one
static void points(const std::vector<std::string>& texts, std::vector<std::pair<double, double>> expected, double size = 10) {
    Graph g;
    for (const std::string& t : texts) g.add(t);
    g.analyze();
    g.wait();
    PointsFinder finder;
    const SearchArea area = {-size, -size, size, size, size / 400, size / 400};
    do {
        finder.update(g, g.expressions[0].id, area);
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    } while (finder.searching());
    finder.update(g, g.expressions[0].id, area);
    std::string found;
    for (const InterestingPoint& p : finder.points()) {
        char text[80];
        std::snprintf(text, sizeof text, " (%.9g, %.9g)", p.x, p.y);
        found += text;
    }
    bool ok = finder.points().size() == expected.size();
    for (const auto& [x, y] : expected) {
        bool some = false;
        for (const InterestingPoint& p : finder.points()) some = some || (std::fabs(p.x - x) < 1e-6 * size && std::fabs(p.y - y) < 1e-6 * size);
        ok = ok && some;
    }
    std::string all;
    for (const std::string& t : texts) all += t + "; ";
    expect(ok, "points of " + all + "found" + found);
}
static void testPoints() {
    const double pi = std::acos(-1.0), r = std::sqrt(2.0);
    points({"y = x^2 - 4"}, {{-2, 0}, {2, 0}, {0, -4}});
    points({"y = x^3 - 3x"}, {{0, 0}, {-std::sqrt(3.0), 0}, {std::sqrt(3.0), 0}, {-1, 2}, {1, -2}});
    points({"y = (x-3)^2"}, {{3, 0}, {0, 9}});
    points({"y = x", "y = x^2/2"}, {{0, 0}, {2, 2}});
    points({"y = x^2 + 1", "y = 2x"}, {{0, 1}, {1, 2}});                 // they touch
    points({"y = |x+3|-2"}, {{-5, 0}, {-1, 0}, {0, 1}, {-3, -2}});
    points({"y = 5"}, {{0, 5}});
    points({"y = sin(x)^2 + cos(x)^2", "y = 1"}, {{0, 1}});              // the same line
    points({"y = 1/x"}, {});              points({"y = 1/x^2"}, {});
    points({"y = floor(x) + 1/2"}, {{0, 0.5}});
    points({"y = mod(x, 2) + 1"}, {{0, 1}});
    points({"y = sign(x)"}, {{0, 0}});
    points({"y = tan(x)"}, {{0, 0}, {pi, 0}, {-pi, 0}, {2 * pi, 0}, {-2 * pi, 0}, {3 * pi, 0}, {-3 * pi, 0}});
    points({"y = x {1 < x < 3}"}, {});    points({"y = sqrt(x) - 1"}, {{0, -1}, {1, 0}});
    points({"y = cos(x)"}, {{0, 1}, {pi / 2, 0}, {-pi / 2, 0}, {pi, -1}, {-pi, -1}, {3 * pi / 2, 0}, {-3 * pi / 2, 0}}, 6);
    points({"y = sin(1000x)"}, {{0, 0}});                                // too many
    points({"x = (y-3)^2 - 4"}, {{5, 0}, {0, 1}, {0, 5}, {-4, 3}});
    points({"x = y^2", "y = x"}, {{0, 0}, {1, 1}});
    points({"y < 4 - x^2", "y = 3"}, {{-2, 0}, {2, 0}, {0, 4}, {-1, 3}, {1, 3}});
    points({"x^2 + y^2 = 9"}, {{3, 0}, {-3, 0}, {0, 3}, {0, -3}});
    points({"(x-3)^2 + (y-4)^2 = 4"}, {{3, 6}, {3, 2}});
    points({"x^2 + y^2 = 4", "y = x", "x^2 - y^2 = 0"}, {{2, 0}, {-2, 0}, {0, 2}, {0, -2}, {r, r}, {-r, -r}, {r, -r}, {-r, r}});
    points({"y = a x - 2", "a = 2", "(x-1)^2 + y^2 = 1"}, {{1, 0}, {0, -2}, {1 + 1 / std::sqrt(5.0), 2 / std::sqrt(5.0)}, {1 - 1 / std::sqrt(5.0), -2 / std::sqrt(5.0)}});
    points({"y = sum_(n=1)^50000 sin(n x)/n"}, {{pi, 0}, {-pi, 0}, {0, 0}}, 4);
    points({"y = 2 + j x"}, {{0, 2}});
    // The search of a long curve waits while it is being drawn, and then it starts again
    Graph g;
    g.add("y = sum_(n=1)^50000 sin(n x)/n"); g.analyze(); g.wait();
    PointsFinder finder;
    const SearchArea area = {-4, -4, 4, 4, 0.02, 0.02};
    finder.update(g, g.expressions[0].id, area);
    finder.update(g, g.expressions[0].id, area, true);
    do {
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
        finder.update(g, g.expressions[0].id, area);
    } while (finder.searching());
    finder.update(g, g.expressions[0].id, area);
    expect(finder.points().size() == 3, "the search starts again");
}

int main() {
    const double pi = std::acos(-1.0);
    testComplexAndSums();
    testTape();
    testConditions();
    testPeriods();
    testElliptic();
    testAntiderivative();
    testLong();
    testPoints();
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
    expect(std::isnan(value("sqrt(-1)")), "sqrt(-1) is not real");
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
    expect(line({"b = 2a", "a = 3"}).value.re == 6, "b = 2a");
    expect(line({"f(3)", "f(x) = x^2+a", "a = 1"}).value.re == 10, "f(3)");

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

    // Settings
    Settings settings;
    expect(settings.set("theme", "2") && settings.set("lineWidth", "99") && settings.set("alsoI", "1") && !settings.set("nothing", "1"), "set");
    expect(settings.save("test_settings.txt"), "save settings");
    Settings loaded;
    loaded.load("test_settings.txt");
    expect(loaded.theme == 2 && loaded.lineWidth == 8 && loaded.math.alsoI && loaded.colors[3] == -1, "load settings");
    std::remove("test_settings.txt");

    // Sliders and files
    Graph g;
    g.add("a = 2"); g.add("y = a x"); g.analyze();
    g.setSlider(g.expressions[0], 3.14159); g.analyze();
    expect(g.expressions[0].text == "a = 3.1", g.expressions[0].text);
    expect(g.constants["a"].re == 3.1, "slider value");
    g.is3D = true;
    expect(g.save("test_session.txt"), "save");
    Graph h;
    expect(h.load("test_session.txt") && h.is3D && h.expressions.size() == 2 && h.expressions[1].text == "y = a x", "load");
    std::remove("test_session.txt");
    expect(!h.load("no such file"), "missing file");

    std::cout << checks - failures << " of " << checks << " checks passed\n";
    Background::finish();
    return failures != 0;
}
