// Tests of the parser and of the analysis of the list. They do not open a window.
#include "drawing/dashes.h"
#include "document/graph.h"
#include "algebra/series.h"
#include <fstream>
#include "drawing/regions.h"

#include "document/points.h"
#include "language/tape.h"
#include <algorithm>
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
        {"{(1+1)*2 = 4: 7}", 7}, {"max({1<2:3}, 2)", 3}, {"min(4, 2, 3)", 2}, {"max(1, 5, 2, 4)", 5}, {"min(3, max(1, 2, 7), 9)", 3}};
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
    {   // The limits never go inside of an exponent, and the ones that are there are taken out
        const std::string limits = "\\left\\{4\\le V\\le 48\\right\\}", wanted = "\\left\\{0\\le V\\le 50\\right\\}";
        const std::pair<std::string, std::string> cases[] = {{"V=24" + limits, "V=24"}, {"V=2^{4}" + limits, "V=2^{4}"}, {"V=24^{" + limits + "}", "V=24"}, {"V=2^{4" + limits + "}", "V=2^{4}"},
            {"V=\\frac{48}{2}" + limits, "V=\\frac{48}{2}"}, {"V=24{4<=V<=48}", "V=24"}, {"V=2^{4}{4<=V<=48}", "V=2^{4}"}, {"V=2^4{4<=V<=48}", "V=2^4"}, {"V_{in}=2^{4}\\left\\{4\\le V_{in}\\le 48\\right\\}", "V_{in}=2^{4}"}};
        for (const auto& [text, before] : cases) {
            Graph h;
            h.expressions.emplace_back();
            Expression& e = h.expressions[0];
            e.text = text;
            h.analyze();
            const bool was = e.kind == Kind::Slider && e.limited;
            if (!was) { e.kind = Kind::Slider; e.limited = true; e.name = "V"; e.sliderMin = 4; e.sliderMax = 48; }        // as when it was already wrong
            const std::string own = text.compare(0, 6, "V_{in}") == 0 ? "\\left\\{0\\le V_{in}\\le 50\\right\\}" : wanted;
            expect(h.setLimits(e, "0", "50", ""), "limits of " + text);
            expect(e.text == before + own, "text of the limits of " + text + ": " + e.text);
            h.analyze();
            expect(e.kind == Kind::Slider && e.limited && e.error.empty() && e.sliderMin == 0 && e.sliderMax == 50, "slider of " + text + ": " + e.error);
            h.setSlider(e, 12);
            h.analyze();
            expect(e.error.empty() && e.value.re == 12 && e.sliderMax == 50, "value of " + text + ": " + e.text);
        }
    }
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
    for (const char* t : {"\\frac{1}{ }", "\\sum_{n=}^{ }", "\\sqrt{ }", "x^{ }", "\\frac{1}", "[1,2"}) rejected(t);

    for (const char* t : {"sum", "sum(n)", "sum_(n=1)", "sum_(n=1)^3", "sum_(2=1)^3 n", "sum_1^3 n", "int_0^1 t^2", "int_0^1", "stem", "sum(n=1,3,n", "sum_(e=1)^3 e", "sum_(n=\xE2\x88\x9E)"})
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
    kind({"z = sum_(n=1)^50000 sin(n x y)/n"}, Kind::Surface, true); kind({"sum_(n=1)^2000 sin(n x + y + z)/n = 0"}, Kind::Error, true);
    {   // The period of a sum until floor(x/T) is not an integer, and the limit N of another sum is
        Graph g;
        for (const char* t : {"T = 0.5", "y = sum_(n=0)^(floor(x/T)) e^(-(x - n T))", "N = 3", "y = sum_(n=1)^N x^n"}) g.add(t);
        g.analyze(); g.wait();
        expect(!g.expressions[0].integer && g.expressions[2].integer, "which sliders are integers");
    }
    // Sums that are geometric series: the formula against the terms one by one
    {
        const std::vector<std::vector<std::string>> all = {
            {"y = sum_(n=0)^400 {x > n T: e^(-3(x - n T)) cos(20(x - n T)), 0}", "T = 0.02"}, {"y = sum_(n=0)^(floor(x/T)) e^(-3(x - n T)) sin(20(x - n T))", "T = 0.02"},
            {"y = sum_(n=0)^400 (step(x - n T) - step(x - (n + D) T))", "T = 0.02", "D = 0.3"}, {"y = sum_(n=0)^300 0.99^n cos(n x)"}, {"y = sum_(n=0)^300 (-0.98)^n e^(x n/100)"},
            {"y = sum_(n=1)^200 cos(n x)"}, {"y = sum_(n=1)^200 sin(n x)^2"}, {"y = sum_(n=5)^100 cos(n x/9) sin(x + n/3)"}, {"y = sum_(n=0)^200 sinh(n x/100)"},
            {"y = sum_(n=0)^200 {3 < n <= 100 x: cos(n/7), 0}"}, {"y = sum_(n=0)^200 {n > 100 x: e^(-n/20), 2}"}, {"y = sum_(n=0)^50 h(x - n/10)", "h(t) = {t >= 0: e^(-t), 0}"}, {"y = sum_(n=0)^99 (e^(-n x) + cos(n))^2"}};
        for (const auto& lines : all) {
            double worst = 0, size = 1;
            Graph a, b;
            b.options.formulas = false;
            for (const std::string& l : lines) { a.add(l); b.add(l); }
            a.analyze(); a.wait(); b.analyze(); b.wait();
            if (!a.expressions[0].function || !b.expressions[0].function) { expect(false, lines[0] + ": " + a.expressions[0].error); continue; }
            const NodePtr closed = withoutSeries(b.expressions[0].function, b.constants, b.functions);
            expect(closed != b.expressions[0].function && !a.expressions[0].slow, "a formula for " + lines[0]);
            for (double x = -0.4031; x < 3.2; x += 0.0317) {
                Values v = b.constants; v["x"] = x;
                Values w = a.constants; w["x"] = x;
                const double one = evaluate(b.expressions[0].function, v, b.functions);
                size = std::max(size, std::fabs(one));
                for (const double other : {evaluate(closed, v, b.functions), evaluate(a.expressions[0].function, w, a.functions)}) worst = std::max(worst, std::isfinite(other - one) ? std::fabs(other - one) : 1e9);
            }
            expect(worst < 1e-10 * size, "the formula of " + lines[0] + ", error " + std::to_string(worst));
        }
        for (const char* t : {"y = sum_(n=1)^300 cos(n x)/n", "y = sum_(n=1)^300 cos(n^2 x)", "y = sum_(n=1)^300 {sin(n) > 0: x, 0}"}) {
            Graph g; g.add(t); g.analyze(); g.wait();
            expect(withoutSeries(g.expressions[0].function, {}, g.functions) == g.expressions[0].function, std::string("no geometric series in ") + t);
        }
        // The transform of pulses, and three ways to write the answer of a filter
        const auto at = [](std::vector<std::string> lines, double x) {
            Graph g;
            for (const char* t : {"V = 24", "D = 0.3", "T = 0.05", "L = 0.1", "C = 0.1", "R = 4", "M = 0.5", "u(t) = {mod(t, T) < D T: V, 0}", "H(s) = 1/(L C s^2 + L/R s + 1)", "K(s) = (R + M s)/(L s (1 + (R + M s) C s) + R + M s)"}) g.add(t);
            for (const std::string& l : lines) g.add(l);
            g.analyze(); g.wait();
            Values v = g.constants; v["x"] = x;
            const Expression& e = g.expressions.back();
            return e.function && !e.slow ? evaluate(e.function, v, g.functions) : std::nan("");
        };
        for (const double x : {0.013, 0.31, 1.234, 40.001}) {
            const double one = at({"y = invlaplace(H(s) laplace(u(t)))"}, x), two = at({"y = invlaplace(V H(s) (1 - e^(-D T s))/(s (1 - e^(-T s))))"}, x),
                         three = at({"y = int_0^x u(q) e^(-(x - q)/(2 R C)) sin(w (x - q))/(w L C) dq", "w = sqrt(1/(L C) - 1/(2 R C)^2)", "y = int_0^x u(q) e^(-(x - q)/(2 R C)) sin(w (x - q))/(w L C) dq"}, x);
            expect(std::fabs(one - two) < 1e-9 && std::fabs(three - two) < 1e-9, "answers to pulses at " + std::to_string(x) + ": " + std::to_string(one) + " " + std::to_string(two) + " " + std::to_string(three));
        }
        expect(std::fabs(at({"y = invlaplace(K(s) laplace(u(t)))"}, 200.0) - 24 * 0.3) < 0.2, "a load of order 3 goes to D V");
    }
    kind({"sum_(n=1)^2000 sin(n x + y + z) = 0"}, Kind::Implicit3D, true);       // a geometric series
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
static void testInverseHyperbolic() {
    equal("asinh(2)", std::asinh(2.0)); equal("acosh(3)", std::acosh(3.0)); equal("atanh(0.5)", std::atanh(0.5));
    equal("arcsinh(-2)", std::asinh(-2.0)); equal("arccosh(1)", 0); equal("arctanh(-0.3)", std::atanh(-0.3));
    near("acosh(0.5)", Value(0, std::acos(0.5))); near("asinh(sinh(1.2))", 1.2); near("tanh(atanh(0.7))", 0.7);
    kind({"y = acosh(x)"}, Kind::CurveY); kind({"y = asinh(x)"}, Kind::CurveY); kind({"y = atanh(x)"}, Kind::CurveY);
    for (const auto& [f, slope] : {std::pair{"asinh", 1 / std::sqrt(5.0)}, std::pair{"acosh", 1 / std::sqrt(3.0)}}) {
        const Expression e = line({std::string("g'(2)"), std::string("g(x) = ") + f + "(x)"});
        expect(std::fabs(e.value.re - slope) < 1e-9, std::string("derivative of ") + f + " " + std::to_string(e.value.re) + e.error);
    }
}

// The fast method for sums of waves, against the terms one by one
static void sameWaves(std::vector<std::string> texts, double tolerance = 1e-9) {
    Graph g;
    for (const std::string& t : texts) g.add(t);
    g.analyze(); g.wait();
    const Expression& e = g.expressions[0];
    std::vector<double> x, v;
    for (int i = 0; i < 61; i++) x.push_back(-7.3 + 0.2437 * i);
    v.resize(x.size());
    const double* input = x.data();
    if (!e.function) { expect(false, texts[0] + ": " + e.error); return; }
    const auto f = LongFunction::build(e.function, g.constants, g.functions, {"x"}, -1);
    f->run(&input, x.size(), v.data());
    double worst = 0;
    bool same = true;
    for (size_t i = 0; i < x.size(); i++) {
        Values all = g.constants;
        all["x"] = x[i];
        double w = NAN;
        try { w = evaluate(e.function, all, g.functions); } catch (const ExpressionError&) {}
        if (std::isfinite(w) != std::isfinite(v[i])) { same = false; std::cout << "  x = " << x[i] << ": " << v[i] << " and " << w << std::endl; break; }
        if (std::isfinite(w)) worst = std::max(worst, std::fabs(v[i] - w) / (1 + std::fabs(w)));
    }
    expect(same && worst < tolerance, texts[0] + ": different by " + std::to_string(worst * 1e9) + "e-9");
}

static void testWaves() {
    sameWaves({"y = sum_(n=1)^700 cos(n x)/n^2"});                      sameWaves({"y = sum_(n=1)^300 sin((2n-1) x)/(2n-1)"});
    sameWaves({"y = 3 + sum_(n=1)^40 (cos(n x + 1/n) - 2 sin(n w x))/n", "w = 0.7"});
    sameWaves({"y = |sum_(n=-200)^200 e^(j n x)/(n^2 + j)|"});          sameWaves({"y = real(sum_(n=1)^90 e^(j n x - n/9))"});
    sameWaves({"y = sum_(n=1)^150 e^(-n/10) cos(n x) sin(2n x)"});      sameWaves({"y = sum_(n=0)^80 e^(-n x^2) cos(n x)"});
    sameWaves({"y = sum_(n=1)^60 x cos(n x)^2/n"});                     sameWaves({"y = sum_(n=1)^100 cos(n^2 x)/n^2"});
    sameWaves({"y = sum_(n=1)^120 {mod(n,2)=1: 1/n, 0} sin(n x)"});     sameWaves({"y = sum_(n=1)^200 1/n sin(n x) {x>1}"});
    sameWaves({"y = sum_(n=1)^50 sin(n floor(x))"});                    sameWaves({"y = sqrt(x) + sum_(n=1)^64 cos(n x)/n"});
    sameWaves({"y = sum_(n=1)^30 sum_(k=1)^30 sin(n x) cos(k x)/(n k)"}); sameWaves({"y = sum_(n=1)^250 |a(n)| cos(n x + arg(a(n)))", "a(n) = (1 - e^(j n))/(j n)"});
    sameWaves({"y = sum_(n=1)^95 e^(n x)/n!"});                         sameWaves({"y = sum_(n=1)^95 e^(n (x + 3j x))/n!"});      // the powers are too large for the fast method
    sameWaves({"y = sum_(n=1)^3000 cos(n 1000x)/n"}, 1e-7);             sameWaves({"y = sum_(n=1)^50 cos(2pi n x/T)/n", "T = 3"});
    // The absolute error of a series, only in one part: the other points have no value, and trying them again took seconds
    const std::vector<std::string> texts = {"y = |f(x) - g(x)|{-3<x<3}", "g(x) = 5/6 + sum_(n=1)^1000 2|a(n)| cos(n w x + arg(a(n)))", "a(n) = 1/12 int_-3^3 f(t) e^(-j n w t) dt", "w = pi/6",
                                            "f(x) = r(x+3) + r(x+1) - 4r(x) + r(x-1) + r(x-3)", "r(t) = int_0^t step(x) dx"};
    std::vector<double> x;
    for (int i = 0; i < 4000; i++) x.push_back(-10 + 0.005 * i);
    longValues(texts, {0});
    const Expression e = line(texts);
    expect(e.kind == Kind::CurveY && e.slow, "error of a series " + e.error);
    if (!e.slow) return;
    std::vector<double> v(x.size());
    const double* input = x.data();
    e.slow->run(&input, x.size(), v.data());                            // the coefficients
    const auto start = std::chrono::steady_clock::now();
    e.slow->run(&input, x.size(), v.data());
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    bool good = true;
    for (size_t i = 0; i < x.size(); i++) if (std::fabs(std::fabs(x[i]) - 3) > 1e-9) good = good && (std::fabs(x[i]) < 3 ? v[i] >= 0 && v[i] < 0.01 : std::isnan(v[i]));
    expect(good, "the series is near the function, and has no value outside");
    expect(seconds < 0.2, "4000 points of the error in " + std::to_string(seconds) + " s");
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
    near("|sum_(n=1)^3 -n|", 6); near("|sum_(n=1)^2 |n-5|/2|+1", 4.5); near("2|sum_(n=1)^2 e^(j n pi) n|", 2); near("|prod_(n=1)^3 -n|N", 24);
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

// The answers of the symbolic part, as they are shown, without \\left and \\right
static std::string solution(std::vector<std::string> texts) {
    std::string s = line(texts, false, texts.size() - 1).solution;
    for (const std::string r : {"\\left", "\\right"}) for (size_t p; (p = s.find(r)) != std::string::npos;) s.erase(p, r.size());
    return s;
}
static void solved(std::vector<std::string> texts, const std::string& expected) {
    const std::string s = solution(texts);
    expect(s == expected, texts.back() + " gives " + s + " and not " + expected);
}

static void testSymbolic() {
    solved({"d/dx x^3"}, "3x^{2}");
    solved({"\\frac{d}{dx}x^{3}"}, "3x^{2}");
    solved({"\\frac{d^{2}}{dx^{2}}\\sin(2x)"}, "-4\\sin(2x)");
    solved({"f(x) = x^2 sin(x)", "f'(x)"}, "x^{2}\\cos(x)+2x\\sin(x)");
    solved({"f(x) = x^4", "f''(3)"}, "108");
    solved({"y = d/dx ln|x|"}, "\\frac{1}{x}");
    solved({"int x dx"}, "\\frac{x^{2}}{2}+C");
    solved({"\\int_{ }^{ }x dx"}, "\\frac{x^{2}}{2}+C");
    solved({"int_0^t x dx"}, "\\frac{t^{2}}{2}");          // t does not need a value
    solved({"int_0^1 x^2 dx"}, "\\frac{1}{3}");
    solved({"int_0^(2pi) 1/(2+cos(x)) dx"}, "\\frac{2\\sqrt{3}\\pi}{3}");
    solved({"d/dx int_0^(x^2) e^(-t^2) dt"}, "2xe^{-x^{4}}");
    solved({"sum_(n=1)^N 1/pi int_-pi^pi t sin(n t) dt sin(n x)"}, "-2\\sum_{n=1}^{N}\\frac{(-1)^{n}\\sin(nx)}{n}");
    // The formula depends on the sign of a, and the slider can change it
    solved({"a = 4", "int 1/(x^2+a) dx"}, "\\frac{\\arctan(\\frac{x}{\\sqrt{a}})}{\\sqrt{a}}+C");
    solved({"a = -4", "int 1/(x^2+a) dx"}, "\\frac{\\ln|\\frac{x-\\sqrt{-a}}{x+\\sqrt{-a}}|}{2\\sqrt{-a}}+C");
    Graph g;
    for (const char* t : {"a = 4", "int 1/(x^2+a) dx"}) g.add(t);
    g.analyze();
    const std::string first = g.expressions[1].solution;
    g.setSlider(g.expressions[0], 5); g.analyze();
    expect(g.expressions[1].solution == first, "the formula is the same for a = 5");
    g.setSlider(g.expressions[0], -5); g.analyze();
    expect(g.expressions[1].solution != first && !g.expressions[1].solution.empty(), "the formula changes for a = -5");
    const std::vector<std::string> series = {"c(n) = 1/(2pi) int_-pi^pi sign(sin(t)) e^(-j n t) dt", "N = 5", "g(x) = sum_(n=-N)^N c(n) e^(j n x)"};
    expect(!line(series).solution.empty() && line(series, false, 2).solution.empty(), "a sum with the term 1/0 has no formula");
    expect(!solution({"sum_(n=1)^9 int_0^pi sin(n t) dt"}).empty(), "a sum without that term does");
    // Without a formula. The value of the ones with limits is still there
    for (const char* t : {"int_0^1 x^x dx", "int_0^1 sin(t^2) dt"}) expect(line({t}).unsolved && line({t}).kind == Kind::Constant && solution({t}).empty(), std::string(t) + " has no formula");
    for (const char* t : {"int x^x dx", "int e^(e^(e^x)) dx", "int |sin(x)| dx"}) expect(line({t}).kind == Kind::Error, std::string(t) + " has no antiderivative");
    for (const char* t : {"int e^(e^x) dx", "int e^(x + e^x) dx", "int e^(e^(2x)) dx", "int_0^1 e^(e^x) dx"}) expect(!solution({t}).empty(), std::string(t) + " has a formula");
    expect(solution({"int_0^1 1/x dx"}).empty() && solution({"int_-1^1 1/x^2 dx"}).empty(), "integrals that do not converge");
    for (const char* t : {"d/dx x^2", "int x dx", "y = int sin(x) dx", "x = d/dy y^2"}) expect(line({t}).kind == Kind::CurveY || line({t}).kind == Kind::CurveX, std::string(t) + " is drawn");
    kind({"f(x) = int cos(x) dx", "f(2) + 1"}, Kind::Constant, false, 1);
    expect(std::fabs(line({"f(x) = int cos(x) dx", "f(2) + 1"}, false, 1).value.re - std::sin(2) - 1) < 1e-12, "a function that is an integral");
    rejected("int_0 x dx"); rejected("int_0^{ } x dx"); kind({"f(x) = x^2", "f'"}, Kind::Error, false, 1); rejected("d/dx");

    // The derivative of each answer must be the function, in places that the program did not use
    const std::vector<std::string> list = {"x^3-2x", "1/(x^3+1)", "1/(x^4+1)", "(x+1)/(x^2-5x+6)", "x^4/(x^2-1)^2", "sin(x)^4", "tan(x)^3", "sec(x)^3", "x^2 e^x", "e^x sin(2x)", "e^(-x^2)",
        "ln(x)^2", "x arctan(x)", "arcsin(x)", "sqrt(1-x^2)", "sqrt(x^2+2x+5)", "1/(x sqrt(x^2+1))", "x sqrt(x+1)", "1/(2+cos(x))", "1/(1+e^x)", "sin(ln(x))", "sqrt(tan(x))", "x^5 e^(2x)", "x cos(x)^2",
        "ln(x+sqrt(x^2+1))", "e^x (1/x+ln(x))", "sin(x)/x", "x^2 sqrt(4-x^2)", "1/(5+4sin(x))", "|x-1|", "x 2^x", "1/(x^6-1)", "e^(sqrt(x))", "sinh(x)^2", "(2x+3)/(x^2+2x+5)^2"};
    for (const std::string& t : list) {
        const Expression e = line({"int " + t + " dx"});
        expect(!e.solution.empty() && e.function, "an antiderivative for " + t);
        if (!e.function) continue;
        int good = 0;
        for (const double x : {-2.31, -0.77, 0.219, 0.63, 0.911, 1.37, 2.77, 5.1}) {
            const double h = 1e-4, f = value(t, x), F = (8 * (evaluate(e.function, {{"x", x + h}}, {}) - evaluate(e.function, {{"x", x - h}}, {})) - evaluate(e.function, {{"x", x + 2 * h}}, {}) + evaluate(e.function, {{"x", x - 2 * h}}, {})) / (12 * h);
            if (!std::isfinite(f) || !std::isfinite(F)) continue;
            good++;
            expect(std::fabs(F - f) < 1e-5 * (1 + std::fabs(f)), "the integral of " + t + " at " + std::to_string(x));
        }
        expect(good >= 2, "places to check the integral of " + t);
    }
    // The formula that is shown can be written again, and it has the same value
    for (const std::string& t : list) {
        std::string s = line({"int " + t + " dx"}).solution;
        s = s.substr(0, s.size() - 2);
        const Expression e = line({"int " + t + " dx"}), again = line({s});
        if (!again.function || !e.function) { expect(false, "the formula of " + t + " can be read: " + s); continue; }
        for (const double x : {0.31, 0.77, 1.9, 3.3}) {
            const double a = evaluate(again.function, {{"x", x}}, {}), b = evaluate(e.function, {{"x", x}}, {});
            if (std::isfinite(b)) expect(std::fabs(a - b) < 1e-9 * (1 + std::fabs(b)), "the formula of " + t + " is " + s);
        }
    }
    for (const auto& [t, v] : std::vector<std::pair<const char*, double>>{{"Si(1)", 0.946083070367183}, {"Si(-10)", -1.65834759421887}, {"Ci(1)", 0.337403922900968}, {"Ci(10)", -0.0454564330044554}, {"Ei(1)", 1.89511781635594}, {"Ei(-2)", -0.0489005107080611}, {"Ei(50)", 1.05856368971317e20}, {"erfi(1)", 1.65042575879754}})
        near(t, v, 1e-12 * std::fabs(v) + 1e-14);
}

static void near3(const std::string& text, glm::vec3 expected) {
    const Expression e = line({text});
    const glm::vec3 c = e.tint.value_or(glm::vec3(-1)) * 255.0f;
    char got[120];
    std::snprintf(got, sizeof got, " is %.0f %.0f %.0f %s", c.r, c.g, c.b, e.error.c_str());
    expect(e.kind == Kind::Color && glm::length(c - expected) < 1.8f, text + got);
}

static void testDashes() {
    // x^2 + y^2 = 30^2 in a grid: one closed line, with a whole number of dashes
    const int n = 41;
    auto grid = [&](auto f) { std::vector<float> v; for (int y = 0; y < n; y++) for (int x = 0; x < n; x++) v.push_back((float)f(2.0 * x - 40, 2.0 * y - 40)); return v; };
    const std::vector<Line> circle = followEquation(grid([](double x, double y) { return x * x + y * y - 900; }), n, n, 2);
    expect(circle.size() == 1 && circle[0].front() == circle[0].back(), "a circle is one closed line");
    std::vector<DashAnchor> anchors;
    const auto pieces = dashes(circle, 10, anchors, {0, 0}, {1, 1}, {80, 80});
    float length = 0;
    for (const DashPiece& p : pieces) length += glm::length(p.b - p.a);
    expect(std::fabs(length - 188.5f) < 1, "length of the circle");
    const float turns = length / pieces[0].period;
    expect(std::fabs(turns - std::round(turns)) < 1e-3f, "whole number of dashes");
    expect(followEquation(grid([](double x, double y) { return 1 / (x - y / 3 - 0.3); }), n, n, 2).empty(), "a pole is not a line");
    expect(followEquation(grid([](double x, double y) { return x * y + 1e-3; }), n, n, 2).size() == 2, "the two parts of a hyperbola");
    expect(followEquation(grid([](double x, double) { return std::sqrt(x) - 3; }), n, n, 2).size() == 1, "undefined values");

    // A curve with a jump, and the same dashes after moving the graph
    std::vector<float> samples;
    for (int i = 0; i < 200; i++) { samples.push_back(i < 100 ? 0.0f : 1.0f); samples.push_back(i == 99 ? 1.0f : 0.0f); }
    expect(followCurve(samples, 0, 1, 50, 20, false, {200, 100}).size() == 2, "a jump cuts the line");
    Line a;
    for (int x = 0; x <= 200; x++) a.push_back({x, 50});
    std::vector<DashAnchor> kept;
    const auto phaseAt = [](const std::vector<DashPiece>& p, float x) { return std::fmod(p[0].phase + x - p[0].a.x, p[0].period); };
    const float first = phaseAt(dashes({a}, 12, kept, {0, 0}, {0.1, 0.1}, {200, 100}), 80);
    float moved = 0;
    for (int i = 1; i <= 30; i++) moved = phaseAt(dashes({a}, 12, kept, {0.7 * i, 0}, {0.1, 0.1}, {200, 100}), 80 - 7.0f * i + 12 * 100);   // the same point of the graph
    expect(std::min(std::fabs(first - moved), 12 - std::fabs(first - moved)) < 0.05f, "the dashes move with the graph");
}

static void testColors() {
    {   // a color and a derivative in the same list
        Graph g;
        g.add("D = rgb(255, 128, 0)"); g.add("y = d/dx sin(x^2)");
        g.analyze();
        expect(g.expressions[0].kind == Kind::Color && g.expressions[1].kind == Kind::CurveY && !g.expressions[1].solution.empty(), "a color next to a derivative");
    }
    near3("C = rgb(86, 101, 179)", {86, 101, 179});
    near3("C_1 = hsv(0, 1, 1)", {255, 0, 0}); near3("C = hsv(120, 1, 1)", {0, 255, 0}); near3("C = hsv(210, 0.5, 0.8)", {102, 153, 204});
    near3("C = oklab(1, 0, 0)", {255, 255, 255}); near3("C = oklab(0.627955, 0.224863, 0.125846)", {255, 0, 0});
    near3("C = oklch(0.627955, 0.257683, 29.2339)", {255, 0, 0}); near3("C = okhsv(29.2339, 1, 1)", {255, 0, 0}); near3("C = okhsv(142.4953, 1, 1)", {0, 255, 0}); near3("C = okhsv(0, 0, 1)", {255, 255, 255});
    kind({"rgb(1,2,3)"}, Kind::Error); kind({"C = rgb(1,2)"}, Kind::Error); kind({"C = rgb(1,2,3)", "y = C x"}, Kind::Error, false, 1); kind({"C = rgb(1,2,3) + 1"}, Kind::Error);
    const Expression map = line({"a = 2", "C = hsv(40 a x, 1, 1)"}, false, 1);
    expect(map.kind == Kind::Color && map.shades.size() == 16 && !map.paint.empty() && map.uniforms.count("a"), "a color that changes with x");

    // Styles, and the file with all of them
    Graph g;
    for (const char* t : {"C = hsv(40 x, 1, 1)", "w = 3", "y = x", "y < x", "y <= x", "a = 2"}) g.add(t);
    Style& s = g.expressions[2].style;
    s.colorName = "C"; s.width = "w + 1"; s.opacity = "0.5"; s.dash = Style::Dotted; s.lines = false;
    g.expressions[3].style.custom = 0x102030; g.expressions[3].visible = false;
    Expression& a = g.expressions[5];
    a.animation = Animation::Repeat; a.speed = 2.5; a.sliderMin = -1.0 / 3; a.step = 0.1;
    for (int i = 0; i < 2; i++) {
        g.analyze();
        const Expression& e = g.expressions[2];
        expect(e.lineWidth == 4 && e.opacity == 0.5f && !e.paint.empty() && e.uniforms.empty() && dashOf(e) == Style::Dotted && !e.style.lines, "a style with names");
        expect(dashOf(g.expressions[3]) == Style::Dashed && dashOf(g.expressions[4]) == Style::Solid, "the border of < and <=");
        expect(toHex(*g.expressions[3].tint) == 0x102030 && !g.expressions[3].visible, "a color without a name");
        const Expression& b = g.expressions[5];
        expect(b.animation == Animation::Repeat && b.speed == 2.5 && b.sliderMin == -1.0 / 3 && b.sliderMax == 10 && b.step == 0.1 && b.text == "a = 2", "the properties of a slider");
        expect(g.save("test_styles.txt") && g.load("test_styles.txt") && g.expressions.size() == 6, "the file is read again");
    }
    { std::ofstream file("test_styles.txt"); file << "OpenGLGrapher 2\n2D\n3 0 -5 5 0.5 a = 1\n"; }
    expect(g.load("test_styles.txt") && g.expressions[0].color == 3 && !g.expressions[0].visible && g.expressions[0].step == 0.5 && g.expressions[0].text == "a = 1", "the files of the previous version");
    std::remove("test_styles.txt");

    // Animations
    const auto animated = [&](Animation mode, double seconds) {
        Graph h; h.add("a = 9"); h.analyze(); h.sweepTime = 10;
        h.expressions[0].animation = mode; h.play(h.expressions[0], true);
        for (double t = 0; t < seconds - 1e-9; t += 0.05) { h.animate(0.05); h.analyze(); }
        return h.expressions[0].value.re;
    };
    expect(std::fabs(animated(Animation::Bounce, 1) - 9) < 0.21, "back and forth");
    expect(std::fabs(animated(Animation::Repeat, 1) + 9) < 0.21, "repeat");
    expect(animated(Animation::Once, 1) == 10, "once");
    expect(std::fabs(animated(Animation::Forever, 2) - 13) < 0.21, "without end");
    g.expressions.clear();
    for (const char* t : {"1", "2", "3", "4"}) g.add(t);
    const auto order = [&] { std::string r; for (const Expression& e : g.expressions) r += e.text; return r; };
    g.move(0, 2); expect(order() == "2314", "move down"); g.move(3, 0); expect(order() == "4231", "move up");
}

// Points, curves and surfaces with parameters, and polar, cylindrical and spherical coordinates
static void testShapes() {
    using System = Shape::System;
    const double PI = 3.14159265358979323846;
    const auto at = [](const std::vector<std::string>& texts, std::vector<double> parameters, glm::dvec3 expected, bool is3D = false) {
        const Expression e = line(texts, is3D);
        if (!e.shape || e.shape->parameters.size() != parameters.size()) { expect(false, texts[0] + " is not a shape: " + e.error); return; }
        std::vector<const double*> values;
        for (const double& p : parameters) values.push_back(&p);
        const glm::dvec3 p = e.shape->run(values.data(), 1)[0];
        expect(glm::length(p - expected) < 1e-9, texts[0] + " is at " + std::to_string(p.x) + ", " + std::to_string(p.y) + ", " + std::to_string(p.z));
    };
    const auto limits = [](const std::vector<std::string>& texts, double low, double high, bool is3D = false, size_t which = 0) {
        const Expression e = line(texts, is3D);
        expect(e.shape && e.shape->parameters.size() > which && std::fabs(e.shape->parameters[which].low - low) < 1e-9 && std::fabs(e.shape->parameters[which].high - high) < 1e-9, "limits of " + texts[0] + ": " + e.error);
    };
    // What each line is
    kind({"(1, 2)"}, Kind::Point);                      kind({"p = (a, 2)", "a = 1"}, Kind::Point);
    kind({"(cos(t), sin(t))"}, Kind::Curve);            kind({"f(t) = (t, t^2)"}, Kind::Curve);
    kind({"r = 1 + cos(theta)"}, Kind::Curve);          kind({"rho = phi"}, Kind::Curve);         kind({"theta = r"}, Kind::Curve);
    kind({"r = 2"}, Kind::Curve);                       kind({"r = 2", "y = r x"}, Kind::Slider);
    kind({"r = 1 + cos(theta)", "theta = 2"}, Kind::Curve);
    expect(line({"r = 1 + cos(theta)", "theta = 2"}).shape->parts.size() == 2, "a circle, because theta is a number");
    kind({"r = 1", "r = 2"}, Kind::Curve, false, 1);    kind({"r = 1", "r = 2", "y = r"}, Kind::Error, false, 1);
    kind({"r < 2 + sin(theta)"}, Kind::Implicit);       kind({"r^2 = 9cos(2theta)"}, Kind::Implicit);    kind({"r = x"}, Kind::Implicit);
    kind({"(t, t)", "t = 3"}, Kind::Point);             kind({"(1, 2, 3)"}, Kind::Error);         kind({"(x, 2)"}, Kind::Field);
    kind({"r = theta z"}, Kind::Error);                 kind({"y = p", "p = (1, 2)"}, Kind::Error);
    kind({"y = A sin(x + phi)", "A = 1"}, Kind::Error); expect(line({"y = sin(x + phi)"}).missing.size() == 1, "phi is a missing number");
    kind({"y = r x"}, Kind::Error);                     kind({"(a cos(t), t)"}, Kind::Error);     expect(line({"(a cos(t), t)"}).missing == std::vector<std::string>{"a"}, "only a is missing");
    kind({"f(t) = t^2"}, Kind::CurveY);                 kind({"F(omega) = sin(omega)/omega"}, Kind::CurveY);   kind({"c(n) = 1/n"}, Kind::Definition);
    kind({"(1, 2, 3)"}, Kind::Point, true);             kind({"(1, 2)"}, Kind::Point, true);      kind({"(cos(t), sin(t), t)"}, Kind::Curve, true);
    kind({"(u, v, u v)"}, Kind::Patch, true);           kind({"rho = 2"}, Kind::Patch, true);     kind({"r = 1 + z/3"}, Kind::Patch, true);
    kind({"z = r cos(theta)"}, Kind::Patch, true);      kind({"f(r, theta) = r"}, Kind::Patch, true);   kind({"B(rho, z) = rho z"}, Kind::Surface, true);
    kind({"r^2 + z^2 = 4"}, Kind::Implicit3D, true);    kind({"rho = r + 1"}, Kind::Implicit3D, true);  kind({"rho < 2"}, Kind::Implicit3D, true);
    kind({"(t u, v, 1)"}, Kind::Error, true);
    expect(line({"rho = 2"}, true).shape->system == System::Spherical && line({"r = 2"}, true).shape->system == System::Cylindrical, "sphere and cylinder");
    expect(line({"r = sin(theta) cos(phi)"}, true).shape->system == System::Physics, "theta from the z axis");
    // Where their points are
    at({"(1, -2)"}, {}, {1, -2, 0});
    at({"(cos(t), a t)", "a = 2"}, {PI / 3}, {0.5, 2 * PI / 3, 0});
    at({"r = 2 + theta"}, {PI / 2}, {0, 2 + PI / 2, 0});
    at({"r = -1"}, {0}, {-1, 0, 0});
    at({"theta = r"}, {PI}, {-PI, 0, 0});
    at({"r = 1 + z"}, {PI / 2, 2}, {0, 3, 2}, true);
    at({"z = r theta"}, {2, PI}, {-2, 0, 2 * PI}, true);
    at({"rho = 2"}, {PI / 2, PI / 2}, {0, 2, 0}, true);
    at({"rho = 2"}, {0, 0}, {0, 0, 2}, true);
    at({"r = 2 + 0 theta phi"}, {PI / 2, 0}, {2, 0, 0}, true);
    at({"phi = rho"}, {PI / 2, 0}, {PI / 2, 0, 0}, true);
    at({"(u, v, u v)"}, {2, 3}, {2, 3, 6}, true);
    at({"(v, u, 1)"}, {2, 3}, {3, 2, 1}, true);
    at({"(t, int_0^t x^2 dx)"}, {3}, {3, 9, 0});
    // Limits: from the period, from the conditions, or written under the line
    limits({"(cos(t), sin(t))"}, 0, 2 * PI);            limits({"(cos(3t), sin(3t))"}, 0, 2 * PI / 3);   limits({"(t, t^2)"}, 0, 1);
    limits({"r = cos(theta/3)"}, 0, 6 * PI);            limits({"r = theta"}, 0, 12 * PI);               limits({"r = 2 {0 < theta < pi}"}, 0, PI);
    limits({"(t, t^2) {-a <= t <= 2}", "a = 3"}, -3, 2);                                                 limits({"rho = 2"}, 0, PI, true, 1);
    limits({"r = 1"}, 0, 2 * PI, true);                 limits({"(cos(t), sin(t), t)"}, 0, 2 * PI, true);
    Graph g;
    g.add("(t, t^2)"); g.expressions[0].domain["t"] = {"-a", "2 pi"}; g.add("a = 1"); g.add("(3, a)"); g.add("p=\\left(1.5,2\\right)"); g.analyze();
    const auto& e = g.expressions[0];
    expect(e.shape && e.shape->parameters[0].low == -1 && std::fabs(e.shape->parameters[0].high - 2 * PI) < 1e-12, "limits with formulas");
    expect(g.save("test_shapes.txt"), "save shapes");
    Graph h;
    expect(h.load("test_shapes.txt") && h.expressions[0].domain["t"] == std::make_pair(std::string("-a"), std::string("2pi")), "load the limits");
    std::remove("test_shapes.txt");
    g.moveTo(g.expressions[2], {4.123, 2.5}, {0.01, 0.01}); g.moveTo(g.expressions[3], {-1, 0.256}, {0.01, 0.01}); g.analyze();
    expect(g.expressions[2].text == "(4.12,a)" || g.expressions[2].text == "(4.12, a)", g.expressions[2].text);
    expect(g.constants["a"].re == 2.5, "the slider of a point moves");
    expect(g.expressions[3].text == "p=\\left(-1,0.26\\right)", g.expressions[3].text);
    g.expressions[0].domain["t"] = {"2", "1"}; g.analyze();
    expect(g.expressions[0].kind == Kind::Error && g.expressions[0].shape, "wrong limits can be corrected");
    // Limits of a wire, also when they are half written
    for (const bool magnetic : {false, true}) for (const auto& [text, high] : std::vector<std::pair<std::string, double>>{{"4pi", 4 * PI}, {"4 pi", 4 * PI}, {"4\\pi", 4 * PI}, {"4\xCF\x80", 4 * PI}, {"4*pi", 4 * PI}, {"4PI", NAN}, {"pi4", 4 * PI}, {"4p", NAN}, {"4j", NAN}, {"4+", NAN}}) {
        Graph w;
        w.is3D = true; w.magnetic = magnetic;
        w.add("(cos(t), sin(t), 0.1t)"); w.add("A = 1"); w.expressions[0].domain["t"] = {"0", text}; w.analyze();
        const Expression& wire = w.expressions[0];
        expect(wire.shape && !wire.shape->parameters.empty(), "the limits stay on the screen with " + text);
        if (std::isnan(high)) expect(wire.kind == Kind::Error, text + " is not a limit");
        else expect(wire.kind == Kind::Curve && std::fabs(wire.shape->parameters[0].high - high) < 1e-12, "limit " + text + ": " + wire.error);
    }
    g.options.degrees = true; g.expressions[0].text = "r = 2"; g.analyze();
    expect(g.expressions[0].shape && g.expressions[0].shape->parameters[0].high == 360, "degrees");
    // Lines: near the curve, and cut in the jumps
    const Sight sight = {{-10, -10, -1}, {10, 10, 1}, {0.02, 0.02, 1}, 15};
    const auto follow = [&](const std::string& text) { return followShape(*line({text}).shape, sight); };
    const std::vector<Path> circle = follow("(5cos(t), 5sin(t))");
    expect(circle.size() == 1, "a circle is one line");
    double worst = 0;
    for (size_t i = 1; i < circle[0].size(); i++) worst = std::max(worst, std::fabs(glm::length(0.5 * (circle[0][i] + circle[0][i - 1])) - 5));
    expect(worst < 0.25 * 0.02, "the circle is smooth: " + std::to_string(worst));
    expect(follow("(t, floor(t)) {-3.5 < t < 3.5}").size() == 8, "the steps of floor");
    const std::vector<Path> root = follow("(t, sqrt(t - 1)) {0 < t < 4}");
    expect(root.size() == 1 && std::fabs(root[0][0].x - 1) < 1e-6, "sqrt starts at its place");
    expect(clipPaths(follow("(t, tan(t)) {-6 < t < 6}"), {-10, -10, -1}, {10, 10, 1}).size() == 5, "tan has 5 parts");
    const std::vector<Path> cut = clipPaths({{{-20, 0, 0}, {20, 0, 0}}, {{0, 20, 0}, {20, 20, 0}}}, {-10, -10, -1}, {10, 10, 1});
    expect(cut.size() == 1 && cut[0].front().x == -10 && cut[0].back().x == 10, "the part inside of a box");
    // Surfaces
    const Sight box = {glm::dvec3(-5), glm::dvec3(5), glm::dvec3(0.01), 5};
    const PatchMesh ball = meshOf(*line({"rho = 3"}, true).shape, box, 65);
    double area = 0, turned = 1;
    for (size_t i = 0; i + 2 < ball.indices.size(); i += 3) area += 0.5 * glm::length(glm::cross(ball.vertices[ball.indices[i + 1]].point - ball.vertices[ball.indices[i]].point, ball.vertices[ball.indices[i + 2]].point - ball.vertices[ball.indices[i]].point));
    for (const auto& v : ball.vertices) turned = std::min(turned, (double)std::fabs(glm::dot(v.normal, v.point) / 3));
    expect(std::fabs(area / (36 * PI) - 1) < 0.005, "area of a sphere " + std::to_string(area));
    expect(turned > 0.999, "the light of a sphere " + std::to_string(turned));
    const PatchMesh half = meshOf(*line({"rho = 3 {z > 0.5}"}, true).shape, box, 65);
    double lowest = 5;
    for (const unsigned int i : half.indices) lowest = std::min(lowest, (double)half.vertices[i].point.z);
    expect(std::fabs(lowest - 0.5) < 0.001, "a cut surface has a clean edge " + std::to_string(lowest));
}

// Integrals that appear in physics and engineering: their formulas agree with the numbers
static void testIntegrals() {
    MathOptions numbers; numbers.formulas = false;
    const std::vector<std::pair<const char*, double>> known = {
        {"int_-infty^infty e^(-x^2) dx", std::sqrt(3.14159265358979323846)}, {"int_0^infty sin(x)/x dx", 1.5707963267948966}, {"int_0^infty x^3/(e^x-1) dx", 6.493939402266829},
        {"int_0^infty e^(-2t) cos(3t) dt", 2.0 / 13}, {"int_-infty^infty 1/(1+x^2) dx", 3.14159265358979323846}, {"int_0^infty besselJ(0,x) e^(-x) dx", 0.7071067811865475},
        {"int_-1^1 legendre(3,x)^2 dx", 2.0 / 7}, {"int_-1^1 legendre(2,x) legendre(4,x) dx", 0}, {"int_0^(2pi) 1/(2+cos(t)) dt", 3.6275987284684357},
        {"int_0^pi cos(sin(t)) dt", 2.403939430634413}, {"int_0^(pi/2) 1/sqrt(1-0.25sin(t)^2) dt", 1.6857503548125961}};
    for (const auto& [text, expected] : known) { near(text, expected, 1e-8); near(text, expected, 1e-7, numbers); }
    near("legendre(4, 0.3)", 0.0729375); near("hermite(3, 2)", 40); near("laguerre(2, 1)", -0.5); near("chebyshev(5, 0.5)", 0.5);
    near("besselJ(0, 1)", 0.7651976865579666); near("besselJ(2, 5)", 0.04656511627775222); near("besselY(0, 1)", 0.08825696421567697);
    near("besselI(1, 1)", 0.565159103992485); near("besselK(0, 1)", 0.42102443824070834);
    near("sinc(0.5)", 0.6366197723675814); near("rect(0.2)", 1); near("rect(0.7)", 0); near("step(-1)", 0);
    // Fourier transforms, with their variable and a slider
    solved({"T = 2", "F(w) = int_-infty^infty rect(t/T) e^(-j w t) dt"}, "\\frac{2\\sin(\\frac{Tw}{2})}{w}");
    for (const char* text : {"int_-infty^infty e^(-a t^2) e^(-j x t) dt", "int_0^infty e^(-a t) e^(-j x t) dt", "int_-infty^infty e^(-a |t|) e^(-j x t) dt", "1/(2pi) int_-infty^infty 2a/(a^2+w^2) e^(j w x) dw",
                             "int_0^pi (a - x cos(t))/(x^2 + a^2 - 2 a x cos(t)) dt", "int_0^pi 1/sqrt(x^2 + a^2 + 1 - 2 a x cos(t)) dt", "int_0^pi cos(x sin(t)) dt"}) {
        Graph a, b;
        b.options.formulas = false;
        for (Graph* g : {&a, &b}) { g->add(std::string("f(x) = ") + text); g->add("a = 1.3"); g->add("f(0.7)"); g->analyze(); g->wait(); }
        const Value p = a.expressions[2].value, q = b.expressions[2].value;
        expect(std::hypot(p.re - q.re, p.im - q.im) < 1e-7 && std::isfinite(p.re), std::string(text) + ": " + std::to_string(p.re) + " and with numbers " + std::to_string(q.re));
    }
}

// Errors found with random formulas. The values come from another program
static void testOddities() {
    near("besselJ(-1.5,2.3)", -0.2399164463132565); near("besselY(-0.7,2.3)", 0.24466052422245932); near("besselI(-1.3,2.3)", 1.6948795613524);
    near("erf(1+2j)", {-0.5366435657785664, -5.0491437034470374}, 1e-12); near("erf(5+5j)", {0.9303796037430946, 0.03893619089512167}, 1e-12);
    near("erfcx(2-7j)", {0.02185339668743829, 0.07500963593542481}, 1e-12); near("erfi(1+j)", {0.19045346923783463, 1.3161512816979477}, 1e-12);
    near("arcsin(-10^6+1000j)", {-1.5697963271282294, 14.508658238523719}, 1e-12); near("arcsin(10^6-1000j)", {1.5697963271282294, -14.508658238523719}, 1e-12);
    // Without a value when a part has none, also in the quick loops of a curve
    for (const char* text : {"sign(ellipK(x))", "max(2,ellipK(x))", "max(ellipK(x),2)", "min(2,ellipK(x))", "min(ellipK(x),2)"}) {
        const NodePtr n = parseStatement(text, {}).lhs;
        expect(std::isnan(value(text, 3)), std::string(text) + " has no value");
        const auto tape = Tape::build(n, {}, {}, {"x"});
        const std::vector<double> x(9, 3); std::vector<double> y(9), im(9);
        const double* in[] = {x.data()};
        expect(tape && tape->run(in, 9, y.data(), im.data()) && std::all_of(y.begin(), y.end(), [](double v) { return std::isnan(v); }), std::string(text) + " has no value in a curve");
    }
    // The graphics card has less digits: what does not change goes already calculated
    expect(line({"y = x + csc(4^6)"}).glsl.find("m_csc") == std::string::npos, "a constant is calculated with all its digits");
    // The value of a slider can be a calculation
    for (const char* text : {"c = pi/2 {0 <= c <= pi}", "c = 7.5*10^-8 {10^-8 <= c <= 2*10^-7}", "c = -2^3/3 {-5 < c < 5}", "c = \\frac{\\pi}{2}\\left\\{0<c<4\\right\\}"}) {
        Graph g;
        g.add(text); g.analyze(); g.wait();
        Expression& e = g.expressions[0];
        expect(e.kind == Kind::Slider && e.limited, std::string(text) + " is a slider " + e.error);
        const double middle = (e.sliderMin + e.sliderMax) / 2, range = e.sliderMax - e.sliderMin;
        g.setSlider(e, middle); g.analyze(); g.wait();
        expect(g.expressions[0].limited && std::fabs(g.expressions[0].value.re - middle) < 0.01 * range, "it moves: " + g.expressions[0].text + " " + g.expressions[0].error);
    }
    const std::string power = "f(x) = d/dx x^3.58^9";
    expect(line({power}).error.empty(), "a power with too many digits: " + line({power}).error);
}

int main() {
    testOddities();
    testShapes();
    testIntegrals();
    testColors();

    testDashes();
    testSymbolic();
    const double pi = std::acos(-1.0);
    testComplexAndSums();
    testTape();
    testConditions();
    testPeriods();
    testElliptic();
    testAntiderivative();
    testLong(); testWaves(); testInverseHyperbolic();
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
    // Two heights that are equal are a line, and the others are surfaces
    kind({"2x = (x^2-y^2)/a", "a = 8.5"}, Kind::Crossing, true);   kind({"2x = (x^2-y^2)/8"}, Kind::Implicit);
    kind({"x^2+y^2=9"}, Kind::Implicit3D, true);          kind({"x = y^2"}, Kind::Implicit3D, true);    kind({"2x < x^2-y^2"}, Kind::Implicit3D, true);
    kind({"f(x,y) = g(x,y)", "f(x,y) = 2x", "g(x,y) = x^2-y^2"}, Kind::Crossing, true);
    kind({"f(x,y) = 2x", "g(x,y) = x^2-y^2", "f(x,y) = g(x,y)"}, Kind::Crossing, true, 2);
    kind({"f(x,y) = 2x", "f(x,y) = 3x"}, Kind::Error, true, 1);     kind({"f(x,y) = g(x,y) + 1", "g(x,y) = x y"}, Kind::Surface, true);
    {
        Graph g;
        g.is3D = true; g.add("2x = x^2-y^2"); g.expressions[0].wall = true; g.analyze();
        expect(g.expressions[0].kind == Kind::Implicit3D && g.save("test_wall.txt"), "all the points of an equation");
        Graph h;
        expect(h.load("test_wall.txt") && h.expressions[0].wall, "load an equation as a surface");
        std::remove("test_wall.txt");
    }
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
