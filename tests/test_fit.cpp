// Tables and the nearest formula. The certified values are of the Statistical Reference Datasets of NIST (nonlinear regression), which
// are of public use. Then data made with a known formula and noise: the letters must come back within what the errors say
#include "numeric/fit.h"
#include "document/graph.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <random>

static int passed = 0, total = 0;
static double slowest = 0;
static std::string slow;
static void result(bool good, const std::string& text) {
    total++;
    if (good) passed++; else std::printf("FAILED: %s\n", text.c_str());
}
static std::string n(double v) { char t[40]; std::snprintf(t, sizeof t, "%.10g", v); return t; }
static NodePtr formula(const std::string& f) { return parseStatement(f, {}).lhs; }
static Fit fit(const std::string& f, const std::vector<std::string>& letters, const std::vector<double>& cells, int cols = 2) {
    const auto start = std::chrono::steady_clock::now();
    const Fit r = fitOf(formula(f), letters, cells, cols, {}, {});
    const double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    if (t > slowest) { slowest = t; slow = f; }
    return r;
}
static std::vector<double> together(const std::vector<double>& x, const std::vector<double>& y) { std::vector<double> c; for (size_t i = 0; i < x.size(); i++) { c.push_back(x[i]); c.push_back(y[i]); } return c; }

// The values, their standard deviations and the rest that NIST gives
static void certified(const char* name, const std::string& f, const std::vector<std::string>& letters, const std::vector<double>& x, const std::vector<double>& y, const std::vector<double>& values, const std::vector<double>& errors, double rest) {
    try {
        const Fit r = fit(f, letters, together(x, y));
        std::string why;
        for (size_t i = 0; i < values.size(); i++) {
            if (std::fabs(r.values[i] - values[i]) > 1e-6 * std::fabs(values[i])) why += letters[i] + " = " + n(r.values[i]) + ", NIST " + n(values[i]) + "  ";
            if (!(std::fabs(r.errors[i] - errors[i]) <= 1e-5 * errors[i])) why += "error of " + letters[i] + " " + n(r.errors[i]) + ", NIST " + n(errors[i]) + "  ";
        }
        if (std::fabs(r.rest - rest) > 1e-7 * rest) why += "rest " + n(r.rest) + ", NIST " + n(rest);
        result(why.empty(), std::string(name) + ": " + why);
    } catch (const ExpressionError& e) { result(false, std::string(name) + ": " + e.what()); }
}
// Data with noise: the letters are nearer than 4.5 deviations of the true ones, and the deviation of the noise comes back
static void recovers(const std::string& f, const std::vector<std::string>& letters, const std::vector<double>& truth, double from, double to, int count, double noise, unsigned seed = 1) {
    std::mt19937 random(seed);
    std::normal_distribution<double> g(0, noise);
    const NodePtr node = formula(f);
    std::vector<double> cells;
    for (int i = 0; i < count; i++) {
        const double x = from + (to - from) * i / (count - 1);
        Values v{{"x", x}};
        for (size_t k = 0; k < letters.size(); k++) v[letters[k]] = truth[k];
        cells.push_back(x); cells.push_back(compute(node, v, {}).re + (noise > 0 ? g(random) : 0));
    }
    try {
        const Fit r = fit(f, letters, cells);
        std::string why;
        // sin(x + 2 pi) and -a sin(-x) are the same curve, so the curves are compared, and then the letters when they are the same
        double worst = 0;
        for (int i = 0; i <= 100; i++) {
            Values a{{"x", from + (to - from) * i / 100}}, b = a;
            for (size_t k = 0; k < letters.size(); k++) { a[letters[k]] = truth[k]; b[letters[k]] = r.values[k]; }
            worst = std::max(worst, std::fabs(compute(node, a, {}).re - compute(node, b, {}).re));
        }
        if (worst > (noise > 0 ? 4 * noise : 1e-7)) why += "the curve is " + n(worst) + " away  ";
        if (noise > 0 && std::fabs(r.deviation / noise - 1) > 0.45) why += "the noise is " + n(noise) + " and it says " + n(r.deviation);
        for (size_t k = 0; k < letters.size() && noise > 0; k++) if (std::isfinite(r.errors[k]) && std::fabs(r.values[k] - truth[k]) > 4.5 * r.errors[k] && std::fabs(std::fabs(r.values[k]) - std::fabs(truth[k])) > 4.5 * r.errors[k] && f.find("sin") == std::string::npos) why += "  " + letters[k] + " = " + n(r.values[k]) + " +- " + n(r.errors[k]) + ", true " + n(truth[k]);
        result(why.empty(), f + ": " + why);
    } catch (const ExpressionError& e) { result(false, f + ": " + e.what()); }
}
static void reads(const std::string& text, const std::string& expected) {
    try { const std::string s = tableText(tableFrom(text)); result(s == expected, "\"" + text + "\" is " + s + ", expected " + expected); }
    catch (const ExpressionError& e) { result(std::string(e.what()).find(expected) != std::string::npos, "\"" + text + "\": " + e.what() + ", expected " + expected); }
}

int main() {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    certified("Misra1a", "a (1 - e^(-b x))", {"a", "b"}, {77.6, 114.9, 141.1, 190.8, 239.9, 289.0, 332.8, 378.4, 434.8, 477.3, 536.8, 593.1, 689.1, 760.0},
              {10.07, 14.73, 17.94, 23.93, 29.61, 35.18, 40.02, 44.82, 50.76, 55.05, 61.01, 66.40, 75.47, 81.78}, {238.94212918, 5.5015643181e-4}, {2.7070075241, 7.2668688436e-6}, 0.12455138894);
    certified("DanWood", "a x^b", {"a", "b"}, {1.309, 1.471, 1.490, 1.565, 1.611, 1.680}, {2.138, 3.421, 3.597, 4.340, 4.882, 5.660}, {0.76886226176, 3.8604055871}, {0.018281973860, 0.051726610913}, 4.3173084083e-3);
    certified("BoxBOD", "a (1 - e^(-b x))", {"a", "b"}, {1, 2, 3, 5, 7, 10}, {109, 149, 149, 191, 213, 224}, {213.80940889, 0.54723748542}, {12.354515176, 0.10455993237}, 1168.0088766);
    certified("Rat42", "a/(1 + e^(b - c x))", {"a", "b", "c"}, {9, 14, 21, 28, 42, 57, 63, 70, 79}, {8.93, 10.8, 18.59, 22.33, 39.35, 56.11, 61.73, 64.62, 67.08}, {72.462237576, 2.6180768402, 0.067359200066}, {1.7340283401, 0.088295217536, 3.4465663377e-3}, 8.0565229338);
    certified("Rat43", "a/(1 + e^(b - c x))^(1/d)", {"a", "b", "c", "d"}, {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15}, {16.08, 33.83, 65.80, 97.20, 191.55, 326.20, 386.87, 520.53, 590.03, 651.92, 724.93, 699.56, 689.96, 637.56, 717.41},
              {699.64151270, 5.2771253025, 0.75962938329, 1.2792483859}, {16.302297817, 2.0828735829, 0.19566123451, 0.68761936385}, 8786.4049080);
    // A line: the formulas of any book of statistics
    {
        std::vector<double> x, y;
        std::mt19937 random(3);
        std::normal_distribution<double> g(0, 0.7);
        for (int i = 0; i < 40; i++) { x.push_back(0.3 * i - 2); y.push_back(1.7 * x.back() - 4 + g(random)); }
        double mx = 0, my = 0, xx = 0, xy = 0;
        for (size_t i = 0; i < x.size(); i++) { mx += x[i] / 40; my += y[i] / 40; }
        for (size_t i = 0; i < x.size(); i++) { xx += (x[i] - mx) * (x[i] - mx); xy += (x[i] - mx) * (y[i] - my); }
        const double a = xy / xx, b = my - a * mx;
        double rest = 0;
        for (size_t i = 0; i < x.size(); i++) rest += std::pow(y[i] - a * x[i] - b, 2);
        const double s = std::sqrt(rest / 38), ea = s / std::sqrt(xx), eb = s * std::sqrt(1 / 40.0 + mx * mx / xx);
        const Fit r = fit("a x + b", {"a", "b"}, together(x, y));
        result(std::fabs(r.values[0] - a) < 1e-10 && std::fabs(r.values[1] - b) < 1e-10 && std::fabs(r.errors[0] - ea) < 1e-8 * ea && std::fabs(r.errors[1] - eb) < 1e-8 * eb && std::fabs(r.rest - rest) < 1e-9 * rest, "a line with the formulas of a book");
    }
    for (const double noise : {0.0, 0.03}) for (const unsigned seed : {1u, 2u}) {
        recovers("a x^2 + b x + c", {"a", "b", "c"}, {0.4, -2, 1}, -3, 8, 60, noise, seed);
        recovers("a e^(-b x) + c", {"a", "b", "c"}, {3, 0.7, 0.5}, 0, 8, 60, noise, seed);
        recovers("a e^(b x)", {"a", "b"}, {0.02, 1.3}, 0, 5, 60, noise, seed);
        recovers("a sin(b x + c) + d", {"a", "b", "c", "d"}, {2, 5.5, 0.6, -1}, 0, 10, 120, noise, seed);
        recovers("a e^(-(x - b)^2/(2 c^2))", {"a", "b", "c"}, {4, 1.2, 0.35}, -2, 4, 80, noise, seed);
        recovers("a/((x - b)^2 + c)", {"a", "b", "c"}, {1, 2.5, 0.2}, 0, 5, 90, noise, seed);
        recovers("a e^(-b x) sin(c x)", {"a", "b", "c"}, {3, 0.3, 4}, 0, 9, 150, noise, seed);
        recovers("a tanh(b (x - c))", {"a", "b", "c"}, {1.5, 2, 1}, -2, 4, 60, noise, seed);
        recovers("a ln(x) + b", {"a", "b"}, {1.2, 0.3}, 0.1, 9, 50, noise, seed);
    }
    recovers("a sin(2 pi b x)", {"a", "b"}, {1, 60}, 0, 0.1, 400, 0.05);           // of the electric grid, 6 waves
    recovers("a sin(2 pi b x)", {"a", "b"}, {1, 1234}, 0, 0.05, 1000, 0.1);
    recovers("a (1 - e^(-x/b))", {"a", "b"}, {12, 0.0047}, 0, 0.025, 500, 0.1);     // a capacitor
    recovers("a x + b", {"a", "b"}, {2, 1}, 0, 10, 20000, 0.5);

    reads("1\t2\n3\t4\n", "1,2;3,4");
    reads("1,5\t2,25\n3\t4", "1.5,2.25;3,4");
    reads("x,y\n1,2\n3,4", "1,2;3,4");
    reads("Time (s);Volts\r\n0,1;2,5\r\n0,2;3,5\r\n", "0.1,2.5;0.2,3.5");
    reads("1 2\n 3   4", "1,2;3,4");
    reads("1,5 2,5\n3,5 4,5", "1.5,2.5;3.5,4.5");
    reads("1, 2, 3\n4, 5, 6", "1,2,3;4,5,6");
    reads("1e-3 -2E4\n+3 .5", "0.001,-20000;3,0.5");
    reads("1,2;3,4", "1,2;3,4");
    reads("7\n8\n9", "7;8;9");
    reads("1 2\n3", "Row 2 has 1 number, and the others have 2");
    reads("1 2\n3 q", "Row 2 has something that is not a number");
    reads("", "There are no numbers");
    {   // Text and back
        std::mt19937 random(5);
        Table t; t.cols = 3;
        for (int i = 0; i < 300; i++) t.cells.push_back(std::ldexp((double)random() - 2e9, (int)(random() % 90) - 70));
        result(tableFrom(tableText(t)).cells == t.cells, "a table written and read is the same");
    }

    // In the list
    {
        Graph g;
        const int t = g.addTable("0,1;1,3;2,5;3,7");
        g.add("fit(T, a x + b)");
        g.add("f(x) = fit(T, a x + b)"); g.add("f(10)");
        g.analyze(); g.wait();
        const Expression& T = g.expressions[(size_t)t];
        result(T.error.empty() && T.places.size() == 4 && T.kind == Kind::Answers && T.places[2].y == 5, "a table is drawn: " + T.error + " " + std::to_string(T.places.size()));
        const Expression& e = g.expressions[(size_t)t + 1];
        std::string rows;
        for (const Row& r : e.found) rows += r.label + r.latex + "; ";
        result(e.error.empty() && e.found.size() == 5 && e.found[0].latex == "y=2x+1" && e.kind == Kind::CurveY, "fit in the list: " + rows + e.error + " " + std::to_string((int)e.kind));
        result(std::fabs(g.expressions.back().value.re - 21) < 1e-9, "f(10) = " + n(g.expressions.back().value.re) + g.expressions.back().error);
        g.add("a = 3"); g.analyze(); g.wait();
        result(g.expressions[(size_t)t + 1].found.size() == 4, "a letter with a value is not searched");
        g.expressions[(size_t)t].start["data"] = "0,1;1,3;oh"; g.analyze(); g.wait();
        result(g.expressions[(size_t)t].kind == Kind::Error, "a table with a wrong row says it: " + g.expressions[(size_t)t].error);
    }
    {
        Graph g;
        g.add("fit([0, 1; 1, 3; 2, 9; 3, 19], a x^2 + b x + c)");
        g.add("fit([0, 1, 2, 3; 1, 2, 4, 8], y = a b^x)");
        g.add("fit(3, a x)"); g.add("fit([1, 2; 3, 4], a x + b + c)"); g.add("fit([1, 2; 3, 4], 5 x)");
        g.analyze(); g.wait();
        result(g.expressions[0].found.size() > 3 && g.expressions[0].found[0].latex == "y=2x^{2}+1", "a matrix as a table: " + (g.expressions[0].found.empty() ? g.expressions[0].error : g.expressions[0].found[0].latex));
        result(g.expressions[1].found.size() > 2 && g.expressions[1].found[0].latex == "y=2^{x}", "two rows as a table: " + (g.expressions[1].found.empty() ? g.expressions[1].error : g.expressions[1].found[0].latex));
        for (size_t i = 2; i < 5; i++) result(!g.expressions[i].error.empty(), g.expressions[i].text + " is an error: " + g.expressions[i].error);
    }
    {   // How the formula is written
        const auto row = [&](const std::string& data, const std::string& f, const std::string& wanted) {
            Graph g;
            g.addTable(data); g.add("fit(T, " + f + ")");
            g.analyze(); g.wait();
            const Expression& e = g.expressions.back();
            result(e.error.empty() && !e.found.empty() && e.found[0].latex == wanted, f + " is written as " + (e.found.empty() ? e.error : e.found[0].latex) + ", expected " + wanted);
        };
        row("0,0.25;1,1.5;2,2.75;3,4", "a x + b", "y=1.25x+0.25");
        row("0,-0.25;1,1;2,2.25;3,3.5", "a x + b", "y=1.25x-0.25");
        row("0,0.5;1,0.75;2,1.125;3,1.6875", "a b^x", "y=0.5\\cdot 1.5^{x}");
        row("1,250000;2,500000;3,750000;4,1000000", "a x", "y=2.5\\cdot10^{5}x");
        // The sign of w does not change this curve
        std::string data;
        for (int i = 1; i <= 12; i++) { const double x = 0.4 * i; data += (i > 1 ? ";" : "") + n(x) + "," + n(4.2 / std::hypot(x * x - 7.29, 0.8 * x)); }
        Graph g;
        g.addTable(data); g.add("fit(T, A/sqrt((x^2 - w^2)^2 + (g x)^2))");
        g.analyze(); g.wait();
        std::string rows;
        bool positive = g.expressions.back().found.size() > 3;
        for (const Row& r : g.expressions.back().found) { rows += r.latex + "; "; positive = positive && r.latex.find("=-") == std::string::npos; }
        result(positive, "a sign that does not matter is positive: " + rows);
    }
    {   // z = f(x, y)
        std::string data;
        std::mt19937 random(8);
        std::normal_distribution<double> noise(0, 0.02);
        for (int i = 0; i < 12; i++) for (int k = 0; k < 12; k++) { const double x = 0.25 * i, y = 0.3 * k; data += (data.empty() ? "" : ";") + n(x) + "," + n(y) + "," + n(2 * x - 0.5 * y * y + 1 + noise(random)); }
        Graph g;
        g.is3D = true;
        g.addTable(data);
        g.add("fit(T, a x + b y^2 + c)");
        g.analyze(); g.wait();
        const Expression& e = g.expressions[1];
        result(e.error.empty() && e.found.size() == 6 && e.kind == Kind::Surface && g.expressions[0].places.size() == 144, "a surface: " + e.error + " " + std::to_string((int)e.kind) + " " + std::to_string(e.found.size()));
    }
    std::printf("%d/%d passed. The slowest fit took %.2f s: %s\n", passed, total, slowest, slow.c_str());
    return passed != total;
}
