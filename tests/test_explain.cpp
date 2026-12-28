// The explanations: each one repeats by hand what the program did, so its last numbers must be the ones of the answer.
// Also the texts of the methods: that their formulas can be read, and that what they name exists.
// tests_explain "line" "line"...   writes the explanation of the last line. With -t first, the lines are equations in time
// tests_explain -l "line"...      the same, as it is copied for LaTeX
// tests_explain -e folder [text]    explains every line of the examples, and writes the ones that take long
#include "document/mathfield.h"
#include "explain/explain.h"
#include "explain/methods.h"

#include <algorithm>
#include <cmath>
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <optional>
#include <set>
#include <sstream>
#include <thread>

static int total = 0, passed = 0;
static void check(const std::string& name, bool good, const std::string& got = "") {
    total++; passed += good;
    if (!good) std::cout << "FAILED " << name << (got.empty() ? "" : ": ") << got << std::endl;
}

static Worked explain(const Graph& graph, const Expression& e) {
    Worked w;
    const Graph::Asked asked = graph.asked(e);
    const JobPtr job = Background::start([&] { w = explained(asked); });
    while (!job->done()) std::this_thread::sleep_for(std::chrono::milliseconds(1));
    return w;
}
static void analyze(Graph& graph) { graph.analyze(); graph.wait(); graph.analyze(); graph.wait(); graph.analyze(); }
static Worked explain(std::vector<std::string> lines) {
    Graph graph;
    if (lines[0] == "-t") { graph.simulate = true; lines.erase(lines.begin()); }
    for (const std::string& l : lines) graph.add(l);
    analyze(graph);
    const Expression& e = graph.expressions.back();
    if (!e.error.empty()) std::cout << e.text << ": " << e.error << std::endl;
    return explain(graph, e);
}

// Commands that the reader of formulas knows. Another one would be written as a word
static std::string strange(const std::string& latex) {
    static const std::set<std::string> known = {"frac", "sqrt", "left", "right", "begin", "end", "sum", "prod", "int", "iint", "iiint", "oint", "oiint", "lim", "cdot", "times", "pm", "le", "ge", "ne", "to", "infty",
        "nabla", "partial", "approx", "operatorname", "mathrm", "circ", "sin", "cos", "tan", "sec", "csc", "cot", "arcsin", "arccos", "arctan", "sinh", "cosh", "tanh", "ln", "log", "exp", "det", "min", "max", "arg",
        "infinity", "varepsilon"};
    for (size_t i = 0; i < latex.size(); i++) {
        if (latex[i] == '$' || latex[i] == '#') return latex.substr(i, 1);
        if (latex[i] != '\\' || i + 1 >= latex.size() || !std::isalpha((unsigned char)latex[i + 1])) { if (latex[i] == '\\') i++; continue; }
        size_t k = i + 1;
        while (k < latex.size() && std::isalpha((unsigned char)latex[k])) k++;
        const std::string word = latex.substr(i + 1, k - i - 1);
        if (!known.count(word) && std::find(GREEK_LETTERS.begin(), GREEK_LETTERS.end(), word) == GREEK_LETTERS.end() && word != "Gamma" && word != "Delta" && word != "Phi" && word != "Psi" && word != "Omega" && word != "Lambda" && word != "Sigma" && word != "Theta" && word != "Pi") return word;
        i = k - 1;
    }
    int braces = 0;
    for (size_t i = 0; i < latex.size(); i++) { if (latex[i] == '\\') { i++; continue; } braces += latex[i] == '{' ? 1 : latex[i] == '}' ? -1 : 0; if (braces < 0) return "}"; }
    if (braces) return "{";
    MathField field(latex);
    return field.empty() ? "empty" : "";
}

// The parts of a formula between some signs, outside of its braces and parentheses
static std::vector<std::string> partsOf(const std::string& latex, const std::vector<std::string>& signs) {
    std::vector<std::string> out(1);
    int depth = 0;
    for (size_t i = 0; i < latex.size();) {
        if (latex.compare(i, 5, "\\left") == 0) { depth++; out.back() += latex.substr(i, 6); i += 6; continue; }
        if (latex.compare(i, 6, "\\right") == 0 && !std::isalpha((unsigned char)latex[i + 6])) { depth--; out.back() += latex.substr(i, 7); i += 7; continue; }
        if (latex.compare(i, 6, "\\begin") == 0) depth++;
        if (latex.compare(i, 4, "\\end") == 0) depth--;
        if (latex[i] == '{' || latex[i] == '(' || latex[i] == '[') depth++;
        if (latex[i] == '}' || latex[i] == ')' || latex[i] == ']') depth--;
        const auto sign = depth ? signs.end() : std::find_if(signs.begin(), signs.end(), [&](const std::string& s) { return latex.compare(i, s.size(), s) == 0; });
        if (sign != signs.end()) { out.emplace_back(); i += sign->size(); } else out.back() += latex[i++];
    }
    return out;
}
// Both sides of each = that have only numbers must be equal, as they are rounded: 0.7-\frac{0.0648422}{-1.64422}=0.7394364978
static int sums = 0;
static std::string unequal(const std::string& latex) {
    const auto read = [](const std::string& text) -> NodePtr {
        try { const Statement s = parseStatement(text, {}); return s.lhs && s.relation.empty() && s.point.empty() && s.defines.empty() ? s.lhs : nullptr; }
        catch (const ExpressionError&) { return nullptr; }
    };
    const auto value = [](const NodePtr& e, const Values& letters) -> std::optional<Value> {
        try {
            if (!e) return {};
            const Value v = compute(e, letters, {});
            return std::isfinite(v.re + v.im) ? std::optional<Value>(v) : std::nullopt;
        } catch (const ExpressionError&) { return {}; }
    };
    // The largest number that is written, because a difference of two of them has fewer good digits
    const auto largest = [](const std::string& text) { double most = 0; for (size_t i = 0; i < text.size();) { if (!std::isdigit((unsigned char)text[i])) { i++; continue; } size_t n = 0; most = std::max(most, std::stod(text.substr(i, 30), &n)); i += n; } return most; };
    for (const std::string& piece : partsOf(latex, {",", "\\to", ";"})) {
        const std::vector<std::string> sides = partsOf(piece, {"=", "\\approx"});
        for (size_t i = 1; i < sides.size(); i++) {
            // The first = of a formula can be an equation. After it, a side with letters is the same thing written in another way
            const NodePtr left = read(sides[i - 1]), right = read(sides[i]);
            if (!left || !right) continue;
            std::set<std::string> letters, others;
            collectVariables(left, letters); collectVariables(right, others);
            if (letters != others || (!letters.empty() && i < 2)) continue;
            Values some;
            double number = 0.61;
            for (const std::string& name : letters) { some[name] = number; number += 0.37; }
            const auto a = value(left, some), b = value(right, some);
            if (!a || !b) continue;
            sums++;
            const double size = std::max({std::hypot(a->re, a->im), std::hypot(b->re, b->im), 0.02 * std::min(largest(sides[i - 1]), 1e3)});
            if (std::hypot(a->re - b->re, a->im - b->im) > 2e-3 * size) return sides[i - 1] + " is not " + sides[i] + " in " + latex;
        }
    }
    return "";
}

// Everything that the window needs: a method that exists, formulas that can be read, and numbers that agree
static std::string wrong(const Worked& w) {
    for (const std::string& p : w.problems) return "a part failed: " + p;
    for (const Worked::Part& p : w.parts) {
        if (!methodNamed(p.method)) return "the method " + p.method + " does not exist";
        for (const Worked::Step& s : p.steps) {
            if (s.text.empty() && s.formulas.empty() && s.table.empty()) return p.title + " has an empty step";
            for (const std::string& f : s.formulas) if (const std::string x = strange(f); !x.empty()) return x + " in " + f;
            for (const std::string& f : s.formulas) if (const std::string x = unequal(f); !x.empty()) return x;
            for (const auto& row : s.table) {
                if (row.size() != s.table[0].size()) return p.title + ": a table has rows of different lengths";
                for (const std::string& c : row) if (!c.empty() && c[0] != '"') if (const std::string x = strange(c); !x.empty()) return x + " in a table: " + c;
            }
        }
    }
    return "";
}

static void write(const Worked& w) {
    for (const std::string& p : w.problems) std::cout << "PROBLEM " << p << "\n";
    for (const Worked::Part& p : w.parts) {
        std::cout << "== [" << p.method << "] " << p.title << "\n";
        for (const Worked::Step& s : p.steps) {
            if (!s.text.empty()) std::cout << "  - " << s.text << "\n";
            for (const std::string& f : s.formulas) std::cout << "      " << f << "\n";
            for (const auto& row : s.table) { std::cout << "      |"; for (const std::string& c : row) std::cout << " " << (!c.empty() && c[0] == '"' ? c.substr(1) : c) << " |"; std::cout << "\n"; }
        }
        std::cout << "  result:";
        for (const double r : p.result) std::printf(" %.10g", r);
        std::cout << "\n";
        if (!p.note.empty()) std::cout << "  note: " << p.note << "\n";
    }
}

static void examples(const std::string& folder, const std::string& text, bool print) {
    namespace fs = std::filesystem;
    std::error_code error;
    int lines = 0, parts = 0;
    for (const auto& entry : fs::recursive_directory_iterator(folder, error)) {
        const std::string name = entry.path().parent_path().filename().u8string() + "/" + entry.path().stem().u8string();
        if (entry.path().extension() != ".graph" || name.find(text) == std::string::npos) continue;
        Graph g;
        g.load(entry.path().u8string());
        if (g.motor || g.materials) continue;
        analyze(g);
        for (const Expression& e : g.expressions) {
            if (!canExplain(e)) continue;
            const auto start = std::chrono::steady_clock::now();
            const Worked w = explain(g, e);
            const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
            const std::string problem = wrong(w);
            lines++; parts += (int)w.parts.size();
            check(name + ": " + e.text, problem.empty(), problem);
            check(name + ": " + e.text, seconds < 20, std::to_string(seconds) + " seconds");
            if (print && (seconds > 0.5 || w.parts.empty())) std::printf("%5.1f s, %zu parts: %s: %s\n", seconds, w.parts.size(), name.c_str(), e.text.c_str());
        }
    }
    if (print) std::cout << lines << " lines, " << parts << " parts, " << sums << " numbers compared" << std::endl;
}

// The rows of a table, as numbers: 6\cdot10^{-5}
static std::vector<std::vector<double>> tableOf(const std::vector<std::string>& lines, const std::string& method) {
    std::vector<std::vector<double>> out;
    for (const Worked::Part& p : explain(lines).parts) if (p.method == method) for (const Worked::Step& s : p.steps) for (size_t i = 1; i < s.table.size(); i++) {
        out.emplace_back();
        for (const std::string& c : s.table[i]) { double v = NAN; try { v = compute(parseStatement(c, {}).lhs, {}, {}).re; } catch (const ExpressionError&) {} out.back().push_back(v); }
    }
    return out;
}
static void tables() {
    // The comparison itself: it sees a wrong number, and it accepts the rounded ones
    check("a wrong number is seen", !unequal("x_{1}=0.7-\\frac{0.0648422}{-1.64422}=0.7494364978").empty());
    check("a wrong formula is seen", !unequal("\\left(x+1\\right)^{2}=x^{2}+2x+1=x^{2}+x+1").empty());
    check("a good number is accepted", unequal("x_{1}=0.7-\\frac{0.0648422}{-1.64422}=0.7394364978").empty());
    check("an equation is not a mistake", unequal("x^{2}=4x-4").empty());
    // Each turn has a thirty-second part of the interval before, and the sign changes in it
    const auto b = tableOf({"solve(cos(x) = x)"}, "bracket");
    bool good = b.size() > 5;
    for (size_t i = 0; i < b.size(); i++) {
        good = good && b[i][1] <= 0.7390851332151607 + 1e-15 && b[i][2] >= 0.7390851332151607 - 1e-15 && b[i][3] * b[i][4] <= 0;
        if (i && b[i][0] == b[i - 1][0] + 1 && b[i - 1][2] - b[i - 1][1] > 1e-9) good = good && std::fabs((b[i - 1][2] - b[i - 1][1]) / (b[i][2] - b[i][1]) - 32) < 0.1;
    }
    check("the intervals are 32 times smaller each turn", good, std::to_string(b.size()) + " rows");
    // A sum with many terms: it must not take minutes, although then only the method in general is shown
    const auto start = std::chrono::steady_clock::now();
    const Worked sum = explain(std::vector<std::string>{"f(x) = abs(sum_(n=1)^1000 abs(sin(2n)/n + j cos(n)/n) cos(n x + arg(sin(2n)/n + j cos(n)/n)))"});
    check("the steps of a long sum", (!sum.parts.empty() || !sum.method.empty()) && wrong(sum).empty() && std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() < 20, wrong(sum));
    // Each guess is the one before and its step
    const auto n = tableOf({"solve(cos(x) = x)"}, "newton");
    good = n.size() > 3;
    for (size_t i = 0; i < n.size(); i++) {
        good = good && std::fabs(n[i][2] - (std::cos(n[i][1]) - n[i][1])) < 1e-3 * std::fabs(n[i][2]) + 2e-15 && std::fabs(n[i][3] + 1 + std::sin(n[i][1])) < 1e-4;
        if (i) good = good && std::fabs(n[i - 1][1] + n[i - 1][4] - n[i][1]) < 1e-4;
    }
    check("the guesses of Newton-Raphson follow their steps", good, std::to_string(n.size()) + " rows");
}

static void methodsAreGood() {
    std::set<std::string> keys;
    check("there are methods", methods().size() > 50, std::to_string(methods().size()));
    for (const Method& m : methods()) {
        check(m.key + " is only once", keys.insert(m.key).second);
        check(m.key + " has all its parts", !m.name.empty() && !m.group.empty() && !m.use.empty() && !m.code.empty() && !m.idea.empty() && !m.limit.empty() && !m.history.empty() && !m.steps.empty() && !m.sources.empty());
        for (const Method::Step& s : m.steps) for (const std::string& f : s.formulas) check(m.key + ": " + f, strange(f).empty(), strange(f));
        for (const Method::Source& s : m.sources) check(m.key + ": " + s.text, s.link.rfind("https://", 0) == 0 && s.text.size() > 5, s.link);
        std::istringstream files(m.code);
        for (std::string file; std::getline(files, file, ',');) { file = file.substr(file.find_first_not_of(' ')); file = file.substr(0, file.find(' ')); if (file.rfind("src/", 0) == 0) check(m.key + ": " + file + " exists", !std::filesystem::exists("src") || std::filesystem::exists(file)); }
    }
}

// The numbers that a part finds, with the ones that are known in another way
static void trace(const std::vector<std::string>& lines, const std::string& method, const std::vector<double>& answer, double error = 1e-8) {
    std::string name;
    for (const std::string& l : lines) name += (name.empty() ? "" : "; ") + l;
    const Worked w = explain(lines);
    const std::string problem = wrong(w);
    check(name, problem.empty(), problem);
    for (const Worked::Part& p : w.parts) if (p.method == method && !p.result.empty()) {
        bool good = p.result.size() == answer.size();
        std::string got;
        for (size_t i = 0; i < p.result.size(); i++) { char text[40]; std::snprintf(text, sizeof text, "%.10g ", p.result[i]); got += text; good = good && std::fabs(p.result[i] - answer[i]) <= error * (1 + std::fabs(answer[i])); }
        check(name + " with " + method, good, got);
        return;
    }
    check(name + " with " + method, false, "it is not there");
}

int main(int argc, char** argv) {
    if (argc > 2 && std::string(argv[1]) == "-e") { examples(argv[2], argc > 3 ? argv[3] : "", true); std::cout << passed << "/" << total << std::endl; Background::finish(); return 0; }
    if (argc > 2 && std::string(argv[1]) == "-l") { std::cout << latexOf(explain(std::vector<std::string>(argv + 2, argv + argc))); Background::finish(); return 0; }
    if (argc > 1) { const Worked w = explain(std::vector<std::string>(argv + 1, argv + argc)); write(w); if (!wrong(w).empty()) std::cout << "WRONG " << wrong(w) << "\n"; Background::finish(); return 0; }
    methodsAreGood();
    tables();

    const double pi = 3.14159265358979323846, e = 2.71828182845904523536;
    // Equations
    trace({"solve(x^2 - 3x + 2 = 0)"}, "quadratic", {1, 0, 2, 0});
    trace({"solve(x^3 - 6x^2 + 11x - 6 = 0)"}, "cubic", {1, 0, 2, 0, 3, 0});
    trace({"solve(x^4 - 5x^2 + 4 = 0)"}, "cubic", {1, 0, -1, 0, 2, 0, -2, 0});
    trace({"solve(cos(x) = x)"}, "newton", {0.7390851332151607});
    trace({"solve(cos(x) = x)"}, "bracket", {0.7390851332151607});
    trace({"solve(x e^x = 3)"}, "newton", {1.0499088949640400});
    trace({"solve(sqrt(x + 3) = x + 1)"}, "undo", {1});
    trace({"solve(3e^(2x) + 1 = 7)"}, "undo", {std::log(2.0) / 2});
    trace({"solve(x + y = 3, x - y = 1)"}, "gauss", {2, 1});
    trace({"solve(x^2 + y^2 = 5, x y = 2)"}, "newton", {-2, -1});
    // Matrices
    trace({"M = [2, 1; 1, 3]", "inv(M)"}, "gauss", {0.6, -0.2, -0.2, 0.4});
    trace({"M = [1, 2, 3; 4, 5, 6; 7, 8, 10]", "det(M)"}, "determinant", {-3});
    trace({"M = [2, 1; 1, 3]", "solve(M, (3, 5))"}, "gauss", {0.8, 1.4});
    trace({"M = [0, 1; -1, 0]", "expm(M)"}, "expm", {std::cos(1.0), std::sin(1.0), -std::sin(1.0), std::cos(1.0)});
    trace({"M = [1, 2; 3, 4; 5, 6]", "singular(M)"}, "svd", {9.525518091565104, 0.5143005806586441});
    trace({"M = [1, 2; 2, 4]", "rank(M)"}, "gauss", {1});
    trace({"M = [1, 2; 3, 4]", "M M"}, "products", {7, 10, 15, 22});
    trace({"dot((1, 2, 3), (4, 5, 6))"}, "products", {32});
    trace({"cross((1, 2, 3), (4, 5, 6))"}, "products", {-3, 6, -3});
    // Calculus
    trace({"f(x) = x^2 sin(x)", "f'(x)"}, "derivative", {2 * std::sin(1.0) + std::cos(1.0), 2 * std::sin(1.0) + std::cos(1.0)});
    trace({"int_0^1 x e^x dx"}, "integral", {1});
    trace({"int_0^1 e^(-x^2) dx"}, "quadrature", {0.7468241328124271});
    trace({"int_0^infty e^(-x) x^2 dx"}, "quadrature", {2});
    trace({"int_0^3 floor(x) x dx"}, "integral", {6.5});
    trace({"int_-1^2 abs(x) dx"}, "integral", {2.5});
    trace({"series(sin(x), x = 0, 7)"}, "taylor", {std::sin(0.2), std::sin(0.2)});
    trace({"lim_(x->0) (1 - cos(x))/x^2"}, "limit", {0.5});
    trace({"lim_(x->0) (1 - cos(x))/x^2"}, "extrapolation", {0.5});
    trace({"lim_(x->infty) (1 + 2/x)^x"}, "limit", {e * e});
    trace({"lim_(x->0^+) x ln(x)"}, "limit", {0});
    trace({"sum_(n=1)^10 n^2"}, "sum", {385});
    trace({"prod_(n=1)^5 n"}, "sum", {120});
    trace({"sum_(n=1)^infty (-1)^(n+1)/n"}, "extrapolation", {std::log(2.0), std::log(2.0)}, 1e-6);
    trace({"residue(1/(z^2 (z - 1)), z = 0)"}, "residue", {-1, 0});
    trace({"laplace(t e^(-2t) + sin(3t))"}, "laplace", {1.0 / 16 + 3.0 / 13, 1.0 / 16 + 3.0 / 13});
    // Several letters
    trace({"extrema(x^3 - 3x + y^2)"}, "lagrange", {2, -2});
    trace({"lagrange(x y, x^2 + y^2 = 8)"}, "lagrange", {4, 4, -4, -4});
    // Changes, data and digits. The number of an equation is what is left when its answer is put in it
    trace({"dsolve(y'' + 3y' + 2y = 0, y(0) = 1, y'(0) = 0)"}, "characteristic", {0});
    trace({"dsolve(y' = y^2, y(0) = 1)"}, "characteristic", {0});
    trace({"-t", "x(0) = 1", "x'' = -x - 0.2 x'"}, "runge-kutta", {std::exp(-0.1) * (std::cos(std::sqrt(0.99)) + 0.1 / std::sqrt(0.99) * std::sin(std::sqrt(0.99))), -std::exp(-0.1) / std::sqrt(0.99) * std::sin(std::sqrt(0.99))});
    trace({"fit([0,1;1,3;2,5;3,7.2], a x + b)"}, "fit", {2.06, 0.96});
    trace({"fit([0,2;1,2*0.6065306597126334;2,2*0.3678794411714423;3,2*0.22313016014842982], a e^(-b x))"}, "fit", {2, 0.5});
    (void)pi;
    // The lines of the examples that are fast; tests_explain -e examples does all of them
    for (const char* topic : {"Linear algebra/", "Vector calculus/", "Exact answers/", "Dynamical systems/", "Limits and sums/Li"}) examples("examples", topic, false);
    Background::finish();
    check("the numbers of the steps are compared", sums > 70, std::to_string(sums));
    std::cout << passed << "/" << total << " tests passed" << std::endl;
    return passed == total ? 0 : 1;
}
