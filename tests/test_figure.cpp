// The figures for a document: the numbers of the axes, the exact points of the graphs, and the files.
// tests_figure folder   also writes some figures there, to compile them with LaTeX and look at them
#include "figure/collect.h"
#include "figure/letters.h"
#include "figure/write.h"
#include "base/compress.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>

using namespace figure;

static int total = 0, passed = 0;
static void check(const std::string& name, bool good, const std::string& got = "") {
    total++; passed += good;
    if (!good) std::cout << "FAILED " << name << (got.empty() ? "" : ": ") << got << std::endl;
}
static bool near(double a, double b, double error) { return std::fabs(a - b) <= error; }

static std::string textsOf(const Ticks& t) { std::string all; for (const Tick& k : t.all) if (!k.text.empty()) all += (all.empty() ? "" : " ") + k.text; return all + (t.factor.empty() ? "" : " | " + t.factor); }

// The data of a list of expressions, seen from low to high
static Data dataOf(const std::vector<std::string>& lines, const Options& o, glm::dvec2 low, glm::dvec2 high, const std::function<void(Graph&)>& change = {}) {
    Graph graph;
    for (const std::string& l : lines) graph.add(l);
    if (change) change(graph);
    graph.analyze(); graph.wait(); graph.analyze();
    for (const Expression& e : graph.expressions) if (!e.error.empty()) std::cout << e.text << ": " << e.error << std::endl;
    Settings settings;
    Data base, out;
    base.x = "$x$"; base.y[0] = "$y$"; base.low = low; base.high = high; base.ratio = 1;
    const Request r = requestOf(graph, baseTheme(1), settings, o, base);
    collect(r, [&](Data d) { out = std::move(d); });
    return out;
}

static std::string folder;
static void save(const std::string& name, const std::string& content) { std::ofstream(folder + "/" + name, std::ios::binary) << content; }
static void files(const std::string& name, const Options& o, const Data& d) {
    const Page page = layout(o, d).page;
    const std::string whole = pdf(page), vector = svg(page), image = png(page, 100, false), without = pdf(page, false), texts = latexText(page, name + "-lines"), code = pgfplots(o, d, name);
    check(name + ": PDF", whole.rfind("%PDF-1.", 0) == 0 && whole.find("%%EOF") != std::string::npos);
    check(name + ": SVG", vector.rfind("<svg", 0) == 0 || vector.find("<svg") < 200);
    check(name + ": PNG", image.rfind("\x89PNG", 0) == 0);
    check(name + ": PGFPlots", code.find("\\begin{tikzpicture}") != std::string::npos && code.find("nan,") == code.find("nan,nan"));
    if (folder.empty()) return;
    save(name + ".pdf", whole); save(name + ".svg", vector); save(name + ".png", png(page, 200, false)); save(name + "-lines.pdf", without); save(name + "-lines.tex", texts); save(name + "-code.tex", code);
}

int main(int argc, char** argv) {
    if (argc > 1) folder = argv[1];
    const Values none;
    // Numbers of the axes
    Axis a;
    check("ticks", textsOf(ticksOf(a, 0, 1, 200, 40, none)) == "$0.0$ $0.2$ $0.4$ $0.6$ $0.8$ $1.0$", textsOf(ticksOf(a, 0, 1, 200, 40, none)));
    check("ticks with a factor", textsOf(ticksOf(a, 0, 50000, 200, 40, none)) == "$0$ $10$ $20$ $30$ $40$ $50$ | $\\times 10^{3}$", textsOf(ticksOf(a, 0, 50000, 200, 40, none)));
    check("small ticks", textsOf(ticksOf(a, -2e-4, 2e-4, 200, 45, none)) == "$-200$ $-100$ $0$ $100$ $200$ | $\\times 10^{-6}$", textsOf(ticksOf(a, -2e-4, 2e-4, 200, 45, none)));
    a.factor = "1000";
    check("other unit", textsOf(ticksOf(a, 0, 0.02, 200, 45, none)) == "$0$ $5$ $10$ $15$ $20$", textsOf(ticksOf(a, 0, 0.02, 200, 45, none)));
    a = {}; a.format = Axis::Pi;
    check("parts of pi", textsOf(ticksOf(a, 0, 6.3, 200, 45, none)) == "$0$ $\\frac{\\pi}{2}$ $\\pi$ $\\frac{3\\pi}{2}$ $2\\pi$", textsOf(ticksOf(a, 0, 6.3, 200, 45, none)));
    a = {}; a.log = true;
    check("logarithms", textsOf(ticksOf(a, 1, 1000, 200, 30, none)) == "$10^{0}$ $10^{1}$ $10^{2}$ $10^{3}$", textsOf(ticksOf(a, 1, 1000, 200, 30, none)));
    check("small ticks of logarithms", ticksOf(a, 1, 1000, 200, 30, none).all.size() == 4 + 24);
    a = {}; a.ticks = "0, pi/2, sqrt(4)"; a.names = "a, $\\frac{T}{2}$, b";
    check("own places and names", textsOf(ticksOf(a, 0, 3, 200, 30, none)) == "a $\\frac{T}{2}$ b" && near(ticksOf(a, 0, 3, 200, 30, none).all[1].value, 1.5707963267948966, 1e-15));
    a = {}; a.step = "0.25"; a.minor = 4;
    check("own step", textsOf(ticksOf(a, 0, 1, 200, 40, none)) == "$0.00$ $0.25$ $0.50$ $0.75$ $1.00$" && ticksOf(a, 0, 1, 200, 40, none).all.size() == 5 + 16);
    a = {}; a.format = Axis::Prefix;
    check("prefixes", textsOf(ticksOf(a, 0, 2000, 200, 40, none)) == "$0$ $500$ $1$ k $1.5$ k $2$ k", textsOf(ticksOf(a, 0, 2000, 200, 40, none)));

    // These two never ended: a view where an axis goes away from the eye, and numbers with no digits left for the step
    for (const bool upright : {false, true}) for (const float range : {10.0f, 0.004f, 3e6f}) {
        Options o;
        Data d;
        d.space = true; d.upright = upright; d.range = range; d.eye = {3, 2, 4};
        d.matrix = glm::mat4(1);
        check("the box of a view along an axis", layout(o, d).panels.size() == 1);
    }
    check("numbers very far from 0", ticksOf({}, 1e17, 1e17 + 64, 200, 40, none).all.size() < 20000);

    // The options go to the file and come back
    {
        Options o;
        check("normal options need no text", o.text().empty(), o.text());
        o.title = "Voltage of the coil, 100%"; o.y[2].log = true; o.x.low = "-pi/2"; o.legend = Options::Below; o.width = 17.8; o.share[1] = 0.5;
        o.notes.push_back({"1", "2|3", "Peak of $v_L$ = 3 V", 4, "0", "", 1});
        o.series["Rotor position"]["f_color"] = "ff0000";
        Options back;
        std::istringstream words(o.text());
        for (std::string w; words >> w;) back.set(w.substr(0, w.find('=')), w.substr(w.find('=') + 1));
        check("options in the file", back.text() == o.text() && back.title == o.title && back.notes.size() == 1 && back.notes[0].y == "2|3" && back.series["Rotor position"]["f_color"] == "ff0000" && back.y[2].log && back.x.low == "-pi/2", back.text());
        back.set("width", "nan"); back.set("height", "1e9"); back.set("columns", "-5"); back.set("note", "|||"); back.set("nothing", "1");
        check("wrong options", back.width == 17.8 && back.height == 60 && back.columns == 1 && back.notes.size() == 1);
    }

    // Exact points
    {
        Options o;
        const Data d = dataOf({"y = sin(x)"}, o, {-6, -4}, {6, 4});
        double worst = 0, first = 1e9, last = -1e9;
        size_t points = 0;
        for (const auto& l : d.series.at(0).lines) for (const auto& p : l) { worst = std::max(worst, std::fabs(p.y - std::sin(p.x))); first = std::min(first, p.x); last = std::max(last, p.x); points++; }
        check("points of a sine are exact", worst < 1e-12 && first < -6 && last > 6, std::to_string(worst));
        check("few points", points < 400, std::to_string(points));
        // Between two points the straight line is less than a hundredth of a point away from the curve
        const Panel p = layout(o, d).panels.at(0);
        double away = 0;
        for (const auto& l : d.series[0].lines) for (size_t i = 1; i < l.size(); i++) { const double x = (l[i].x + l[i - 1].x) / 2; away = std::max(away, std::fabs(p.toPage({x, (l[i].y + l[i - 1].y) / 2}).y - p.toPage({x, std::sin(x)}).y)); }
        check("the line is on the curve", away < 0.06, std::to_string(away));
        check("legend name", d.series[0].name == "$\\sin\\left(x\\right)$", d.series[0].name);
        const glm::dvec2 unit = (p.to - p.from) / (p.high - p.low);
        check("the scale of the screen stays", near(unit.x, unit.y, 1e-9 * unit.x) && near(p.from.x, -6, 1e-9) && near(p.to.x, 6, 1e-9));
    }
    {
        const Data d = dataOf({"y = 1/x"}, {}, {-5, -5}, {5, 5});
        bool crosses = false;
        for (const auto& l : d.series.at(0).lines) for (size_t i = 1; i < l.size(); i++) crosses |= l[i].x * l[i - 1].x < 0;
        check("a pole is not a line", !crosses && d.series[0].lines.size() == 2, std::to_string(d.series[0].lines.size()));
    }
    {
        const Data d = dataOf({"x^2 + y^2 = 4", "x^2 + y^2 < 9 {x > 0}", "(x-1)^2 + y^2 <= 1/4"}, {}, {-5, -4}, {5, 4});
        double worst = 0;
        for (const auto& l : d.series.at(0).lines) for (const auto& p : l) worst = std::max(worst, std::fabs(glm::length(p) - 2));
        check("circle", worst < 1e-3 && !d.series[0].lines.empty(), std::to_string(worst));
        const auto area = [](const Series& s) { double all = 0; for (const auto& l : s.region) for (size_t i = 0; i < l.size(); i++) { const auto &p = l[i], &q = l[(i + 1) % l.size()]; all += (p.x * q.y - p.y * q.x) / 2; } return all; };
        check("area of half a circle", near(area(d.series.at(1)), 4.5 * 3.14159265, 0.03), std::to_string(area(d.series.at(1))));
        check("area of a small circle", near(area(d.series.at(2)), 0.25 * 3.14159265, 0.004), std::to_string(area(d.series.at(2))));
        check("< is dashed", d.series[1].dash == 2 && d.series[2].dash == 1);
    }
    {
        const Data d = dataOf({"1 < x^2 + y^2 < 4", "y < x"}, {}, {-3, -3}, {3, 3});
        double all = 0;
        for (const auto& l : d.series.at(0).region) for (size_t i = 0; i < l.size(); i++) { const auto &p = l[i], &q = l[(i + 1) % l.size()]; all += (p.x * q.y - p.y * q.x) / 2; }
        check("a region with a hole", near(all, 3 * 3.14159265, 0.02) && d.series[0].region.size() == 2, std::to_string(all));
        check("a region below a line", !d.series.at(1).region.empty());
    }
    {
        Options o;
        o.x.log = o.y[0].log = true; o.x.low = "1"; o.x.high = "1000"; o.y[0].low = "0.001"; o.y[0].high = "1";
        const Data d = dataOf({"y = 1/sqrt(1 + (x/50)^2)"}, o, {1, 0.001}, {1000, 1});
        double worst = 0;
        for (const auto& l : d.series.at(0).lines) for (const auto& p : l) worst = std::max(worst, std::fabs(p.y * std::hypot(1, p.x / 50) - 1));
        check("axes with logarithms", worst < 1e-9 && d.series[0].lines[0].size() > 10 && d.series[0].lines[0].size() < 200, std::to_string(worst));
        files("filter", o, d);
    }
    // Simplification
    {
        std::vector<glm::dvec2> line;
        for (int i = 0; i <= 10000; i++) line.push_back({i * 0.02, 30 * std::sin(i * 0.002)});
        const auto less = simpler(line, 0.02);
        double worst = 0;
        size_t k = 0;
        for (const auto& p : line) { while (less[k + 1].x < p.x - 1e-12) k++; const double s = (p.x - less[k].x) / (less[k + 1].x - less[k].x); const glm::dvec2 q = less[k + 1] - less[k]; worst = std::max(worst, std::fabs(less[k].y + s * q.y - p.y) * q.x / glm::length(q)); }
        check("simpler line", worst < 0.0201 && less.size() < 300, std::to_string(worst) + " " + std::to_string(less.size()));
    }

    // Files
    {
        Options o;
        files("sine", o, dataOf({"y = sin(x)", "y = cos(x)/2", "y = x^2/8", "(1, sin(1))"}, o, {-6.3, -2.5}, {6.3, 2.5}));
        o.frame = Options::Middle; o.grid = 0; o.legend = Options::Below;
        files("middle", o, dataOf({"y = x^3 - 3x", "y < x^2 - 1", "x^2 + y^2 = 4"}, o, {-3, -3}, {3, 3}));
        o = {}; o.frame = Options::Left; o.marks = 1; o.x.format = Axis::Pi; o.legend = Options::Right; o.title = "Harmonics of a square wave"; o.width = 14; o.scale = Options::Free; o.colors = Options::Black;
        o.x.label = "Angle $\\omega t$"; o.y[0].label = "Voltage $v/V_{DC}$";
        files("harmonics", o, dataOf({"y = 4/pi sin(x)", "y = 4/pi (sin(x) + sin(3x)/3)", "y = 4/pi \\sum_{n=0}^{20} sin((2n+1)x)/(2n+1)"}, o, {0, -1.5}, {12.6, 1.5}));
    }
    {
        // Two graphs with the same time, as the ones of a converter
        Options o;
        o.height = 7; o.x.factor = "1000000"; o.x.label = "Time $t$ (\xC2\xB5s)"; o.y[0].label = "$v_L$ (V)"; o.y[1].label = "$i_L$ (A)"; o.notes.push_back({"3e-6", "2.2", "$\\Delta i_L$", 0, "5e-6", "2.45", 1});
        Data d;
        d.low = {0, 0}; d.high = {2e-5, 1}; d.low.y = d.high.y = NAN;
        Series v, i;
        v.name = "$v_L$"; v.color = {0.12f, 0.4f, 0.7f}; v.data = i.data = true; i.panel = 1; i.name = "$i_L$"; i.color = {0.75f, 0.15f, 0.15f};
        v.lines = {{{0, 7}, {5e-6, 7}, {5e-6, -5}, {1e-5, -5}, {1e-5, 7}, {1.5e-5, 7}, {1.5e-5, -5}, {2e-5, -5}}}; i.lines = {{{0, 1.5}, {5e-6, 2.5}, {1e-5, 1.5}, {1.5e-5, 2.5}, {2e-5, 1.5}}};
        d.series = {v, i};
        const Drawing two = layout(o, d);
        check("two panels", two.panels.size() == 2 && near(two.panels[0].low.x, two.panels[1].low.x, 1e-9) && two.panels[0].low.y > two.panels[1].high.y);
        files("converter", o, d);
        // Measurements
        Options m;
        Data e;
        Series points;
        points.data = true; points.plot = 4; points.name = "Measured, 5% of error"; points.errors = {0.2, 0.3, 0.2, 0.4, 0.3}; points.lines = {{{1, 2.1}, {2, 3.9}, {3, 6.2}, {4, 7.8}, {5, 10.1}}};
        Series bars = points;
        bars.errors.clear(); bars.plot = 2; bars.name = "Bars"; bars.color = {0.2f, 0.5f, 0.3f};
        e.series = {bars, points}; e.x = "Current (A)"; e.y[0] = "Force (N)";
        files("measured", m, e);
    }
    {
        // What the user writes in Error, for the points of a table
        const auto errors = [](const std::string& text) {
            return dataOf({"k = 2"}, {}, {0, -8}, {4, 8}, [&](Graph& g) { g.expressions[g.addTable("1,2;2,-4;3,6")].start["f_error"] = text; });
        };
        const auto same = [](const Data& d, std::vector<double> right) { return d.series.size() == 1 && d.series[0].errors.size() == right.size() && std::equal(right.begin(), right.end(), d.series[0].errors.begin(), [](double a, double b) { return near(a, b, 1e-12); }); };
        check("without errors", same(errors(""), {}));
        check("the same error for all", same(errors("0.1"), {0.1, 0.1, 0.1}));
        check("a percentage", same(errors("5%"), {0.1, 0.2, 0.3}));
        check("a formula with a slider", same(errors("0.1 k + 0.01 x"), {0.21, 0.22, 0.23}));
        check("an error that is wrong", !errors("0.1 +").problem.empty() && !errors("y = 2").problem.empty());
        Options a, b;
        a.width = 17; a.frame = Options::Left; a.title = "One"; a.x.low = "2"; b.title = "Two"; b.file = "two.pdf";
        b.takeLook(a);
        check("the look of another figure", b.width == 17 && b.frame == Options::Left && b.title == "Two" && b.file == "two.pdf" && b.x.low.empty());
    }
    {
        // Letters and files
        check("escaped for LaTeX", forLatex("5% of R_1 & $x_1$") == "5\\% of R\\_1 \\& $x_1$", forLatex("5% of R_1 & $x_1$"));
        check("size of a text", write("AV", 10).width > 5 && near(write("AV", 20).width, 2 * write("AV", 10).width, 1e-6));
        check("fraction is taller", write("$\\frac{a}{b}$", 10).ascent > write("$a$", 10).ascent + 2);
    }
    std::cout << passed << "/" << total << " passed" << std::endl;
    return passed != total;
}
