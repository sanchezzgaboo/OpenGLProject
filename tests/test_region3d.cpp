// Solid regions of the 3D graph, F(x, y, z) < 0: their volume and their centre against exact formulas and against the integrals that
// the program calculates with another method. Then stems in 3D
#include "document/graph.h"
#include "numeric/region3d.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <functional>
#include <random>

static int passed = 0, total = 0;
static double slowest = 0;
static std::string slow;
static const double pi = 3.14159265358979323846;
static void result(bool good, const std::string& text) {
    total++;
    if (good) passed++; else std::printf("FAILED: %s\n", text.c_str());
}
static std::string n(double v) { char t[40]; std::snprintf(t, sizeof t, "%.8g", v); return t; }

static SolidSize sizeOf(const std::string& F) {
    const auto tape = Tape::build(parseStatement(F, {}).lhs, {}, {}, {"x", "y", "z"});
    const auto start = std::chrono::steady_clock::now();
    const SolidSize s = measureSolid(*tape);
    const double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    if (t > slowest) { slowest = t; slow = F; }
    return s;
}
// F < 0 has this volume and this centre
static void solid(const std::string& F, double volume, glm::dvec3 centre = glm::dvec3(0), double within = 5e-5) {
    const SolidSize s = sizeOf(F);
    const double size = std::cbrt(volume);
    result(s.closed && !s.empty && std::fabs(s.volume - volume) < within * volume, F + " < 0: volume " + n(s.volume) + ", expected " + n(volume) + (s.closed ? "" : " (without end)"));
    result(s.sure <= volume * (1 + 1e-9), F + " < 0: the boxes that are inside have " + n(s.sure) + ", more than " + n(volume));
    result(glm::length(s.centre - centre) < 10 * within * size, F + " < 0: centre " + n(s.centre.x) + " " + n(s.centre.y) + " " + n(s.centre.z));
}
static void endless(const std::string& F) { result(!sizeOf(F).closed, F + " < 0 has no end"); }

static Graph list(const std::vector<std::string>& lines) {
    Graph g;
    g.is3D = true;
    g.expressions.clear();
    for (const std::string& l : lines) g.add(l);
    g.analyze(); g.wait();
    return g;
}
static double volumeOf(const Graph& g, size_t i) {
    for (const Row& r : g.expressions[i].found) if (r.label == "Volume") {
        std::string t = r.latex;
        const size_t at = t.find("\\cdot 10^{");
        return std::atof(t.c_str()) * (at == std::string::npos ? 1 : std::pow(10.0, std::atoi(t.c_str() + at + 10)));
    }
    return NAN;
}

int main(int count, char** lines) {
    if (count > 1) {
        const Graph g = list(std::vector<std::string>(lines + 1, lines + count));
        for (const Expression& e : g.expressions) { std::printf("kind %d %s %s\n", (int)e.kind, e.error.c_str(), e.note.c_str()); for (const Row& r : e.found) std::printf("   %s %s\n", r.label.c_str(), r.latex.c_str()); }
        return 0;
    }
    // Exact volumes
    solid("x^2 + y^2 + z^2 - 4", 4.0 / 3 * pi * 8);
    solid("x^2 + y^2 + z^2 - 0.0001", 4.0 / 3 * pi * 1e-6);
    solid("(x - 3)^2 + (y + 2)^2 + (z - 1)^2 - 1", 4.0 / 3 * pi, {3, -2, 1});
    solid("(x - 300)^2 + (y + 200)^2 + (z - 100)^2 - 2500", 4.0 / 3 * pi * 125000, {300, -200, 100});
    solid("x^2/9 + y^2/4 + z^2 - 1", 4.0 / 3 * pi * 6);
    solid("max(abs(x) - 1, abs(y) - 2, abs(z) - 3)", 48);
    solid("max(-x, -y, -z, x + y + z - 1)", 1.0 / 6, glm::dvec3(0.25));
    solid("max(x^2 + y^2 - 1, abs(z) - 1)", 2 * pi);
    solid("max(x^2 + y^2 - z^2, -z, z - 2)", 8 * pi / 3, {0, 0, 1.5});
    solid("max(x^2 + y^2 - z, z - 1)", pi / 2, {0, 0, 2.0 / 3});
    solid("max(x^2 + y^2 + z^2 - 1, -z)", 2 * pi / 3, {0, 0, 0.375});
    solid("(sqrt(x^2 + y^2) - 2)^2 + z^2 - 0.25", 2 * pi * pi * 2 * 0.25, glm::dvec3(0), 2e-4);
    solid("max(x^2 + y^2 - 1, x^2 + z^2 - 1)", 16.0 / 3);                                  // two cylinders of Steinmetz
    solid("max(x^2 + y^2 - 1, x^2 + z^2 - 1, y^2 + z^2 - 1)", 8 * (2 - std::sqrt(2.0)));      // and three
    solid("abs(x) + abs(y) + abs(z) - 1", 4.0 / 3);
    solid("x^4 + y^4 + z^4 - 1", 8 * std::pow(std::tgamma(1.25), 3) / std::tgamma(1.75));
    solid("max(1 - x^2 - y^2 - z^2, x^2 + y^2 + z^2 - 4)", 4.0 / 3 * pi * 7);                // hollow
    solid("max(x^2 + y^2 + z^2 - 1, (x - 1)^2 + y^2 + z^2 - 1)", 5 * pi / 12, {0.5, 0, 0});    // two balls

    // Boxes that were turned at random: the planes are not the ones of the grid
    std::mt19937 random(5);
    std::uniform_real_distribution<double> u(-1, 1);
    for (int k = 0; k < 12; k++) {
        const double a = 3 * u(random), b = 3 * u(random), h = 0.4 + std::fabs(u(random));
        char t[600];
        const double c = std::cos(a), s = std::sin(a), d = std::cos(b), e = std::sin(b);
        std::snprintf(t, sizeof t, "max(abs((%.15g) x + (%.15g) y) - 1, abs((%.15g) x + (%.15g) y + (%.15g) z) - %.15g, abs((%.15g) x + (%.15g) y + (%.15g) z) - 0.5)", c, s, -s * d, c * d, e, h, s * e, -c * e, d);
        solid(t, 4 * h, glm::dvec3(0), 2e-4);
    }

    endless("x^2 + y^2 - 1"); endless("z"); endless("x^2 + y^2 - z^2 - 1"); endless("sin(x) + sin(y) + sin(z)"); endless("1 - x^2 - y^2 - z^2");
    result(sizeOf("x^2 + y^2 + z^2 + 1").empty, "nothing is inside");

    // As they are written in the list, against the integrals of the program
    const auto line = [](const std::string& text, double volume) {
        const Graph g = list({text});
        const Expression& e = g.expressions[0];
        result(e.error.empty() && e.kind == Kind::Implicit3D && e.solid && std::fabs(volumeOf(g, 0) - volume) < 1e-3 * volume, text + ": volume " + n(volumeOf(g, 0)) + ", expected " + n(volume) + " " + e.error);
    };
    line("x^2 + y^2 + z^2 < 4", 32 * pi / 3);
    line("4 > x^2 + y^2 + z^2", 32 * pi / 3);
    line("x^2 + y^2 + z^2 <= 4 {z > 0}", 16 * pi / 3);
    line("x^2 + y^2 < z {z < 1}", pi / 2);
    line("1 < x^2 + y^2 + z^2 < 4", 28 * pi / 3);
    line("rho < 2", 32 * pi / 3);
    line("z < 4 - x^2 - y^2 {z > 0}", 8 * pi);
    line("R = {x^2 + y^2 < 1, 0 < z < 3}", 3 * pi);
    const auto both = [](const std::string& region) {
        const Graph g = list({"R = " + region, "V = \\iiint_{R} 1 dV"});
        const auto v = g.constants.find("V");
        const double with = v == g.constants.end() ? NAN : v->second.re, boxes = volumeOf(g, 0);
        result(std::fabs(with - boxes) < 1e-3 * std::fabs(with), region + ": boxes " + n(boxes) + ", iiint " + n(with) + " " + g.expressions[0].error + g.expressions[1].error);
    };
    both("{x^2 + y^2 + z^2 < 4, z > 1}");
    both("{x > 0, y > 0, z > 0, x + 2 y + 3 z < 6}");
    both("{x^2 + y^2 < z, z < 2 - x}");
    both("{0 < x < 1, 0 < y < x, 0 < z < x y}");
    both("{0 < x < 20, 0 < y < 1/50, 0 < z < 1 + x y}");
    both("{x^2 + y^2 + z^2 < 9, x^2 + y^2 > 1}");
    {
        const Graph g = list({"x^2 + y^2 < 1"});
        result(g.expressions[0].kind == Kind::Implicit3D && std::isnan(volumeOf(g, 0)) && !g.expressions[0].found.empty(), "a cylinder without end has no volume");
    }
    {
        Graph g = list({"a = 2", "x^2 + y^2 + z^2 < a^2"});
        g.expressions[1].start["open"] = "y";
        g.expressions[1].start["openat"] = "a/4";
        g.analyze();
        result(g.expressions[1].openAxis == 1 && std::fabs(g.expressions[1].openAt - 0.5) < 1e-12, "the plane that cuts it can use a slider");
    }

    // Stems
    const auto stems = [](const std::string& text, size_t count, const std::function<glm::dvec3(const glm::dvec3&)>& tip) {
        const Graph g = list({text});
        const Expression& e = g.expressions[0];
        bool good = e.error.empty() && e.kind == Kind::Stem && e.stems.size() == count;
        for (const auto& [from, to] : e.stems) good = good && glm::length(to - tip(from)) < 1e-9;
        result(good, text + ": " + std::to_string(e.stems.size()) + " stems, expected " + std::to_string(count) + " " + e.error);
    };
    stems("stem_(n=0)^5 n^2/5", 6, [](const glm::dvec3& p) { return glm::dvec3(p.x, 0, p.x * p.x / 5); });
    stems("stem_(n=0)^3 stem_(m=1)^4 n m/4", 16, [](const glm::dvec3& p) { return glm::dvec3(p.x, p.y, p.x * p.y / 4); });
    stems("stem_(n=0)^7 e^(j pi n/4)", 8, [](const glm::dvec3& p) { return glm::dvec3(p.x, std::cos(pi * p.x / 4), std::sin(pi * p.x / 4)); });

    std::printf("%d/%d passed. The slowest took %.2f s: %s\n", passed, total, slowest, slow.c_str());
    return passed == total ? 0 : 1;
}
