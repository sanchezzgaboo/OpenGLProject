// Induced currents and heat in 3D, against measurements, against the elements in 2D and against formulas.
// cmake --build build --target tests_solid
#include "graph.h"
#include "solid.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>

using glm::dvec3;
static const double PI = 3.14159265358979323846;
static int passed = 0, total = 0;

static void check(const std::string& name, double value, double expected, double tolerance) {
    total++;
    const bool good = std::fabs(value - expected) <= tolerance * std::max(std::fabs(expected), 1e-300);
    if (good) passed++;
    std::printf("%s%s: %.6g, expected %.6g (%.2g %%)\n", good ? "" : "FAILED: ", name.c_str(), value, expected, 100 * std::fabs(value / expected - 1));
}

struct Problem {
    MaterialRequest r;
    explicit Problem(double hertz, int study = FemProblem::Magnetic) { r.options.unit = 1; r.options.hertz = hertz; r.options.study = study; }
    void add(BuildPart part, const std::string& material, std::map<std::string, double> amounts = {}) {
        MaterialPiece p;
        p.material = material; p.amounts = amounts; p.id = (int)r.pieces.size() + 1;
        if (amounts.count("turns")) part.turns = amounts["turns"];
        r.pieces.push_back(p); r.parts.push_back(part);
    }
    SolidSolution solve(int bricks) const {
        const auto start = std::chrono::steady_clock::now();
        std::vector<double> degrees;
        SolidSolution s = r.options.study == FemProblem::Heat ? solveSolidHeat(r, bricks, degrees) : solveSolid(r, bricks);
        std::printf("   %d x %d x %d points, %d steps, %.1f s %s%s\n", s.size[0], s.size[1], s.size[2], s.steps, std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count(), s.error.c_str(), s.warning.c_str());
        return s;
    }
};
static BuildPart block(dvec3 from, dvec3 to) { BuildPart p; const dvec3 l = to - from; p.width = l.x; p.height = l.y; p.depth = l.z; p.at = (from + to) / 2.0; return p; }
static BuildPart cylinder(double radius, double hole, double length, int axis = 1) { BuildPart p; p.kind = BuildPart::Cylinder; p.radius = radius; p.hole = hole; p.length = length; p.axis = axis; return p; }
static BuildPart coil(double hole, double thick, double length) { BuildPart p; p.kind = BuildPart::Coil; p.around = BuildPart::Round; p.hole = hole; p.thick = thick; p.length = length; return p; }

// TEAM problem 7: a plate of aluminium with a hole that is not in its center, under a coil. K. Fujiwara and T. Nakata, COMPEL 9 (1990).
// The numbers are measurements, in gauss and in 1e6 A/m2, at two moments of the turn: www.compumag.org/wp/team
static void team7(double hertz) {
    static const double field[2][17][4] = {
        {{-4.90, -1.16, -3.63, -1.38}, {-17.88, 2.84, -18.46, 1.20}, {-22.13, 4.15, -23.62, 2.15}, {-20.19, 4.00, -21.59, 1.63}, {-15.67, 3.07, -16.09, 1.10}, {0.36, 2.31, 0.23, 0.27}, {43.64, 1.89, 44.35, -2.28}, {78.11, 4.97, 75.53, -1.40}, {71.55, 12.61, 63.42, 4.17},
         {60.44, 14.15, 53.20, 3.94}, {53.91, 13.04, 48.66, 4.86}, {52.62, 12.40, 47.31, 4.09}, {53.81, 12.05, 48.31, 3.69}, {56.91, 12.27, 51.26, 4.60}, {59.24, 12.66, 53.61, 3.48}, {52.78, 9.96, 46.11, 4.10}, {27.61, 2.36, 24.96, 0.98}},
        {{-1.83, -1.63, -0.86, -1.35}, {-8.50, -0.60, -7.00, -0.71}, {-13.60, -0.43, -11.58, -0.81}, {-15.21, 0.11, -13.36, -0.67}, {-14.48, 1.26, -13.77, 0.15}, {-5.62, 3.40, -6.74, 1.39}, {28.77, 6.53, 24.63, 2.67}, {60.34, 10.25, 53.19, 3.00}, {61.84, 11.83, 54.89, 4.01},
         {56.64, 11.83, 50.72, 3.80}, {53.40, 11.01, 48.03, 4.00}, {52.36, 10.58, 47.13, 3.02}, {53.93, 10.80, 48.25, 2.20}, {56.82, 10.54, 51.35, 2.78}, {59.48, 10.62, 53.35, 1.58}, {52.08, 9.03, 45.37, 1.37}, {26.56, 1.79, 24.01, 0.93}}};
    // Along the face at the side of the coil. The official table says z = 0, but its title is exchanged with the other one: this side has the
    // largest currents, as the elements in 2D say (see "plate"), and COMSOL uses these same numbers for z = 19 mm in its example of this problem
    static const double near[12][5] = {{0, 0.461, -0.662, 1.057, -0.915}, {18, 0.621, -0.644, 1.597, -1.036}, {126, 1.573, -1.027, 4.163, -2.328}, {144, 0.556, -0.757, 1.143, -1.193}, {162, 0.237, -0.364, 0.672, -0.613}, {180, 0.097, -0.149, 0.307, -0.259},
        {198, -0.034, 0.015, -0.050, 0.061}, {216, -0.157, 0.154, -0.370, 0.334}, {234, -0.305, 0.311, -0.749, 0.674}, {252, -0.478, 0.508, -1.205, 1.064}, {270, -0.660, 0.747, -1.575, 1.404}, {288, -1.217, 1.034, -2.583, 2.331}};
    Problem p(hertz);
    p.add(block({0, 0, 0}, {29.4, 29.4, 1.9}), "custom", {{"conductivity", 3.526e7}});
    p.add(block({1.8, 1.8, 0}, {12.6, 12.6, 1.9}), "air");
    BuildPart c;
    c.kind = BuildPart::Coil; c.around = BuildPart::Square; c.axis = 2; c.width = c.depth = 15; c.thick = 2.5; c.length = 10; c.at = {19.4, 10, 9.9};
    p.add(c, "copper", {{"turns", 1}, {"current", 2742}});
    const SolidSolution s = p.solve(120000);
    const int at = hertz > 100 ? 2 : 0;
    for (int line = 0; line < 2; line++) {
        double wrong = 0, all = 0;
        for (int i = 0; i < 17; i++) for (const int quarter : {0, 1}) {
            const double value = 1e4 * s.at({1.8 * i, line ? 14.4 : 7.2, 3.4}, s.phase + quarter * PI / 2).z, measured = field[line][i][at + quarter];
            wrong += std::pow(value - measured, 2); all += measured * measured;
            if (line == 0 && i % 4 == 0) std::printf("   x = %5.1f mm, %2d deg: %7.2f G, measured %7.2f\n", 18.0 * i, 90 * quarter, value, measured);
        }
        check("TEAM 7 at " + std::to_string((int)hertz) + " Hz, difference of B along the line " + (line ? "A2-B2" : "A1-B1"), 1 + std::sqrt(wrong / all), 1, hertz > 100 ? 0.11 : 0.06);
    }
    double wrong = 0, all = 0;
    for (const auto& u : near) {
        if (u[0] == 0 || u[0] == 18 || u[0] == 126) continue;                      // at the edges the density changes too much
        for (const int quarter : {0, 1}) {
            const double value = 1e-6 * s.current({u[0] / 10, 7.2, 1.9 - 1e-6}, s.phase + quarter * PI / 2).y, measured = u[1 + at + quarter];
            wrong += std::pow(value - measured, 2); all += measured * measured;
            if ((int)u[0] % 36 == 0) std::printf("   x = %5.1f mm, %2d deg: %7.3f MA/m2, reference %7.3f\n", u[0], 90 * quarter, value, measured);
        }
    }
    check("TEAM 7, difference of the currents of the plate", 1 + std::sqrt(wrong / all), 1, 0.2);
}

// Things that turn around the axis y, with the triangles of the drawing in 2D
struct Flat {
    std::shared_ptr<const FemSolution> s, magnetic;
    Flat(double hertz, int study, const std::vector<std::tuple<std::string, std::map<std::string, std::string>, std::string>>& pieces) {
        Graph g;
        g.materials = true; g.mat.round = true; g.mat.study = study;
        char t[40]; std::snprintf(t, sizeof t, "%.17g", hertz); g.mat.frequency = t;
        for (const auto& [text, start, current] : pieces) { Expression& e = g.expressions[g.add(text)]; e.start = start; e.current = current; }
        g.analyze();
        solveMaterials(g.pieces(), [&](MaterialPicture q) { s = q.solution; magnetic = q.magnetic; if (!q.error.empty()) std::printf("%s\n", q.error.c_str()); });
    }
};

int main(int count, char** given) {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    const std::string only = count > 1 ? given[1] : "";
    const auto wanted = [&](const char* name) { return only.empty() || only == name; };
    if (wanted("team50")) team7(50);
    if (wanted("team200")) team7(200);
    if (wanted("round")) {
        for (const auto& [name, hole, material, hertz, tolerance] : std::vector<std::tuple<std::string, double, std::string, double, double>>{{"Disc of copper", 0, "copper", 200, 0.06}, {"Ring of copper", 1.2, "copper", 500, 0.06}, {"Ring of stainless steel", 1.2, "stainless", 5000, 0.07}}) {
            Problem p(hertz);
            p.add(cylinder(2, hole, 1), material);
            BuildPart c = coil(2.5, 0.5, 1);
            c.at.y = 1;
            p.add(c, "copper", {{"turns", 100}, {"current", 1}});
            const SolidSolution s = p.solve(120000);
            char a[60]; std::snprintf(a, sizeof a, "%g<x<2 \\left\\{-0.5<y<0.5\\right\\}", hole);
            const Flat f(hertz, FemProblem::Magnetic, {{a, {{"of", material}}, ""}, {"2.5<x<3 \\left\\{0.5<y<1.5\\right\\}", {{"turns", "100"}}, "1"}});
            check(name + ": watts", s.induced, f.s->parts[0].lost, tolerance);
            check(name + ": the coil gives them", (s.coils[0].volts.real() - s.coils[0].resistance) / 2, s.induced, 0.003);
            check(name + ": inductance of the coil", s.inductance[0], f.s->parts[1].linkage.real(), 0.03);
            check(name + ": force", s.parts[0].force.y, f.s->parts[0].force.y, 0.1);
        }
    }
    if (wanted("plate")) {
        // A thick plate that hides the field, as the one of TEAM 7 at 200 Hz
        Problem p(200);
        p.add(cylinder(15, 0, 1.9), "custom", {{"conductivity", 3.526e7}});
        BuildPart c = coil(7.5, 2.5, 10);
        c.at.y = 8.95;
        p.add(c, "copper", {{"turns", 1}, {"current", 2742}});
        const SolidSolution s = p.solve(120000);
        const Flat f(200, FemProblem::Magnetic, {{"0<x<15 \\left\\{-0.95<y<0.95\\right\\}", {{"of", "custom"}, {"conductivity", "3.526*10^7"}}, ""}, {"7.5<x<10 \\left\\{3.95<y<13.95\\right\\}", {{"turns", "1"}}, "2742"}});
        double strong = 1;
        for (const dvec3 at : {dvec3(0.01, 2.45, 0), dvec3(4, 2.45, 0), dvec3(12, 2.45, 0), dvec3(0.01, -2, 0)}) {
            std::complex<double> v; FemSolution::Field g{0, 0}; int r;
            if (at.x < 1 && at.y > 0) strong = s.strength(at);
            f.s->at({at.x, at.y}, v, g, r);
            const std::complex<double> here(s.at(at, s.phase).y, -s.at(at, s.phase + PI / 2).y);
            std::printf("   %.4g %+.4gj, in 2D %.4g %+.4gj mT\n", 1e3 * here.real(), 1e3 * here.imag(), 1e3 * g.y.real(), 1e3 * g.y.imag());
            check("Field near a thick plate, difference", 1 + std::abs(here - g.y) / strong, 1, 0.04);
        }
        // The density of the currents in the face that sees the coil, in the middle, and in the other face, with its phase
        double most = 0, wrong = 0;
        for (const double y : {0.949, 0.0, -0.949}) for (const double x : {4.0, 7.0, 9.0, 12.0}) {
            std::complex<double> v; FemSolution::Field g{0, 0}; int r;
            f.s->at({x, y}, v, g, r);
            const std::complex<double> flat = f.s->current({x, y}, r, v), here(s.current({x, y, 0.01}, s.phase).z, -s.current({x, y, 0.01}, s.phase + PI / 2).z);
            most = std::max(most, std::abs(flat)); wrong = std::max(wrong, std::abs(here + flat));      // the axis z of the drawing in 2D goes the other way
            std::printf("   x = %4.1f, y = %5.2f: %7.3f %+7.3fj, in 2D %7.3f %+7.3fj MA/m2\n", x, y, 1e-6 * here.real(), 1e-6 * here.imag(), 1e-6 * flat.real(), 1e-6 * flat.imag());
        }
        check("Currents inside of a thick plate, worst difference", 1 + wrong / most, 1, 0.04);
        check("Watts of a thick plate", s.induced, f.s->parts[0].lost, 0.05);
    }
    if (wanted("circuit")) {
        // A ring that is closed is the short circuit of a transformer
        Problem p(50);
        BuildPart core;
        core.kind = BuildPart::Core; core.width = 6; core.height = 6; core.depth = 1.2; core.leg = 1.2;
        p.add(core, "custom", {{"mu", 2000}});
        BuildPart c = coil(1, 0.4, 2);
        c.at.x = -2.4;
        p.add(c, "copper", {{"winding", 1}, {"turns", 200}, {"feed", 1}});
        BuildPart ring = cylinder(1.3, 1, 0.5);
        ring.at.x = 2.4;
        p.add(ring, "copper");
        const SolidSolution s = p.solve(120000);
        const double ohms = 2 * PI * 0.0115 / (5.8e7 * 0.003 * 0.005), amperes = std::sqrt(2 * s.induced / ohms);
        check("Current of a closed ring in a core", amperes, 200 * std::abs(s.coils[0].amperes), 0.08);
        check("Its power", s.coils[0].gives, s.lost, 0.003);
    }
    if (wanted("iron")) {
        // Iron that saturates and has currents
        Problem p(50);
        p.add(cylinder(0.5, 0, 3), "custom", {{"mu", 500}, {"saturation", 1.6}, {"conductivity", 5e5}});
        p.add(coil(0.8, 0.5, 3), "copper", {{"turns", 300}, {"current", 6}});
        const SolidSolution s = p.solve(120000);
        const Flat f(50, FemProblem::Magnetic, {{"0<x<0.5 \\left\\{-1.5<y<1.5\\right\\}", {{"of", "custom"}, {"mu", "500"}, {"saturation", "1.6"}, {"conductivity", "5*10^5"}}, ""}, {"0.8<x<1.3 \\left\\{-1.5<y<1.5\\right\\}", {{"turns", "300"}}, "6"}});
        check("Iron that saturates: watts", s.induced, f.s->parts[0].lost, 0.06);
        check("Iron that saturates: energy", s.energy, 2 * f.s->energy, 0.06);
    }
    if (wanted("heat")) {
        {   // One that conducts very well has only one temperature, and its real surface matters
            Problem p(0, FemProblem::Heat);
            p.add(cylinder(2, 0, 3, 2), "copper", {{"watts", 5}});
            const SolidSolution s = p.solve(60000);
            check("Heat of a cylinder", s.hottest - 20, 5 / (10 * 2 * PI * 0.02 * (0.02 + 0.03)), 0.03);
            check("All of it goes to the air", s.cooled, 5, 1e-5);
        }
        {   // A long cylinder that conducts badly: its center is hotter by q r^2 / (4 k)
            Problem p(0, FemProblem::Heat);
            p.add(cylinder(1, 0, 12), "custom", {{"watts", 20}, {"conduction", 1}});
            const SolidSolution s = p.solve(120000);
            const double q = 20 / (PI * 1e-4 * 0.12);
            check("Center of a rod against its surface", s.value(SolidSolution::Heat, {0.01, 0, 0.01}) - s.value(SolidSolution::Heat, {0.7, 0, 0.01}), q * 0.49e-4 / 4, 0.03);
            check("Its center", s.value(SolidSolution::Heat, {0.01, 0, 0.01}) - 20, q * 0.01 / 20 + q * 1e-4 / 4, 0.02);
        }
        {   // A fin: a bar with one end at 100 degrees
            Problem p(0, FemProblem::Heat);
            p.add(block({-1, -1, -1}, {0, 1, 1}), "copper", {{"hot", 100}});
            p.add(block({0, -0.2, -0.2}, {10, 0.2, 0.2}), "steel");
            const SolidSolution s = p.solve(120000);
            const double k = 50, m = std::sqrt(10 * 4 * 0.004 / (k * 0.004 * 0.004)), g = 10 / (m * k), l = 0.1;
            for (const double x : {0.03, 0.06, 0.1}) check("Fin at " + std::to_string(x), s.value(SolidSolution::Heat, {100 * x - 1e-6, 0, 0}) - 20, 80 * (std::cosh(m * (l - x)) + g * std::sinh(m * (l - x))) / (std::cosh(m * l) + g * std::sinh(m * l)), 0.01);
        }
        {   // Two layers: the temperature falls in the insulator
            Problem p(0, FemProblem::Heat);
            p.add(block({-3, 0, -3}, {3, 1, 3}), "copper", {{"hot", 80}});
            p.add(block({-3, 1, -3}, {3, 1.5, 3}), "custom", {{"conduction", 0.1}});
            p.add(block({-3, 1.5, -3}, {3, 2.5, 3}), "copper", {{"hot", 30}});
            const SolidSolution s = p.solve(60000);
            check("Middle of an insulator", s.value(SolidSolution::Heat, {0, 1.25, 0}), 55, 0.002);
        }
    }
    if (wanted("induction")) {
        // An induction heater: currents, heat, and a resistance that grows with it
        Problem p(400, FemProblem::Heat);
        p.add(cylinder(1.5, 0, 1), "aluminium");
        p.add(coil(2, 0.6, 1.5), "copper", {{"turns", 50}, {"current", 12}});
        const SolidSolution s = p.solve(100000);
        const Flat f(400, FemProblem::Heat, {{"0<x<1.5 \\left\\{-0.5<y<0.5\\right\\}", {{"of", "aluminium"}}, ""}, {"2<x<2.6 \\left\\{-0.75<y<0.75\\right\\}", {{"turns", "50"}}, "12"}});
        // Steps in place of a round edge: with these bricks the disc takes some percent less, so its rise is also checked for each watt
        check("Disc that is heated: watts", s.induced, f.magnetic->parts[0].lost, 0.08);
        check("Disc that is heated: rise for each watt", (s.parts[0].warm - 20) / s.induced, (f.s->parts[0].mean - 20) / f.magnetic->parts[0].lost, 0.03);
        check("Its coil: rise", s.parts[1].warm - 20, f.s->parts[1].mean - 20, 0.03);
        check("The air takes all", s.cooled, s.watts, 1e-4);
    }
    std::printf("%d of %d checks passed\n", passed, total);
    return passed == total ? 0 : 1;
}
