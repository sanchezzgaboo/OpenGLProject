// Transformers and inductors: against measured cores, against other programs and against formulas.
// cmake --build build --target tests_design
#include "physics/solid/design.h"
#include "physics/fem/fem.h"
#include "document/graph.h"
#include "physics/solid/solid.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>

using glm::dvec3;
using Complex = std::complex<double>;
static const double PI = 3.14159265358979323846;
static int passed = 0, total = 0;

static void check(const std::string& name, double value, double expected, double tolerance) {
    total++;
    const bool good = std::fabs(value - expected) <= tolerance * std::max(std::fabs(expected), 1e-300);
    if (good) passed++;
    std::printf("%s%s: %.6g, expected %.6g (%.2g %%)\n", good ? "" : "FAILED: ", name.c_str(), value, expected, 100 * (value / expected - 1));
}

struct Problem {
    MaterialRequest r;
    explicit Problem(double hertz) { r.options.unit = 2; r.options.hertz = hertz; }
    void add(BuildPart part, const std::string& material, std::map<std::string, double> amounts = {}) {
        MaterialPiece p;
        p.material = material; p.amounts = amounts; p.id = (int)r.pieces.size() + 1;
        if (amounts.count("turns")) part.turns = amounts["turns"];
        r.pieces.push_back(p); r.parts.push_back(part);
    }
};
// In mm
static BuildPart core(double width, double height, double leg, double depth, double gap) { BuildPart p; p.kind = BuildPart::Core; p.shape = BuildPart::E; p.width = width; p.height = height; p.leg = leg; p.depth = depth; p.gap = gap; return p; }
static BuildPart around(double width, double depth, double thick, double length) { BuildPart p; p.kind = BuildPart::Coil; p.width = width; p.depth = depth; p.thick = thick; p.length = length; return p; }

// Inductance for one turn of three E cores of ferrite N87 with a gap in the central leg. TDK measures them, and gives AL = K1 g^K2, in nH and mm:
// data sheets B66317 (February 2025), B66325 (October 2022) and B66387 (October 2024). The permeability is the one of the core without a gap
static void cores(int bricks) {
    struct Core { const char* name; double width, height, leg, depth, mu, k1, k2; };
    for (const Core& c : {Core{"E 25/13/7", 25.05, 25.1, 7.25, 7.25, 1620, 90, -0.731}, Core{"E 42/21/15", 42.15, 42.0, 11.95, 14.95, 1690, 272, -0.741}, Core{"E 65/32/27", 65.15, 65.0, 19.65, 27.0, 1730, 716, -0.762}})
        for (const double gap : {0.1, 0.5, 1.0, 2.0}) {
            if (gap < 0.2 && c.width > 60) continue;
            Problem p(10000);
            p.add(core(c.width, c.height, c.leg, c.depth, gap), "custom", {{"mu", c.mu}});
            const double window = (c.width - 2 * c.leg) / 2;
            p.add(around(c.leg + 0.24 * window, c.depth + 0.24 * window, 0.76 * window, 0.86 * (c.height - c.leg)), "copper", {{"turns", 100}, {"current", 0.01}});
            const auto start = std::chrono::steady_clock::now();
            const SolidSolution s = solveSolid(p.r, bricks);
            char name[80]; std::snprintf(name, sizeof name, "%s, gap %.1f mm, AL in nH (%.1f s, %d steps)", c.name, gap, std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count(), s.steps);
            const double AL = 1e9 * s.inductance[0] / 1e4;
            check(name, AL, c.k1 * std::pow(gap, c.k2), 0.14);
            // The same drawing with NGSolve 6.2.2608: curl elements of order 3 on tetrahedra
            struct Other { double width, gap, value; };
            for (const Other& o : {Other{25.05, 0.5, 161.96}, Other{25.05, 2.0, 59.03}, Other{42.15, 0.5, 477.54}, Other{65.15, 1.0, 735.78}}) if (o.width == c.width && o.gap == gap) check("   the same with NGSolve", AL, o.value, 0.05);
        }
}

// With a gauge the thickness of the coil is calculated. In mm
static BuildPart wound(BuildPart p, Gauge wire, double turns) { p.wire = wire; p.turns = turns; p.layers = layersOf(wire, turns, p.length / 1000); p.thick = p.layers.thick * 1000; return p; }
static std::map<std::string, double> amounts(const BuildPart& p, std::map<std::string, double> more) { more["turns"] = p.turns; more["wire"] = p.wire.copper; more["strands"] = p.wire.strands; more["fill"] = p.fill(1e-3); if (p.wire.wide > 0) more["foil"] = p.wire.wide; return more; }

// Bessel functions of a complex number
static std::complex<double> bessel(int n, std::complex<double> z) { std::complex<double> sum = 0, term = n ? z / 2.0 : 1.0; for (int k = 0; k < 200; k++) { sum += term; term *= -z * z / 4.0 / double((k + 1) * (k + 1 + n)); } return sum; }

static void wires() {
    check("AWG 24 in mm", 1000 * gaugeDiameter(24), 0.5106, 1e-3);
    check("AWG 10 in mm", 1000 * gaugeDiameter(10), 2.588, 1e-3);
    const Gauge one{0.5e-3, 1}, many{0.1e-3, 100};
    check("Enamel: diameter of a wire of 0.5 mm, that IEC 60317 allows up to 0.566 mm in grade 2", 1000 * one.outer(), 0.566, 0.02);
    const Layers l = layersOf(one, 100, 20e-3);
    check("Layers of 100 turns in 20 mm", l.count, 3, 0); check("Turns of each one", l.each, 35, 0);
    check("Metal of 100 strands of 0.1 mm, in mm2", 1e6 * many.area(), 0.7854, 1e-4);
    const double sigma = 5.8e7, d = 1e-3, mu0 = 4e-7 * PI;
    // One wire far from the others: exact, with Bessel functions
    for (const double hertz : {1e3, 1e4, 3e4, 1e5}) {
        const double w = 2 * PI * hertz;
        const std::complex<double> k = std::sqrt(std::complex<double>(0, -w * mu0 * sigma)), z = k * d / 2.0;
        char name[80]; std::snprintf(name, sizeof name, "Skin of a wire of 1 mm at %g kHz", hertz / 1000);
        check(name, woundMaterial(d, 0.1, sigma, hertz).skin, (z * bessel(0, z) / (2.0 * bessel(1, z))).real(), 0.05);
        // In a field that crosses it: the polarization of a cylinder, that for a few wires adds to the permeability
        const std::complex<double> each = -2.0 * bessel(1, z) / (z * bessel(0, z)) * 1.0 + 1.0;
        std::snprintf(name, sizeof name, "What a field across it loses at %g kHz", hertz / 1000);
        check(name, -woundMaterial(d, 0.1, sigma, hertz).mu.imag() / 0.1, std::fabs(2 * each.imag()), 0.08);
    }
}

// A round coil of one layer without a core, with the formula of Wheeler, and the resistance of its copper
static void air(int bricks) {
    Problem p(100);
    BuildPart c; c.kind = BuildPart::Coil; c.around = BuildPart::Round; c.hole = 10; c.length = 40;
    c = wound(c, {gaugeDiameter(20), 1}, 44);
    p.add(c, "copper", amounts(c, {{"current", 1}}));
    const Design d = designOf(p.r, bricks);
    const double r = 10 + c.thick / 2, copper = 44 * 2 * PI * r * 1e-3 / (5.8e7 * c.wire.area());
    check("Coil without a core: resistance", d.coil[0].direct, copper, 1e-3);
    check("Its inductance, against the integral of the rings of Maxwell, in uH", 1e6 * d.coil[0].inductance, 16.3502, 0.005);
}

// 3 layers of 12 turns of a wire of 0.5 mm around a hole of 10 mm, without a core. FEMM 4.2 with the 36 wires drawn one by one, and
// triangles smaller than a third of the skin depth: resistance divided by the one at 1 Hz, and uH
static void alternating(int bricks) {
    struct Other { double hertz, ratio, henries; };
    for (const Other& o : {Other{20000, 0.1361037 / 0.1166197, 12.3563}, Other{100000, 0.4794769 / 0.1166197, 12.0362}, Other{300000, 1.2575521 / 0.1166197, 11.4034}}) {
        Graph g;                                 // as it is written in the program
        g.materials = true;
        MaterialOptions& m = g.mat;
        m.unit = 2; m.frequency = std::to_string(o.hertz); m.round = true; m.space = false; m.detail = 1;
        const int at = g.addPart("coil", "", {{"around", "round"}, {"axis", "y"}, {"hole", "5"}, {"length", "6.8"}, {"turns", "36"}, {"wire", "0.5"}});
        g.expressions[at].current = "1";
        g.analyze();
        const std::string note = g.expressions[at].note;
        if (!note.empty()) std::printf("%s\n", note.c_str());
        MaterialPicture last;
        solveMaterials(g.pieces(), [&](MaterialPicture p) { last = std::move(p); });
        char name[100];
        const double direct = 36 * 2 * PI * (5 + 1.5 * 0.5629) * 1e-3 / (5.8e7 * PI * 0.25e-6 / 4);
        std::snprintf(name, sizeof name, "Resistance at %g kHz, by the one of a constant current, in 2D", o.hertz / 1000);
        check(name, last.solution ? 2 * last.solution->lost / direct : 0, o.ratio, 0.06);
        m.space = true;
        g.analyze();
        const Design d = designOf(g.pieces(), bricks);
        name[std::strlen(name) - 2] = '3';
        check(name, d.coil[0].ohms / d.coil[0].direct, o.ratio, 0.06);
        check("   Inductance in uH", 1e6 * d.coil[0].inductance, o.henries, 0.02);
    }
}

// The current where a core with a gap loses 10 % of its inductance. TDK gives it for its E cores, with its N87
static void saturation(int bricks) {
    for (const double gap : {0.5, 1.0}) {
        Problem p(0);
        p.add(core(25.05, 25.1, 7.25, 7.25, gap), "ferrite");
        const double window = (25.05 - 2 * 7.25) / 2;
        BuildPart c = around(7.25 + 0.24 * window, 7.25 + 0.24 * window, 0.76 * window, 0.86 * (25.1 - 7.25));
        c.turns = 100;
        p.add(c, "copper", {{"turns", 100}, {"current", 0.1}});
        Design d = designOf(p.r, bricks);
        bend(d, p.r, bricks, [] {});
        // I = (0.9 AL / K3)^(1 / K4) with 100 turns, at 100 degrees, that are the ones of the ferrite of the list
        const double AL = 90 * std::pow(gap, -0.731);
        char name[100]; std::snprintf(name, sizeof name, "E 25/13/7 with %.1f mm, 100 turns: amperes where it loses 10 %%", gap);
        check(name, d.saturates, std::pow(0.9 * AL / 125, -1 / 0.873), 0.08);
    }
}

// What must be true in any transformer
static void transformer(int count) {
    Problem p(50000);
    p.add(core(42.15, 42.0, 11.95, 14.95, 0), "ferrite");
    BuildPart a = wound(around(14, 17, 1, 26), {0.1e-3, 60}, 20);
    BuildPart b = wound(around(14 + 2 * a.thick + 0.4, 17 + 2 * a.thick + 0.4, 1, 26), {0.1e-3, 200}, 5);
    p.add(a, "copper", amounts(a, {{"winding", 1}, {"feed", 100}}));
    p.add(b, "copper", amounts(b, {{"winding", 2}, {"ohms", 2}}));
    const Design d = designOf(p.r, 60000), fine = designOf(p.r, count);
    // The same drawing with NGSolve 6.2.2608, curl elements of order 3. The formula of a straight field, mu0 N^2 length (a/3 + gap + b/3) / height, gives 1.807
    check("Leakage of two coils, against NGSolve, in uH", 1e6 * fine.leakage(), 1.7648, 0.03);
    check("The same with fewer bricks", d.leakage() / fine.leakage(), 1, 0.03);
    check("Voltage without load", d.open, 100.0 / 4, 0.01);
    check("Field in the leg", d.field, 100 / (2 * PI * 50000 * 20 * 11.95e-3 * 14.95e-3), 0.01);
    check("Power that comes out of the source", d.taken, d.given + d.coreWatts + d.coil[0].watts + d.coil[1].watts, 1e-3);
    // The complete field with its load has to give the same as the circuit
    const SolidSolution s = solveSolid(p.r, 60000);
    check("Current of the source, from the field with its load", std::abs(s.coils[0].amperes), std::abs(d.coil[0].amperes), 0.01);
    check("Voltage of the load", std::abs(s.coils[1].volts), d.loaded, 0.01);
    // Too many turns are a message, and not a circuit
    auto large = p.r; large.parts[1].thick *= 8;
    check("A coil that does not fit is a message", designOf(large, 20000).error.find("does not fit") != std::string::npos, 1, 0);
    // The text for SPICE: two coils that are joined, with the losses of the core over the first one
    const Complex j(0, 2 * PI * 50000), L1 = j * d.coil[0].inductance, L2 = j * d.coil[1].inductance, M = d.joined * std::sqrt(L1 * L2), Z2 = 2 + d.coil[1].ohms + L2;
    const Complex in = L1 - M * M / Z2, both = 1.0 / (1.0 / in + 1 / d.coreOhms), v = 100.0 * both / (both + d.coil[0].ohms), i2 = v / in * M / Z2;
    check("Voltage of the load with the coils of the text for SPICE", 2 * std::abs(i2), d.loaded, 1e-3);
    check("Losses of the wires", s.lost - s.core, d.coil[0].watts + d.coil[1].watts, 0.03);
}

// A square voltage, and the thin gap between the two halves of a core
static void square(int) {
    // The definition of iGSE, step by step, against the short formula
    for (const double a : {1.2, 1.46, 2.0}) for (const double on : {1.0, 0.4}) {
        const double b = 2.6, f = 1e5, top = 0.1;
        double c = 0, mean = 0;
        const int n = 20000;
        for (int i = 0; i < n; i++) c += std::pow(std::fabs(std::cos(2 * PI * (i + 0.5) / n)), a) * std::pow(2, b - a) * 2 * PI / n;
        const double k = 1 / (std::pow(2 * PI, a - 1) * c);
        for (int i = 0; i < n; i++) { const double x = std::fmod(2.0 * i / n, 1.0); mean += (x < on ? k * std::pow(2 * top / (on / (2 * f)), a) * std::pow(2 * top, b - a) : 0) / n; }
        char t[80]; std::snprintf(t, sizeof t, "Square voltage by a sine, exponent %g, on %g", a, on);
        check(t, squareLoss(a, on), mean / (std::pow(f, a) * std::pow(top, b)), 2e-3);
    }
    check("With small currents (exponent 2) it is 8 / pi^2", squareLoss(2, 1), 8 / (PI * PI), 1e-6);
    Problem p(50000);
    p.add(core(42.15, 42.0, 11.95, 14.95, 0), "ferrite");
    BuildPart a = wound(around(14, 17, 1, 26), {0.1e-3, 60}, 20), b = wound(around(14 + 2 * a.thick + 0.4, 17 + 2 * a.thick + 0.4, 1, 26), {0.1e-3, 200}, 5);
    p.add(a, "copper", amounts(a, {{"winding", 1}, {"feed", 100}}));
    p.add(b, "copper", amounts(b, {{"winding", 2}, {"ohms", 2}}));
    const Design sine = designOf(p.r, 40000);
    p.r.options.square = true; p.r.options.on = 1;
    const Design d = designOf(p.r, 40000);
    check("Field with a square voltage", d.field, 100.0 / (4 * 50000 * 20 * 11.95e-3 * 14.95e-3), 0.015);
    check("Power that comes out of the source", d.taken, d.given + d.coreWatts + d.coil[0].watts + d.coil[1].watts, 1e-3);
    check("The load of 25 V effective", d.given, 25 * 25 / 2.0, 0.03);
    check("Twice the one of the sine", d.given / sine.given, 2, 0.02);
}
// The contact adds its reluctance two times: in the central leg, and in the other two together
static void contact(int) {
    const double gap = 0.02;
    double value[2];
    for (const int k : {0, 1}) {
        Problem p(1000);
        BuildPart c = core(42.15, 42.0, 11.95, 14.95, 0);
        c.contact = k * gap;
        p.add(c, "custom", {{"mu", 2300}});
        p.add(around(14, 17, 5, 26), "copper", {{"turns", 100}, {"current", 0.01}});
        value[k] = solveSolid(p.r, 60000).inductance[0];
    }
    const double A = 11.95e-3 * 14.95e-3;
    check("Reluctance of a contact of 0.02 mm", 1e4 / value[1] - 1e4 / value[0], 2 * gap * 1e-3 / (4e-7 * PI * A), 0.05);
    check("Inductance that is left", value[1] / value[0], 1 / (1 + 2 * gap * 2300 / 97.0), 0.06);
}

// The electric field between layers, with every wire drawn, in 2D
static void layers(int) {
    const double E0 = 8.8541878128e-12;
    const auto disk = [](double x0, double y0, double r) { MeshRegion m; m.sides.push_back([=](const double* x, const double* y, int n, double* out) { for (int i = 0; i < n; i++) out[i] = (x[i] - x0) * (x[i] - x0) + (y[i] - y0) * (y[i] - y0) - r * r; }); return m; };
    for (const double copper : {0.1e-3, 0.5e-3, 2e-3}) for (const double apart : {0.0, 0.1, 0.5}) {
        const Gauge wire{copper, 1};
        const double d = wire.outer();
        FemProblem p; p.kind = FemProblem::Electric;
        MeshRequest r;
        size_t middle = 0;
        for (int row = -1; row < 2; row++) for (int i = -3; i < 4; i++) {
            const double x = 1.0001 * i, y = row * (1.0001 + apart);
            FemPart enamel, metal;
            enamel.material.epsilon = 3.5; metal.metal = true; metal.volts = row ? -1 : 1;
            p.parts.push_back(enamel); p.parts.push_back(metal);
            r.regions.push_back(disk(x, y, 0.5)); r.regions.push_back(disk(x, y, 0.5 * copper / d));
            if (!row && !i) middle = p.parts.size() - 1;
        }
        Mesher mesher(r);
        const auto s = solveFem(p, mesher, 0.01, 30000);
        char t[100]; std::snprintf(t, sizeof t, "Layers of wires of %g mm, %g diameters of air", 1000 * copper, apart);
        check(t, E0 * d / (2 * rowDistance(wire, apart * d / 2)), s->parts[middle].charge / 4, 0.05);
    }
    // Two sheets with a voltage that grows along them: C (2 / m)^2 / 3 for each pair of m layers
    const Gauge wire{0.3e-3, 1};
    const double d = wire.outer(), sheet = E0 / (2 * rowDistance(wire, 0)) * 200 * d * (0.08 + 2 * PI * d);
    check("Two full layers", layerCapacitance(wire, 400, 200, 0.08), sheet / 3, 0.01);
    check("Ten layers", layerCapacitance(wire, 2000, 200, 0.08), 9 * sheet * 4 / 300 * (0.08 + 2 * PI * 5 * d) / (0.08 + 2 * PI * d), 0.01);
    check("One layer is not known", layerCapacitance(wire, 200, 200, 0.08), 0, 0);
    // A whole transformer. The first coil has two layers, and the foil of insulation is of 0.2 mm
    Problem p(50000);
    p.add(core(42.15, 42.0, 11.95, 14.95, 0), "ferrite");
    BuildPart a = wound(around(14, 17, 1, 26), {0.5e-3, 1}, 80), b = wound(around(14 + 2 * a.thick + 0.4, 17 + 2 * a.thick + 0.4, 1, 26), {0.5e-3, 1}, 20);
    b.over = 0.2;
    p.add(a, "copper", amounts(a, {{"winding", 1}, {"feed", 100}})); p.add(b, "copper", amounts(b, {{"winding", 2}, {"ohms", 2}}));
    const Design t = designOf(p.r, 40000);
    const double area = 20 * b.wire.outer() * (0.062 + 2 * PI * (a.thick + 0.1) * 1e-3);
    check("Between the coils, as two sheets", t.between, E0 * area / (2 * rowDistance(a.wire, 0.1e-3 / 3)), 0.01);
    check("Resonance", t.resonance(), 1 / (2 * PI * std::sqrt(t.coil[0].inductance * t.coil[0].farads)), 1e-9);
    std::printf("   layers %.4g pF, between the coils %.4g pF, %.4g mH, resonance %.4g kHz\n", 1e12 * t.coil[0].farads, 1e12 * t.between, 1e3 * t.coil[0].inductance, 1e-3 * t.resonance());
    check("The text for SPICE has them", t.spice().find("C1 p1 p2") != std::string::npos && t.spice().find("C4 p2 s2") != std::string::npos, 1, 0);
}

// Sheets of metal: resistance by the one of a constant current of m layers, with the exact formula of P. L. Dowell, 1966. x: thickness by the skin depth
static double dowell(double x, int m) {
    return x * ((std::sinh(2 * x) + std::sin(2 * x)) / (std::cosh(2 * x) - std::cos(2 * x)) + 2 * (m * m - 1) / 3.0 * (std::sinh(x) - std::sin(x)) / (std::cosh(x) + std::cos(x)));
}
static void foil(int) {
    const double sigma = 5.8e7, MU0 = 4e-7 * PI, t = 0.2e-3;
    for (const double x : {0.3, 1.0, 4.0}) for (const int m : {1, 3, 10}) {
        const double hertz = x * x / (t * t * PI * MU0 * sigma);
        const Wound w = woundFoil(t, 0.8, sigma, hertz);
        char name[100]; std::snprintf(name, sizeof name, "%d sheets of %g skin depths, against Dowell", m, x);
        // The square of a ramp from 0 to m is m^2 / 3
        check(name, w.skin - 2 * PI * hertz * MU0 * sigma * t * t * w.mu.imag() / 0.8 * m * m / 3.0, dowell(x, m), 1e-6);
    }
    const Gauge sheet{0.2e-3, 1, 29.6e-3}, thick{0.3e-3, 1, 29.6e-3};
    Problem p(50000);
    p.add(core(42.15, 42.0, 11.95, 14.95, 0), "ferrite");
    BuildPart a = wound(around(13, 16, 1, 29.6), sheet, 10), b = wound(around(13 + 2 * a.thick + 0.8, 16 + 2 * a.thick + 0.8, 1, 29.6), thick, 5);
    check("A layer for each turn", a.layers.count, 10, 0); check("Thickness of ten sheets in mm", a.thick, 2.5, 1e-9);
    p.add(a, "copper", amounts(a, {{"winding", 1}, {"feed", 100}})); p.add(b, "copper", amounts(b, {{"winding", 2}, {"ohms", 5}}));
    const auto x = [&](const Gauge& g, double hertz) { return g.copper * std::sqrt(PI * hertz * MU0 * sigma); };
    const Design sine = designOf(p.r, 60000);
    check("Coil of 10 sheets at 50 kHz, against Dowell", sine.coil[0].ohms / sine.coil[0].direct, dowell(x(sheet, 50000), 10), 0.1);
    check("Coil of 5 thicker sheets", sine.coil[1].ohms / sine.coil[1].direct, dowell(x(thick, 50000), 5), 0.1);
    // With a square voltage and a resistance the current is square, and its sines are 1, 1/3, 1/5... The leakage takes a part of the last ones
    p.r.options.square = true; p.r.options.on = 1;
    const Design d = designOf(p.r, 60000);
    double both = 0, one = 0;
    for (int n = 1; n < 400; n += 2) {
        const double load = 5 + d.coil[1].direct, i = 1 / (n * std::hypot(1, n * 2 * PI * 50000 * d.leakage() / 4 / load));
        one += i * i; both += i * i * dowell(x(thick, 50000 * n), 5);
    }
    check("The same with a square current, all its sines", d.coil[1].ohms / d.coil[1].direct, both / one, 0.1);
    check("Its losses are its resistance and its current", d.coil[1].watts, 0.5 * std::norm(d.coil[1].amperes) * d.coil[1].ohms, 1e-9);
    check("Power that comes out of the source", d.taken, d.given + d.coreWatts + d.coil[0].watts + d.coil[1].watts, 1e-3);
    std::printf("   ohms by the ones of a constant current: sine %.4g and %.4g, square %.4g and %.4g. Between the coils %.4g pF\n", sine.coil[0].ohms / sine.coil[0].direct, sine.coil[1].ohms / sine.coil[1].direct, d.coil[0].ohms / d.coil[0].direct, d.coil[1].ohms / d.coil[1].direct, 1e12 * d.between);
    // A constant current plus the triangle of a square voltage: the first sine is almost all
    Problem q(50000);
    q.add(core(42.15, 42.0, 11.95, 14.95, 1), "ferrite");
    q.add(a, "copper", amounts(a, {{"winding", 1}, {"feed", 100}}));
    const Design first = designOf(q.r, 40000);
    q.r.options.square = true; q.r.options.on = 1;
    const Design all = designOf(q.r, 40000);
    check("Effective triangle, by its first sine", std::abs(all.coil[0].amperes) / (4 / PI * std::abs(first.coil[0].amperes)), std::sqrt(std::pow(PI, 4) / 96), 5e-3);
    check("How a foil is written", wireDiameter(" Foil 0.2 mm", [](const std::string& t, void*) { return std::atof(t.c_str()); }, nullptr), 0.2e-3, 1e-9);
}

int main(int count, char** words) {
    const std::string only = count > 1 ? words[1] : "";
    const int bricks = count > 2 ? std::atoi(words[2]) : 220000;
    if (only.empty() || only == "cores") cores(bricks);
    if (only.empty() || only == "wires") wires();
    if (only.empty() || only == "air") air(count > 2 ? bricks : 220000);
    if (only.empty() || only == "alternating") alternating(bricks);
    if (only.empty() || only == "saturation") saturation(count > 2 ? bricks : 20000);
    if (only.empty() || only == "transformer") transformer(bricks);
    if (only.empty() || only == "square") square(bricks);
    if (only.empty() || only == "contact") contact(bricks);
    if (only.empty() || only == "layers") layers(bricks);
    if (only.empty() || only == "foil") foil(bricks);
    std::printf("%d of %d checks passed\n", passed, total);
    return passed == total ? 0 : 1;
}
