// Finite elements against exact solutions.
// cmake --build build --target tests_fem
#include "antenna.h"
#include "fem.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>

using glm::dvec2;
using Complex = std::complex<double>;
static const double PI = 3.14159265358979323846, MU0 = 4e-7 * PI, EPS0 = 8.8541878128e-12;
static int passed = 0, total = 0;
// tolerance: a part of the expected value
static void check(const std::string& name, double value, double expected, double tolerance) {
    total++;
    const double wrong = std::fabs(value - expected) / std::max(std::fabs(expected), 1e-300);
    if (wrong <= tolerance) passed++;
    else std::printf("FAILED: %s\n   %.10g, expected %.10g, error %.2g\n", name.c_str(), value, expected, wrong);
}
static void check(const std::string& name, bool good) { total++; if (good) passed++; else std::printf("FAILED: %s\n", name.c_str()); }

using Side = std::function<double(double, double)>;
static MeshRegion region(std::vector<Side> sides) {
    MeshRegion r;
    for (const Side& f : sides) r.sides.push_back([f](const double* x, const double* y, int n, double* out) { for (int i = 0; i < n; i++) out[i] = f(x[i], y[i]); });
    return r;
}
static MeshRegion box(double a, double b, double c, double d) { return region({[=](double x, double) { return std::max(a - x, x - b); }, [=](double, double y) { return std::max(c - y, y - d); }}); }
static MeshRegion disk(double x0, double y0, double r) { return region({[=](double x, double y) { return (x - x0) * (x - x0) + (y - y0) * (y - y0) - r * r; }}); }

static std::shared_ptr<FemSolution> solve(const std::string& name, FemProblem p, std::vector<MeshRegion> regions, double error = 0.003, int most = 12000) {
    MeshRequest r;
    r.regions = std::move(regions);
    r.half = p.axial;
    const auto start = std::chrono::steady_clock::now();
    Mesher mesher(r);
    const double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    auto s = solveFem(p, mesher, error, most);
    std::printf("%-32s %6zu triangles %7d unknowns, error %.4f, %d steps, mesh %.0f ms, all %.0f ms\n", name.c_str(), s->mesh->triangles.size(), s->unknowns, std::sqrt(s->error2), s->steps, 1000 * t, 1000 * std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
    check(name + ": " + s->error, s->error.empty());
    return s;
}
static double size(const FemSolution::Field& f) { return std::sqrt(std::norm(f.x) + std::norm(f.y)); }
static FemSolution::Field field(const FemSolution& s, dvec2 p) { Complex v; FemSolution::Field f{0, 0}; int r; if (!s.at(p, v, f, r)) std::printf("nothing at %g %g\n", p.x, p.y); return f; }
static double jump(const FemSolution& s) {      // between the mesh and the space outside
    double worst = 0, most = 0;
    for (int i = 0; i < 24; i++) {
        const double a = s.problem.axial ? PI * (i + 0.5) / 24 - PI / 2 : 2 * PI * i / 24;
        const dvec2 p = s.mesh->center + dvec2(std::cos(a), std::sin(a)) * s.mesh->radius * 0.9995;
        Complex v;
        FemSolution::Field g;
        s.outside(p, v, g);
        const auto f = field(s, p);
        worst = std::max(worst, std::sqrt(std::norm(f.x - g.x) + std::norm(f.y - g.y))); most = std::max(most, size(g));
    }
    return worst / most;
}
static Complex value(const FemSolution& s, dvec2 p) { Complex v = NAN; FemSolution::Field f; int r; s.at(p, v, f, r); return v; }
static FemPart current(double i, double turns = 1) { FemPart q; q.amperes = i; q.driven = true; q.turns = turns; return q; }
static FemPart iron(double mu, double saturation = 0) { FemPart q; q.material.mu = mu; q.material.saturation = saturation; return q; }
static FemPart metal(double v) { FemPart q; q.metal = true; q.volts = v; return q; }

int main() {
    // ---- Magnetic
    {
        FemProblem p; p.unit = 0.01; p.parts = {current(100)};
        const auto s = solve("wire", p, {disk(0, 0, 1)});
        for (const double r : {1.2, 1.4}) check("wire outside", size(field(*s, {r * 0.6, r * 0.8})), MU0 * 100 / (2 * PI * r * 0.01), 3e-3);
        check("wire inside", size(field(*s, {0.3, 0.4})), MU0 * 100 * 0.5 / (2 * PI * 0.01), 1e-3);
        const auto f = field(*s, {1.2, 0});
        check("direction", f.y.real() > 0 && std::fabs(f.x.real()) < 0.01 * f.y.real());
    }
    {
        FemProblem p; p.unit = 0.001; p.parts = {current(-1), {}, current(1)};
        const auto s = solve("coaxial cable", p, {disk(0, 0, 5), disk(0, 0, 4), disk(0, 0, 1)});
        const double a = 1, b = 4, c = 5;
        const double L = MU0 / (2 * PI) * (std::log(b / a) + 0.25 + (std::pow(c, 4) * std::log(c / b) / std::pow(c * c - b * b, 2) - (3 * c * c - b * b) / (4 * (c * c - b * b))));
        check("coaxial inductance", 2 * s->energy, L, 1e-4);
        check("the same from the flux", (s->parts[2].linkage - s->parts[0].linkage).real(), L, 1e-4);
    }
    {
        FemProblem p; p.unit = 0.01; p.parts = {current(1000), current(-1000)};
        const auto s = solve("two wires", p, {disk(-2, 0, 0.5), disk(2, 0, 0.5)});
        const double F = MU0 * 1e6 / (2 * PI * 0.04);
        check("force of two wires", s->parts[1].force.x, F, 1e-3);
        check("push of two wires", s->parts[1].push.x, F, 1e-3);
        check("equal and opposite", s->parts[0].force.x, -F, 1e-3);
        check("nothing across", std::fabs(s->parts[0].force.y) < 1e-3 * F);
        check("two wires, inductance", 2 * s->energy / 1e6, MU0 / PI * (std::log(4 / 0.5) + 0.25), 1e-3);
    }
    {
        FemProblem p; p.outside = {0.6, 0.8}; p.parts = {iron(50)};
        const auto s = solve("iron cylinder in a field", p, {disk(1, -2, 1)});
        const auto f = field(*s, {1.2, -1.7});
        check("iron cylinder x", f.x.real(), 0.6 * 100 / 51, 1e-3);
        check("iron cylinder y", f.y.real(), 0.8 * 100 / 51, 1e-3);
        const dvec2 q = dvec2(1.25, 0);          // outside: the field of a line dipole
        check("outside of the cylinder", field(*s, dvec2(1, -2) + q).x.real(), 0.6 * (1 + 49 / 51.0 / (1.25 * 1.25)), 3e-3);
    }
    {
        FemProblem p; p.outside = {0, 1}; p.axial = true; p.parts = {iron(100)};
        const auto s = solve("iron sphere in a field", p, {disk(0, 0, 1)});
        check("iron sphere", field(*s, {0.3, 0.2}).y.real(), 300 / 102.0, 1e-3);
        check("iron sphere, on the axis", field(*s, {0, 0}).y.real(), 300 / 102.0, 1e-3);
    }
    {
        FemProblem p; p.axial = true; p.parts = {iron(1)}; p.parts[0].material.remanence = {0, 1.2};
        const auto s = solve("magnet, a sphere", p, {disk(0, 0, 1)});
        check("sphere magnet", field(*s, {0.3, -0.2}).y.real(), 0.8, 1e-3);
        const double z = 1.4;                    // a dipole outside
        check("sphere magnet, outside", field(*s, {0, z}).y.real(), 0.8 / (z * z * z), 2e-2);
    }
    for (const double b0 : {0.2, 1.5, 4.0}) {    // the field inside is uniform, also when it saturates: B + mu0 H = 2 B0
        FemProblem p; p.outside = {b0, 0}; p.parts = {iron(2000, 2)};
        const auto s = solve("saturated cylinder", p, {disk(0, 0, 1)});
        const double b = field(*s, {0.2, 0.3}).x.real();
        double h, slope;
        magnetize(p.parts[0].material, b, h, slope);
        check("saturated cylinder", b + MU0 * h, 2 * b0, 2e-3);
    }
    {
        FemProblem p; p.outside = {0, 1.8}; p.axial = true; p.parts = {iron(5000, 2.1)};
        const auto s = solve("saturated sphere", p, {disk(0, 0, 1)});
        const double b = field(*s, {0.2, 0.3}).y.real();
        double h, slope;
        magnetize(p.parts[0].material, b, h, slope);
        check("saturated sphere", b + 2 * MU0 * h, 5.4, 2e-3);
    }
    {
        // A thin ring, with the formula of its inductance
        FemProblem p; p.unit = 0.01; p.axial = true; p.parts = {current(1)};
        const auto s = solve("ring", p, {disk(3, 0, 0.1)});
        check("inductance of a ring", 2 * s->energy, MU0 * 0.03 * (std::log(8 * 3 / 0.1) - 1.75), 2e-3);
        check("ring, center", field(*s, {0, 0}).y.real(), MU0 / 0.06, 2e-3);
        check("ring, from the flux", s->parts[0].linkage.real(), 2 * s->energy, 1e-6);
    }
    {
        // Two rings: force from the mutual inductance (Maxwell), with a derivative
        const auto M = [](double a, double b, double d) {
            const double k2 = 4 * a * b / ((a + b) * (a + b) + d * d), k = std::sqrt(k2);
            double x = 1, y = std::sqrt(1 - k2), c = k, sum = k2 / 2, two = 1;
            for (int i = 0; i < 12; i++) { c = (x - y) / 2; const double m = (x + y) / 2; y = std::sqrt(x * y); x = m; sum += two * c * c; two *= 2; }
            const double K = PI / (2 * x), E = K * (1 - sum);
            return MU0 * std::sqrt(a * b) * ((2 / k - k) * K - 2 / k * E);
        };
        FemProblem p; p.unit = 0.01; p.axial = true; p.parts = {current(1000), current(500)};
        const auto s = solve("two rings", p, {disk(3, 0, 0.05), disk(2, 1.5, 0.05)}, 0.002, 20000);
        const double F = 1000 * 500 * (M(0.03, 0.02, 0.0151) - M(0.03, 0.02, 0.0149)) / 0.0002;
        check("force of two rings", s->parts[1].force.y, F, 4e-3);
        check("push of two rings", s->parts[1].push.y, F, 4e-3);
    }
    {
        // Core with a gap: the reluctance of the gap and of the iron
        FemProblem p; p.unit = 0.01; p.parts = {iron(5000), {}, {}, current(500, 100), current(-500, 100)};
        const auto s = solve("core with a gap", p, {box(-3, 3, -3, 3), box(-2, 2, -2, 2), box(2, 3, -0.02, 0.02), box(-2, -1.6, -1.5, 1.5), box(-3.4, -3, -1.5, 1.5)}, 0.005, 20000);
        const double b = MU0 * 500 / (0.0004 + 0.2 / 5000);
        check("core with a gap", std::fabs(field(*s, {2.5, 0}).y.real()), b, 0.02);
    }
    // Without a formula: the same with benchmarks/fem/blocks.py, another program with another method
    {
        FemProblem p; p.unit = 0.01; p.parts = {iron(1.05), iron(1500, 2.05)}; p.parts[0].material.remanence = {0, 1.3};
        const auto s = solve("magnet over steel", p, {box(-1, 1, 0, 1), box(-1.5, 1.5, -1.2, -0.5)});
        check("magnet over steel, blocks.py", s->parts[0].force.y, -724.8, 0.01);
        check("the two forces are opposite", s->parts[1].force.y, -s->parts[0].force.y, 2e-3);
    }
    for (const auto& [i, flux] : {std::pair(400.0, 0.020545), {3000.0, 0.022411}, {12000.0, 0.025637}}) {
        FemProblem p; p.unit = 0.01; p.parts = {iron(5000, 2.15), {}, current(i), current(-i)};
        const auto s = solve("closed core", p, {box(-3, 3, -3, 3), box(-2, 2, -2, 2), box(-2, -1.6, -1.5, 1.5), box(-3.4, -3, -1.5, 1.5)});
        check("closed core, blocks.py", (s->parts[2].linkage - s->parts[3].linkage).real(), flux, 2e-3);
    }
    for (const auto& [i, force, flux] : {std::tuple(400.0, -0.12778, 2.0785e-5), {20000.0, -140.7, 6.7993e-4}}) {
        FemProblem p; p.unit = 0.01; p.axial = true; p.parts = {iron(1500, 2.05), current(i), iron(1500, 2.05)};
        const auto s = solve("plunger", p, {box(-9, 0.9, 1.5, 3.5), box(1, 1.5, -1, 1), box(-9, 0.9, -1, 1.2)});
        check("plunger, force, blocks.py", s->parts[0].force.y, force, 0.01);
        check("plunger, flux, blocks.py", s->parts[1].linkage.real(), flux, 0.006);
    }
    // ---- Alternating currents
    for (const double f : {50.0, 5000.0, 100000.0}) {
        FemProblem p; p.unit = 0.001; p.frequency = f; p.parts = {current(2)};
        p.parts[0].material.conductivity = 5.8e7; p.parts[0].solid = true;
        const auto s = solve("skin effect", p, {disk(0, 0, 1)}, 0.002, 20000);
        const Complex z = wireImpedance(f, 0.001, 5.8e7);
        check("current", s->parts[0].amperes.real(), 2, 1e-3);
        check("resistance of a wire", s->parts[0].lost / 2, z.real(), 2e-3);
        check("resistance from the voltage", (s->parts[0].volts / 2.0).real(), z.real(), 2e-3);
        // The energy inside gives the internal inductance: with the one outside until the circle
        check("inside of the wire", size(field(*s, {0.5, 0})) < MU0 * 2 * 0.51 / (2 * PI * 0.001));
    }
    {
        // Tube of copper in a slow field: it shields 1 / (1 + j w mu0 sigma a d / 2)
        FemProblem p; p.unit = 0.01; p.frequency = 200; p.outside = {0.001, 0};
        FemPart tube; tube.material.conductivity = 5.8e7; tube.solid = true;
        p.parts = {tube, {}};
        const auto s = solve("shield", p, {disk(0, 0, 5), disk(0, 0, 4.95)}, 0.003, 20000);
        const Complex in = field(*s, {0.5, 1}).x / 0.001, expected = 1.0 / Complex(1, 2 * PI * 200 * MU0 * 5.8e7 * 0.04975 * 0.0005 / 2);
        check("shield, strength", std::abs(in), std::abs(expected), 4e-3);
        check("shield, phase", std::arg(in), std::arg(expected), 4e-3);
        check("shield, no current", std::abs(s->parts[0].amperes) < 1e-6);
    }
    // ---- Electric
    {
        FemProblem p; p.kind = FemProblem::Electric; p.unit = 0.001; p.parts = {metal(0), {}, metal(10)};
        p.parts[1].material.epsilon = 2.3;
        const auto s = solve("coaxial capacitor", p, {disk(0, 0, 5), disk(0, 0, 4), disk(0, 0, 1)});
        const double C = 2 * PI * EPS0 * 2.3 / std::log(4.0);
        check("coaxial capacitance", s->parts[2].charge / 10, C, 1e-4);
        check("the other charge", s->parts[0].charge / 10, -C, 1e-4);
        check("from the energy", 2 * s->energy / 100, C, 1e-4);
        check("its field", size(field(*s, {2, 0})), 10 / std::log(4.0) / 0.002, 4e-3);
    }
    {
        FemProblem p; p.kind = FemProblem::Electric; p.parts = {metal(1), metal(-1)};
        const auto s = solve("two cylinders", p, {disk(-2, 0, 0.5), disk(2, 0, 0.5)});
        const double C = PI * EPS0 / std::acosh(4);
        check("two cylinders", s->parts[0].charge / 2, C, 1e-3);
        const double h = 1e-5, dC = PI * EPS0 * (1 / std::acosh(4 + h) - 1 / std::acosh(4 - h)) / (2 * h);
        check("their force", s->parts[1].force.x, 0.5 * 4 * dC, 2e-3);
    }
    {
        FemProblem p; p.kind = FemProblem::Electric; p.axial = true; p.parts = {metal(1)};
        const auto s = solve("sphere with a voltage", p, {disk(0, 0, 1)});
        check("sphere", s->parts[0].charge, 4 * PI * EPS0, 1e-4);
        check("sphere, outside", value(*s, {0.9, 1.1}).real(), 1 / std::hypot(0.9, 1.1), 1e-3);
    }
    {
        FemProblem p; p.kind = FemProblem::Electric; p.axial = true; p.outside = {0, 2}; p.parts = {{}};
        p.parts[0].material.epsilon = 5;
        const auto s = solve("sphere of glass in a field", p, {disk(0, 0, 1)});
        check("sphere of glass", field(*s, {0.3, 0.2}).y.real(), 2 * 3 / 7.0, 1e-3);
    }
    {
        FemProblem p; p.kind = FemProblem::Electric; p.outside = {3, 0}; p.parts = {metal(0)};
        p.parts[0].floating = true;
        const auto s = solve("metal without a charge", p, {disk(0, 0, 1)});
        check("metal without a charge", std::fabs(s->parts[0].charge) < 1e-3 * EPS0);
        check("its largest field", size(field(*s, {1.0001, 0})), 6, 5e-3);
    }
    // ---- Windings in a circuit
    const auto winding = [](int which, double turns, double sigma, double sense = 1) { FemPart q; q.winding = which; q.turns = turns; q.sense = sense; q.material.conductivity = sigma; return q; };
    {
        // A cable with its return around: its inductance and its resistance are known
        const double a = 1, b = 2, c = 2.5, sigma = 5.8e7, f = 400, w = 2 * PI * f;
        FemProblem p; p.unit = 0.001; p.depth = 100; p.frequency = f;
        p.windings.resize(1); p.windings[0].open = false; p.windings[0].volts = 12; p.windings[0].ohms = 0.05;
        p.parts = {winding(0, 1, sigma, -1), winding(0, 1, 0), winding(0, 1, sigma)};
        p.parts[1] = {};
        const auto s = solve("cable with a source", p, {disk(0, 0, c), disk(0, 0, b), disk(0, 0, a)}, 0.001);
        const double L = 100 * MU0 / (2 * PI) * (0.25 + std::log(b / a) + std::pow(c, 4) / std::pow(c * c - b * b, 2) * std::log(c / b) - (3 * c * c - b * b) / (4 * (c * c - b * b)));
        const double R = 100 / sigma / (PI * 1e-6) * (1 / (a * a) + 1 / (c * c - b * b));
        const Complex i = 12.0 / Complex(0.05 + R, w * L);
        check("inductance of the cable", s->inductance[0].real(), L, 1e-4);
        check("resistance of the cable", s->windings[0].resistance, R, 1e-3);
        check("its current", std::abs(s->windings[0].amperes - i) / std::abs(i) < 1e-3);
        check("its power", s->windings[0].gives, s->lost + s->windings[0].load, 1e-3);
        // With a capacitor that cancels the inductance
        p.windings[0].farads = 1 / (w * w * L);
        const auto t = solve("resonance", p, {disk(0, 0, c), disk(0, 0, b), disk(0, 0, a)}, 0.001);
        check("resonance", std::abs(t->windings[0].amperes), 12 / (0.05 + R), 3e-3);
        p.windings[0].farads = 0; p.frequency = 0;
        const auto d = solve("direct current", p, {disk(0, 0, c), disk(0, 0, b), disk(0, 0, a)}, 0.001);
        check("direct current", d->windings[0].amperes.real(), 12 / (0.05 + R), 1e-3);
    }
    {
        // A transformer: 100 turns with 230 V, and 25 turns with a load
        FemProblem p; p.unit = 0.01; p.depth = 0.05; p.frequency = 50;
        p.windings.resize(2); p.windings[0].open = p.windings[1].open = false; p.windings[0].volts = 23; p.windings[1].ohms = 2;
        const double sigma = 5.8e7;
        p.parts = {iron(20000), {}, winding(0, 100, sigma), winding(0, 100, sigma, -1), winding(1, 25, sigma), winding(1, 25, sigma, -1)};
        const std::vector<MeshRegion> shape = {box(-3, 3, -3, 3), box(-2, 2, -2, 2), box(-2, -1.2, -1.5, 1.5), box(-3.8, -3, -1.5, 1.5), box(1.2, 2, -1.5, 1.5), box(3, 3.8, -1.5, 1.5)};
        const auto s = solve("transformer with a load", p, shape, 0.003);
        const auto &one = s->windings[0], &two = s->windings[1];
        check("the inductances are symmetrical", s->inductance[1].real(), s->inductance[2].real(), 1e-6);
        check("the voltage is the one of the turns", std::abs(two.volts) < 23 / 4.0 && std::abs(two.volts) > 0.9 * 23 / 4.0);
        check("the current also", std::abs(one.amperes) > std::abs(two.amperes) / 4 && std::abs(one.amperes) < 1.1 * std::abs(two.amperes) / 4);
        check("nothing is lost", one.gives, s->lost + two.load, 1e-3);
        // Its flux and its currents are the ones of the circuit
        const Complex flux = s->parts[4].linkage - s->parts[5].linkage;
        check("the law of Faraday", std::abs(two.volts - (Complex(0, 100 * PI) * flux + two.resistance * two.amperes)) < 1e-3 * std::abs(two.volts));
        p.windings[1].open = true;
        const auto o = solve("transformer without a load", p, shape, 0.003);
        check("voltage without a load", std::abs(o->windings[1].volts), 23 / 4.0, 0.03);
        check("no current", std::abs(o->windings[1].amperes) == 0);
        check("current without a load", std::abs(o->windings[0].amperes) < 0.2 * std::abs(one.amperes));
    }
    {
        // Three currents with angles of 120 degrees: the field at the center turns, and it has always the same strength
        FemProblem p; p.unit = 0.01; p.frequency = 50;
        std::vector<MeshRegion> shape;
        for (int k = 0; k < 6; k++) { FemPart q = current(k % 2 ? -100 : 100); q.phase = 2 * PI / 3 * (k / 2); p.parts.push_back(q); const double at = 2 * PI / 3 * (k / 2) + (k % 2 ? PI : 0); shape.push_back(disk(3 * std::cos(at), 3 * std::sin(at), 0.4)); }
        const auto s = solve("three phases", p, shape);
        const auto f = field(*s, {0, 0});
        const double expected = 1.5 * 2 * MU0 * 100 / (2 * PI * 0.03);
        for (const double t : {0.0, 0.7, 1.9}) check("it turns", std::hypot((f.x * std::polar(1.0, t)).real(), (f.y * std::polar(1.0, t)).real()), expected, 3e-3);
    }
    for (const double phase : {0.0, 2.0}) {      // a current that does not return, with an angle: the field continues outside
        FemProblem p; p.unit = 0.01; p.frequency = 60; p.parts = {current(-500), iron(100)}; p.parts[0].phase = phase;
        const auto s = solve("net current with an angle", p, {disk(2, 0.5, 0.5), disk(-1.5, -1.5, 0.6)});
        check("net current: " + std::to_string(jump(*s)), jump(*s) < 0.03);
    }
    // ---- Heat
    {
        FemProblem p; p.kind = FemProblem::Heat; p.unit = 0.001; p.exchange = 15; p.air = 25;
        FemPart wire; wire.material.heat = 0.4; wire.watts = 3;
        p.parts = {wire};
        const auto s = solve("hot wire", p, {disk(0, 0, 2)});
        const double surface = 25 + 3 / (15 * 2 * PI * 0.002);
        check("surface of the wire", s->parts[0].coldest, surface, 1e-4);
        check("center of the wire", s->parts[0].hottest - surface, 3 / (4 * PI * 0.4), 1e-3);
    }
    {
        // A pipe with insulation: resistances in series
        FemProblem p; p.kind = FemProblem::Heat; p.unit = 0.01; p.exchange = 8; p.air = 20;
        FemPart in, pipe; in.material.heat = 0.04; pipe.fixed = true; pipe.temperature = 90; pipe.material.heat = 400;
        p.parts = {in, pipe};
        const auto s = solve("pipe with insulation", p, {disk(0, 0, 4), disk(0, 0, 2)});
        const double q = 70 / (std::log(2.0) / (2 * PI * 0.04) + 1 / (8 * 2 * PI * 0.04));
        check("pipe with insulation", s->parts[0].coldest, 20 + q / (8 * 2 * PI * 0.04), 1e-3);
    }
    for (int kind = 0; kind < 4; kind++) {       // the field continues outside
        FemProblem p; p.axial = kind & 1; p.unit = 0.01; p.kind = kind > 1 ? FemProblem::Electric : FemProblem::Magnetic; p.outside = kind == 3 ? dvec2(0, 5) : kind == 2 ? dvec2(3, 4) : kind ? dvec2(0, 1e-3) : dvec2(1e-3, 2e-3);
        p.parts = {kind > 1 ? metal(3) : current(500), kind > 1 ? metal(-1) : current(300), iron(100)};
        const auto s = solve("space outside", p, {disk(2, 0.5, 0.5), disk(3, 2, 0.4), disk(1.5, -1.5, 0.6)});
        check("space outside " + std::to_string(kind) + ": " + std::to_string(jump(*s)), jump(*s) < 0.03);
    }
    std::printf("%d of %d checks passed\n", passed, total);
    return passed == total ? 0 : 1;
}
