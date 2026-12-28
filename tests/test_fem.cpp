// Finite elements against exact solutions.
// cmake --build build --target tests_fem
#include "physics/fields/antenna.h"
#include "physics/fem/fem.h"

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

static FemMovie move(const std::string& name, const FemProblem& p, const std::shared_ptr<const Mesh>& mesh, double seconds, int steps, int frames = 100, const FemWatts& heats = {}) {
    const auto start = std::chrono::steady_clock::now();
    FemMovie last;
    moveFem(p, mesh, seconds, steps, frames, heats, [&](const FemMovie& m) { last = m; });
    std::printf("%-32s %6zu triangles, %d steps (%d of Newton) in %.2f s\n", name.c_str(), mesh->triangles.size(), steps, last.tries, std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
    check(name + ": " + last.error + last.warning, last.error.empty() && last.warning.empty() && last.finished);
    return last;
}
static FemPart coil(int k, double turns, double sense = 1) { FemPart q; q.winding = k; q.turns = turns; q.sense = sense; q.material.conductivity = 5.8e7; return q; }

// What changes with time
static void testTime() {
    {
        // A coil without iron: L and R in series
        FemProblem p; p.axial = true; p.unit = 0.01; p.parts = {coil(0, 200)};
        FemWinding w; w.open = false; w.volts = 5; w.ohms = 0.3; p.windings = {w};
        p.frequency = 1e-3;
        const auto s = solve("coil in time", p, {box(2, 3, -1, 1)});
        const double L = s->inductance[0].real(), R = 0.3 + s->windings[0].resistance, tau = L / R;
        p.frequency = 0;
        double before = 0;
        for (const int steps : {50, 100, 200}) {
            const FemMovie m = move("coil and resistance", p, s->mesh, 4 * tau, steps);
            double worst = 0;
            for (size_t i = 1; i < m.times.size(); i++) worst = std::max(worst, std::fabs(m.amperes[0][i] * R / 5 - (1 - std::exp(-m.times[i] / tau))));
            std::printf("   largest error %.3g\n", worst);
            if (before > 0) check("second order", worst < before / 3);
            check("coil and resistance", worst < 0.0015 * std::pow(50.0 / steps, 2) * 4);
            before = worst;
            check("its energy", m.frames.back()->energy, 0.5 * L * std::pow(m.amperes[0].back(), 2), 1e-3);
            check("its voltage", m.volts[0].back(), 5 - 0.3 * m.amperes[0].back(), 1e-9);
        }
        // With a capacitor and almost without resistance, it oscillates. The source starts at 5 V
        p.windings[0].ohms = 0; p.parts[0].material.conductivity = 1e13; p.windings[0].farads = 1e-5;
        const double w0 = 1 / std::sqrt(L * 1e-5);
        const FemMovie m = move("coil and capacitor", p, s->mesh, 4 * PI / w0, 800);
        double worst = 0;
        for (size_t i = 0; i < m.times.size(); i++) worst = std::max(worst, std::fabs(m.amperes[0][i] / (5 * w0 * 1e-5) - std::sin(w0 * m.times[i])));
        check("coil and capacitor: " + std::to_string(worst), worst < 2e-3);
        // A voltage that is a formula: a square one
        p.windings[0].farads = 0; p.parts[0].material.conductivity = 5.8e7; p.windings[0].ohms = 0.3;
        p.windings[0].voltsAt = [&](double t) { return std::fmod(t, tau / 5) < tau / 10 ? 10.0 : 0.0; };
        const FemMovie q = move("square voltage", p, s->mesh, 8 * tau, 1600);
        double mean = 0;
        for (size_t i = 1201; i <= 1600; i++) mean += q.amperes[0][i] / 400;
        check("square voltage", mean, 5 / R, 0.01);
    }
    {
        // With one frequency, after some turns, it has to be the result of the complex numbers. With all the kinds of piece
        FemProblem p; p.unit = 0.01; p.depth = 0.05; p.frequency = 50;
        FemWinding a, b; a.open = b.open = false; a.volts = 20; a.ohms = 0.5; b.number = 2; b.ohms = 1;
        p.windings = {a, b};
        FemPart plate; plate.solid = true; plate.material.conductivity = 3.5e7;
        FemPart bar = plate; bar.driven = true; bar.amperes = 300; bar.phase = 1; FemPart back = bar; back.amperes = -300;
        p.parts = {iron(300), {}, coil(0, 100), coil(0, 100, -1), coil(1, 50), coil(1, 50, -1), plate, bar, back};
        const std::vector<MeshRegion> shape = {box(-3, 3, -3, 3), box(-2, 2, -2, 2), box(-2, -1.2, -1.5, 1.5), box(-3.8, -3, -1.5, 1.5), box(1.2, 2, -1.5, 1.5), box(3, 3.8, -1.5, 1.5), box(-2.5, 2.5, 3.5, 4.2), disk(0, -4.5, 0.6), disk(2, -4.5, 0.6)};
        const auto s = solve("all of it with a frequency", p, shape, 0.02, 1500);
        const int turn = 120, turns = 12;
        const FemMovie m = move("all of it in time", p, s->mesh, turns / 50.0, turns * turn, 24);
        const auto phasor = [&](const std::vector<double>& v) { Complex sum(0); const size_t n = v.size() - 1; for (int i = 0; i < turn; i++) sum += v[n - i] * std::polar(2.0 / turn, -2 * PI * i * -1.0 / turn); return sum; };
        for (int k = 0; k < 2; k++) {
            const Complex now = phasor(m.amperes[k]), v = phasor(m.volts[k]), one = s->windings[k].amperes, two = s->windings[k].volts;
            check("current " + std::to_string(k) + ": " + std::to_string(std::abs(now - one) / std::abs(one)), std::abs(now - one) < 4e-3 * std::abs(one));
            check("voltage " + std::to_string(k) + ": " + std::to_string(std::abs(v - two) / std::abs(two)), std::abs(v - two) < 4e-3 * std::abs(two));
        }
        const auto last = m.at((int)m.frames.size() - 1);      // the angle is 0 again
        for (const int k : {6, 7, 8}) check("a solid piece", std::fabs(last->parts[k].amperes.real() - s->parts[k].amperes.real()) < 0.01 * 300);
        for (const int k : {7, 8}) check("voltage of a solid piece", std::fabs(last->parts[k].volts.real() - s->parts[k].volts.real()) < 5e-3 * std::abs(s->parts[k].volts));
        for (const dvec2 q : {dvec2(0, 2.5), dvec2(1, -3.7), dvec2(-1, 3.8)}) { const auto f = field(*last, q), g = field(*s, q); check("field in time", std::hypot(f.x.real() - g.x.real(), f.y.real() - g.y.real()) < 0.01 * size(g)); }
        for (const dvec2 q : {dvec2(0, 4.1), dvec2(0.4, -4.4)}) {
            Complex v, r, w, none; FemSolution::Field f; int region;
            last->at(q, v, f, region, &r); s->at(q, w, f, region);
            check("current density", std::fabs(last->current(q, region, v, r).real() - s->current(q, region, w).real()) < 0.01 * std::abs(s->current(q, region, w)));
        }
    }
    {
        // A transformer that is connected when its voltage is 0. The iron saturates, and the current is much larger than the usual one
        FemProblem p; p.unit = 0.01; p.depth = 0.05; p.frequency = 50;
        FemWinding a; a.open = false; a.volts = 100; a.phase = -PI / 2; a.ohms = 0.2;
        p.windings = {a};
        p.parts = {iron(5000, 1.9), {}, coil(0, 300), coil(0, 300, -1)};
        const std::vector<MeshRegion> shape = {box(-3, 3, -3, 3), box(-2, 2, -2, 2), box(-2, -1.4, -1.5, 1.5), box(-3.6, -3, -1.5, 1.5)};
        const auto s = solve("transformer that is connected", p, shape, 0.02, 2500);
        const FemMovie m = move("transformer that is connected", p, s->mesh, 0.06, 600);
        const double R = 0.2 + m.frames[0]->windings[0].resistance;
        double high = 0, given = 0, flux = 0;
        for (size_t i = 0; i < m.times.size(); i++) high = std::max(high, m.amperes[0][i]);
        const double h = 0.06 / 600;
        size_t frame = 1;
        double wrongEnergy = 0, wrongFlux = 0, most = 0, mostFlux = 0;
        for (size_t i = 1; i < m.times.size(); i++) {
            const auto v = [&](size_t k) { return 100 * std::sin(100 * PI * m.times[k]) - R * m.amperes[0][k]; };
            given += h * (v(i) * m.amperes[0][i] + v(i - 1) * m.amperes[0][i - 1]) / 2;
            flux += h * (v(i) + v(i - 1)) / 2;
            if (frame < m.frames.size() && std::fabs(m.frames[frame]->time - m.times[i]) < h / 2) {
                const auto& f = *m.frames[frame++];
                wrongEnergy = std::max(wrongEnergy, std::fabs(f.energy - given)); most = std::max(most, given);
                wrongFlux = std::max(wrongFlux, std::fabs((f.parts[2].linkage - f.parts[3].linkage).real() - flux)); mostFlux = std::max(mostFlux, std::fabs(flux));
            }
        }
        std::printf("   highest current %.4g A, usual %.4g A, energy %.4g J (error %.2g), flux %.4g Wb (error %.2g)\n", high, std::abs(s->windings[0].amperes), most, wrongEnergy, mostFlux, wrongFlux);
        check("the current of the connection", high > 10 * std::abs(s->windings[0].amperes));
        check("the energy is the one of the source", wrongEnergy < 0.01 * most);
        check("the flux is the integral of the voltage", wrongFlux < 0.003 * mostFlux);
    }
    {
        // A small ball that is heated, and cooled by the air
        FemProblem p; p.kind = FemProblem::Heat; p.axial = true; p.unit = 0.01; p.air = 20; p.exchange = 10;
        FemPart ball; ball.watts = 2; ball.material.heat = 400; ball.material.capacity = 3.45e6; p.parts = {ball};
        const auto s = solve("ball", p, {disk(0, 0, 1)}, 0.01);
        const double h = 10 * 4 * PI * 1e-4, tau = 3.45e6 * 4 / 3 * PI * 1e-6 / h;
        const FemMovie m = move("ball that is heated", p, s->mesh, 3 * tau, 150);
        double worst = 0;
        for (const auto& f : m.frames) worst = std::max(worst, std::fabs(f->parts[0].mean - 20 - 2 / h * (1 - std::exp(-f->time / tau))));
        check("ball that is heated: " + std::to_string(worst), worst < 2e-3 * 2 / h);
        // A bar that cools, with a Biot number of 1. Its first two terms, from the zeros of x J1 = J0
        FemProblem q; q.kind = FemProblem::Heat; q.unit = 0.01; q.air = 20; q.exchange = 100;
        FemPart bar; bar.material.heat = 1; bar.material.capacity = 2e6; bar.start = 100; q.parts = {bar};
        FemProblem warm = q; warm.parts[0].watts = 100;         // so the triangles have something to follow
        const auto r = solve("bar", warm, {disk(0, 0, 1)}, 0.003);
        const double whole = 1e-4 * 2e6;           // seconds of a Fourier number of 1
        const FemMovie c = move("bar that cools", q, r->mesh, whole, 400, 400);
        const auto exact = [&](double fourier) {
            double sum = 0;
            for (const double guess : {1.2558, 4.0795, 7.1558}) {
                double z = guess;
                for (int i = 0; i < 20; i++) { const double f = z * std::cyl_bessel_j(1, z) - std::cyl_bessel_j(0, z), d = z * std::cyl_bessel_j(0, z) + std::cyl_bessel_j(1, z); z -= f / d; }
                const double a = std::cyl_bessel_j(0, z), b = std::cyl_bessel_j(1, z);
                sum += 2 / z * b / (a * a + b * b) * std::exp(-z * z * fourier);
            }
            return 20 + 80 * sum;
        };
        for (const double t : {0.1, 0.3, 1.0}) check("center of a bar that cools", value(*c.at(c.nearest(t * whole)), {0, 0}).real(), exact(t), 1e-3);
    }
}

static int report() { std::printf("%d of %d checks passed\n", passed, total); return passed == total ? 0 : 1; }

// With "time" or "still", only that part. They can run together
int main(int argc, char** argv) {
    const std::string only = argc > 1 ? argv[1] : "";
    if (only != "still") testTime();
    if (only == "time") return report();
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
        // Two round magnets with a piece of air that touches both. It must not join them. Outside of each one its field is the one of a dipole
        FemProblem p; p.parts = {FemPart{}, iron(1), iron(1)}; p.parts[1].material.remanence = {1, 0}; p.parts[2].material.remanence = {0, 1.2};
        auto s = solve("two magnets and a piece of air", p, {box(-1.5, 4.5, -1.5, 1.5), disk(0, 0, 1), disk(3, 0, 1)});
        const double turn = -1.2 / 2 / 9 * PI / MU0;
        check("torque of a magnet that touches a piece of air", s->parts[1].torque, turn, std::fabs(turn) * 0.004);
        check("the two magnets are not joined", s->parts[1].body != s->parts[2].body && s->parts[1].alone);
        check("the air has no force", s->parts[0].force.x == 0 && s->parts[0].torque == 0);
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
    return report();
}
