// Waves in 3D against exact results. Arguments: which ones, to run them at the same time
#include "base/background.h"
#include "physics/fields/antenna.h"
#include "physics/solid/solid.h"
#include "physics/fields/yee.h"

#include <chrono>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>

using glm::dvec3;
using glm::ivec3;
using Complex = std::complex<double>;
static const double PI = 3.14159265358979323846, C0 = 299792458.0, ETA = 376.730313668;
static int passed = 0, total = 0;
static void near(const char* name, double value, double exact, double tolerance) {
    total++;
    const double error = std::fabs(value / exact - 1);
    if (error <= tolerance) passed++;
    std::printf("%s %s: %.5g, exact %.5g, error %.2f %%\n", error <= tolerance ? "ok  " : "FAIL", name, value, exact, 100 * error);
}
static void check(const char* name, bool ok) { total++; if (ok) passed++; else std::printf("FAIL %s\n", name); }

// G. Mie, 1908: power that a ball scatters, as an area. index 0: a metal
static double mie(double k, double radius, Complex index) {
    const double x = k * radius;
    const auto psi = [](int n, double r) { return r * std::sph_bessel(n, r); };
    const auto xi = [&](int n, double r) { return Complex(psi(n, r), -r * std::sph_neumann(n, r) * -1.0); };
    const double m = index.real();
    double sum = 0;
    for (int n = 1; n < x + 12; n++) {
        const auto slope = [&](const auto& f, double r) { return f(n - 1, r) - (double)n / r * f(n, r); };
        const double p = psi(n, x), dp = slope(psi, x);
        const Complex q = xi(n, x), dq = slope(xi, x);
        Complex a, b;
        if (m == 0) { a = dp / dq; b = p / q; }
        else {
            const double pm = psi(n, m * x), dpm = slope(psi, m * x);
            a = (m * pm * dp - p * dpm) / (m * pm * dq - q * dpm);
            b = (pm * dp - m * p * dpm) / (pm * dq - m * q * dpm);
        }
        sum += (2 * n + 1) * (std::norm(a) + std::norm(b));
    }
    return 2 * PI / (k * k) * sum;
}

static YeeProblem ball(double cubes, double x, YeeProblem::Matter matter) {       // radius 1 m, "cubes" of them in it
    YeeProblem p;
    p.step = 1 / cubes; p.frequency = x * C0 / (2 * PI);
    const int half = (int)std::ceil(cubes * 1.25) + 6;
    p.low = ivec3(-half); p.high = ivec3(half);
    p.matter = {{}, matter};
    p.at = [](const dvec3& r) { return glm::dot(r, r) <= 1 ? 1 : 0; };
    p.arrives = 1;
    return p;
}
static YeeResult timed(const YeeProblem& p) {
    const auto start = std::chrono::steady_clock::now();
    const YeeResult r = solveYee(p);
    std::printf("     %d x %d x %d, %d turns, %d steps, difference %.3f, %.1f s\n", r.size[0], r.size[1], r.size[2], r.turns, r.steps, r.difference, std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
    check("it is steady", r.steady);
    return r;
}

int main(int count, char** words) {
    const std::string which = count > 1 ? words[1] : "";
    if (which.empty() || which == "metal") {
        YeeProblem::Matter metal; metal.metal = true;
        for (const double cubes : {12.0, 20.0}) near("metal ball, k r = 1.5", timed(ball(cubes, 1.5, metal)).shadow, mie(1.5, 1, 0), cubes > 15 ? 0.03 : 0.06);
    }
    if (which.empty() || which == "glass") {
        YeeProblem::Matter glass; glass.epsilon = 4;
        for (const double cubes : {12.0, 20.0}) near("glass ball, k r = 1", timed(ball(cubes, 1, glass)).shadow, mie(1, 1, 2), cubes > 15 ? 0.025 : 0.045);
        // The power that is lost inside, against the one that disappears from the wave
        YeeProblem::Matter wet; wet.epsilon = 4; wet.conductivity = 0.02;
        const YeeProblem p = ball(16, 1, wet);
        const YeeResult r = timed(p);
        double heat = 0;
        const auto at = [&](int i, int j, int k) { return i + (size_t)r.size[0] * (j + (size_t)r.size[1] * k); };
        for (int k = 0; k < r.size[2]; k++) for (int j = 0; j < r.size[1]; j++) for (int i = 0; i < r.size[0]; i++) for (int a = 0; a < 3; a++) {
            dvec3 q = dvec3(p.low + ivec3(i, j, k)) * p.step; q[a] += p.step / 2;
            int inside = 0;
            for (int c = 0; c < 8; c++) inside += p.at(q + dvec3(c & 1 ? 0.25 : -0.25, c & 2 ? 0.25 : -0.25, c & 4 ? 0.25 : -0.25) * p.step);
            heat += 0.5 * wet.conductivity * inside / 8.0 * (std::pow(r.re[a][at(i, j, k)], 2) + std::pow(r.im[a][at(i, j, k)], 2)) * std::pow(p.step, 3);
        }
        near("heat of a wet ball", r.absorbed, heat, 0.03);
    }
    if (which.empty() || which == "sources") {
        // A short wire with the same current everywhere
        YeeProblem p;
        p.frequency = C0; p.step = 1 / 40.0;     // the wave has 1 m
        p.low = ivec3(-16); p.high = ivec3(16);
        p.matter = {{}}; p.at = [](const dvec3&) { return 0; };
        YeeProblem::Source wire;
        wire.axis = 2; wire.amperes = 2;
        wire.inside = [](const dvec3& r) { return std::fabs(r.z) < 0.05 && std::fabs(r.x) < 0.01 && std::fabs(r.y) < 0.01; };       // 4 sides: 0.1 m
        p.sources = {wire};
        const YeeResult a = timed(p);
        near("power of a short wire", a.radiated, ETA * PI / 3 * 0.01 * 4, 0.04);
        near("directivity of it", a.directivity, 1.5, 0.03);
        check("nothing along the wire", std::fabs(a.best.z) < 0.3);
        near("the field at a side, 0.3 m", std::hypot(a.re[2][28 + 33 * (16 + 33 * 16)], a.im[2][28 + 33 * (16 + 33 * 16)]), [] {       // Hertz
            const double k = 2 * PI, r = 0.3; const Complex j(0, 1);
            return std::abs(j * ETA * k * 2.0 * 0.1 / (4 * PI * r) * (1.0 + 1.0 / (j * k * r) - 1 / (k * k * r * r)));
        }(), 0.04);
        // A square loop of 0.1 x 0.1 m. Its potential is 1 A inside of it, in a slab of 1 cube
        YeeProblem::Source loop;
        loop.potential = [&](const dvec3& r) { return dvec3(0, 0, std::fabs(r.x) < 0.05 && std::fabs(r.y) < 0.05 && std::fabs(r.z) < 0.0125 ? 40.0 : 0.0); };
        p.sources = {loop};
        const YeeResult b = timed(p);
        near("power of a small loop", b.radiated, ETA * std::pow(2 * PI, 4) * std::pow(0.01, 2) / (12 * PI), 0.06);
        near("directivity of the loop", b.directivity, 1.5, 0.04);
    }
    if (which.empty() || which == "parts") {
        // The same as a user builds it, in cm, with a wave of 30 cm
        MaterialRequest r;
        r.options.study = FemProblem::Wave; r.options.space = true; r.options.hertz = 1e9; r.options.strength = 0;
        const auto add = [&](BuildPart part, const char* material, double amperes) {
            MaterialPiece q;
            q.id = (int)r.parts.size() + 1; q.material = material;
            if (amperes != 0) q.amounts["current"] = amperes;
            r.pieces.push_back(q); r.parts.push_back(part);
        };
        const auto solve = [&] { SolidPicture last; solveSolids(r, [&](SolidPicture p) { last = p; }); if (!last.error.empty()) std::printf("%s\n", last.error.c_str()); return last.solution; };
        BuildPart rod;
        rod.kind = BuildPart::Cylinder; rod.radius = 0.15; rod.length = 6.8; rod.at.y = 3.7;
        add(rod, "copper", 0); rod.at.y = -3.7; add(rod, "copper", 0);
        rod.length = 0.6; rod.at.y = 0; add(rod, "copper", 1);
        const auto dipole = solve();
        for (short k = 0; k < 3; k++) check("a thin part is in the drawing of the mesh", std::find(dipole->part.begin(), dipole->part.end(), k) != dipole->part.end());
        std::printf("     %d x %d x %d, step %.3f cm, Z = %.1f + j%.1f ohm %s\n", dipole->size[0], dipole->size[1], dipole->size[2], dipole->cube, dipole->impedance[2].real(), dipole->impedance[2].imag(), dipole->warning.c_str());
        near("directivity of half a wave", dipole->directivity, 1.64, 0.03);
        near("the power is the one of the source", dipole->radiated, dipole->impedance[2].real() / 2, 0.02);
        // The same with the method of the wires, which knows nothing about a grid
        AntennaWire wire;
        wire.points = {{0, 0, -0.071}, {0, 0, 0.071}}; wire.fed = true; wire.volts = 1; wire.feed = -1; wire.id = 0;
        Antenna antenna({{wire}, 0.0015, 0, false}, 1e9);
        const Complex z = antenna.solve(1e9).feeds.at(0).impedance();
        std::printf("     with wires Z = %.1f + j%.1f ohm\n", z.real(), z.imag());
        near("resistance, against the one of the wires", dipole->impedance[2].real(), z.real(), 0.12);
        check("reactance, against the one of the wires", std::fabs(dipole->impedance[2].imag() - z.imag()) < 30);
        // Rods that are a little thicker than a cube
        for (BuildPart& p : r.parts) p.radius = 0.3;
        const auto thick = solve();
        Antenna other({{wire}, 0.003, 0, false}, 1e9);
        near("resistance with thicker rods", thick->impedance[2].real(), other.solve(1e9).feeds.at(0).impedance().real(), 0.15);
        // A plate at a quarter of a wave behind it
        BuildPart plate;
        plate.width = 0.6; plate.height = plate.depth = 30; plate.at.x = -7.5;
        add(plate, "aluminium", 0);
        const auto beam = solve();
        std::printf("     directivity %.2f towards %.2f %.2f %.2f\n", beam->directivity, beam->best.x, beam->best.y, beam->best.z);
        check("the plate sends it to the front", beam->best.x > 0.85 && beam->directivity > 4 && beam->directivity < 7.5);       // an infinite one: about 5.6
        // A loop of a thin coil, with the same current everywhere
        r.parts.clear(); r.pieces.clear();
        BuildPart loop;
        loop.kind = BuildPart::Coil; loop.around = BuildPart::Round; loop.hole = 3.8; loop.thick = 0.4; loop.length = 0.4; loop.turns = 1;
        add(loop, "copper", 1);
        const auto ring = solve();
        const double ka = 2 * PI * 4 / 29.9792458;
        double sum = 0;
        for (int i = 0; i < 2000; i++) { const double w = PI * (i + 0.5) / 2000; sum += std::pow(std::cyl_bessel_j(1.0, ka * std::sin(w)), 2) * std::sin(w) * PI / 2000; }
        near("resistance of a loop", ring->impedance[0].real(), ETA * PI / 2 * ka * ka * sum, 0.05);
        near("its power", ring->radiated, ETA * PI / 4 * ka * ka * sum, 0.05);
    }
    std::printf("%d of %d checks passed\n", passed, total);
    Background::finish();
    return passed == total ? 0 : 1;
}
