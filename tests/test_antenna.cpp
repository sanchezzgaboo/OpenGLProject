// Antennas of thin wires, against the values of books and the conservation of the energy.
// cmake --build build --target tests_antenna
#include "physics/fields/antenna.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>

using glm::dvec3;
using Complex = std::complex<double>;
static const double PI = 3.14159265358979323846, C = 299792458, MU = 4e-7 * PI;
static int passed = 0, total = 0;
static void check(const std::string& name, double value, double expected, double tolerance) {
    total++;
    if (std::fabs(value - expected) <= tolerance * std::fabs(expected)) passed++;
    else std::printf("FAILED: %s\n   %.8g, expected %.8g, relative error %.2g\n", name.c_str(), value, expected, std::fabs(value / expected - 1));
}
static void check(const std::string& name, bool good) { total++; if (good) passed++; else std::printf("FAILED: %s\n", name.c_str()); }

static AntennaWire line(dvec3 a, dvec3 b, bool fed = true, Complex volts = 1, double feed = -1) { AntennaWire w; w.points = {a, b}; w.fed = fed; w.volts = volts; w.feed = feed; return w; }
static AntennaWire circle(double r, double z = 0, bool fed = true) { AntennaWire w; for (int i = 0; i <= 400; i++) w.points.push_back({r * std::cos(2 * PI * i / 400), r * std::sin(2 * PI * i / 400), z}); w.points.back() = w.points[0]; w.closed = true; w.fed = fed; return w; }

struct Result { Antenna antenna; Antenna::Solution s; Pattern p; Complex z; };
static Result run(const std::string& name, std::vector<AntennaWire> wires, double radius, double wave = 1, bool ground = false, double conductivity = 0) {
    for (size_t i = 0; i < wires.size(); i++) wires[i].id = (int)i;
    const auto start = std::chrono::steady_clock::now();
    Antenna a({wires, radius, conductivity, ground}, C / wave);
    auto s = a.solve(C / wave);
    auto p = patternOf(a, s, 73, 97);
    const Complex z = s.feeds.at(0).impedance();
    std::printf("%-28s %4d unknowns  Z = %9.3f %+9.3fj  gain %6.3f dBi  out/in %.5f  %.3f s\n", name.c_str(), a.unknowns(), z.real(), z.imag(), 10 * std::log10(p.highest), (p.radiated + s.lost) / s.power, std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
    check(name + ": the energy is conserved", (p.radiated + s.lost) / s.power, 1, 0.01);
    return {a, s, p, z};
}

int main() {
    // ---------------------------------------------------------- Dipoles
    // The values of the books are for a wire without thickness, and they are approached slowly, with 1 over the logarithm of the radius
    { const auto r = run("dipole without thickness", {line({0, 0, -0.25}, {0, 0, 0.25})}, 1e-96); check("resistance of the books", r.z.real(), 73.13, 0.005); const auto t = run("two of them", {line({0, 0, -0.25}, {0, 0, 0.25}), line({0.5, 0, -0.25}, {0.5, 0, 0.25})}, 1e-96); check("mutual resistance", (t.z - r.z).real(), -12.5, 0.015); check("mutual reactance", (t.z - r.z).imag(), -29.9, 0.005); }
    { const auto r = run("dipole of half a wave", {line({0, 0, -0.25}, {0, 0, 0.25})}, 1e-6); check("its resistance", r.z.real(), 73.1, 0.06); check("its reactance", r.z.imag(), 42.5, 0.12); check("its gain", 10 * std::log10(r.p.highest), 2.15, 0.02); check("it is widest around", r.p.theta, PI / 2, 1e-6); }
    { const double l = 0.02; const auto r = run("short dipole", {line({0, 0, -l / 2}, {0, 0, l / 2})}, 1e-48); check("short dipole", r.z.real(), 20 * PI * PI * l * l, 0.005); check("gain of a short dipole", r.p.highest, 1.5, 0.005); check("its reactance", r.z.imag(), -120 / (PI * l) * (std::log(l / 2 / 1e-48) - 1), 0.02); }
    { const auto r = run("monopole over a ground", {line({0, 0, 0}, {0, 0, 0.25}, true, 1, 0)}, 1e-6, 1, true); const auto d = run("the same as a dipole", {line({0, 0, -0.25}, {0, 0, 0.25})}, 1e-6); check("half of a dipole", std::abs(r.z - d.z / 2.0) < 0.005 * std::abs(d.z)); check("twice its gain", r.p.highest, 2 * d.p.highest, 0.002); }
    {   // The image, against two real antennas
        const auto g = run("dipole over a ground", {line({-0.24, 0, 0.3}, {0.24, 0, 0.3})}, 1e-4, 1, true);
        const auto r = run("dipole and its opposite", {line({-0.24, 0, 0.3}, {0.24, 0, 0.3}), line({-0.24, 0, -0.3}, {0.24, 0, -0.3}, true, -1)}, 1e-4);
        check("the ground is a mirror", std::abs(g.z - r.z) < 1e-6 * std::abs(r.z));
    }
    // ---------------------------------------------------------- Loops
    { const double r0 = 0.004, a = 4e-6; const auto r = run("small loop", {circle(r0)}, a); check("resistance of a small loop", r.z.real(), 20 * PI * PI * std::pow(2 * PI * r0, 4), 0.015); check("its inductance", r.z.imag() / (2 * PI * C), MU * r0 * (std::log(8 * r0 / a) - 2), 0.015); check("gain of a small loop", r.p.highest, 1.5, 0.01); }
    { const auto r = run("loop of one wave", {circle(1 / (2 * PI))}, 1e-4); check("gain of a loop of one wave", 10 * std::log10(r.p.highest) > 3.1 && 10 * std::log10(r.p.highest) < 3.7); check("along its axis", r.p.gain[0], r.p.highest, 0.005); }
    // ---------------------------------------------------------- Several wires
    {   // A folded dipole, of four wires that touch, has four times the impedance at its resonance
        const double l = 0.47, d = 0.01;
        const auto r = run("folded dipole", {line({0, 0, -l / 2}, {0, 0, l / 2}), line({d, 0, -l / 2}, {d, 0, l / 2}, false), line({0, 0, l / 2}, {d, 0, l / 2}, false), line({0, 0, -l / 2}, {d, 0, -l / 2}, false)}, 5e-4);
        check("folded dipole: " + std::to_string(r.z.real()), r.z.real() > 250 && r.z.real() < 310);
    }
    {   // A dipole cut in two wires that touch away from the source
        const auto one = run("a dipole in one wire", {line({0, 0, -0.24}, {0, 0, 0.24})}, 1e-4);
        const auto two = run("the same in two wires", {line({0, 0, -0.24}, {0, 0, 0.12}, true, 1, 2 / 3.0), line({0, 0, 0.12}, {0, 0, 0.24}, false)}, 1e-4);
        check("wires that touch are joined", std::abs(one.z - two.z) < 0.02 * std::abs(one.z));
    }
    {   // A wire that ends in the middle of another one
        const auto r = run("monopole with a hat", {line({0, 0, 0}, {0, 0, 0.1}, true, 1, 0), line({-0.08, 0, 0.1}, {0.08, 0, 0.1}, false)}, 1e-4, 1, true);
        const auto s = run("without it", {line({0, 0, 0}, {0, 0, 0.1}, true, 1, 0)}, 1e-4, 1, true);
        check("a hat makes it seem longer", r.z.imag() > s.z.imag() * 0.6 && r.z.real() > 1.5 * s.z.real());
    }
    { const auto r = run("Yagi of three elements", {line({0, 0, -0.237}, {0, 0, 0.237}), line({-0.2, 0, -0.25}, {-0.2, 0, 0.25}, false), line({0.2, 0, -0.22}, {0.2, 0, 0.22}, false)}, 1e-3); check("gain of a Yagi", 10 * std::log10(r.p.highest) > 7.5 && 10 * std::log10(r.p.highest) < 9.8); check("towards its director", std::fabs(r.p.phi) < 1e-9 && std::fabs(r.p.theta - PI / 2) < 1e-9); }
    // ---------------------------------------------------------- Losses, and near fields
    {
        const double f = 1e6, a = 1e-3, sigma = 5.8e7, skin = 1 / std::sqrt(PI * f * MU * sigma);
        check("resistance at a high frequency", wireImpedance(f, a, sigma).real(), 1 / (2 * PI * a * skin * sigma) * (1 + skin / (2 * a)), 2e-3);
        check("resistance at a low one", wireImpedance(1, a, sigma).real(), 1 / (PI * a * a * sigma), 1e-6);
        check("inductance inside", wireImpedance(1, a, sigma).imag() / (2 * PI), MU / (8 * PI), 1e-4);
        const auto r = run("small loop of copper", {circle(0.01)}, 1e-4, 1, false, sigma);
        check("it loses more than it radiates", r.s.lost > r.p.radiated);
    }
    {
        const auto r = run("near field", {line({0, 0, -0.25}, {0, 0, 0.25})}, 1e-5);
        const auto far = r.antenna.far(r.s, PI / 2, 0);
        const auto e = r.antenna.electric(r.s, {200, 0, 0}), h = r.antenna.magnetic(r.s, {200, 0, 0});
        check("the near field joins the far one", std::abs(e[2]) * 200, std::abs(far[0]), 1e-3);
        check("impedance of the vacuum", std::abs(e[2]) / std::abs(h[1]), MU * C, 1e-3);
        // curl H = j w e E, with differences
        const dvec3 p(0.13, 0.07, 0.1); const double d = 1e-4;
        const auto part = [&](int of, int along) { dvec3 q(0); q[along] = d; return (r.antenna.magnetic(r.s, p + q)[of] - r.antenna.magnetic(r.s, p - q)[of]) / (2 * d); };
        const Complex curl = part(1, 0) - part(0, 1), other = Complex(0, 2 * PI / (MU * C)) * r.antenna.electric(r.s, p)[2];
        check("equation of Maxwell", std::abs(curl - other) < 0.01 * std::abs(other));
    }
    {   // The same integral as in the magnetic field: a loop at a very low frequency is only its inductance
        const auto r = run("loop as an inductor", {circle(0.03)}, 5e-4, 100);
        WireGroup g{0, {Wire{}}}; g.wires[0].points = circle(3).points; g.wires[0].closed = true; g.wires[0].length = 6 * PI;
        FieldOptions o; o.thickness = 0.05;
        check("Neumann and the moments", r.z.imag() / (2 * PI * C / 100), wireValues({g}, o).at(0).inductance - MU / (8 * PI) * 2 * PI * 0.03, 5e-3);
    }
    { bool thrown = false; try { Antenna({{line({0, 0, -1}, {0, 0, 1})}, 1e-3, 0, true}, C); } catch (const ExpressionError&) { thrown = true; } check("a wire under the ground", thrown); }
    std::printf("%d of %d checks passed\n", passed, total);
    return passed == total ? 0 : 1;
}
