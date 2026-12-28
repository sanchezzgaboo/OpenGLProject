// Transmission lines against exact results.
// cmake --build build --target tests_line
#include "physics/fields/line.h"

#include <cmath>
#include <cstdio>

using Complex = std::complex<double>;
static const double PI = 3.14159265358979323846;
static int passed = 0, total = 0;
static void check(const std::string& name, Complex value, Complex expected, double tolerance) {
    total++;
    const double wrong = std::abs(value - expected) / std::max(std::abs(expected), 1e-300);
    if (wrong <= tolerance) passed++;
    else std::printf("FAILED: %s\n   %.8g %+.8gj, expected %.8g %+.8gj, error %.2g\n", name.c_str(), value.real(), value.imag(), expected.real(), expected.imag(), wrong);
}
static LinePicture solve(const LineRequest& r) { LinePicture last; solveLine(r, [&](LinePicture p) { last = std::move(p); }); total++; if (last.error.empty()) passed++; else std::printf("FAILED: %s\n", last.error.c_str()); return last; }
static std::shared_ptr<const Tape> formula(const char* text, const char* name) { return Tape::build(parseStatement(text, {}, MathOptions()).lhs, {}, {}, {name}); }

int main() {
    LineRequest r;
    LineOptions& o = r.options;
    o.first = 50; o.last = 150;
    {
        o.R = 30; o.L = 20; o.metres = 2.7;                  // the formula of the impedance
        const auto p = solve(r);
        const Complex z(30, 2 * PI * 1e8 * 20e-9), t = Complex(0, std::tan(2 * PI * 2.7 / o.wave()));
        check("impedance at the source", p.input, 50.0 * (z + 50.0 * t) / (50.0 + z * t), 1e-9);
        check("load", p.volts.back() / p.amperes.back(), z, 1e-9);
        check("power without losses", p.given, p.arrives, 1e-9);
        double low = 1e9, high = 0;
        for (const Complex& v : p.volts) { low = std::min(low, std::abs(v)); high = std::max(high, std::abs(v)); }
        check("standing waves", high / low, p.swr, 1e-4);
        check("the middle of the sweep", p.sweep[200].second, p.input, 1e-9);
        o.decibels = 0.5;
        const auto q = solve(r);
        const Complex g = Complex(0.5 / 8.685889638, 2 * PI / o.wave()) * 2.7, h = std::tanh(g);
        check("with losses", q.input, 50.0 * (z + 50.0 * h) / (50.0 + z * h), 1e-9);
        o.decibels = 0; o.L = 0;
    }
    {
        o.R = 100; o.metres = o.wave() / 4 * 2;              // a quarter of a wave joins 50 and 100 ohm
        r.impedance = formula(("{x<" + std::to_string(o.wave() / 4) + ":50,70.710678}").c_str(), "x");
        const auto p = solve(r);
        check("quarter of a wave", p.input, 50, 1e-3);
        r.impedance = nullptr;
        // One stub: d = (wave / 2 pi) atan(sqrt(ZL / Z0)), and its length from the part that is left
        const double d = o.wave() / (2 * PI) * std::atan(std::sqrt(2.0));
        const Complex t(0, std::sqrt(2.0)), y = (50.0 + 100.0 * t) / (50.0 * (100.0 + 50.0 * t));
        o.stub = true; o.from = d; o.size = o.wave() / (2 * PI) * std::atan(1 / (50 * y.imag()));
        if (o.size < 0) o.size += o.wave() / 2;
        o.metres = 3;
        const auto q = solve(r);
        check("one stub", q.input, 50, 8e-3);
        check("the stub does not absorb", q.given, q.arrives, 1e-6);
        o.open = true; o.size += o.wave() / 4;
        check("one stub, open", solve(r).input, 50, 8e-3);
        o.stub = o.open = false;
    }
    {
        // A step: the bounces
        o.evolves = true; o.R = 150; o.inside = 10; o.metres = 1; o.nanoseconds = 10 * o.across();
        r.impedance = formula("50", "x");
        const auto p = solve(r);
        const double gl = 0.5, gs = -40 / 60.0;
        double end = 0, wave = 50 / 60.0;
        size_t k = 0;
        for (int bounce = 0; bounce < 5; bounce++) {
            end += wave * (1 + gl); wave *= gl * gs;
            while (k < p.times.size() && p.times[k] < (2 * bounce + 2) * o.across()) k++;
            check("bounce " + std::to_string(bounce), p.end[k], end, 1e-9);
        }
        // Until a capacitor is full: v = 2 - 2 e^(-t / (Z0 C)) for a source of 2 V that has the resistance of the line
        o.R = 1e12; o.parallel = true; o.C = 40; o.inside = 50; o.amplitude = 2;
        const auto c = solve(r);
        double worst = 0;
        for (size_t i = 0; i < c.times.size(); i++) if (const double t = c.times[i] - o.across(); t > 0) worst = std::max(worst, std::fabs(c.end[i] - 2 * (1 - std::exp(-t / 2))));
        check("capacitor at the end: " + std::to_string(worst), worst < 5e-3 ? 1 : 0, 1, 0);
        // And a coil: v = 2 e^(-t Z0 / L)
        o.C = 0; o.R = 0; o.parallel = false; o.L = 100;
        const auto l = solve(r);
        worst = 0;
        for (size_t i = 0; i < l.times.size(); i++) if (const double t = l.times[i] - o.across(); t > 0.02) worst = std::max(worst, std::fabs(l.end[i] - 2 * std::exp(-t / 2)));
        check("coil at the end: " + std::to_string(worst), worst < 1e-2 ? 1 : 0, 1, 0);
        o.amplitude = 1;
    }
    for (int kind = 0; kind < 8; kind++) {      // a sine in time ends as the one of the complex numbers, with everything together
        o = LineOptions(); o.evolves = true; o.metres = 2; o.inside = 30; o.decibels = 0.4; o.R = 80; o.L = 30; o.C = kind & 1 ? 0 : 25; o.parallel = kind & 2;
        o.stub = true; o.open = kind & 4; o.from = 0.5; o.size = 0.3; o.megahertz = 80;
        r.impedance = formula("40+20x", "x"); r.voltage = formula("cos(2pi*0.08*t)", "t");
        o.nanoseconds = 400;
        const auto p = solve(r);
        LineRequest one = r; one.options.evolves = false;
        const auto q = solve(one);
        Complex start = 0, end = 0;
        const double dt = p.times[1];
        const int turn = (int)std::lround(12.5 / dt);
        // Fourier in a whole number of steps, with least squares because it is not exactly one turn
        double cc = 0, cs = 0, ss = 0, a[4] = {};
        for (size_t i = p.times.size() - turn; i < p.times.size(); i++) { const double c = std::cos(2 * PI * 0.08 * p.times[i]), s = -std::sin(2 * PI * 0.08 * p.times[i]); cc += c * c; cs += c * s; ss += s * s; a[0] += p.start[i] * c; a[1] += p.start[i] * s; a[2] += p.end[i] * c; a[3] += p.end[i] * s; }
        const double d = cc * ss - cs * cs;
        start = Complex(a[0] * ss - a[1] * cs, a[1] * cc - a[0] * cs) / d; end = Complex(a[2] * ss - a[3] * cs, a[3] * cc - a[2] * cs) / d;
        check("source in time " + std::to_string(kind), start, q.volts.front(), 3e-3);
        check("load in time " + std::to_string(kind), end, q.volts.back(), 3e-3);
    }
    std::printf("%d of %d checks passed\n", passed, total);
    return passed != total;
}
