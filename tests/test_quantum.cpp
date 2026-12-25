// Energies and functions of the equation of Schrodinger, compared with exact solutions
#include "expression.h"
#include "quantum.h"

#include <chrono>
#include <cmath>
#include <cstdio>

using Complex = std::complex<double>;
static const double PI = 3.14159265358979323846;
static int passed = 0, total = 0;

static void check(const std::string& name, double value, double expected, double tolerance) {
    total++;
    if (std::fabs(value - expected) <= tolerance) passed++;
    else std::printf("FAILED: %s: %.12g, expected %.12g, error %.2g\n", name.c_str(), value, expected, value - expected);
}

static QuantumPicture solve(const char* name, const std::string& potential, QuantumOptions o, const std::vector<std::string>& inputs = {"x"}) {
    const auto start = std::chrono::steady_clock::now();
    QuantumRequest r;
    r.options = o;
    if (!potential.empty()) r.potential = Tape::build(parseStatement(potential, {}).lhs, {}, {}, inputs);
    QuantumPicture all;
    solveQuantum(r, [&](QuantumPicture p) { all = std::move(p); });
    std::printf("%-26s %4zu states, %4d ms %s\n", name, all.states.size(), (int)std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - start).count(), all.error.c_str());
    return all;
}

int main() {
    QuantumOptions o;
    {
        o.from = 0; o.to = 1; o.count = 10;
        const auto p = solve("box", "", o);
        for (int n = 1; n <= 10; n++) check("box", p.states[n - 1].energy, n * n * PI * PI / 2, 1e-7 * n * n * n * n);
        double worst = 0;
        for (int i = 0; i < p.size; i++) worst = std::max(worst, std::fabs(p.states[2].values[i] - std::sqrt(2.0) * std::sin(3 * PI * (p.from + i * p.step))));
        check("function of the box", worst, 0, 1e-6);
        check("its spread", p.states[0].spread, std::sqrt(1 / 12.0 - 1 / (2 * PI * PI)), 1e-7);
    }
    {
        o = {}; o.from = -12; o.to = 12; o.count = 12;
        const auto p = solve("oscillator", "x^2/2", o);
        for (int n = 0; n < 12; n++) check("oscillator", p.states[n].energy, n + 0.5, 2e-7);
        for (int a = 0; a < 12; a++) for (int b = 0; b <= a; b++) { double sum = 0; for (int i = 0; i < p.size; i++) sum += p.states[a].values[i] * p.states[b].values[i] * p.step; check("they are different", sum, a == b, 1e-9); }
    }
    {
        // A well with a finite depth: k tan(k a) = q, where k^2 + q^2 = 2 V
        o = {}; o.from = -9.7; o.to = 10.1; o.count = 3;
        const auto p = solve("finite well", "{|x| < 1.234: 0, 10}", o);
        const double a = 1.234;
        double low = 1e-6, high = PI / 2 / a - 1e-9;
        for (int i = 0; i < 100; i++) { const double k = (low + high) / 2; (k * std::tan(k * a) < std::sqrt(20 - k * k) ? low : high) = k; }
        check("finite well", p.states[0].energy, low * low / 2, 2e-5);
    }
    {
        // Two wells: two energies that are almost equal. Exact ones of the potential of Poschl and Teller
        o = {}; o.from = -15; o.to = 15; o.count = 4;
        const auto p = solve("Poschl-Teller", "-15/cosh(x)^2", o);       // l (l + 1) / 2 = 15: l = 5
        for (int n = 0; n < 4; n++) check("Poschl-Teller", p.states[n].energy, -std::pow(5 - n, 2) / 2.0, 2e-6);
        o.from = -30; o.to = 30;
        const auto q = solve("two equal wells", "-15/cosh(x-12)^2 - 15/cosh(x+12)^2", o);
        check("two wells", q.states[0].energy, -12.5, 1e-5);
        check("two wells, the other one", q.states[1].energy, -12.5, 1e-5);
        double dot = 0;
        for (int i = 0; i < q.size; i++) dot += q.states[0].values[i] * q.states[1].values[i] * q.step;
        check("they are not the same one", dot, 0, 1e-9);
        o = {}; o.from = 0; o.to = 25; o.count = 3;
        const auto t = solve("triangle", "x", o);        // zeros of Airy, by 2^(-1/3)
        const double zeros[] = {2.338107410459767, 4.087949444130971, 5.520559828095551};
        for (int n = 0; n < 3; n++) check("triangle", t.states[n].energy, zeros[n] * std::pow(2, -1 / 3.0), 1e-7);
    }
    {
        // nm and eV: a box of 1 nm has 0.376 eV
        o = {}; o.nano = true; o.from = 0; o.to = 1; o.count = 2;
        check("nm and eV", solve("box of 1 nm", "", o).states[0].energy, 0.37603016, 1e-7);
        o = {}; o.nano = true; o.space = QuantumOptions::Atom; o.count = 2;
        check("hydrogen in eV", solve("hydrogen, eV", "", o).states[0].energy, -13.605693, 2e-5);
    }
    {
        // A packet without forces: its center moves with k, and its width grows
        o = {}; o.from = -30; o.to = 30; o.packet = true; o.x0 = -8; o.sigma = 1; o.wave = 3;
        const auto p = solve("free packet", "", o);
        check("all of it", p.captured, 1, 2e-5);
        check("its energy", p.energy(), 4.5 + 1 / 8.0, 3e-3);
        for (const double t : {0.0, 1.0, 4.0}) {
            const auto u = p.packet(t);
            double sum = 0, x = 0, xx = 0;
            for (int i = 0; i < p.size; i++) { const double w = std::norm(u[i]) * p.step, at = p.from + i * p.step; sum += w; x += w * at; xx += w * at * at; }
            check("the probability stays", sum, p.captured, 1e-9);
            check("its center", x / sum, -8 + 3 * t, 1e-2);
            check("its width", std::sqrt(xx / sum - x * x / sum / sum), std::sqrt(1 + t * t / 4), 5e-3);
        }
        // A step, with a packet that has almost only one energy: R = ((k - q) / (k + q))^2
        o.from = -150; o.to = 150; o.x0 = -50; o.sigma = 9; o.wave = 2;
        const auto s = solve("step", "{x < 0: 0, 1}", o);
        const auto u = s.packet(50);
        double left = 0;
        for (int i = 0; i < s.size; i++) if (s.from + i * s.step < 0) left += std::norm(u[i]) * s.step;
        const double q = std::sqrt(4 - 2.0);
        check("reflection at a step", left, std::pow((2 - q) / (2 + q), 2), 2e-3);
        // A fast one, and one that is too fast
        o.from = -10; o.to = 10; o.x0 = -4; o.sigma = 1; o.wave = 100;
        const auto f = solve("fast packet", "", o);
        check("energy of a fast packet", f.energy(), 5000.125, 12);
        o.wave = 1e5;
        check("too fast", solve("too fast", "", o).error.empty(), 0, 0);
        // An oscillator returns
        o.from = -12; o.to = 12; o.x0 = 3; o.sigma = 0.5; o.wave = 1;
        const auto r = solve("packet in an oscillator", "x^2/2", o);
        const auto a = r.packet(0), b = r.packet(2 * PI);
        double worst = 0;
        for (int i = 0; i < r.size; i++) worst = std::max(worst, std::fabs(std::norm(a[i]) - std::norm(b[i])));
        check("it returns", worst, 0, 2e-3);
    }
    {
        o = {}; o.space = QuantumOptions::Plane; o.from = -7; o.to = 7; o.count = 10;
        const auto p = solve("oscillator in 2D", "(x^2+y^2)/2", o, {"x", "y"});
        const double exact[] = {1, 2, 2, 3, 3, 3, 4, 4, 4, 4};
        for (int n = 0; n < 10; n++) check("oscillator in 2D", p.states[n].energy, exact[n], 3e-4);
        o.from = 0; o.to = 1; o.count = 6;
        const auto q = solve("square", "", o, {"x", "y"});
        const double box[] = {2, 5, 5, 8, 10, 10};
        for (int n = 0; n < 6; n++) check("square", q.states[n].energy, box[n] * PI * PI / 2, 1e-3);
        double sum = 0;
        for (const double v : q.states[3].values) sum += v * v * q.step * q.step;
        check("probability in the square", sum, 1, 1e-9);
        // A circle with walls: zeros of J0 and J1
        o.from = -1.1; o.to = 1.1; o.count = 3;
        const auto c = solve("circle", "{x^2 + y^2 < 1: 0, 100000}", o, {"x", "y"});
        check("circle", c.states[0].energy, 2.404825557695773 * 2.404825557695773 / 2, 0.06);
    }
    {
        o = {}; o.space = QuantumOptions::Atom; o.count = 5;
        const auto p = solve("hydrogen", "", o);
        check("states", (double)p.states.size(), 15, 0);
        for (const auto& s : p.states) {
            check("hydrogen " + orbitalName(s.n, s.l, 0), s.energy, -0.5 / (s.n * s.n), 1e-6);
            check("mean radius " + orbitalName(s.n, s.l, 0), s.mean, (3 * s.n * s.n - s.l * (s.l + 1)) / 2.0, s.n == 5 ? 0.02 : 2e-3);
        }
        check("1s", std::fabs(orbital(p, 0, 0, {0.3, -0.4, 1.2})), std::exp(-1.3) / std::sqrt(PI), 1e-5);
        int two = 0;
        while (p.states[two].n != 2 || p.states[two].l != 1) two++;
        check("2p x", std::fabs(orbital(p, two, 1, {1, 0.5, -0.7})), 1 * std::exp(-std::sqrt(1.74) / 2) / std::sqrt(32 * PI), 1e-5);
        o.protons = 2; o.count = 2;
        check("helium with one electron", solve("helium+", "", o).states[0].energy, -2, 1e-5);
        o = {}; o.space = QuantumOptions::Atom; o.count = 2; o.reach = 15;
        const auto h = solve("oscillator in 3D", "r^2/2", o, {"r"});
        check("oscillator in 3D", h.states[0].energy, 1.5, 1e-7);
        check("oscillator in 3D, l = 1", h.states[1].energy, 2.5, 1e-6);
    }
    // The harmonics are different, and each one has 1
    for (int l = 0; l < 4; l++) for (int m = -l; m <= l; m++) for (int k = 0; k <= l; k++) for (int n = -k; n <= k; n++) {
        double sum = 0;
        const int a = 40, b = 48;
        for (int i = 0; i < a; i++) for (int j = 0; j < b; j++) {
            const double z = std::cos((i + 0.5) * PI / a), s = std::sqrt(1 - z * z), f = 2 * PI * j / b;
            const glm::dvec3 w(s * std::cos(f), s * std::sin(f), z);
            sum += harmonic(l, m, w) * harmonic(k, n, w) * s * PI / a * 2 * PI / b;
        }
        check("harmonics", sum, l == k && m == n, 3e-3);
    }
    std::printf("%d of %d checks passed\n", passed, total);
    return passed == total ? 0 : 1;
}
