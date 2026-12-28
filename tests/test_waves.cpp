// Waves of one frequency compared with exact solutions: a wire, cylinders of metal and glass (series of Bessel functions), and the power
#include "physics/fem/fem.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>

using glm::dvec2;
using Complex = std::complex<double>;
static const double PI = 3.14159265358979323846, LIGHT = 299792458.0, OHM = 4e-7 * PI * LIGHT;
static int passed = 0, total = 0;

static void check(const std::string& name, Complex value, Complex expected, double tolerance) {
    total++;
    const double error = std::abs(value - expected) / std::max(std::abs(expected), 1e-300);
    if (error <= tolerance) passed++;
    else std::printf("FAILED: %s: %.8g%+.8gj, expected %.8g%+.8gj, error %.2g\n", name.c_str(), value.real(), value.imag(), expected.real(), expected.imag(), error);
}

static MeshRegion disk(double x, double y, double r) {
    MeshRegion m;
    m.sides.push_back([=](const double* a, const double* b, int n, double* out) { for (int i = 0; i < n; i++) out[i] = std::hypot(a[i] - x, b[i] - y) - r; });
    return m;
}
static MeshRegion box(double a, double b, double c, double d) {
    MeshRegion m;
    m.sides.push_back([=](const double* x, const double* y, int n, double* out) { for (int i = 0; i < n; i++) out[i] = std::max({a - x[i], x[i] - b, c - y[i], y[i] - d}); });
    return m;
}

// Everything is in metres, and the wave has 1 m
static std::shared_ptr<FemSolution> solve(const char* name, FemProblem p, std::vector<MeshRegion> regions, double space = 0.5, double error = 0.01) {
    const auto start = std::chrono::steady_clock::now();
    p.kind = FemProblem::Wave;
    p.frequency = LIGHT;
    MeshRequest r;
    r.margin = 1.1; r.space = space;
    for (const FemPart& q : p.parts) r.sides.push_back(0.2 / std::clamp(waveIndex(q.material, LIGHT).real(), 1.0, 12.0));
    r.sides.push_back(0.2);
    r.regions = std::move(regions);
    Mesher mesher(r);
    const auto s = solveFem(p, mesher, error, 40000);
    std::printf("%-30s %6zu triangles, %6d unknowns, error %.4f, in %.4g mW, out %.4g, lost %.4g, %d ms %s\n", name, s->mesh->triangles.size(), s->unknowns, std::sqrt(s->error2), s->entered * 1e3, s->radiated * 1e3, s->absorbed * 1e3,
        (int)std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - start).count(), s->error.c_str());
    return s;
}
static Complex value(const FemSolution& s, const dvec2& q) { Complex v; FemSolution::Field f; int r; if (!s.at(q, v, f, r)) s.outside(q, v, f); return v; }

static Complex J(double n, Complex z) {          // series, for complex numbers
    Complex term = 1, sum = 0;
    for (int i = 1; i <= n; i++) term *= z / (2.0 * i);
    for (int k = 0; k < 200; k++) { sum += term; term *= -z * z / (4.0 * (k + 1) * (k + 1 + n)); }
    return sum;
}
static Complex H(int n, double x) { return {std::cyl_bessel_j(n, x), -std::cyl_neumann(n, x)}; }
template <class F> static Complex slope(F f, int n, Complex z) { return n ? f(n - 1, z) - (double)n / z * f(n, z) : -f(1, z); }

// Waves around a cylinder of radius r at the origin: the part of H_n for each n, for exp(-j k x)
static std::vector<Complex> cylinder(double r, bool metal, Complex e, bool flat) {
    std::vector<Complex> c;
    const double x = 2 * PI * r;
    const auto h = [](int n, Complex z) { return H(n, z.real()); };
    for (int n = 0; n < 30; n++) {
        const Complex index = std::sqrt(e), j = J(n, x), dj = slope(J, n, x), hn = H(n, x), dh = slope(h, n, x);
        Complex a;
        if (metal) a = flat ? -dj / dh : -j / hn;
        else {
            const Complex in = J(n, index * x), q = slope(J, n, index * x) / in * (flat ? 1.0 / index : index);
            a = -(dj - q * j) / (dh - q * hn);
        }
        c.push_back(a * std::pow(Complex(0, -1), n) * (n ? 2.0 : 1.0));
    }
    return c;
}
static Complex around(const std::vector<Complex>& c, const dvec2& q) {
    const double r = glm::length(q), a = std::atan2(q.y, q.x);
    Complex sum = std::polar(1.0, -2 * PI * q.x);
    for (int n = 0; n < (int)c.size(); n++) sum += c[n] * H(n, 2 * PI * r) * std::cos(n * a);
    return sum;
}

int main() {
    {
        // A thin current: E = - w mu0 I / 4 H0(k r), and its power is w mu0 I^2 / 8
        FemProblem p; p.parts.resize(1); p.parts[0].driven = true; p.parts[0].amperes = 0.001;
        const auto s = solve("a current", p, {disk(0.1, 0, 0.01)});
        for (const double x : {0.4, 0.7, 3.0, 20.0}) check("current, E at " + std::to_string(x), value(*s, {0.1, x}), -2 * PI * OHM * 0.001 / 4 * H(0, 2 * PI * x), 3e-3);
        check("current, power", s->radiated, 2 * PI * OHM * 1e-6 / 8, 3e-3);
        check("power that enters", s->entered, s->radiated, 3e-3);
        check("the same in all directions", s->pattern(1), 1, 3e-3);
        FemSolution::Field f; Complex v; int r;
        s->at({0.1, 0.4}, v, f, r);
        check("its magnetic field", f.x, Complex(0, 1) * 2.0 * PI * OHM * 0.001 / 4.0 * H(1, 2 * PI * 0.4) * 1.0, 1e-2);
    }
    for (const bool flat : {false, true}) {
        for (const auto& [name, r, metal, e] : {std::tuple("metal", 0.5, true, Complex(1)), {"small metal", 0.05, true, Complex(1)}, {"glass", 0.6, false, Complex(4)}, {"glass with losses", 0.4, false, Complex(3, -1)}, {"large glass", 1.5, false, Complex(2.25)}}) {
            FemProblem p; p.arrives = 1; p.flat = flat; p.parts.resize(1);
            FemMaterial& m = p.parts[0].material;
            m.epsilon = e.real(); m.conductivity = metal ? 5.8e7 : -e.imag() * 2 * PI * LIGHT * 8.8541878128e-12;
            const std::string all = std::string(name) + (flat ? ", H along z" : ", E along z");
            const auto s = solve(all.c_str(), p, {disk(0, 0, r)});
            const auto c = cylinder(r, metal, e, flat);
            double worst = 0;
            for (int i = 0; i < 60; i++) { const double a = i * 0.7, far = r * (1.02 + i * 0.05); const dvec2 q(far * std::cos(a), far * std::sin(a)); worst = std::max(worst, std::abs(value(*s, q) - around(c, q))); }
            check(all + ", field " + std::to_string(worst), 1 + worst, 1, 1.5e-2);
            double scattered = 0;
            for (int n = 0; n < (int)c.size(); n++) scattered += std::norm(c[n]) * (n ? 0.5 : 1) * 4 / (2 * PI);
            check(all + ", scattered power", s->radiated * 2 * OHM, scattered, 4e-3);
            // What is missing in front: optical theorem
            Complex front = 0;
            for (int n = 0; n < (int)c.size(); n++) front += c[n] * std::pow(Complex(0, 1), n);
            const double gone = -4 / (2 * PI) * front.real();
            check(all + ", total of the theorem", (s->radiated + s->absorbed) * 2 * OHM, gone, 5e-3);
        }
    }
    {
        // A current near glass and a metal: nothing is lost, and with a phase between two of them
        FemProblem p; p.parts.resize(4);
        p.parts[0].material.epsilon = 4; p.parts[1].material.conductivity = 5.8e7;
        for (int i = 2; i < 4; i++) { p.parts[i].driven = true; p.parts[i].amperes = 0.01; p.parts[i].phase = i == 3 ? 1.1 : 0; }
        for (const bool flat : {false, true}) {
            p.flat = flat;
            const auto s = solve("current, glass and metal", p, {box(0.3, 0.8, -1, 1), box(-1, -0.9, -1, 1), disk(0, 0, 0.05), disk(0, 0.4, 0.05)});
            check("nothing is lost", s->radiated / s->entered, 1, 3e-3);
            double sum = 0;
            for (int i = 0; i < 720; i++) sum += s->pattern(i * PI / 360) / 720;
            check("mean of the pattern", sum, 1, 1e-6);
            // The circle can be anywhere
            const auto t = solve("the same, larger", p, {box(0.3, 0.8, -1, 1), box(-1, -0.9, -1, 1), disk(0, 0, 0.05), disk(0, 0.4, 0.05)}, 1.5);
            for (const dvec2 q : {dvec2(1.2, 0.5), {2.5, 1}, {-3, 0.3}, {0.1, -5}}) check("the circle does not matter", value(*s, q), value(*t, q), 2e-2);
            p.parts[1].material.conductivity = 0; p.parts[1].material.epsilon = 2; p.parts[0].material.conductivity = 0.02;
            const auto u = solve("glass with losses", p, {box(0.3, 0.8, -1, 1), box(-1, -0.9, -1, 1), disk(0, 0, 0.05), disk(0, 0.4, 0.05)});
            check("all the power", (u->radiated + u->absorbed) / u->entered, 1, 3e-3);
            p.parts[1].material.conductivity = 5.8e7; p.parts[0].material.conductivity = 0;
        }
    }
    {
        FemProblem p; p.arrives = 1; p.parts.resize(1); p.parts[0].material.epsilon = 2.25;
        solve("20 waves of glass", p, {disk(0, 0, 5)}, 0.5, 0.05);
    }
    std::printf("%d of %d checks passed\n", passed, total);
    return passed == total ? 0 : 1;
}
