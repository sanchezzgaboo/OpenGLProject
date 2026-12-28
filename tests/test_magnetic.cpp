// The magnetic field of wires, against the formulas of books and against an integral with many points.
// cmake --build build --target tests_magnetic
#include "base/background.h"
#include "document/graph.h"
#include "physics/fields/magnetic.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>

using glm::dvec3;
static const double PI = 3.14159265358979323846, MU = 4e-7 * PI;
static int passed = 0, total = 0;

static void check(const std::string& name, double value, double expected, double tolerance) {
    total++;
    if (std::fabs(value - expected) <= tolerance * std::max(std::fabs(expected), 1e-300)) passed++;
    else std::printf("FAILED: %s\n   %.12g, expected %.12g, relative error %.2g\n", name.c_str(), value, expected, std::fabs(value / expected - 1));
}
static void check(const std::string& name, bool good) { total++; if (good) passed++; else std::printf("FAILED: %s\n", name.c_str()); }

static std::vector<Wire> wires(const std::string& text, double current = 1, double reach = 5) {
    Graph g;
    g.is3D = true;
    g.add(text);
    g.analyze(); g.wait(); g.analyze();
    if (!g.expressions[0].shape) { std::printf("%s: %s\n", text.c_str(), g.expressions[0].error.c_str()); return {}; }
    return makeWires(*g.expressions[0].shape, current, reach);
}
static MagneticField fieldOf(const std::string& text, double current = 1, double unit = 1, double radius = 1e-9, double turn = 0) { return MagneticField(wires(text, current), unit, radius, turn); }

// The law of Biot and Savart with n points
template <class F> static dvec3 slowly(const F& curve, double low, double high, dvec3 at, int n) {
    dvec3 b(0);
    const double h = (high - low) / n;
    for (int i = 0; i < n; i++) {
        const double t = low + h * (i + 0.5), d = 1e-5;
        const dvec3 dl = (curve(t + d) - curve(t - d)) / (2 * d) * h, r = at - curve(t);
        b += glm::cross(dl, r) / std::pow(glm::dot(r, r), 1.5);
    }
    return b * 1e-7;
}

// The version for processors without AVX2. In magnetic_kernel.cpp
void magneticBasic(const double* x, const double* y, const double* z, const double* w, int count, double thin, const double* place, double* out);

int main() {
    const MagneticField loop = fieldOf("(cos(t), sin(t), 0)");
    std::printf("loop: %d segments\n", loop.segments());
    for (const double z : {0.0, 0.5, 1.0, 3.0}) check("axis of a loop", loop.at({0, 0, z}).z, MU / (2 * std::pow(1 + z * z, 1.5)), 1e-6);
    check("no other component", std::hypot(loop.at({0, 0, 0.7}).x, loop.at({0, 0, 0.7}).y) < 1e-15);
    // Outside of the axis it has elliptic integrals. std::comp_ellint takes the modulus k
    for (const dvec3 p : {dvec3(0.5, 0, 0), dvec3(0.9, 0, 0.05), dvec3(1.5, 0, 0.8), dvec3(0.99, 0, 0), dvec3(4, 0, -3)}) {
        const double r = p.x, z = p.z, a2 = (1 + r) * (1 + r) + z * z, b2 = (1 - r) * (1 - r) + z * z, k = std::sqrt(4 * r / a2), K = std::comp_ellint_1(k), E = std::comp_ellint_2(k);
        check("loop, Bz", loop.at(p).z, MU / (2 * PI * std::sqrt(a2)) * (K + (1 - r * r - z * z) / b2 * E), 3e-5);
        if (z != 0) check("loop, Br", loop.at(p).x, MU * z / (2 * PI * r * std::sqrt(a2)) * (-K + (1 + r * r + z * z) / b2 * E), 3e-5);
    }
    const MagneticField part = fieldOf("(0, 0, t) {-2 <= t <= 2}", 3);
    check("a straight wire is one segment", part.segments() == 1);
    check("part of a wire", part.at({1, 0, 0}).y, MU * 3 / (4 * PI) * 2 * 2 / std::sqrt(5.0), 1e-12);
    check("very near", part.at({1e-6, 0, 0.3}).y, MU * 3 / (2 * PI * 1e-6), 1e-9);
    const MagneticField line = fieldOf("(0, 0, t) {-infty <= t <= infty}", 10, 0.01);
    check("wire without end", line.at({2, 0, 1}).y, MU * 10 / (2 * PI * 0.02), 1e-7);
    check("few segments", line.segments() <= 2);
    // Inside of the wire
    const MagneticField thick = fieldOf("(0, 0, t) {-infty <= t <= infty}", 10, 1, 0.5);
    check("inside", thick.at({0.2, 0, 0}).y, MU * 10 * 0.2 / (2 * PI * 0.25), 1e-6);
    check("border", thick.at({0.5, 0, 0}).y, MU * 10 / (2 * PI * 0.5), 1e-6);
    check("center", glm::length(thick.at({0, 0, 0})) == 0);
    const double middle = glm::length(fieldOf("(cos(t), sin(t), 0)", 1, 1, 0.05).at({1, 0, 0}));
    check("center of the wire of a loop", std::isfinite(middle) && middle < 2 * MU / (2 * PI * 0.05));
    // In a curved wire, against the integral over its section with uniform current, and with any size of the segments
    for (const double a : {0.05, 0.3}) for (const dvec3 q : {dvec3(1 + 0.5 * a, 0, 0.2 * a), dvec3(1 - 0.7 * a, 0, 0), dvec3(1, 0, 0.95 * a), dvec3(1 + 1.2 * a, 0, 0)}) {
        const MagneticField tube = fieldOf("(cos(t), sin(t), 0)", 1, 1, a);
        // Rings with elliptic integrals. The polar coordinates around the place remove the point where a ring has no value
        dvec3 b(0);
        const int n = 160;
        const double u = q.x - 1, v = q.z;
        for (int i = 0; i < n; i++) {
            const double angle = 2 * PI * (i + 0.5) / n, c = std::cos(angle), s = std::sin(angle), m = u * c + v * s, d = m * m - (u * u + v * v - a * a);
            if (d <= 0) continue;
            const double low = std::max(0.0, -m - std::sqrt(d)), high = -m + std::sqrt(d);
            for (int k = 0; k < n && high > low; k++) {
                const double h = (high - low) / n, l = low + h * (k + 0.5), R = q.x + l * c, z = -l * s, r = q.x, area = l * h * 2 * PI / n / (PI * a * a);
                const double a2 = (R + r) * (R + r) + z * z, b2 = (R - r) * (R - r) + z * z, K = std::comp_ellint_1(std::sqrt(4 * R * r / a2)), E = std::comp_ellint_2(std::sqrt(4 * R * r / a2));
                b.z += area * MU / (2 * PI * std::sqrt(a2)) * (K + (R * R - r * r - z * z) / b2 * E);
                b.x += area * MU * z / (2 * PI * r * std::sqrt(a2)) * (-K + (R * R + r * r + z * z) / b2 * E);
            }
        }
        const dvec3 one = tube.at(q);
        const double error = glm::length(one - b) / (MU / (2 * PI * a));      // compared with the field at the surface
        std::printf("wire of radius %.2f at (%.3f, 0, %.3f): %.4g, with its section %.4g, difference %.1e\n", a, q.x, q.z, glm::length(one), glm::length(b), error);
        check("inside of a curved wire", error < 0.35 * a);
        // Segments of 0.12 rad move the wire up to 0.12^2/12, and the field changes in that part of the radius. Not more
        const double other = glm::length(fieldOf("(cos(t), sin(t), 0)", 1, 1, a, 0.12).at(q) - one) / (MU / (2 * PI * a));
        std::printf("   with segments 4 times longer it changes %.1e\n", other);
        check("any segments", other < 0.12 * 0.12 / 12 / a);
    }
    // The colors: with the limits of all the range of a slider they never change
    {
        const auto request = [](double current) { Graph g; g.is3D = g.magnetic = true; g.add("(3cos(t), 3sin(t), 0)"); g.analyze(); g.wait(); g.analyze(); FieldRequest r; r.wires.push_back({1, g.expressions[0].shape, current}); return r; };
        std::vector<FieldRequest> all;
        for (int i = 0; i <= 24; i++) all.push_back(request(10 * std::cos(2 * PI * i / 24)));
        const FieldLimits limits = limitsOf(all), one = limitsOf({all[0]});
        check("the limits are the ones of the strongest current", limits.high, one.high, 1e-12);
        check("a current that is 0 for a moment", limits.low > one.low / 5 && limits.low <= one.low);
        FieldScale scale;
        FieldPicture p;
        bool steady = true;
        double low = 0, high = 0;
        for (int i = 0; i < 100; i++) {
            const double part = std::fabs(std::cos(0.1 * i));
            p.low = one.low * part; p.high = one.high * part;
            scale.follow(p, &limits, true, 0.02);
            if (!i) { low = scale.low; high = scale.high; }
            steady = steady && scale.low == low && scale.high == high;
        }
        check("the colors do not change while a slider moves", steady && high >= one.high);
        // Without a slider: small changes do nothing, and large ones do
        p.low = one.low; p.high = one.high * 1.1;
        for (int i = 0; i < 50; i++) scale.follow(p, nullptr, false, 0.02);
        const double before = scale.high;
        p.high = before * 20; p.low = p.high / 100;
        for (int i = 0; i < 100; i++) scale.follow(p, nullptr, false, 0.02);
        check("a large change", before == high && scale.high >= p.high);
    }
    // Coils
    const auto helix = [](double t) { return dvec3(std::cos(t), std::sin(t), t / 20); };
    const MagneticField coil = fieldOf("(cos(t), sin(t), t/20) {-60 <= t <= 60}");
    std::printf("coil of 19 turns: %d segments\n", coil.segments());
    for (const dvec3 p : {dvec3(0.1, 0.2, 0.3), dvec3(1.4, -0.3, 1), dvec3(0, 0, 4)}) {
        const dvec3 exact = slowly(helix, -60, 60, p, 400000), b = coil.at(p);
        check("coil", glm::length(b - exact) / glm::length(exact) < 1e-6);
    }
    const auto many = wires("(cos(256 pi t), sin(256 pi t), t) {-1 <= t <= 1}");
    check("many turns are not lost", many.size() == 1 && std::fabs(many[0].length / std::hypot(256 * 2 * PI, 2) - 1) < 1e-3);
    // The law of Ampere: B around a torus with 20 turns
    const MagneticField torus = fieldOf("((3+cos(20t))cos(t), (3+cos(20t))sin(t), sin(20t))");
    std::printf("torus of 20 turns: %d segments\n", torus.segments());
    double around = 0;
    for (int i = 0; i < 720; i++) { const double t = 2 * PI * i / 720; around += glm::dot(torus.at({3 * std::cos(t), 3 * std::sin(t), 0}), dvec3(-std::sin(t), std::cos(t), 0)) * 3 * 2 * PI / 720; }
    check("law of Ampere", std::fabs(around), MU * 20, 1e-6);
    const auto square = wires("(max(-1, min(1, 1.5 cos(t))), max(-1, min(1, 1.5 sin(t))), 0)");
    check("closed", square.size() == 1 && square[0].closed);
    // With the curvature the error falls 16 times with half the length
    double before = 0;
    for (const int n : {16, 32, 64}) {
        Wire w;
        for (int i = 0; i <= n; i++) w.points.push_back({std::cos(2 * PI * i / n), std::sin(2 * PI * i / n), 0});
        w.points.back() = w.points[0];
        w.closed = true;
        const double error = std::fabs(MagneticField({w}, 1, 1e-9).at({0, 0, 0.5}).z / (MU / (2 * std::pow(1.25, 1.5))) - 1);
        if (before > 0) check("fourth order", before / error > 12);
        before = error;
    }
    check("pieces", wires("(cos(t), sin(t), 0) {sin(3t) > 0}").size() >= 3);

    // Both versions of the sum, with a number of segments that does not fill the last group
    {
        Wire w;
        w.current = 2;
        std::vector<double> x, y, z, currents;
        for (int i = 0; i < 24; i++) { w.points.push_back({i % 3, i * 0.4, i % 5}); x.push_back(i % 3); y.push_back(i * 0.4); z.push_back(i % 5); if (i) currents.push_back(2); }
        for (int i = 0; i < 8; i++) { x.push_back(x.back()); y.push_back(y.back()); z.push_back(z.back()); currents.push_back(0); }
        const dvec3 p(0.7, 3.1, 1.9), one = MagneticField({w}, 1, 0.01).at(p);
        dvec3 other;
        magneticBasic(x.data(), y.data(), z.data(), currents.data(), 23, 1e-4, &p.x, &other.x);
        check("without AVX2", glm::length(other * 1e-7 - one) < 1e-13 * glm::length(one));
    }

    // Lines
    const FieldLine one = followField(loop, {0.5, 0, 0}, 5, 0.4);
    check("a line of a loop is closed", one.closed);
    double away = 0;
    for (const dvec3& p : one.points) away = std::max(away, std::fabs(p.y));
    check("and stays in its plane", away < 1e-9);
    // The flux inside of a line of a loop is the same in all its points: r A is constant
    const auto rA = [](const dvec3& p) { const double r = std::hypot(p.x, p.y), a2 = (1 + r) * (1 + r) + p.z * p.z, k2 = 4 * r / a2, k = std::sqrt(k2); return std::sqrt(a2) * ((1 - k2 / 2) * std::comp_ellint_1(k) - std::comp_ellint_2(k)); };
    double worst = 0;
    for (const dvec3& p : one.points) worst = std::max(worst, std::fabs(rA(p) / rA({0.5, 0, 0}) - 1));
    std::printf("line: %d points, flux constant to %.1g\n", (int)one.points.size(), worst);
    check("flux", worst < 2e-3);

    // With fewer segments, for the pictures
    const std::string torusText = "((3+cos(20t))cos(t), (3+cos(20t))sin(t), sin(20t))";
    const MagneticField quickLoop = fieldOf("(cos(t), sin(t), 0)", 1, 1, 1e-9, 0.12), quickCoil = fieldOf("(cos(t), sin(t), t/20) {-60 <= t <= 60}", 1, 1, 1e-9, 0.12), quickTorus = fieldOf(torusText, 1, 1, 1e-9, 0.12);
    std::printf("quick: %d, %d and %d segments\n", quickLoop.segments(), quickCoil.segments(), quickTorus.segments());
    for (const auto& [a, b] : {std::pair<const MagneticField*, const MagneticField*>{&loop, &quickLoop}, {&coil, &quickCoil}, {&torus, &quickTorus}}) {
        double most = 0;
        for (const dvec3 p : {dvec3(0.1, 0.2, 0.3), dvec3(1.3, 0.4, 0.2), dvec3(3, 0.2, 0.1), dvec3(0, 0, 4)}) most = std::max(most, glm::length(a->at(p) - b->at(p)) / glm::length(a->at(p)));
        std::printf("   largest difference %.1g\n", most);
        check("quick", most < 1e-3);
    }
    using Clock = std::chrono::steady_clock;
    const auto since = [](Clock::time_point t) { return std::chrono::duration<double, std::milli>(Clock::now() - t).count(); };
    for (const auto& [name, f] : {std::pair<const char*, const MagneticField*>{"loop", &quickLoop}, {"coil", &quickCoil}, {"torus", &quickTorus}}) {
        std::vector<dvec3> places;
        for (int i = 0; i < 129 * 129; i++) places.push_back({-5 + 10.0 * (i % 129) / 128, 0, -5 + 10.0 * (i / 129) / 128});
        auto t = Clock::now();
        const auto b = f->at(places);
        const double plane = since(t);
        FieldOptions o;
        t = Clock::now();
        const auto lines = fieldLines(*f, o, 5);
        const double follow = since(t);
        size_t points = 0, closed = 0;
        for (const FieldLine& l : lines) { points += l.points.size(); closed += l.closed; }
        std::printf("%-6s plane of 129 x 129: %.1f ms (%.2f ns for each segment), %d lines (%d closed, %d points): %.1f ms\n", name, plane, plane * 1e6 / (129.0 * 129 * f->segments()), (int)lines.size(), (int)closed, (int)points, follow);
    }
    // The whole picture, as the window asks for it
    for (const std::string text : {"(3cos(t), 3sin(t), 0)", "(cos(t), sin(t), t/20) {-60 <= t <= 60}", "((3+cos(20t))cos(t), (3+cos(20t))sin(t), sin(20t))"}) {
        Graph g;
        g.is3D = g.magnetic = true;
        g.add(text); g.add("(3cos(t), 3sin(t), 0)");
        g.analyze(); g.wait(); g.analyze();
        FieldRequest r;
        r.wires.push_back({1, g.expressions[0].shape, 2});
        r.probes.push_back({2, g.expressions[1].shape, 1});
        r.points.push_back({3, {0, 0, 0}});
        const auto start = Clock::now();
        std::printf("picture:");
        FieldPicture last;
        solveField(r, [&](FieldPicture p) { std::printf(" %.0f", since(start)); last = std::move(p); });
        std::printf(" ms\n");
        bool inside = !last.lines->empty();
        for (const FieldLine& l : *last.lines) for (const dvec3& p : l.points) inside = inside && std::max({std::fabs(p.x), std::fabs(p.y), std::fabs(p.z)}) <= 5.0001;
        check("lines inside of the box", inside);
        check("colors", last.low > 0 && last.high >= 10 * last.low * 0.99 && last.slice && last.slice->size() == (size_t)last.size * last.size);
        if (text[1] == '(') check("circulation", std::fabs(last.probes[2].circulation), MU * 40, 1e-5);
    }
    // What is saved
    Graph g, h;
    g.is3D = g.magnetic = true;
    g.field.set("plane", "2"); g.field.set("at", "a + 1"); g.field.set("density", "20"); g.field.set("lines", "0");
    g.add("(cos(t), sin(t), 0)"); g.add("(0, t, 0)"); g.add("a = 3");
    g.expressions[0].current = "5cos(a)"; g.expressions[1].probe = true;
    g.analyze();
    check("current with a slider", g.expressions[0].amperes, 5 * std::cos(3.0), 1e-6);
    check("place of the plane", g.field.offset, 4, 1e-6);
    check("save", g.save("test_magnetic.txt") && h.load("test_magnetic.txt"));
    std::remove("test_magnetic.txt");
    check("load", h.magnetic && h.is3D && h.expressions.size() == 3 && h.expressions[0].current == "5cos(a)" && h.expressions[1].probe && !h.expressions[2].probe && h.field.text() == g.field.text());
    g.expressions[0].current = "5 +* 2";
    g.analyze();
    check("wrong current", std::isnan(g.expressions[0].amperes));
    // ---------------------------------------------------------- Resistance and inductance
    {
        FieldOptions o;                                                 // in centimetres
        o.thickness = 0.05;
        const double R = 0.03, a = 5e-4;
        const auto values = [&](std::vector<std::string> texts, double reach = 5) { std::vector<WireGroup> g; for (const std::string& t : texts) { g.push_back({(int)g.size(), wires(t, 1, reach)}); g.back().endless = t.find("infty") != std::string::npos; } return wireValues(g, o); };
        const auto one = values({"(3cos(t), 3sin(t), 0)"}).at(0);
        check("resistance of a loop", one.resistance, 1.72e-8 * 2 * PI * R / (PI * a * a), 1e-4);
        check("inductance of a loop", one.inductance, MU * R * (std::log(8 * R / a) - 1.75), 1e-3);
        // Two coaxial loops, by Maxwell
        for (const auto& [r, z] : {std::pair<double, double>{3, 2}, {3, 0.4}, {1, 1}, {2.5, 0}}) {
            const double A = R, B = r / 100, d = z / 100, k = std::sqrt(4 * A * B / ((A + B) * (A + B) + d * d));
            char t[100]; std::snprintf(t, sizeof t, "(%gcos(t), %gsin(t), %g)", r, r, z);
            const auto two = values({"(3cos(t), 3sin(t), 0)", t});
            check("mutual inductance of two loops", two.at(0).mutual.at(1), MU * std::sqrt(A * B) * ((2 / k - k) * std::comp_ellint_1(k) - 2 / k * std::comp_ellint_2(k)), 1e-3);
            check("flux of both", two.at(0).flux, two.at(0).inductance + two.at(0).mutual.at(1), 1e-12);
        }
        // A rectangle of straight pieces. F. W. Grover, 1946
        const double x = 0.08, y = 0.04, d = std::hypot(x, y);
        const double grover = MU / PI * (-2 * (x + y) + 2 * d - x * std::log((x + d) / y) - y * std::log((y + d) / x) + x * std::log(2 * x / a) + y * std::log(2 * y / a)) + MU / (8 * PI) * 2 * (x + y);
        Wire w; w.closed = true; for (const dvec3 p : {dvec3(0, 0, 0), dvec3(8, 0, 0), dvec3(8, 4, 0), dvec3(0, 4, 0), dvec3(0, 0, 0)}) w.points.push_back(p); w.length = 24;
        check("inductance of a rectangle", wireValues({{0, {w}}}, o).at(0).inductance, grover, 3e-3);
        o.degrees = 120;
        check("hot copper", values({"(3cos(t), 3sin(t), 0)"}).at(0).resistance, one.resistance * 1.393, 1e-9);
        o.degrees = 20; o.hertz = 1e6;
        const auto fast = values({"(3cos(t), 3sin(t), 0)"}).at(0);
        const double skin = 1 / std::sqrt(PI * 1e6 * MU / 1.72e-8);
        check("skin effect", fast.resistance, 1.72e-8 * 2 * PI * R / (2 * PI * a * skin) * (1 + skin / (2 * a)), 0.01);
        check("the inside is almost empty", fast.inductance < one.inductance && fast.inductance > MU * R * (std::log(8 * R / a) - 2));
        o.hertz = 0; o.metal = 1;
        check("aluminium, for each metre", values({"(0, 0, t) {-infty <= t <= infty}"}).at(0).resistance, 2.82e-8 / (PI * a * a), 1e-9);
        check("an open wire has no inductance", std::isnan(values({"(0, 0, t) {-2 <= t <= 2}"}).at(0).inductance));
    }
    {   // The file of an antenna
        Graph g, h;
        g.is3D = g.antenna = true;
        g.add("(0, 0, t) {-2 <= t <= 2}"); g.add("(1, 0, t) {-2 <= t <= 2}"); g.add("a = 0.5");
        g.expressions[0].current = "2e^(-j*a)"; g.expressions[0].start["feed"] = "a/2"; g.expressions[1].probe = true;
        g.ant.set("frequency", "60a"); g.ant.set("ground", "1"); g.ant.set("field", "2"); g.ant.set("range", "16");
        g.analyze();
        check("voltage with a phase", std::abs(g.expressions[0].volts - std::polar(2.0, -0.5)) < 1e-6);
        check("its place", g.expressions[0].feed, 0.25, 1e-6);
        check("frequency from a slider", g.ant.megahertz, 30, 1e-6);
        check("usual limits", g.ant.from == 15 && g.ant.to == 45);
        g.save("test_magnetic.txt");
        check("load an antenna", h.load("test_magnetic.txt") && h.antenna && h.is3D && !h.magnetic && h.ant.text() == g.ant.text() && h.expressions[1].probe && h.expressions[0].start["feed"] == "a/2" && h.expressions[0].current == g.expressions[0].current);
        std::remove("test_magnetic.txt");
        g.expressions[0].current = "2 +* 3";
        g.analyze();
        check("wrong voltage", !std::isfinite(std::abs(g.expressions[0].volts)));
    }
    std::printf("%d of %d checks passed\n", passed, total);
    return passed != total;
}
