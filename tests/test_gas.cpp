// A gas that is compressed, against exact solutions and well known results
//   tests_gas [group]
#include "../include/gas.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstring>
#include <string>

using glm::dvec3;
static const double PI = 3.14159265358979323846, GAMMA = 1.4;
static int passed = 0, total = 0;
static void check(const std::string& name, double value, double expected, double tolerance) {
    total++;
    const double error = std::fabs(value - expected) / (expected != 0 ? std::fabs(expected) : 1);
    const bool good = error <= tolerance;
    passed += good;
    std::printf("%s%s: %.6g, expected %.6g (%.2g %%)\n", good ? "" : "FAILED: ", name.c_str(), value, expected, 100 * (expected != 0 ? (value - expected) / std::fabs(expected) : error));
    std::fflush(stdout);
}
// Air of density 1 and pressure 1/gamma, so its sound is 1
static GasProblem simple(int nx, int ny, double step, GasProblem::Side x, GasProblem::Side y, int nz = 1) {
    GasProblem p;
    p.c[0] = nx; p.c[1] = ny; p.c[2] = nz; p.step = step;
    p.side[0][0] = p.side[0][1] = x; p.side[1][0] = p.side[1][1] = y; p.side[2][0] = p.side[2][1] = y;
    p.kelvin = 1 / (GAMMA * 287.05); p.pressure = 1 / GAMMA; p.viscosity = 0;
    return p;
}
static double run(GasSolver& s, double until) {
    const auto start = std::chrono::steady_clock::now();
    while (s.status().time < until * (1 - 1e-9) && !s.status().broken) s.step(until - s.status().time);
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    std::printf("   %ld steps, %.2f s, largest Mach %.3g, %ld repaired%s\n", s.status().steps, seconds, s.status().mach, s.status().repaired, s.status().broken ? ", BROKEN" : "");
    return seconds;
}

// Pressure in the middle of two gases, exact (Toro)
struct Tube { double d0, u0, p0, d1, u1, p1, p = 0, u = 0; };
static void solve(Tube& t) {
    const auto f = [](double p, double d, double pk) { const double c = std::sqrt(GAMMA * pk / d); return p > pk ? (p - pk) * std::sqrt(2 / (GAMMA + 1) / d / (p + (GAMMA - 1) / (GAMMA + 1) * pk)) : 2 * c / (GAMMA - 1) * (std::pow(p / pk, (GAMMA - 1) / (2 * GAMMA)) - 1); };
    double a = 1e-9, b = 100 * std::max(t.p0, t.p1);
    for (int i = 0; i < 200; i++) { const double m = std::sqrt(a * b); (f(m, t.d0, t.p0) + f(m, t.d1, t.p1) + t.u1 - t.u0 > 0 ? b : a) = m; }
    t.p = a; t.u = 0.5 * (t.u0 + t.u1) + 0.5 * (f(a, t.d1, t.p1) - f(a, t.d0, t.p0));
}
static double densityAt(const Tube& t, double s) {
    const double g = (GAMMA - 1) / (GAMMA + 1);
    const auto side = [&](double d, double u, double pk, double way) {       // way 1: the one of the left
        const double c = std::sqrt(GAMMA * pk / d), x = way * s, v = way * u, m = way * t.u;
        if (t.p > pk) return x < v - c * std::sqrt((GAMMA + 1) / (2 * GAMMA) * t.p / pk + (GAMMA - 1) / (2 * GAMMA)) ? d : d * (t.p / pk + g) / (g * t.p / pk + 1);
        const double inside = d * std::pow(t.p / pk, 1 / GAMMA), cs = c * std::pow(t.p / pk, (GAMMA - 1) / (2 * GAMMA));
        if (x < v - c) return d;
        return x > m - cs ? inside : d * std::pow(2 / (GAMMA + 1) + g / c * (v - x), 2 / (GAMMA - 1));
    };
    return s < t.u ? side(t.d0, t.u0, t.p0, 1) : side(t.d1, t.u1, t.p1, -1);
}
static void tube() {
    for (const bool strong : {false, true}) {
        // Sod, and one with a pressure of 1000 and 0.01
        Tube t = strong ? Tube{1, 0, 1000, 1, 0, 0.01} : Tube{1, 0, 1, 0.125, 0, 0.1};
        solve(t);
        GasProblem p = simple(400, 4, 1 / 400.0, GasProblem::Slip, GasProblem::Loop);
        p.begins = [&](dvec3 x, double& d, dvec3& v, double& b) { const bool left = x.x < 0.5; d = left ? t.d0 : t.d1; v = dvec3(0); b = left ? t.p0 : t.p1; };
        GasSolver s(p);
        const double end = strong ? 0.012 : 0.2;
        run(s, end);
        const auto b = s.channel(Press), k = s.channel(Warm);
        double wrong = 0, whole = 0, high = 0, most = 0;
        for (int i = 0; i < 400; i++) { const double x = (i + 0.5) / 400, d = (b[i] + p.pressure) / (287.05 * k[i]), exact = densityAt(t, (x - 0.5) / end); wrong += std::fabs(d - exact); whole += exact; high = std::max(high, d); most = std::max(most, exact); }
        check(strong ? "Tube with 100000 times more pressure at one side: mean error of the density, %" : "Tube of Sod: mean error of the density, %", 100 * wrong / whole, 0, strong ? 4.5 : 0.7);
        check("   Largest density", high, most, strong ? 0.05 : 0.01);
        check("   Mass", s.status().mass, 1, 1e-5);
    }
}
// A whirl that goes with the wind and comes back to the same place without a change (Shu, 1998)
static void whirl() {
    double before = 0;
    for (const int n : {32, 64, 128}) {
        GasProblem p = simple(n, n, 10.0 / n, GasProblem::Loop, GasProblem::Loop);
        const double strength = 0.6;
        const auto exact = [&](dvec3 x, double& d, dvec3& v, double& b) {
            const double dx = x.x - 5, dy = x.y - 5, r2 = dx * dx + dy * dy, e = strength / (2 * PI) * std::exp(0.5 * (1 - r2)), t = 1 - 0.5 * (GAMMA - 1) * e * e;
            d = std::pow(t, 1 / (GAMMA - 1)); b = std::pow(d, GAMMA) / GAMMA; v = {0.5 - e * dy, -e * dx * -1, 0};
        };
        p.begins = exact;
        GasSolver s(p);
        run(s, 20);
        const auto y = s.channel(SpeedY);
        double wrong = 0, most = 0;
        for (int j = 0; j < n; j++) for (int i = 0; i < n; i++) { double d, b; dvec3 v; exact((dvec3(i, j, 0) + 0.5) * p.step, d, v, b); wrong += std::fabs(y[i + n * j] - v.y) / (n * n); most = std::max(most, std::fabs(v.y)); }
        std::printf("   %d bricks: mean error %.3g of %.3g\n", n, wrong, most);
        if (n == 64) check("Whirl after a turn: order of the error with half of the size", std::log2(before / wrong), 4, 0.35);
        if (n == 128) check("   and its error with 128 bricks, %", 100 * wrong / most, 0, 0.05);
        before = wrong;
    }
}
// Sound, and the small swirls of slow air that friction stops (Taylor and Green, 1937)
static void slow() {
    {
        GasProblem p = simple(64, 4, 1 / 64.0, GasProblem::Loop, GasProblem::Loop);
        p.begins = [&](dvec3 x, double& d, dvec3& v, double& b) { const double e = 1e-3 * std::sin(2 * PI * x.x); d = 1 + e; v = {e, 0, 0}; b = (1 + GAMMA * e) / GAMMA; };
        GasSolver s(p);
        run(s, 5);
        const auto b = s.channel(Press);
        std::complex<double> sum = 0;
        for (int i = 0; i < 64; i++) sum += (double)b[i] * std::polar(2 / 64.0, -2 * PI * (i + 0.5) / 64);
        check("Sound after 5 waves: its strength", std::abs(sum), 1e-3, 0.01);
        check("   and its delay, part of a wave", (std::arg(sum) + PI / 2) / (2 * PI), 0, 5e-3);
    }
    for (const bool three : {false, true}) {
        const int n = three ? 32 : 48;
        GasProblem p = simple(n, n, 2 * PI / n, GasProblem::Loop, GasProblem::Loop, three ? 8 : 1);
        const double speed = 0.05, viscosity = 5e-4;
        p.viscosity = viscosity;
        p.begins = [&](dvec3 x, double& d, dvec3& v, double& b) { d = 1; v = speed * dvec3(std::sin(x.x) * std::cos(x.y), -std::cos(x.x) * std::sin(x.y), 0); b = 1 / GAMMA + speed * speed / 4 * (std::cos(2 * x.x) + std::cos(2 * x.y)); d = std::pow(b * GAMMA, 1 / GAMMA); };
        GasSolver s(p);
        const double end = three ? 100 : 400;
        run(s, end);
        const auto v = s.channel(SpeedX);
        double most = 0;
        for (const float a : v) most = std::max(most, (double)std::fabs(a));
        check(three ? "Swirls that friction stops, in 3D: speed that is left" : "Swirls that friction stops: speed that is left", most, speed * std::cos(PI / n) * std::exp(-2 * viscosity * end), 0.01);
    }
}
// The shock at the point of a wedge (theta, beta, M), with a surface that is not along the bricks
static void wedge() {
    const double mach = 2, angle = 10 * PI / 180;
    for (const bool slips : {true, false}) {
        GasProblem p = simple(180, 120, 1 / 120.0, GasProblem::Open, GasProblem::Slip);
        p.wind = {mach, 0, 0};
        p.bodies = {{NAN, slips}};
        const auto distance = [&](int, dvec3 x) { return (x.y - (x.x - 0.3) * std::tan(angle)) * std::cos(angle); };
        p.body.assign(p.bricks(), -1);
        for (int j = 0; j < p.c[1]; j++) for (int i = 0; i < p.c[0]; i++) if (distance(0, {(i + 0.5) * p.step, (j + 0.5) * p.step, 0}) < 0) p.body[i + p.c[0] * j] = 0;
        findSlopes(p, {1}, distance);
        GasSolver s(p);
        run(s, 2);
        const auto b = s.channel(Press);
        const auto at = [&](double x, double y) { return b[(int)(x / p.step) + p.c[0] * (int)(y / p.step)] * GAMMA + 1; };
        // Exact: 39.31 degrees, and a pressure 1.7066 times larger
        const std::string name = slips ? "Shock of a wedge of 10 degrees at Mach 2" : "   With friction in its surface";
        check(name + ": pressure behind it", at(1.1, 0.35), 1.7066, slips ? 0.02 : 0.1);
        double places[2];
        for (int k = 0; k < 2; k++) { const double x = k ? 1.35 : 0.85; int j = p.c[1] - 1; while (j > 0 && b[(int)(x / p.step) + p.c[0] * j] * GAMMA + 1 < 1.3533) j--; const int i = (int)(x / p.step); const double lower = b[i + p.c[0] * j] * GAMMA + 1, upper = b[i + p.c[0] * (j + 1)] * GAMMA + 1; places[k] = (j + 0.5 + (lower - 1.3533) / (lower - upper)) * p.step; }
        check("   and its angle", std::atan2(places[1] - places[0], 0.5) * 180 / PI, 39.31, 0.03);
    }
}
// The shock in front of a cylinder at Mach 3, that does not touch it. The pressure at its front is exact (Rayleigh), and the distance of the
// shock is a formula from measurements (Billig, 1967). Behind it the air has to be smooth: a shock that moves slowly through the bricks can
// leave waves that are not real
static void bow() {
    const double mach = 3, R = std::getenv("FINE") ? 40 : 20;
    GasProblem p = simple((int)(4.5 * R), (int)(8 * R), 1 / R, GasProblem::Open, GasProblem::Open);
    p.wind = {mach, 0, 0};
    p.bodies = {{NAN, true}};
    const double cx = 2.75, cy = 4;
    const auto distance = [&](int, dvec3 x) { return 1 - std::hypot(x.x - cx, x.y - cy); };
    p.body.assign(p.bricks(), -1);
    for (int j = 0; j < p.c[1]; j++) for (int i = 0; i < p.c[0]; i++) if (distance(0, {(i + 0.5) * p.step, (j + 0.5) * p.step, 0}) > 0) p.body[i + p.c[0] * j] = 0;
    findSlopes(p, {1}, [&](int b, dvec3 x) { return -distance(b, x); });
    GasSolver s(p);
    run(s, 8);
    const auto b = s.channel(Press), v = s.channel(SpeedY);
    const auto at = [&](const std::vector<float>& f, int i, int j) { return (double)f[i + (size_t)p.c[0] * j]; };
    const int front = (int)((cx - 1) * R);
    int shock = 0;
    const int j = p.c[1] / 2;
    double most = 0;
    for (int i = front - 3; i <= front; i++) most = std::max(most, at(b, i, j) * GAMMA + 1);
    while (shock < front && at(b, shock, j) * GAMMA + 1 < 5.67) shock++;
    const double upper = at(b, shock, j) * GAMMA + 1, lower = at(b, std::max(shock - 1, 0), j) * GAMMA + 1, place = (shock + 0.5 - (upper - 5.67) / (upper - lower)) / R;
    check("Cylinder at Mach 3: pressure at its front", most, 12.06, 0.03);
    check("   Distance of the shock, by the radius", (cx - 1) - place, 0.6486, 0.15);
    // What changes from one brick to the other ones around it
    double sum = 0; int count = 0;
    for (int y = 4; y < p.c[1] - 4; y++) for (int x = 4; x < p.c[0] - 4; x++) {
        bool in = std::hypot((x + 0.5) / R - cx, (y + 0.5) / R - cy) > 1.3 && (x + 0.5) / R < cx - 0.3;
        double least = 1e9, high = 0, mean = 0;
        for (int n = -4; n <= 4 && in; n++) for (int m = -4; m <= 4; m++) { const double q = at(b, x + m, y + n) * GAMMA + 1; least = std::min(least, q); high = std::max(high, q); }
        if (!in || least < 1.5 || high > 1.35 * least) continue;
        for (int n = -2; n <= 2; n++) for (int m = -2; m <= 2; m++) mean += at(v, x + m, y + n) / 25;
        sum += (at(v, x, y) - mean) * (at(v, x, y) - mean); count++;
    }
    check("   Waves behind it that are not real, by the wind", count > 500 ? std::sqrt(sum / count) / mach : NAN, 0, 0.002);
}
// A shear flow between two walls that go with a slope of 1/2 across the bricks. Friction stops it as exp(-t), in a known time
static void slope() {
    for (const double off : {0.0, 0.3}) {
        const double H = 8, U = 0.2, across = 2 / std::sqrt(5.0), along = 1 / std::sqrt(5.0);
        GasProblem p = simple(80, 40, 1, GasProblem::Loop, GasProblem::Loop);
        p.viscosity = U * H / 50; p.bodies = {{}};
        const auto place = [=](dvec3 x) { double v = x.y - x.x / 2 - off; v -= 40 * std::floor(v / 40); return (v - 20) * across; };       // 0 in the middle
        const auto distance = [=](int, dvec3 x) { return H / 2 - std::fabs(place(x)); };
        p.body.assign(p.bricks(), -1);
        for (int j = 0; j < 40; j++) for (int i = 0; i < 80; i++) if (distance(0, {i + 0.5, j + 0.5, 0}) < 0) p.body[i + 80 * j] = 0;
        findSlopes(p, {1}, distance);
        p.begins = [=](dvec3 x, double&, dvec3& v, double&) { const double u = U * std::cos(PI * place(x) / H); v = {u * across, u * along, 0}; };
        GasSolver s(p);
        const auto momentum = [&] { const auto x = s.channel(SpeedX), y = s.channel(SpeedY); double sum = 0; for (size_t i = 0; i < x.size(); i++) sum += x[i] * across + y[i] * along; return sum; };
        const double time = H * H / (p.viscosity * PI * PI), first = momentum();
        std::vector<dvec3> f;
        run(s, time);
        s.meanForces(f);
        check("Air between two walls that are not along the bricks: how fast friction stops it", std::log(first / momentum()), 1, 0.01);
        check("   and the force on the walls", (f[0].x * across + f[0].y * along) * time / (first - momentum()), 1, 0.03);
    }
}
// A cylinder in a channel, from Schaefer and Turek (1996): d diameters are the unit, the channel is 4.1 of them high and its mean speed is U
static void channel(double reynolds, double d, double U, double until, double& drag, double& top, double& lift, double& whirls) {
    const int ny = (int)(4.1 * d + 0.5), nx = (int)(16 * d);
    GasProblem p = simple(nx, ny, 4.1 / ny, GasProblem::Open, GasProblem::Wall);
    const double h = p.step;
    p.wind = {U, 0, 0}; p.viscosity = U / reynolds; p.bodies = {{}};
    const auto distance = [=](int, dvec3 x) { return std::hypot(x.x - 2, x.y - 2) - 0.5; };
    const auto enters = [=](double y) { return 6 * U * y * (4.1 - y) / 4.1 / 4.1; };
    p.body.assign(p.bricks(), -1);
    for (int j = 0; j < ny; j++) {
        for (int i = 0; i < nx; i++) if (distance(0, {(i + 0.5) * h, (j + 0.5) * h, 0}) < 0) p.body[i + nx * j] = 0;
        GasProblem::Source o; o.bricks = {nx * j, nx * j + 1}; o.speed = {enters((j + 0.5) * h), 0, 0}; p.sources.push_back(o);
    }
    findSlopes(p, {1}, distance);
    p.begins = [=](dvec3 x, double&, dvec3& v, double&) { v = {enters(x.y), 0, 0}; };
    GasSolver s(p);
    std::vector<dvec3> f;
    const auto start = std::chrono::steady_clock::now();
    const int parts = (int)(until * 20), from = (int)(0.7 * parts);
    int turns = 0;
    double first = 0, last = 0, old = 0;
    drag = top = lift = whirls = 0;
    for (int k = 1; k <= parts && !s.status().broken; k++) {
        const double end = k * 0.05 / U;
        while (s.status().time < end * (1 - 1e-9) && !s.status().broken) s.step(end - s.status().time);
        s.meanForces(f);
        const double x = f[0].x / (0.5 * U * U), y = f[0].y / (0.5 * U * U);
        if (k > from) { drag += x / (parts - from); top = std::max(top, x); lift = std::max(lift, std::fabs(y)); if (old < 0 && y >= 0) { const double t = 0.05 * (k - y / (y - old)); if (turns++ == 0) first = t; last = t; } }
        old = y;
    }
    if (turns > 1) whirls = (turns - 1) / (last - first);
    std::printf("   %d x %d bricks, %ld steps in %.1f s, its mass changes %.2g\n", nx, ny, s.status().steps, std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count(), s.status().mass - 1);
}
static void street() {
    double drag, top, lift, whirls;
    channel(20, 12, 0.15, 14, drag, top, lift, whirls);
    check("Cylinder in a channel, Reynolds 20, 12 bricks across it: drag", drag, 5.58, 0.06);
    channel(100, 16, 0.15, 26, drag, top, lift, whirls);
    check("Cylinder in a channel, Reynolds 100, 16 bricks across it: largest drag", top, 3.23, 0.08);
    check("   Largest lift", lift, 1.0, 0.3);
    check("   Whirls (Strouhal)", whirls, 0.3, 0.08);
}
// A closed room keeps its air, with a strong explosion inside. And the calculation can stop and continue
static void closed() {
    for (const int nz : {1, 40}) {
        GasProblem p = simple(nz == 1 ? 128 : 48, nz == 1 ? 96 : 40, 0.01, GasProblem::Wall, GasProblem::Wall, nz);
        p.viscosity = 1e-6; p.gravity = {0, -0.1, 0};
        p.bodies = {{}, {}};
        p.body.assign(p.bricks(), -1);
        GasProblem::Source o;
        o.pressure = 20 * p.pressure; o.kelvin = 5 * p.kelvin; o.smoke = {1, 0.5f, 0}; o.once = true;
        for (int k = 0; k < nz; k++) for (int j = 0; j < p.c[1]; j++) for (int i = 0; i < p.c[0]; i++) {
            const int n = i + p.c[0] * (j + p.c[1] * k);
            if (i >= 30 && i < 32 && j < 30) p.body[n] = 0;                      // thinner than what the parabolas need
            else if (i >= 20 && i < 28 && j >= 32 && j < 36) p.body[n] = 1;
            else if (i > 8 && i < 16 && j > 8 && j < 16 && (nz == 1 || (k > 8 && k < 16))) o.bricks.push_back(n);
        }
        p.sources = {o};
        GasSolver s(p), other(p), third(p);
        run(s, 1);
        const std::string name = nz == 1 ? "" : " in 3D";
        check("Explosion in a closed room" + name + ": its air", s.status().mass, 1, 2e-5);
        check("   Bricks that were repaired", (double)s.status().repaired, 0, 0);
        // Half of it, and the other half in another solver
        const long half = 60;
        while (other.status().steps < half) other.step();
        std::vector<float> state, a, b;
        other.keep(state);
        const bool good = third.resume(state);
        for (int k = 0; k < 40; k++) { other.step(); third.step(); }
        other.keep(a); third.keep(b);
        check("   It continues with the same numbers", good && a.size() == b.size() && std::memcmp(a.data(), b.data(), a.size() * sizeof(float)) == 0, 1, 0);
        check("   It does not continue from another problem", GasSolver(simple(32, 32, 1, GasProblem::Wall, GasProblem::Wall)).resume(state), 0, 0);
    }
}
static void speed() {
    for (const int nz : {1, 64}) {
        GasProblem p = simple(nz == 1 ? 768 : 128, nz == 1 ? 384 : 64, 0.01, GasProblem::Open, GasProblem::Open, nz);
        p.wind = {0.15, 0, 0}; p.viscosity = 1e-5; p.noise = 0.05; p.smoke = [](dvec3) { return glm::vec3(1); };
        GasSolver s(p);
        const auto start = std::chrono::steady_clock::now();
        const int many = nz == 1 ? 60 : 30;
        for (int k = 0; k < many; k++) s.step();
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        std::printf("   %zu bricks: %.3g ms each step, %.3g million bricks and steps each second, %.0f MB\n", p.bricks(), 1000 * seconds / many, p.bricks() * many / seconds / 1e6, GasSolver::memory(p));
    }
}

int main(int count, char** words) {
    const std::string only = count > 1 ? words[1] : "";
    const std::pair<const char*, void (*)()> groups[] = {{"tube", tube}, {"whirl", whirl}, {"slow", slow}, {"wedge", wedge}, {"bow", bow}, {"slope", slope}, {"street", street}, {"closed", closed}, {"speed", speed}};
    for (const auto& [name, work] : groups) if (only.empty() || only == name) work();
    std::printf("%d of %d checks passed\n", passed, total);
    return passed == total ? 0 : 1;
}
