// The hybrid stepper motor: its teeth, its magnetic network and its movement, against exact formulas, against the finite elements of a
// complete section, and against what the maker measured.
// cmake --build build --target tests_motor. "tests_motor table" writes src/tooth_table.h
#include "document/graph.h"
#include "physics/motor/tooth_table.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <future>
#include <sstream>
#include <string>

static const double PI = 3.14159265358979323846, MU0 = 4e-7 * PI;
static int passed = 0, total = 0;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

static void check(const std::string& name, double value, double expected, double tolerance) {
    total++;
    if (std::fabs(value - expected) <= tolerance) passed++;
    else std::printf("FAILED: %s\n   %.15g, expected %.15g, error %.2g\n", name.c_str(), value, expected, std::fabs(value - expected));
}
static void check(const std::string& name, bool good) { total++; if (good) passed++; else std::printf("FAILED: %s\n", name.c_str()); }

static MotorPicture run(const MotorRequest& r) {
    MotorPicture last;
    solveMotor(r, [&](MotorPicture p) { last = std::move(p); });
    check("solved: " + last.error, last.error.empty() && last.table);
    return last;
}
// From the lines of a file, as in the interface. "micro=1 speed=600 : A(u) = cos(u) : B(u) = sin(u)"
static MotorPicture run(const std::string& text) {
    Graph g;
    g.motor = true;
    std::istringstream in(text.substr(0, text.find(" : ")));
    for (std::string w; in >> w;) g.mot.set(w.substr(0, w.find('=')), w.substr(w.find('=') + 1));
    for (size_t k = text.find(" : "); k != std::string::npos;) { const size_t e = text.find(" : ", k + 3); g.add(text.substr(k + 3, e == std::string::npos ? e : e - k - 3)); k = e; }
    g.analyze(); g.wait(); g.analyze();
    check(text + ": " + g.motorError(), g.motorError().empty());
    for (const Expression& e : g.expressions) check(text + ": " + e.error, e.error.empty());
    return run(g.machine());
}

// ------------------------------------------------------------------ The magnetism

static void tooth() {
    // A smooth rotor in front of slots of parallel sides, as deep as their pitch. Carter, 1901
    for (const int n : {48, 96}) {
        ToothShape s; s.across = n; s.rotor = 0.999; s.stator = 0.5; s.depth = s.pitch; s.iron.mu = 1e9; s.iron.saturation = 0;
        const auto r = solveTooth(s, meshTooth(s), 0, 100);
        const double g = s.gap, w = s.pitch * 0.5, k = 2 / PI * (std::atan(w / (2 * g)) - g / w * std::log(1 + w * w / (4 * g * g))), exact = (s.pitch - k * w) / g;
        std::printf("tooth with %d columns: %.6g, Carter %.6g (%.2f %%)\n", n, r.flux / (MU0 * 100), exact, 100 * (r.flux / (MU0 * 100) / exact - 1));
        check("Carter", r.flux / (MU0 * 100), exact, exact * 0.25 / n);
        check("coenergy without saturation", 2 * r.coenergy / 100, r.flux, r.flux * 2e-4);
    }
}
static void table() {
    // The stored one is the one that this program calculates
    const ToothShape shape = MotorNetwork::shape(motorList()[0]);
    const auto again = ToothTable::make(shape, 420, true);
    double worst = 0, most = 0;
    check("size of the stored table", again->fluxes().size() == sizeof TOOTH_FLUX / sizeof *TOOTH_FLUX);
    for (size_t k = 0; k < again->fluxes().size(); k++) { worst = std::max(worst, std::fabs(again->fluxes()[k] - TOOTH_FLUX[k])); most = std::max(most, std::fabs(TOOTH_FLUX[k])); }
    check("the stored table is this one", worst / most, 0, 1e-5);
    std::printf("table of a tooth: %.2f s, differs %.1g from the stored one\n", again->seconds, worst / most);
    // Against the finite elements in other potentials, and its slopes
    const ToothMesh m = meshTooth(shape);
    for (const int moved : {0, 6, 18}) for (const double f : {33.0, 170.0, 390.0}) {
        const auto r = solveTooth(shape, m, moved, f);
        const double angle = 2 * PI * moved / m.across, e = 1e-5;
        const auto v = again->at(angle, f);
        check("flux of the table", v.flux, r.flux, 0.006 * r.flux);
        check("coenergy of the table", v.coenergy, r.coenergy, 0.012 * r.coenergy);
        check("force", v.force, (again->at(angle + e, f).coenergy - again->at(angle - e, f).coenergy) / (2 * e), 1e-6 * r.coenergy);
        check("flux as a slope", v.flux, (again->at(angle, f + e).coenergy - again->at(angle, f - e).coenergy) / (2 * e), 1e-6 * r.flux);
    }
}
// A complete section with one wheel, in the finite elements of the materials, with the current of only two poles. For each metre.
// flux: through a coil. crosses: the part of it that arrives at the rotor
struct WholeCut { double torque = 0, flux = 0, crosses = 0; int triangles = 0; std::string error; };
static WholeCut section(const MotorData& d, double electric, double ni) {
    const double mm = 1e3, r = d.radius * mm, bore = r + d.gap * mm, slot = bore + d.depth * mm, shoe = slot + d.pole * mm / 4, inner = shoe + d.tall * mm, outer = d.outer * mm, pitch = 2 * PI / d.teeth, half = d.pole * mm / 2;
    const double arc = ((d.perPole - 1) * d.vernier + d.toothStator) * pitch / 2, angle = electric / d.teeth;
    using Side = MeshRegion::Side;
    const auto side = [](std::function<double(double, double)> f) -> Side { return [f](const double* x, const double* y, int n, double* out) { for (int i = 0; i < n; i++) out[i] = f(x[i], y[i]); }; };
    // Polar, with the angle from the first pole
    const auto polar = [&](std::function<double(double, double)> f) { return side([f](double x, double y) { return f(std::hypot(x, y), std::atan2(y, x)); }); };
    MeshRequest q;
    FemProblem p;
    p.unit = 1e-3; p.depth = 1;
    FemMaterial iron; iron.mu = 7000;
    const auto add = [&](std::vector<Side> sides, const FemMaterial& m, double size, double amperes = 0, bool driven = false) {
        q.regions.push_back({std::move(sides)}); q.sides.push_back(size);
        FemPart part; part.material = m; part.amperes = amperes; part.driven = driven; p.parts.push_back(part);
    };
    const double fine = 0.12;
    add({polar([=](double a, double) { return a - outer; })}, iron, 1.5);
    add({polar([=](double a, double) { return a - inner; })}, FemMaterial{}, 1);
    add({polar([=](double a, double) { return a - shoe; }), polar([=](double a, double) { return slot - a; }), polar([=](double, double t) { return (std::fabs(std::remainder(t, PI / 4)) - arc) * slot; })}, iron, 0.4);
    add({side([=](double x, double y) { const double t = std::atan2(y, x), c = std::remainder(t, PI / 4), a = std::hypot(x, y); return std::fabs(a * std::sin(c)) - half; }), polar([=](double a, double) { return a - inner - 0.3; }), polar([=](double a, double) { return shoe - 0.3 - a; })}, iron, 0.8);
    // The teeth of the stator
    add({polar([=](double a, double) { return a - slot - 0.05; }), polar([=](double a, double) { return bore - a; }), polar([=](double, double t) {
        const double c = std::remainder(t, PI / 4), first = -(d.perPole - 1) / 2.0 * pitch * d.vernier;
        double near = 1e9;
        for (int m = 0; m < d.perPole; m++) near = std::min(near, std::fabs(c - first - m * pitch * d.vernier));
        return (near - d.toothStator * pitch / 2) * bore; })}, iron, fine * 1.5);
    // The rotor and its teeth
    add({polar([=](double a, double) { return a - r + d.depth * mm; })}, iron, 1.5);
    add({polar([=](double a, double) { return a - r; }), polar([=](double a, double) { return r - d.depth * mm - 0.05 - a; }), polar([=](double, double t) { return (std::fabs(std::remainder(t - angle - pitch / 2, pitch)) - d.toothRotor * pitch / 2) * r; })}, iron, fine * 1.5);
    // The coils
    const double thick = std::min(2 * PI * (shoe + d.tall * mm / 2) / 16 - half - 0.4, half * 1.4);
    for (const int sign : {1, -1}) add({side([=](double x, double y) {
        const double u = std::fabs(x), v = y;
        return std::max(std::fabs(u - (shoe + inner) / 2) - d.tall * mm / 2 + 0.3, std::fabs(v * sign - half - 0.15 - thick / 2) - thick / 2); })}, FemMaterial{}, 0.8, sign * 2 * ni, true);
    q.sides.push_back(4);
        Mesher mesher(q);
    WholeCut out;
    out.error = mesher.error();
    if (!out.error.empty()) return out;
    const auto s = solveFem(p, std::make_shared<Mesh>(mesher.mesh()));
    out.error = s->error + s->warning; out.triangles = (int)mesher.mesh().triangles.size();
    const auto A = [&](double r, double t) { FemSolution::Complex v; FemSolution::Field b; int region; s->at({r * std::cos(t), r * std::sin(t)}, v, b, region); return v.real(); };
    out.crosses = A(r + d.gap * mm / 2, PI / 8) - A(r + d.gap * mm / 2, -PI / 8);
    out.torque = s->parts[6].torque; out.flux = (s->parts[7].linkage.real() - s->parts[8].linkage.real());
    return out;
}
static void complete() {
    // With a gap of 0.25 mm, because the triangles of the materials do not see one of 0.065 mm in 42 mm
    MotorData d = motorList()[0];
    d.gap = 0.25e-3;
    const double ni = 12, start = now();
    const auto teeth = ToothTable::make(MotorNetwork::shape(d), 30);
    const auto keeps = teeth->together(d.perPole, 0);
    std::future<WholeCut> other = std::async(std::launch::async, [&] { return section(d, 2.0, ni); });
    const WholeCut all[] = {section(d, 1.2, ni), other.get()};
    for (int k = 0; k < 2; k++) {
        const WholeCut& s = all[k];
        const auto v = teeth->at(k ? 2.0 : 1.2, ni, keeps);
        check("mesh of the section: " + s.error, s.error.empty());
        std::printf("complete section, %d triangles: torque %.5g N m/m, with the teeth %.5g (%.1f %%). Flux %.4g and %.4g (%.1f %%). Leakage of a pole %.3g\n", s.triangles, s.torque, 2 * d.teeth * v.force, 100 * (s.torque / (2 * d.teeth * v.force) - 1),
            s.crosses / (MU0 * ni), v.flux / (MU0 * ni), 100 * (s.crosses / v.flux - 1), (s.flux - s.crosses) / (MU0 * ni));
        check("torque of a complete section", s.torque, 2 * d.teeth * v.force, 0.045 * std::fabs(s.torque));
        check("flux that crosses the air", s.crosses, v.flux, 0.055 * v.flux);
        check("flux between the poles", (s.flux - s.crosses) / (MU0 * ni), 4.25, 0.25);
    }
    std::printf("   %.1f s\n", now() - start);
}
static void network() {
    const MotorData d = fitMotor(motorList()[0]);
    const auto t = MotorTable::make(d, 3.2);
    const MotorNetwork& n = *t->network;
    const double e = 1e-4;
    double worst = 0;
    for (const double u : {0.3, 1.1, 2.0, 4.0, 5.1}) for (const double a : {-1.2, 0.0, 0.4, 2.5}) for (const double b : {-0.7, 1.4}) {
        const auto s = n.solve(u, a, b);
        const auto slope = [&](double x, double y, double z) { return (n.solve(u + x * e, a + y * e, b + z * e).coenergy - n.solve(u - x * e, a - y * e, b - z * e).coenergy) / (2 * e); };
        check("torque is the slope of the coenergy", s.torque, slope(1, 0, 0) * d.teeth, 1e-5);
        check("flux of the coil A", s.flux[0], slope(0, 1, 0), 1e-7);
        check("flux of the coil B", s.flux[1], slope(0, 0, 1), 1e-7);
        // The flux that enters in the rotor leaves it
        double in = 0;
        for (const auto& p : s.through) in += p[0] + p[1];
        check("no flux is lost", in, 0, 1e-9);
        const auto v = t->at(u / d.teeth, a, b);
        worst = std::max(worst, std::fabs(v.torque - s.torque));
        check("torque of the smooth table", v.torque, s.torque, 1.5e-3);
        check("flux of the smooth table", v.fa, s.flux[0], 6e-5);
        // Half a turn of the currents is the same with the other sign
        const auto o = n.solve(u + PI, -a, -b);
        check("the other half", o.torque, s.torque, 1e-9);
    }
    std::printf("network against the smooth table: torque differs %.2g N m at most\n", worst);
}
static void fits() {
    for (const MotorData& d : motorList()) {
        MotorRequest r;
        r.options.data = d; r.options.A = d.amperes; r.options.look = MotorOptions::Angle;
        const auto p = run(r);
        const MotorTable& t = *p.table;
        std::printf("%-5s %5.1f turns, magnet %.3g T, wire %.3g mm, copper %.0f %%, holds %.3g N m, detent %.1f %%, %.3g mH, %.3g V/(rad/s)\n", d.id.c_str(), p.data.turns, p.data.remanence, p.data.wire() * 1e3, 100 * p.data.fill(), t.holding, 100 * t.detent / t.holding, t.inductance * 1e3, t.linked * d.teeth);
        check(d.id + " holds what its maker says", t.holding, d.holding, 0.005 * d.holding);
        check(d.id + " has its inductance", t.inductance, d.henries, 0.005 * d.henries);
        check(d.id + " has a magnet that exists", p.data.remanence > 0.8 && p.data.remanence < 1.42);
        check(d.id + " has a wire that fits", p.data.fill() > 0.1 && p.data.fill() < 0.45);
        check(d.id + " has a usual detent torque", t.detent > 0.03 * t.holding && t.detent < 0.15 * t.holding);
        const double teeth = d.teeth;
        // Turned by hand with the current in a coil, it is still each full turn of the currents, and the detent torque four times
        check("a coil alone holds the rotor in front of it", t.torque(0, 1.41 * d.amperes, 0), 0, 1e-4);
        check("and pulls it back", t.torque(0.3 / teeth, 1.41 * d.amperes, 0) < -0.05 * d.holding);
        for (const double u : {0.2, 0.9}) check("detent torque each 1.8 degrees", t.torque(u / teeth, 0, 0), t.torque((u + PI / 2) / teeth, 0, 0), 2e-4);
    }
    // A motor that the maker did not make
    MotorPicture p = run("look=1 motor=own rated=2 ohms=1.5 henries=3 holding=1 inertia=300 radius=19");
    check("own motor holds", p.table && std::fabs(p.table->holding - 1) < 0.01);
    check("own motor has its inductance", p.table && std::fabs(p.table->inductance - 3e-3) < 3e-5);
}

// ------------------------------------------------------------------ The movement

static void still() {
    // Without movement it only makes heat: R I^2 in both coils
    auto p = run("speed=0 drive=0 micro=0 span=50");
    check("heat of the coils", p.heat / 0.05, 2 * 5.0, 0.02);
    check("nothing moves", p.worst, 0, 0.3);
    // Moved a little, it swings with its natural frequency: a step of 1/16 without friction
    p = run("speed=400 travel=0.0625 drive=0 micro=16 friction=0 span=60 amperes=1 ramp=0");
    // Until the friction of the iron stops it
    std::vector<double> turns;
    for (size_t k = 1; k < p.samples.size(); k++) if (p.times[k] > 1e-3 && turns.size() < 4 && p.samples[k - 1].speed > 0 && p.samples[k].speed <= 0) turns.push_back(p.times[k]);
    const double hertz = turns.size() > 2 ? (turns.size() - 1) / (turns.back() - turns.front()) : 0, middle = p.samples.back().wanted;
    std::printf("swings %.4g times each second, and its stiffness gives %.4g\n", hertz, p.natural);
    check("natural frequency", hertz, p.natural, 0.12 * p.natural);
    check("it goes to the wanted place", middle, 0.0625, 1e-5);
}
static void energy() {
    for (const char* drive : {"drive=0", "drive=1 decay=0", "drive=1 decay=1", "drive=1 decay=2", "drive=2 volts=6"}) for (const char* move : {"micro=1 speed=300", "micro=16 speed=1500 ramp=30000", "micro=0 speed=200 load=0.1"}) {
        const auto p = run(std::string(drive) + " " + move);
        check(std::string(drive) + " " + move + ": energy", p.wrong, 0, 4e-6);
        check(std::string(drive) + " " + move + ": it has all the parts", p.given, p.heat + p.rubbed + p.kinetic + p.stored + p.moved, 1e-5 * std::fabs(p.given) + 1e-7);
    }
    // A weight that is lifted: 0.1 N m by the angle
    const auto p = run("drive=0 micro=0 speed=200 load=0.1 span=200");
    check("work over the load", p.moved, 0.1 * (p.samples.back().position - p.samples.front().position) * 1.8 * PI / 180, 1e-6);
}
static void curve() {
    // The maker measured this motor with 24 V and 1 A. Nothing was fitted to these numbers
    MotorRequest r;
    r.options.data = motorList()[0]; r.options.look = MotorOptions::Speed;
    const auto p = run(r);
    const double rates[] = {200, 1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000, 9000, 10000}, measured[] = {0.397, 0.375, 0.317, 0.235, 0.153, 0.131, 0.110, 0.093, 0.078, 0.078, 0.064};
    const MotorTable& t = *p.table;
    double sum = 0;
    for (int k = 0; k < 11; k++) {
        const double all = pullOut(t, std::sqrt(2.0), 24, rates[k]) - t.hysteresis - 2e-3 - t.eddy * rates[k] * 2 * PI / 200;
        std::printf("   %5.0f steps/s: %.4f N m, measured %.3f (%+.0f %%)\n", rates[k], all, measured[k], 100 * (all / measured[k] - 1));
        sum += std::pow(all - measured[k], 2) / 11;
        check("torque at " + std::to_string((int)rates[k]) + " steps/s", all, measured[k], 0.075);
    }
    std::printf("   usual difference %.3f N m\n", std::sqrt(sum));
    check("the curve of the maker", std::sqrt(sum), 0, 0.035);
}
static void limits() {
    // With a bit less than the torque of the curve it follows, and with a bit more it loses steps
    MotorRequest r;
    r.options.data = motorList()[0]; r.options.look = MotorOptions::Speed;
    const auto t = run(r).table;
    for (const double rate : {500.0, 6000.0}) {
        const double most = pullOut(*t, std::sqrt(2.0), 24, rate) - t->hysteresis - 2e-3 - t->eddy * rate * 2 * PI / 200;
        for (const double part : {0.75, 1.1}) {
            // The load grows slowly, so it does not hit the rotor
            char line[300];
            std::snprintf(line, sizeof line, "drive=0 micro=0 speed=%g ramp=20000 span=500 : M(t) = %.6g \\left\\{t<0.3: t/0.3, 1\\right\\}", rate, most * part);
            const auto p = run(line);
            std::printf("%g steps/s with %.2f of the largest torque (%.4g N m): lost %d\n", rate, part, most, p.lost);
            check(std::string(line) + (part < 1 ? " follows" : " loses steps"), part < 1 ? p.lost == 0 : p.lost != 0);
            check("steps are lost by fours", p.lost % 4 == 0);
        }
    }
    // With a load and at a middle speed it swings more and more, before that torque: the resonance of a coil that has no more voltage
    const auto p = run("drive=0 micro=0 speed=3000 ramp=20000 span=500 : M(t) = 0.17 \\left\\{t<0.35: 0, t<0.4: (t-0.35)/0.05, 1\\right\\}"), calm = run("drive=0 micro=0 speed=3000 ramp=20000 span=500 : M(t) = 0.06 \\left\\{t<0.35: 0, t<0.4: (t-0.35)/0.05, 1\\right\\}");
    std::printf("3000 steps/s with 0.17 N m: lost %d. With 0.06: %d\n", p.lost, calm.lost);
    check("resonance of the middle speeds", p.lost != 0 && calm.lost == 0);
    // At once it cannot start so fast, and with a ramp it can
    check("it does not start at 4000 steps/s", run("speed=4000 travel=400 drive=0 micro=16").lost != 0);
    check("with a ramp it does", run("speed=4000 travel=400 ramp=40000 drive=0 micro=16").lost == 0);
}
static void shapes() {
    MotorRequest r;
    r.options.data = motorList()[0]; r.options.look = MotorOptions::Wave;
    const auto p = run(r);
    std::printf("still, a sine is %.3g degrees away, and the corrected one %.2g\n", p.before, p.after);
    check("the corrected shape has no error", p.after, 0, 1e-6);
    check("a sine has some", p.before > 0.02 && p.before < 0.5);
    // The same with its harmonics as A(u) and B(u), and in a slow movement
    std::string u = "u";
    char add[60];
    for (size_t k = 0; k + 1 < p.bends.size(); k += 2) { std::snprintf(add, sizeof add, "+%.5f sin(%d u)", p.bends[k] * PI / 180, 2 * ((int)k + 2)); u += add; }
    const std::string slow = " micro=0 speed=20 drive=0 span=400 friction=0", own = " : A(u) = cos(" + u + ") : B(u) = sin(" + u + ")";
    const double sine = run("shape=0" + slow).usual, corrected = run("shape=1" + slow).usual, written = run("shape=2" + slow + own).usual;
    std::printf("slow movement: error %.3g steps with a sine, %.3g corrected, %.3g with A(u) and B(u)\n", sine, corrected, written);
    check("corrected in movement", corrected < 0.35 * sine);
    check("written in the list", written < 0.45 * sine);
}
static void choppers() {
    // Ripple with the coil still: the current goes down by V/L for the time that it rests, with fast decay
    const auto fast = run("speed=0 drive=1 decay=2 off=20 span=20 micro=0"), slow = run("speed=0 drive=1 decay=0 off=20 span=20 micro=0");
    const auto ripple = [](const MotorPicture& p) { float low = 1e9f, high = -1e9f; for (size_t k = p.samples.size() / 2; k < p.samples.size(); k++) { low = std::min(low, p.samples[k].ia); high = std::max(high, p.samples[k].ia); } return (double)(high - low); };
    const auto v = fast.table->at(PI / 4 / 50, 1, 1);
    const double inductance = (v.laa * v.lbb - v.lab * v.lab) / (v.lbb + std::fabs(v.lab));
    std::printf("ripple: %.3g A with fast decay, %.3g with slow. (V + R I) t / L = %.3g\n", ripple(fast), ripple(slow), (24 + 5) * 20e-6 / v.laa);
    check("ripple with fast decay", ripple(fast), (24 + 5) * 20e-6 / std::min(inductance, v.laa), 0.35 * (24 + 5) * 20e-6 / v.laa);
    check("less with slow decay", ripple(slow) < 0.4 * ripple(fast));
    // The current that goes down is not followed with slow decay
    const auto wrong = [](const MotorPicture& p) { double sum = 0; for (const auto& s : p.samples) sum += std::pow(s.ia - s.ra, 2); return std::sqrt(sum / p.samples.size()); };
    const double lags = wrong(run("speed=600 ramp=30000 drive=1 decay=0")), follows = wrong(run("speed=600 ramp=30000 drive=1 decay=1"));
    std::printf("the current is %.3g A away with slow decay, and %.3g with mixed\n", lags, follows);
    check("mixed decay follows better", follows < 0.6 * lags);
}
static void words() {
    // theta(t) in degrees
    const auto p = run("drive=0 micro=0 span=100 : \\theta(t) = 9 sin(20 pi t)");
    double most = 0;
    for (const auto& s : p.samples) most = std::max(most, (double)std::fabs(s.wanted));
    check("theta(t) of the list", most, 5, 0.01);
    check("and the rotor follows it", p.usual < 0.3 && p.lost == 0);
    // All the options are the same after they are written and read
    MotorOptions o, again;
    o.look = 2; o.shape = 1; o.drive = 0; o.micro = 0; o.decay = 2; o.motor = "own"; o.amperes = "1.5"; o.travel = "a+1"; o.radius = "14"; o.voltage = true; o.inside = false;
    std::istringstream in(o.text());
    for (std::string w; in >> w;) again.set(w.substr(0, w.find('=')), w.substr(w.find('=') + 1));
    check("options: " + o.text(), again.text() == o.text() && again.look == 2 && again.micro == 0 && again.radius == "14" && again.voltage && !again.inside);
    Graph g;
    g.motor = true;
    g.add("A(u, v) = u"); g.analyze(); g.wait(); g.analyze();
    check("an error of A(u)", !g.motorError().empty());
}

// Not a test: how much the results change with what makers do not write. Only when it is asked, "tests_motor guesses"
static void guesses() {
    const auto look = [](const char* name, const std::function<void(MotorData&)>& change) {
        MotorData d = motorList()[0];
        change(d);
        MotorRequest r;
        r.options.data = d; r.options.look = MotorOptions::Wave;
        const auto p = run(r);
        if (!p.table) return;
        std::printf("%-22s %5.1f turns, magnet %.3g T, detent %4.1f %%, sine %.3g degrees away, sin(4u) %5.2f, sin(8u) %5.2f. Torque", name, p.data.turns, p.data.remanence, 100 * p.table->detent / p.table->holding, p.before, p.bends[0], p.bends[2]);
        for (const double rate : {1000.0, 3000.0, 6000.0}) std::printf(" %.3f", pullOut(*p.table, std::sqrt(2.0), 24, rate) - p.table->hysteresis - 2e-3 - p.table->eddy * rate * 2 * PI / 200);
        std::printf("\n");
    };
    look("as it is", [](MotorData&) {});
    look("gap of 0.05 mm", [](MotorData& d) { d.gap = 0.05e-3; });
    look("gap of 0.08 mm", [](MotorData& d) { d.gap = 0.08e-3; });
    look("teeth of 0.38", [](MotorData& d) { d.toothStator = d.toothRotor = 0.375; });
    look("teeth of 0.46", [](MotorData& d) { d.toothStator = d.toothRotor = 0.4583; });
    look("poles with 0.96 pitch", [](MotorData& d) { d.vernier = 0.96; });
}

int main(int count, char** words_) {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    if (count > 1 && std::string(words_[1]) == "table") {
        const auto t = ToothTable::make(MotorNetwork::shape(motorList()[0]), 420, true);
        std::printf("// Made by \"tests_motor table\". The flux of the tooth of the motors of the list, see ToothTable::make\nstatic const char* const TOOTH_KEY = \"%s 420\";\nstatic const double TOOTH_FLUX[] = {", t->shape.key().c_str());
        for (size_t k = 0; k < t->fluxes().size(); k++) std::printf("%s%.9g", k == 0 ? "\n    " : k % 10 ? ", " : ",\n    ", t->fluxes()[k]);
        std::printf("};\n");
        return 0;
    }
    const double start = now();
    // Only the parts whose names are written, or all of them
    for (const auto& [name, part] : {std::pair<const char*, void (*)()>{"tooth", tooth}, {"table", table}, {"complete", complete}, {"network", network}, {"fits", fits}, {"still", still}, {"energy", energy}, {"curve", curve}, {"limits", limits}, {"shapes", shapes}, {"choppers", choppers}, {"words", words}, {"guesses", guesses}}) {
        bool asked = count < 2 && part != guesses;
        for (int k = 1; k < count; k++) asked = asked || std::string(words_[k]) == name;
        if (!asked) continue;
        const double from = now();
        part();
        std::printf("-- %s: %.1f s\n", name, now() - from);
    }
    std::printf("%d of %d passed, in %.1f s\n", passed, total, now() - start);
    return passed == total ? 0 : 1;
}
