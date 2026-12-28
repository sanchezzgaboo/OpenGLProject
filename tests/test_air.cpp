// The study of the air of the program: from the parts to the results. The solver has its own tests in test_flow.cpp
#include "physics/air/flow.h"
#include "physics/solid/solid.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <functional>
#include <string>

static int passed = 0, total = 0, detail = 0;
static void check(const std::string& name, bool good, const std::string& more) {
    total++; passed += good;
    std::printf("%s%s: %s\n", good ? "" : "FAILED ", name.c_str(), more.c_str());
}
static std::string text(const char* format, double a = 0, double b = 0, double c = 0) { char t[200]; std::snprintf(t, sizeof t, format, a, b, c); return t; }

struct Scene {
    MaterialRequest r;
    Scene(int unit) { r.options.study = FemProblem::Air; r.options.space = true; r.options.unit = unit; r.options.detail = detail; r.options.celsius = 20; r.options.strength = 0; }
    BuildPart& add(int kind, const char* of, std::map<std::string, double> amounts = {}) {
        MaterialPiece p; p.id = (int)r.parts.size() + 1; p.material = of; p.amounts = amounts;
        BuildPart b; b.id = p.id; b.kind = kind; b.material = of;
        r.pieces.push_back(p); r.parts.push_back(b);
        return r.parts.back();
    }
    std::shared_ptr<const SolidMovie> movie;
    std::shared_ptr<const SolidSolution> solve() {
        std::shared_ptr<const SolidSolution> last;
        const auto start = std::chrono::steady_clock::now();
        solveSolids(r, [&](SolidPicture p) { last = p.solution; movie = p.movie; if (!p.error.empty()) std::printf("   %s\n", p.error.c_str()); });
        if (last) std::printf("   %d bricks, %d rounds, %.1f s, change %.2g %% %s\n", (int)last->part.size(), last->rounds, std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count(), 100 * last->change, last->warning.c_str());
        return last;
    }
};
static void sizes(BuildPart& p, double w, double h, double d, glm::dvec3 at = glm::dvec3(0)) { p.width = w; p.height = h; p.depth = d; p.at = at; }

// The same fins without and with a fan
static double sink(double speed, double emits = -1) {
    Scene s(1);
    BuildPart& a = s.add(BuildPart::Sink, "aluminium");
    if (emits >= 0) s.r.pieces[0].amounts["emissivity"] = emits;
    sizes(a, 8, 4, 8); a.leg = 0.5; a.thick = 0.1; a.turns = 14; a.axis = 0;
    sizes(s.add(BuildPart::Block, "silicon", {{"watts", 65}}), 3, 0.2, 3, {0, -2.1, 0});
    if (speed > 0) { BuildPart& f = s.add(BuildPart::Cylinder, "plastic", {{"speed", speed}}); f.axis = 0; f.radius = 3.8; f.hole = 1.2; f.length = 1.5; f.at = {-5.5, 0.3, 0}; }
    const auto r = s.solve();
    const double rise = r->parts[1].hottest - 20;
    if (r->coldest < 19.8) for (size_t q = 0, shown = 0; q < r->degrees.size() && shown < 12; q++) if (r->degrees[q] < 20 - 0.5 * (20 - r->coldest)) {      // where
        const int nx = r->size[0] - 1, ny = r->size[1] - 1, i = (int)(q % nx), j = (int)(q / nx % ny), k = (int)(q / nx / ny);
        std::printf("   %.4g degrees at %.4g, %.4g, %.4g\n", r->degrees[q], (r->lines[0][i] + r->lines[0][i + 1]) / 2, (r->lines[1][j] + r->lines[1][j + 1]) / 2, (r->lines[2][k] + r->lines[2][k + 1]) / 2); shown++;
    }
    if (speed > 0) check("Fins with a fan", rise > 8 && rise < 45, text("%.1f degrees over the air, %.3g C/W, %.4g W", rise, rise / 65, r->cooled));
    else check("Fins without a fan", rise > 80 && rise < 250, text("%.1f degrees over the air, %.3g C/W, %.4g W", rise, rise / 65, r->cooled));
    check("Nothing is colder than the air", r->coldest > 19.8, text("%.4g", r->coldest));
    check("All the heat leaves", std::fabs(r->cooled / 65 - 1) < 0.03, text("%.4g W of 65, and %.3g of them radiated", r->cooled, r->radiates));
    return rise;
}
static void still(int) { sink(0); }
static void black(int) {
    const double without = sink(0, 0), painted = sink(0, 0.9);
    // As a box of 8.8 x 4.3 x 8 cm at its mean temperature: what is between the fins only sees other fins
    check("Black fins are colder", painted < 0.88 * without && painted > 0.6 * without, text("%.1f degrees, and %.1f without radiation", painted, without));
}
// The same fan with more and more fins: with a curve, there is a best number of them
static void fins(int) {
    for (const double most : {0.0, 12.0}) for (const int many : {8, 14, 24}) {
        Scene s(1);
        BuildPart& a = s.add(BuildPart::Sink, "aluminium");
        sizes(a, 8, 4, 8); a.leg = 0.5; a.thick = 0.1; a.turns = many; a.axis = 0;
        sizes(s.add(BuildPart::Block, "silicon", {{"watts", 65}}), 3, 0.2, 3, {0, -2.1, 0});
        BuildPart& f = s.add(BuildPart::Cylinder, "plastic", {{"speed", 3}}); f.axis = 0; f.radius = 3.8; f.hole = 1.2; f.length = 1.5; f.at = {-5.5, 0.3, 0};
        if (most > 0) s.r.pieces[2].amounts["pressure"] = most;
        const auto r = s.solve();
        const auto& p = r->parts[2];
        std::printf("   %d fins, up to %g Pa: %.1f degrees over the air\n", many, most, r->parts[1].hottest - 20);
        const double area = 3.14159265 * (3.8 * 3.8 - 1.2 * 1.2) * 1e-4;
        if (most > 0) check("The fan is on its curve", std::fabs(p.pressure - most * (1 - p.blows / area / 3)) < 0.1 * most, text("%.4g m3/s of %.4g, %.3g Pa", p.blows, 3 * area, p.pressure));
    }
}
static void fan(int) { sink(2); }

static void house(int) {
    Scene s(0);
    s.r.options.strength = 2;
    BuildPart& a = s.add(BuildPart::Room, "brick");
    sizes(a, 6, 2.8, 5); a.thick = 0.15;
    sizes(s.add(BuildPart::Block, "air"), 0.4, 1.2, 1.5, {-2.9, 0.2, 0});
    sizes(s.add(BuildPart::Block, "air"), 0.4, 1.2, 1.5, {2.9, 0.2, 0});
    const auto r = s.solve();
    // The pressures of a box in the wind are about 0.7 and -0.25, and an orifice has 0.61. Two of them in series are the least, and one the most, because
    // the stream of the first window arrives directly to the second one
    const double one_ = 0.61 * 1.8 * 2 * std::sqrt(0.95);
    check("Air through two windows", r->parts[0].breathes > one_ / std::sqrt(2) && r->parts[0].breathes < 1.35 * one_, text("%.3g m3/s, and the formula of orifices has %.3g to %.3g", r->parts[0].breathes, one_ / std::sqrt(2), one_));
    const auto& q = r->parts[0];
    check("Age of the air of the house", q.age > 0.3 * q.room / q.breathes && q.age < 6 * q.room / q.breathes, text("%.3g s, volume / flow %.3g, the oldest %.3g", q.age, q.room / q.breathes, r->oldest));
    s.r.pieces.pop_back(); s.r.parts.pop_back();
    const auto one = s.solve();
    check("With one window much less enters", one->parts[0].breathes < 0.4 * r->parts[0].breathes, text("%.3g m3/s, age %.3g s", one->parts[0].breathes, one->parts[0].age));
    check("and its air is older", one->parts[0].age > 5 * q.age && one->parts[0].age < 1e6, text("%.3g times", one->parts[0].age / q.age));
}

static void dart(int) {
    double turns = 0;
    for (const bool flights : {true, false}) {
        Scene s(1);
        s.r.options.strength = 17; s.r.options.angle = 8 * 0.017453292519943295;
        const auto bar = [&](const char* of, double radius, double length, double x) { BuildPart& p = s.add(BuildPart::Cylinder, of); p.axis = 0; p.radius = radius; p.length = length; p.hole = 0; p.at = {x, 0, 0}; };
        bar("steel", 0.12, 3, -6.5); bar("tungsten", 0.3, 5, -2.5); bar("plastic", 0.25, 4, 2);
        if (flights) { sizes(s.add(BuildPart::Block, "plastic"), 4, 4, 0.05, {6, 0, 0}); sizes(s.add(BuildPart::Block, "plastic"), 4, 0.05, 4, {6, 0, 0}); }
        const auto r = s.solve();
        const double turn = r->torque.z - 0.01 * (r->balance.x * r->force.y - r->balance.y * r->force.x), behind = turn / r->force.y;
        if (flights) turns = turn;
        check(flights ? "With flights the air pushes behind the center of mass" : "And without them it almost does not turn it", flights ? behind > 0.04 && turn > 0 : std::fabs(turn) < 0.02 * turns, text("%.3g m behind, across %.3g N, along %.3g N", behind, r->force.y, r->force.x) + text(", mass %.3g g at x = %.3g cm", 1000 * r->mass, r->balance.x));
    }
}

static void cools(int) {
    Scene s(0);
    MaterialOptions& o = s.r.options;
    o.strength = 1; o.celsius = 18; o.evolves = true; o.lapse = 600; o.parts = 40;
    BuildPart& a = s.add(BuildPart::Room, "brick", {{"begins", 30}});
    sizes(a, 6, 2.8, 5); a.thick = 0.15;
    sizes(s.add(BuildPart::Block, "air"), 0.4, 1.2, 1.5, {-2.9, 0.2, 0});
    sizes(s.add(BuildPart::Block, "air"), 0.4, 1.2, 1.5, {2.9, 0.2, 0});
    s.solve();
    const auto& f = s.movie->frames;
    check("The air of a room starts warm", std::fabs(f.front()->parts[0].indoors - 30) < 0.2, text("%.4g", f.front()->parts[0].indoors));
    check("And it is replaced", f.back()->parts[0].indoors < 22 && f.back()->parts[0].warm > 28, text("air %.4g, walls %.4g after 600 s", f.back()->parts[0].indoors, f.back()->parts[0].warm));
}

// A closed house with a heater: all the heat goes through its walls
static void heater(int) {
    Scene s(0);
    s.r.options.celsius = 10;
    BuildPart& a = s.add(BuildPart::Room, "brick");
    sizes(a, 9, 2.8, 7); a.thick = 0.15;
    sizes(s.add(BuildPart::Block, "brick"), 0.1, 2.5, 6.7, {0.5, 0, 0});
    sizes(s.add(BuildPart::Block, "air"), 0.3, 2, 0.9, {0.5, -0.25, 1.5});
    sizes(s.add(BuildPart::Block, "air", {{"watts", 1500}}), 0.3, 0.6, 1, {-3.9, -0.85, 1.5});
    const auto r = s.solve();
    check("Air of a house with a heater", r->parts[0].indoors > 12 && r->parts[0].indoors < 30, text("%.4g degrees, from %.4g to %.4g", r->parts[0].indoors, r->parts[0].coldest, r->parts[0].hottest));
    check("Nothing is colder than outside", r->coldest > 9.9, text("%.4g", r->coldest));
}

// A closed room with a window of glass, at the sun. And one that has mineral wool inside of its bricks
static void glass(int) {
    double inside[3];
    for (const int k : {0, 1, 2}) {
        Scene s(0);
        const double h = 35 * 0.017453292519943295;
        s.r.options.celsius = 10;
        if (k < 2) s.r.options.light = 800.0 * glm::dvec3(std::cos(h), std::sin(h), 0);
        sizes(s.add(BuildPart::Room, "brick"), 5, 2.8, 4); s.r.parts[0].thick = 0.15;
        if (k == 2) { sizes(s.add(BuildPart::Room, "wool"), 4.7, 2.5, 3.7); s.r.parts[1].thick = 0.1; }
        if (k == 1) { sizes(s.add(BuildPart::Block, "air"), 0.4, 1.5, 2.5, {2.425, 0.2, 0}); sizes(s.add(BuildPart::Block, "glass"), 0.02, 1.5, 2.5, {2.42, 0.2, 0}); }
        if (k == 2) sizes(s.add(BuildPart::Block, "air", {{"watts", 500}}), 0.4, 0.6, 1, {-1.6, -0.7, 0});
        const auto r = s.solve();
        const auto& p = r->parts[k == 2 ? 1 : 0];
        inside[k] = p.indoors - 10;
        std::printf("   %.4g degrees over the outside, sun %.4g W, radiated %.4g W, given %.4g W\n", inside[k], r->sun, r->radiates, r->cooled);
        check("Nothing is colder than outside", r->coldest > 9.9, text("%.4g", r->coldest));
        if (k < 2) check("The heat of the sun leaves", std::fabs(r->cooled / r->sun - 1) < 0.06, text("%.4g of %.4g W", r->cooled, r->sun));
        // 500 W through all the surface in the middle of the wool, with the layers of air of a building code: 0.13 and 0.04 m2 K / W
        if (k == 2) { const double area = 2 * (4.6 * 2.4 + 4.6 * 3.6 + 2.4 * 3.6) - 4.6 * 3.6, U = 1 / (0.13 + 0.1 / 0.04 + 0.15 / 0.7 + 0.04); check("Wool inside of the bricks", std::fabs(inside[k] / (500 / (U * area)) - 1) < 0.3, text("%.4g degrees, by the formula %.4g", inside[k], 500 / (U * area))); }
    }
    check("The window heats the room", inside[1] > 1.3 * inside[0], text("%.4g and %.4g degrees", inside[1], inside[0]));
}

// The same bricks for another program, and what this one has with them: tests_air export folder. See benchmarks/flow
static void write(const std::string& folder, const std::string& name, const FlowProblem& f) {
    FILE* out = std::fopen((folder + "/" + name + ".txt").c_str(), "w");
    if (!out) { std::printf("%s cannot be written\n", folder.c_str()); return; }
    std::fprintf(out, "wind %.17g %.17g %.17g\nair %.17g %.17g %.17g %.17g %.17g\nsides", f.wind.x, f.wind.y, f.wind.z, f.air, f.density, f.viscosity, f.conduction, f.capacity);
    for (int d = 0; d < 3; d++) for (int e = 0; e < 2; e++) std::fprintf(out, " %d", f.side[d][e]);
    for (int d = 0; d < 3; d++) { std::fprintf(out, "\nlines"); for (const double x : f.lines[d]) std::fprintf(out, " %.12g", x); }
    std::fprintf(out, "\nbody"); for (const short b : f.body) std::fprintf(out, " %d", b);
    std::fprintf(out, "\nbodies"); for (const auto& b : f.bodies) std::fprintf(out, " %.17g", b.fixed ? b.temperature : f.air);
    FlowSolver s(f);
    while (s.s.rounds < 1500 && (s.s.rounds < 10 || !s.still(1e-5))) s.round();
    s.results();
    glm::dvec3 force(0), torque(0);
    double watts = 0;
    for (const auto& b : s.s.bodies) { force += b.push + b.drag; torque += b.torque; watts += b.gives; }
    // The air that goes to the right through the plane x = 0
    double enters = 0;
    const int nx = (int)f.lines[0].size() - 1, ny = (int)f.lines[1].size() - 1, nz = (int)f.lines[2].size() - 1, at = (int)(std::lower_bound(f.lines[0].begin(), f.lines[0].end(), -1e-9) - f.lines[0].begin());
    for (int k = 0; k < nz; k++) for (int j = 0; j < ny; j++) if (at < nx && std::fabs(f.lines[1][j]) < 0.13999 && f.lines[1][j + 1] < 0.14001) enters += s.s.u[0][s.s.at(at, j, k)] * (f.lines[1][j + 1] - f.lines[1][j]) * (f.lines[2][k + 1] - f.lines[2][k]);
    std::fprintf(out, "\nresult %.8g %.8g %.8g %.8g %.8g\n", force.x, force.y, torque.z, watts, enters);
    std::fclose(out);
    std::printf("%s: %d bricks, %d rounds, moved %.1e, force (%.5g, %.5g) N, torque %.4g N m, heat %.5g W, through the middle %.5g m3/s\n", name.c_str(), (int)f.body.size(), s.s.rounds, s.s.moved, force.x, force.y, torque.z, watts, enters);
}
// From some places, with steps of about h between them, and longer ones after the last
static std::vector<double> places(std::vector<double> x, double h, double before, double after) {
    std::vector<double> all;
    for (size_t i = 0; i + 1 < x.size(); i++) { const int n = std::max(1, (int)std::lround((x[i + 1] - x[i]) / h)); for (int k = 0; k < n; k++) all.push_back(x[i] + (x[i + 1] - x[i]) * k / n); }
    all.push_back(x.back());
    for (double d = h; all.back() < x.back() + after; d *= 1.1) all.push_back(all.back() + d);
    std::reverse(all.begin(), all.end());
    for (double d = h; all.back() > x.front() - before; d *= 1.1) all.push_back(all.back() - d);
    std::reverse(all.begin(), all.end());
    return all;
}
static void comparisons(const std::string& folder) {
    using F = FlowProblem;
    for (const int fine : {1, 2}) {
        const auto shape = [&](F& f, const std::function<int(double, double)>& what) {
            for (size_t j = 0; j + 1 < f.lines[1].size(); j++) for (size_t i = 0; i + 1 < f.lines[0].size(); i++) f.body.push_back((short)what((f.lines[0][i] + f.lines[0][i + 1]) / 2, (f.lines[1][j] + f.lines[1][j + 1]) / 2));
            f.bodies.resize(1); f.bodies[0].fixed = true; f.bodies[0].temperature = f.air;
            f.lines[2] = {0, 0.01};
            f.side[0][0] = F::Wind; f.side[0][1] = F::Open;
            for (int d = 1; d < 3; d++) for (int e = 0; e < 2; e++) f.side[d][e] = F::Mirror;
        };
        // A warm square bar of 1 cm in a wind, with Reynolds 30, so the air behind it is quiet
        F bar;
        bar.wind = {30 * bar.viscosity / 0.01, 0, 0};
        const double h = 0.001 / fine;
        bar.lines[0] = places({-0.005, 0.005}, h, 0.08, 0.2); bar.lines[1] = places({-0.005, 0.005}, h, 0.08, 0.08);
        shape(bar, [](double x, double y) { return std::fabs(x) < 0.005 && std::fabs(y) < 0.005 ? 0 : -1; });
        bar.bodies[0].temperature = 60;
        write(folder, "bar" + std::to_string(fine), bar);
        // A model of a house of 60 x 28 cm, with its two windows, in slow air
        F house;
        house.wind = {0.003, 0, 0};
        const double t = 0.01, g = 0.01 / fine;
        house.lines[0] = places({-0.3, -0.3 + t, 0, 0.3 - t, 0.3}, g, 1.2, 2); house.lines[1] = places({-0.14, -0.14 + t, -0.04, 0.08, 0.14 - t, 0.14}, g, 1.2, 1.2);
        shape(house, [&](double x, double y) { return std::fabs(x) < 0.3 && std::fabs(y) < 0.14 && !(std::fabs(x) < 0.3 - t && std::fabs(y) < 0.14 - t) && !(y > -0.04 && y < 0.08) ? 0 : -1; });
        write(folder, "house" + std::to_string(fine), house);
    }
    Scene s(1);
    s.r.options.strength = 17; s.r.options.angle = 8 * 0.017453292519943295;
    sizes(s.add(BuildPart::Block, "tungsten"), 8, 0.6, 0.6, {-4, 0, 0});
    sizes(s.add(BuildPart::Block, "plastic"), 4, 4, 0.05, {2, 0, 0}); sizes(s.add(BuildPart::Block, "plastic"), 4, 0.05, 4, {2, 0, 0});
    for (const int bricks : {45000, 180000}) { FlowProblem f = airProblem(s.r, bricks, 4); f.model = FlowProblem::Smooth; write(folder, bricks > 1e5 ? "flights2" : "flights1", f); }
}

int main(int count, char** given) {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    if (count > 2) detail = std::atoi(given[2]);              // tests_air group 1: with the bricks of Normal
    const std::string only = count > 1 ? given[1] : "";
    if (only == "export" && count > 2) { comparisons(given[2]); return 0; }
    const auto run = [&](const char* name, void (*work)(int)) { if (only.empty() || only == name) work(0); };
    run("still", still); run("black", black); run("fins", fins); run("glass", glass); run("fan", fan); run("house", house); run("dart", dart); run("cools", cools); run("heater", heater);
    std::printf("%d of %d checks passed\n", passed, total);
    return passed == total ? 0 : 1;
}
