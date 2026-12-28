// The parts that are built with their sizes, and the magnetic field in 3D, against formulas, against the wires and against the elements in 2D.
// cmake --build build --target tests_build
#include "document/graph.h"
#include "physics/solid/solid.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>

using glm::dvec3;
static const double PI = 3.14159265358979323846, MU0 = 4e-7 * PI;
static int passed = 0, total = 0;

static void check(const std::string& name, double value, double expected, double tolerance) {
    total++;
    const bool good = std::fabs(value - expected) <= tolerance * std::max(std::fabs(expected), 1e-300);
    if (good) passed++;
    std::printf("%s%s: %.6g, expected %.6g (%.2g %%)\n", good ? "" : "FAILED: ", name.c_str(), value, expected, 100 * std::fabs(value / expected - 1));
}
static void check(const std::string& name, bool good) { total++; if (good) passed++; else std::printf("FAILED: %s\n", name.c_str()); }

struct Problem {
    MaterialRequest r;
    Problem() { r.options.unit = 1; }
    MaterialPiece& add(BuildPart part, const std::string& material, std::map<std::string, double> amounts = {}) {
        MaterialPiece p;
        p.material = material; p.amounts = amounts; p.id = (int)r.pieces.size() + 1;
        if (amounts.count("turns")) part.turns = amounts["turns"];
        r.pieces.push_back(p); r.parts.push_back(part);
        return r.pieces.back();
    }
    SolidSolution solve(int bricks = 150000) const {
        const auto start = std::chrono::steady_clock::now();
        SolidSolution s = solveSolid(r, bricks);
        std::printf("   %d x %d x %d points, %d steps, %d rounds, %.2f s\n", s.size[0], s.size[1], s.size[2], s.steps, s.rounds, std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
        return s;
    }
};
static BuildPart coil(int around, int axis, double hole, double thick, double length) { BuildPart p; p.kind = BuildPart::Coil; p.around = around; p.axis = axis; p.hole = p.width = p.depth = hole; p.thick = thick; p.length = length; return p; }

static void geometry() {
    // The volume of the faces is the one of the inside, and they look outwards
    const auto volume = [](const BuildPart& p, double size) {
        Model m;
        addPart(m, p, 0, size, dvec3(0));
        double v = 0;
        for (size_t i = 0; i < m.indices.size(); i += 3) {
            const dvec3 a(m.vertices[m.indices[i]].place), b(m.vertices[m.indices[i + 1]].place), c(m.vertices[m.indices[i + 2]].place), n = glm::cross(b - a, c - a), out(m.vertices[m.indices[i]].normal);
            v += glm::dot(a - p.at, n) / 6 * (glm::dot(n, out) < 0 ? -1 : 1);
        }
        return v;
    };
    BuildPart core;
    core.kind = BuildPart::Core; core.width = 6; core.height = 5; core.depth = 2; core.leg = 1; core.at = {0.5, 1, -0.3};
    check("Volume of a core with a window", volume(core, 0.5), (30 - 12) * 2, 1e-4);
    core.shape = BuildPart::E; core.gap = 0.2;
    check("Volume of an E core with a gap", volume(core, 0.5), (30 - 2 * 2 * 4 - 0.2) * 2, 1e-4);
    core.shape = BuildPart::U; core.gap = 0;
    check("Volume of a U", volume(core, 0.5), (30 - 16) * 2, 1e-4);
    BuildPart ring;
    ring.kind = BuildPart::Cylinder; ring.axis = 2; ring.radius = 3; ring.hole = 2; ring.length = 1;
    check("Volume of a ring", volume(ring, 0.5), PI * 5, 3e-3);
    for (int axis = 0; axis < 3; axis++) {
        BuildPart c = coil(BuildPart::Square, axis, 1, 0.5, 2);
        c.width = 1.4; c.depth = 0.8; c.at = {1, 2, 3};
        // The current potential has the curl of a current that is the same at each section
        const double step = 0.01;
        double sum = 0;
        dvec3 low, high;
        c.bounds(low, high);
        dvec3 p = c.at;
        for (double d = 0; d < 1.4; d += step) { p = c.at; p[c.first()] += d + step / 2; sum += glm::length(c.density(p)) * step; }
        check("Current of a coil for each unit of its length, axis " + std::to_string(axis), sum, 0.5, 1e-3);
        dvec3 q = c.at;
        q[axis] += 0.99;
        check("Inside of the hole, axis " + std::to_string(axis), std::fabs(c.potential(q)[axis] - 0.5) < 1e-12);
    }
    BuildPart t = coil(BuildPart::Ring, 1, 2, 0.3, 1);
    t.radius = 3;
    double turn = 0;
    for (int i = 0; i < 100; i++) { const double a = 2 * PI * (i + 0.5) / 100; const dvec3 p(2.5 * std::sin(a), 0, 2.5 * std::cos(a)), d(std::cos(a), 0, -std::sin(a)); turn += glm::dot(t.potential(p), d) * 2.5 * 2 * PI / 100; }
    check("Turns around a ring", turn, 1, 1e-6);
}

int main(int count, char** given) {
    const std::string only = count > 1 ? given[1] : "";
    if (only.empty() || only == "shapes") geometry();
    if (only.empty() || only == "field") {
        {   // A long solenoid of round section, against a sum of loops
            Problem p;
            p.add(coil(BuildPart::Round, 2, 1, 0.4, 4), "copper", {{"current", 2}, {"turns", 300}});
            const SolidSolution s = p.solve(300000);
            const auto exact = [](double z) {
                double b = 0;
                for (int i = 0; i < 400; i++) for (int j = 0; j < 20; j++) { const double a = 0.01 * (1 + 0.4 * (j + 0.5) / 20), d = 0.01 * z - 0.04 * ((i + 0.5) / 400 - 0.5); b += MU0 * 600.0 / 8000 * a * a / 2 / std::pow(a * a + d * d, 1.5); }
                return b;
            };
            check("Solenoid at its center", s.at({0, 0, 0}).z, exact(0), 0.012);
            check("Solenoid at its end", s.at({0, 0, 2}).z, exact(2), 0.015);
            check("Solenoid outside", s.at({0, 0, 4}).z, exact(4), 0.035);
            check("Its energy is L I^2 / 2", s.energy, 0.5 * s.inductance[0] * 4, 0.01);
        }
        {   // A square coil against wires
            Problem p;
            p.add(coil(BuildPart::Square, 1, 2, 0.3, 1), "copper", {{"current", 1}, {"turns", 100}});
            const SolidSolution s = p.solve(300000);
            std::vector<Wire> wires;
            for (int i = 0; i < 10; i++) for (int j = 0; j < 6; j++) {
                Wire w;
                w.closed = true; w.current = 100.0 / 60;
                const double d = 0.3 * (j + 0.5) / 6, y = (i + 0.5) / 10 - 0.5;
                for (int c = 0; c < 4; c++) for (int k = 0; k <= 8; k++) { const double a = PI / 2 * (c + k / 8.0), sx = c == 0 || c == 3 ? 1 : -1, sz = c < 2 ? 1 : -1; w.points.push_back({sx + d * std::cos(a), y, sz + d * std::sin(a)}); }
                w.points.push_back(w.points[0]);
                wires.push_back(w);
            }
            const MagneticField field(wires, 0.01, 1e-3);
            const double sign = field.at(dvec3(0)).y > 0 ? 1 : -1;
            for (const dvec3 at : {dvec3(0), dvec3(0, 1.5, 0), dvec3(0.5, 0.3, 0.4), dvec3(2.5, 0.5, 0)})
                check("Square coil at (" + std::to_string(at.x) + ", " + std::to_string(at.y) + ")", glm::length(s.at(at) - sign * field.at(at)) / glm::length(field.at(at)) + 1, 1, 0.03);
        }
        {   // A magnet: B on the axis of a cylinder
            Problem p;
            BuildPart m;
            m.kind = BuildPart::Cylinder; m.axis = 1; m.radius = 1; m.length = 1;
            p.add(m, "custom", {{"remanence", 1.2}, {"angle", 90}, {"mu", 1}});
            const SolidSolution s = p.solve(250000);
            const auto exact = [](double z) { const double a = z + 0.5, b = z - 0.5; return 0.6 * (a / std::hypot(1, a) - b / std::hypot(1, b)); };
            for (const double z : {0.0, 1.0, 2.0}) check("Magnet at " + std::to_string(z), s.at({0, z, 0}).y, exact(z), 0.035);
        }
    }
    if (only.empty() || only == "iron") {
        {   // A ring with a coil around it
            Problem p;
            BuildPart ring;
            ring.kind = BuildPart::Cylinder; ring.axis = 2; ring.radius = 3; ring.hole = 2; ring.length = 1;
            p.add(ring, "custom", {{"mu", 1000}});
            BuildPart c = coil(BuildPart::Ring, 2, 2, 0.2, 1);
            c.radius = 3;
            p.add(c, "copper", {{"current", 1}, {"turns", 100}});
            const SolidSolution s = p.solve(250000);
            check("Inductance of a ring", s.inductance[0], 4e-7 * 1000 * 1e4 * 0.01 / 2 * std::log(1.5), 0.03);
            check("Field of a ring", glm::length(s.at({2.5, 0, 0})), MU0 * 1000 * 100 / (2 * PI * 0.025), 0.03);
        }
        {   // A core of one window against its magnetic circuit
            Problem p;
            BuildPart core;
            core.kind = BuildPart::Core; core.width = 6; core.height = 6; core.depth = 2; core.leg = 1.2; core.gap = 0.1;
            p.add(core, "custom", {{"mu", 1e5}});
            BuildPart c = coil(BuildPart::Square, 1, 1.4, 0.6, 3);
            c.depth = 2.2; c.at.x = -2.4;
            p.add(c, "copper", {{"current", 1}, {"turns", 200}});
            const SolidSolution s = p.solve(250000);
            check("Field in the gap", std::fabs(s.at({2.4, 0, 0}).y), MU0 * 200 / 0.001, 0.02);
            check("Force between both sides of the energy", s.energy, 0.5 * s.inductance[0], 0.01);
            // A very deep one is the drawing in 2D. The part of its two ends is always the same
            p.r.parts[0].depth = p.r.parts[1].depth = 20; p.r.parts[0].gap = 0.3;
            const SolidSolution deep = p.solve(300000);
            p.r.parts[0].depth = p.r.parts[1].depth = 40;
            const SolidSolution deeper = p.solve(300000);
            Graph g;
            g.materials = true;
            for (const auto& [text, start, current] : std::vector<std::tuple<std::string, std::map<std::string, std::string>, std::string>>{
                {"|x|<3 \\left\\{|y|<3\\right\\}", {{"of", "custom"}, {"mu", "100000"}}, ""}, {"|x|<1.8 \\left\\{|y|<1.8\\right\\}", {{"of", "air"}}, ""}, {"1.8<x<3 \\left\\{|y|<0.15\\right\\}", {{"of", "air"}}, ""},
                {"-3.7<x<-3.1 \\left\\{|y|<1.5\\right\\}", {{"turns", "200"}}, "1"}, {"-1.7<x<-1.1 \\left\\{|y|<1.5\\right\\}", {{"turns", "200"}}, "-1"}}) { Expression& e = g.expressions[g.add(text)]; e.start = start; e.current = current; }
            g.analyze();
            std::shared_ptr<const FemSolution> flat;
            solveMaterials(g.pieces(), [&](MaterialPicture q) { flat = q.solution; });
            for (const dvec3 q : {dvec3(2.4, 0, 0), dvec3(0, 2.4, 0), dvec3(-2.4, 0, 0), dvec3(0.5, 0.4, 0)}) {
                std::complex<double> v; FemSolution::Field f{0, 0}; int r;
                flat->at(glm::dvec2(q), v, f, r);
                check("Deep core at (" + std::to_string(q.x) + ", " + std::to_string(q.y) + ")", 2 * glm::length(deeper.at(q)) - glm::length(deep.at(q)), std::hypot(f.x.real(), f.y.real()), 0.09);
                if (q.y == 0 && q.x < 0) check("Its direction", deep.at(q).y * f.y.real() > 0);
            }
        }
        {   // Round iron that saturates, against the elements in 2D
            Problem p;
            BuildPart bar;
            bar.kind = BuildPart::Cylinder; bar.axis = 1; bar.radius = 0.8; bar.length = 4;
            p.add(bar, "steel");
            p.add(coil(BuildPart::Round, 1, 1, 0.5, 3), "copper", {{"current", 20}, {"turns", 500}});
            const SolidSolution s = p.solve(300000);
            Graph g;
            g.materials = true; g.mat.round = true;
            const auto put = [&](const std::string& text, std::map<std::string, std::string> start, const std::string& current = "") { Expression& e = g.expressions[g.add(text)]; e.start = start; e.current = current; };
            put("0<x<0.8 \\left\\{-2<y<2\\right\\}", {{"of", "steel"}});
            put("1<x<1.5 \\left\\{-1.5<y<1.5\\right\\}", {{"turns", "500"}}, "20");
            g.analyze();
            std::shared_ptr<const FemSolution> flat;
            solveMaterials(g.pieces(), [&](MaterialPicture q) { flat = q.solution; });
            const auto field = [&](double x, double y) { std::complex<double> v; FemSolution::Field f{0, 0}; int r; if (!flat->at({x, y}, v, f, r)) flat->outside({x, y}, v, f); return std::hypot(f.x.real(), f.y.real()); };
            check("Iron that saturates, at its center", glm::length(s.at({0.05, 0, 0.05})), field(0.07, 0), 0.02);
            check("Over it", glm::length(s.at({0, 3, 0})), field(1e-3, 3), 0.03);
            check("At its side", glm::length(s.at({2.5, 0, 0})), field(2.5, 0), 0.05);
            check("Energy", s.energy, flat->energy, 0.03);
        }
    }
    if (only.empty() || only == "circuits") {
        {   // A transformer
            Problem p;
            BuildPart core;
            core.kind = BuildPart::Core; core.shape = BuildPart::E; core.width = 6; core.height = 5; core.depth = 2; core.leg = 2;
            p.add(core, "sheets");
            BuildPart a = coil(BuildPart::Square, 1, 2.2, 0.35, 2.8), b = coil(BuildPart::Square, 1, 3.0, 0.35, 2.8);
            a.depth = 2.2; b.depth = 3.0;
            p.add(a, "copper", {{"winding", 1}, {"turns", 200}, {"feed", 10}});
            p.add(b, "copper", {{"winding", 2}, {"turns", 100}, {"ohms", 10}});
            p.r.options.hertz = 60;
            const SolidSolution s = p.solve(200000);
            const double ratio = std::abs(s.coils[1].volts) / std::abs(s.coils[0].volts);
            check("Voltages of a transformer", ratio, 0.5, 0.05);
            check("Its currents", std::abs(s.coils[1].amperes), std::abs(s.coils[1].volts) / 10, 1e-6);
            check("Its coupling", s.inductance[1] / std::sqrt(s.inductance[0] * s.inductance[3]), 0.995, 0.01);
            check("Its power", s.coils[0].gives, s.coils[1].load + s.lost - s.core, 1e-3);
        }
        {   // The force on a piece of iron is the change of the energy
            const auto of = [](double y, int bricks = 200000) {
                Problem p;
                BuildPart u;
                u.kind = BuildPart::Core; u.shape = BuildPart::U; u.width = 5; u.height = 4; u.depth = 1.5; u.leg = 1;
                p.add(u, "custom", {{"mu", 2000}});
                BuildPart keeper;
                keeper.kind = BuildPart::Block; keeper.width = 5; keeper.height = 1; keeper.depth = 1.5; keeper.at.y = 2.5 + y;
                p.add(keeper, "custom", {{"mu", 2000}});
                BuildPart c = coil(BuildPart::Square, 1, 1.2, 0.6, 2.5);
                c.depth = 1.7; c.at = {-2, 0.3, 0};
                p.add(c, "copper", {{"current", 3}, {"turns", 100}});
                return p.solve(bricks);
            };
            if (only == "circuits") { check("Force with smaller bricks", of(0.3, 600000).parts[1].force.y, of(0.3).parts[1].force.y, 0.05); }
            const SolidSolution a = of(0.24), s = of(0.3), b = of(0.36);
            check("Force of an electromagnet", s.parts[1].force.y, (b.energy - a.energy) / 0.0012, 0.12);
            std::printf("   forces %g %g %g\n", s.parts[0].force.y, s.parts[1].force.y, s.parts[2].force.y);
            check("Both sides pull the same", std::fabs(s.parts[0].force.y + s.parts[2].force.y + s.parts[1].force.y) < 0.06 * std::fabs(s.parts[1].force.y));
        }
    }
    std::printf("%d of %d checks passed\n", passed, total);
    return passed == total ? 0 : 1;
}
