// The files: every example must open without errors, and saving a list and opening it again must give the same one
#include "physics/air/gas_room.h"
#include "document/graph.h"
#include "document/help.h"
#include "physics/solid/solid.h"
#include "language/tape.h"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <set>
#include <sstream>

static int passed = 0, failed = 0;
static void check(bool ok, const std::string& what) {
    ok ? passed++ : failed++;
    if (!ok) std::cout << "FAILED " << what << std::endl;
}

static std::string text(const Graph& g, Graph::Written what = Graph::Everything) { std::ostringstream out; g.write(out, what); return out.str(); }

int main(int argc, char** argv) {
    namespace fs = std::filesystem;
    // Without an argument, all of them. With the folder of a topic only that one, and with "others" only what is not in a file
    const fs::path folder = argc > 1 ? argv[1] : "examples";
    const bool all = argc < 2, others = all || folder == "others";
    std::set<std::string> topics;
    int files = 0;
    std::error_code error;
    for (const auto& entry : fs::recursive_directory_iterator(folder, error)) {
        if (entry.path().extension() != ".graph") continue;
        const std::string name = entry.path().parent_path().filename().u8string() + "/" + entry.path().stem().u8string();
        files++;
        topics.insert(entry.path().parent_path().filename().u8string());
        Graph g;
        check(g.load(entry.path().u8string()), name + " opens");
        check(!g.notes.empty(), name + " has notes");
        check(g.motor || (!g.expressions.empty()), name + " has lines");
        if (g.mat.study == FemProblem::Gas || g.mat.study == FemProblem::Air) check(g.notes.find("\nHow to check: ") != std::string::npos, name + " says how to check it");
        g.analyze();
        g.wait();
        g.analyze();
        for (const Expression& e : g.expressions) {
            check(e.error.empty(), name + ": " + e.text + ": " + e.error);
            check(e.kind != Kind::Empty, name + ": " + e.text + " does nothing");
        }
        if (g.materials && g.mat.study == FemProblem::Gas) {
            // The film takes minutes, so only its beginning
            const GasRoom room = roomOf(g.pieces(), true);
            const GasProblem& p = room.problem;
            const bool flat = p.c[2] == 1;
            check(room.error.empty(), name + " can be calculated: " + room.error);
            check(g.is3D == g.mat.space, name + " is in its view");
            check(room.steps > 100 && room.seconds(flat ? 3e6 : 1.3e6) < 900, name + " takes less than 15 minutes: " + std::to_string(room.seconds(flat ? 3e6 : 1.3e6)));
            if (room.error.empty()) {
                GasSolver solver(p);
                for (int k = 0; k < (flat ? 60 : 12); k++) solver.step(room.info.span);
                const GasStatus& now = solver.status();
                check(!now.broken && now.repaired == 0 && std::fabs(now.mass - 1) < 0.02, name + " is stable");
            }
        } else if (g.materials && g.mat.space) {
            SolidPicture last;
            check(g.is3D, name + " is in 3D");
            solveSolids(g.pieces(), [&](SolidPicture p) { last = std::move(p); });
            check(last.solution && last.solution->finished && last.error.empty() && (g.mat.study == FemProblem::Heat ? last.solution->hottest > g.mat.celsius && std::isfinite(last.solution->hottest) && std::fabs(last.solution->watts) > 0 : last.solution->highest > 0), name + " has a field: " + last.error);
            if (g.mat.moves()) check(last.movie && last.movie->finished && last.movie->frames.size() > 20 && (int)last.movie->times.size() == last.movie->steps + 1, name + " has all its steps");
            if (last.solution) check(last.solution->warning.empty() || (last.solution->air && last.solution->warning.find("keeps swirling") != std::string::npos), name + " has no warning: " + last.solution->warning);
            if (last.solution && last.solution->wave) {
                const SolidSolution& w = *last.solution;
                check(w.radiated > 0 && w.warning.find("still changing") == std::string::npos, name + ": the wave is steady");
                for (size_t i = 0; i < w.impedance.size(); i++) if (w.problem.parts[i].driven) check(w.impedance[i].real() > 0, name + ": its sources give power");
            } else if (last.solution) for (size_t i = 0; i < last.solution->parts.size(); i++) {
                const MaterialRequest& r = last.solution->request;
                const bool open = last.solution->air && (r.parts[i].material == "air" || r.pieces[i].amounts.count("speed"));      // a window and a fan are not solid
                check(open || last.solution->parts[i].volume > 0, name + ": all its parts have bricks");
            }
        } else if (g.materials) {
            MaterialPicture last;
            solveMaterials(g.pieces(), [&](MaterialPicture p) { last = std::move(p); });
            check(last.solution && last.finished && last.error.empty(), name + " has a field: " + last.error);
            if (last.solution) for (const char seen : last.solution->mesh->empty) check(!seen, name + ": all its pieces are seen");
            if (g.mat.bends()) {
                check(g.notes.find("\nHow to check: ") != std::string::npos, name + " says how to check it");
                if (!g.mat.evolves) check(last.bent && last.bent->error.empty() && last.bent->warning.empty() && (g.mat.vibrates || last.bent->farthest > 0) && std::isfinite(last.bent->highest), name + " bends: " + (last.bent ? last.bent->error + last.bent->warning : ""));
                if (g.mat.vibrates && last.bent) check(last.bent->modes.size() > 3 && last.bent->modes.back().hertz > 0, name + " vibrates");
                if (g.mat.evolves) check(last.bending && last.bending->finished && last.bending->error.empty() && last.bending->warning.empty() && last.bending->frames.size() > 20, name + " moves: " + (last.bending ? last.bending->error + last.bending->warning : ""));
                if (g.mat.pushes == MaterialOptions::Wind) check(last.breeze && last.breeze->error.empty() && last.breeze->settled && glm::length(last.breeze->whole()) > 0, name + " has wind");
            }
        }
        if (g.quantum) {
            QuantumPicture last;
            solveQuantum(g.particle(), [&](QuantumPicture p) { last = std::move(p); });
            check(last.error.empty() && g.quantumError().empty() && (!last.states.empty() || last.film.size() > 100), name + " has states: " + last.error + g.quantumError());
        }
        if (g.wave) {
            LinePicture last;
            solveLine(g.cable(), [&](LinePicture p) { last = std::move(p); });
            check(last.error.empty() && g.lineError().empty() && (last.volts.size() > 1 || last.frames.size() > 1), name + " has waves: " + last.error + g.lineError());
        }
        if (g.motor) {
            MotorPicture last;
            solveMotor(g.machine(), [&](MotorPicture p) { last = std::move(p); });
            check(last.error.empty() && g.motorError().empty() && (last.curves.size() > 1 || (last.finished && last.samples.size() > 1000)), name + " has a motor: " + last.error + g.motorError());
            if (!last.samples.empty()) check((last.lost != 0) == (name.find("shake") != std::string::npos), name + " loses its steps only if it says it: " + std::to_string(last.lost));
        }
        if (g.simulate) check(g.request != nullptr, name + " has equations");
        // The same after writing it and reading it
        const std::string before = text(g);
        Graph again;
        std::istringstream in(before);
        check(again.read(in), name + " opens again");
        check(text(again) == before, name + " is the same");
        std::ifstream original(entry.path(), std::ios::binary);
        const std::string bytes((std::istreambuf_iterator<char>(original)), {});
        check(bytes.find('\r') == std::string::npos || bytes.find("\r\n") != std::string::npos, name + " has normal ends of line");
    }
    if (all) check(files > 100, "there are more than 100 examples, in " + folder.u8string());
    else if (!others) check(files > 0, "there are examples in " + folder.u8string());
    if (all) for (const char* topic : {"Laplace", "Fourier", "Vector calculus", "Optics", "Waves", "Mechanics", "Motors", "Heat", "Circuits", "Magnetism", "Antennas", "Magnetic materials", "Induced currents", "Electric fields", "Electromagnetic waves", "Transmission lines", "Smoke", "Solids", "Exact answers", "Data and units", "Solids in space", "Limits and sums"}) check(topics.count(topic) == 1, std::string("topic ") + topic);

    // The examples of the tooltips of the functions can be written as they are
    if (others) for (const FunctionHelp& h : functionHelps()) {
        const std::string line = h.example;
        const size_t equal = line.find(" = ");
        // The ones as "abs(3 + 4j) = 5" say their result
        const bool result = equal != std::string::npos && equal > 1 && line.find('(') < equal && line.find_first_of("xyz") > equal && line.compare(0, 2, "e^") != 0;
        for (const bool space : {false, true}) {
            Graph g;
            g.is3D = space;
            g.simulate = std::strcmp(h.group, "Movement") == 0;
            for (const std::string first : {"A = [2, 1; 1, 3]", "a = (1, 2, 0)", line.find("solve") == 0 ? "b = [3; 1]" : g.simulate ? "b = 1" : "b = (3, 1, 2)", "f(x) = x^2"}) g.add(first);
            if (line.find('F') != std::string::npos) g.add("F(x, y, z) = (x, y, z)");
            if (line.find("_C") != std::string::npos) g.add("C = (cos(t), sin(t), 0)");
            if (line.find("_S") != std::string::npos) g.add("S = (sin(v)cos(u), sin(v)sin(u), cos(v)) {0 < u < 2pi, 0 < v < pi}");
            if (!std::strcmp(h.keys, "D = ")) g.add("L = 1/2 x'^2 - x^2");      // a friction is of a movement
            const int at = g.add(result ? line.substr(0, equal) : line);
            for (int turn = 0; turn < 6; turn++) {
                g.analyze(); g.wait(); g.analyze();
                if (g.expressions[at].missing.empty()) break;
                const auto missing = g.expressions[at].missing;
                for (const auto& name : missing) g.add(name == "F" ? "F(x, y, z) = (-y, x, z)" : name == "C" ? "C = (cos(t), sin(t), 0)" : name + " = 1");
            }
            const Expression& e = g.expressions[at];
            if (!space && !e.error.empty()) continue;                    // it needs the space
            check(e.error.empty(), std::string("the example of ") + h.keys + ": " + e.text + ": " + e.error);
            break;
        }
    }
    for (const RowHelp& h : rowHelps()) check(rowHelp(h.panel, h.row) == h.text, std::string(h.panel) + " has two texts for " + h.row);

    // Parts with their sizes, and straight cuts
    {
        Graph g;
        g.materials = true;
        const int core = g.addPart("core", "Core", {});
        const int first = g.addPart("coil", "", {{"turns", "50"}});
        check(g.expressions[first].isPart() && !g.expressions[first].blank(), "a part without a name is not an empty line");
        g.analyze();
        check(g.fitCoil(g.expressions[first]).empty(), "a coil goes on the core");
        g.analyze();
        const int second = g.addPart("coil", "", {{"turns", "50"}});
        g.analyze();
        check(g.fitCoil(g.expressions[second]).empty(), "another one too");
        g.analyze();
        check(g.expressions[core].part && g.expressions[first].part && g.expressions[second].part && std::fabs(g.expressions[first].part->at.x + g.expressions[second].part->at.x) < 1e-9 && g.expressions[first].part->at.x != 0, "each one on its leg");
        const MaterialRequest flat = g.pieces();
        int coils = 0;
        for (const auto& p : flat.pieces) coils += p.id == g.expressions[first].id;
        check(coils == 2, "the cut of a coil has two sides");
        MaterialPicture last;
        solveMaterials(flat, [&](MaterialPicture p) { last = std::move(p); });
        check(last.solution && last.error.empty() && std::abs(last.solution->net) < 1e-9, "its currents go and come back " + last.error);
        g.mat.space = true;
        check(g.pieces().parts.size() == 3, "the same parts in 3D");
        // A size with a slider, and one that is wrong
        g.expressions[core].start["w"] = "2q";
        g.analyze();
        check(!g.expressions[core].note.empty() && !g.expressions[core].part, "a size without a value has an error");
        g.add("q = 4");
        g.analyze(); g.analyze();
        check(g.expressions[core].note.empty() && g.expressions[core].part && g.expressions[core].part->width == 8, "a size with a slider: " + g.expressions[core].note);
        g.expressions[core].start["leg"] = "5";
        g.analyze();
        check(!g.expressions[core].note.empty() && !g.expressions[core].part, "a leg that does not fit in the core");
    }
    {
        Graph g;
        g.is3D = g.magnetic = true;
        g.addCut({-2, 0, 0}, {4, 0, 0});
        Expression& cut = g.expressions.back();
        cut.text = "mu_0 (x^2 + s)";
        g.analyze();
        check(cut.isCut() && cut.cut && cut.cut->formula && cut.error.empty(), "a cut with a formula: " + cut.error);
        if (cut.cut && cut.cut->formula) {
            const double x = 3, zero = 0, s = 5;
            const double* in[] = {&x, &zero, &zero, &s};
            double re = 0, im = 0;
            check(cut.cut->formula->run(in, 1, &re, &im) && std::fabs(re - 14 * 4e-7 * 3.14159265358979) < 1e-9 * re + 1e-14, "the value of its formula: " + std::to_string(re * 1e6));
        }
        cut.start["bx"] = "-2";
        g.analyze();
        check(!cut.error.empty() || !cut.note.empty(), "a cut without length");
        std::istringstream in(text(g));
        Graph again;
        check(again.read(in) && again.expressions.back().isCut() && text(again) == text(g), "a cut opens again");
    }

    // The regions of the materials
    const auto solve = [](std::vector<std::vector<std::string>> lines, const std::vector<std::pair<std::string, std::string>>& options) {
        Graph g;
        g.materials = true;
        for (const auto& [name, value] : options) g.mat.set(name, value);
        for (const auto& l : lines) {
            Expression& e = g.expressions[g.add(l[0])];
            for (size_t i = 1; i < l.size(); i++) Graph::setProperty(e, l[i].substr(0, l[i].find('=')), l[i].substr(l[i].find('=') + 1));
        }
        g.analyze(); g.wait(); g.analyze();
        MaterialPicture last;
        solveMaterials(g.pieces(), [&](MaterialPicture p) { last = std::move(p); });
        return last;
    };
    for (const auto& [region, area] : std::vector<std::pair<std::string, double>>{{"1 < x < 3 {0 < y < 2}", 4}, {"3 >= x > 1 {0 < y < 2}", 4}, {"|x| < 1 {|y| < 2} {y > x}", 4}, {"y < 4 - x^2 {y > 0}", 32 / 3.0}, {"x > y^2 {x < 4}", 32 / 3.0},
            {"r < 2", 4 * 3.14159265358979}, {"1 < x^2 + y^2 < 4", 3 * 3.14159265358979}, {"0 < y < x < 2", 2}, {"max(|x|, |y|) < 1", 4}, {"1 < x < 3 < 5 {0 < y <= 2}", 4}, {"min(max(|x|, |y|), max(|x - 3|, |y|)) < 1", 8}}) {
        const auto p = solve({{region}}, {{"study", "2"}, {"unit", "0"}});
        const double a = p.solution ? p.solution->parts[0].area : NAN;
        check(std::fabs(a - area) < 1e-4 * area, "area of " + region + ": " + std::to_string(a) + ", expected " + std::to_string(area) + " " + p.error);
    }
    {
        const auto p = solve({{"a = 2"}, {"x^2 + y^2 < 1", "current=3 a", "at_turns=10"}}, {{"unit", "1"}});
        check(p.solution && std::abs(p.solution->net - 60.0) < 1e-9, "a current with a slider and turns");
        const auto q = solve({{"x^2 + y^2 < 1", "current=1e3", "at_of=custom", "at_conductivity=5.8e7", "at_mu=2.5e0"}}, {{"unit", "1"}});
        check(q.solution && std::abs(q.solution->net - 1000.0) < 1e-9 && q.solution->problem.parts[0].material.mu == 2.5 && q.solution->problem.parts[0].material.conductivity == 5.8e7, "numbers such as 5.8e7 in a box");
        // Its own losses: J^2 / sigma, and the surface temperature. The copper is hot, so its resistance grows
        const auto h = solve({{"x^2 + y^2 < 1", "current=30"}}, {{"study", "2"}, {"unit", "2"}});
        const double t = h.solution->parts[0].mean, r = (1 + 0.00393 * (t - 20)) / (5.8e7 * 3.14159265358979e-6), rise = 900 * r / (10 * 2 * 3.14159265358979 * 0.001);
        check(std::fabs(t - 20 - rise) < 1e-3 * rise, "a hot wire has more resistance: " + std::to_string(t - 20) + ", expected " + std::to_string(rise));
        const auto z = solve({{"x^2 + y^2 < 9", "at_volts=0"}, {"x^2 + y^2 < 4", "at_of=plastic"}, {"x^2 + y^2 < 0.36", "at_volts=1"}}, {{"study", "1"}, {"unit", "2"}});
        const double line = 1 / (299792458.0 * 2 * std::sqrt(z.solution->energy * z.empty)), exact = 59.9585 * std::log(2 / 0.6) / std::sqrt(2.3);
        check(std::fabs(line - exact) < 1e-3 * exact, "impedance of a coaxial cable: " + std::to_string(line));
    }

    {
        // In time: a voltage that is a formula, and a hot wire that arrives to its last temperature
        const auto p = solve({{"T = 0.001"}, {"2 < x < 3 {|y| < 1}", "at_winding=1", "at_turns=100", "at_feed={mod(t,T)<T/4:8,0}", "at_ohms=2"}}, {{"round", "1"}, {"evolves", "1"}, {"span", "0.02"}, {"steps", "2000"}, {"detail", "0"}});
        check(p.movie && p.movie->finished && p.movie->times.size() == 2001 && p.movie->frames.size() == 251, "all the steps of a square voltage: " + p.error);
        if (p.movie && p.movie->finished) {
            double mean = 0;
            for (int i = 1901; i <= 2000; i++) mean += p.movie->amperes[0][i] / 100;
            const double r = 2 + p.movie->frames[0]->windings[0].resistance;
            check(std::fabs(mean - 2 / r) < 0.01 * 2 / r, "mean current of a square voltage: " + std::to_string(mean) + ", expected " + std::to_string(2 / r));
        }
        const auto h = solve({{"x^2 + y^2 < 1", "current=30"}}, {{"study", "2"}, {"unit", "2"}, {"evolves", "1"}, {"span", "2000"}});
        const auto end = solve({{"x^2 + y^2 < 1", "current=30"}}, {{"study", "2"}, {"unit", "2"}});
        const double rise = end.solution->parts[0].mean - 20;
        check(h.movie && h.movie->finished && std::fabs(h.movie->frames.back()->parts[0].mean - 20 - rise) < 0.01 * rise, "a hot wire in time arrives to the steady temperature: " + h.error);
        const auto many = solve({{"x^2 + y^2 < 1", "current=30"}}, {{"evolves", "1"}, {"frequency", "1e6"}, {"span", "10"}});
        check(!many.error.empty(), "too many turns are not calculated");
    }

    // What a file keeps
    Graph g;
    g.add("a = 2"); g.add("y = a x");
    g.analyze();
    g.expressions[0].playing = true;
    g.notes = "First line\nSecond line";
    g.view = "1,2,3,4";
    std::istringstream in(text(g));
    Graph h;
    check(h.read(in) && h.notes == g.notes && h.view == g.view && h.expressions[0].playing && h.expressions[1].text == g.expressions[1].text, "notes, view and movement");
    check(text(g, Graph::Still).find("a = 2") == std::string::npos, "the value of a slider that moves is not a change");
    g.expressions[0].playing = false;
    check(text(g, Graph::Still).find("2") != std::string::npos && text(g, Graph::Lines).find("= 2") == std::string::npos, "Lines does not have the values of the sliders");
    for (const char* bad : {"", "Another thing", "OpenGLGrapher 9\n2D\n", "OpenGLGrapher 3\n", "OpenGLGrapher 3\n# only notes"}) {
        std::istringstream wrong(bad);
        Graph k;
        k.add("y = x");
        check(!k.read(wrong) && k.expressions.size() == 1, std::string("not a file: ") + bad);
    }
    std::istringstream windows("OpenGLGrapher 3\r\n# Notes\r\n2D view=0,0,1,1\r\ncolor=1 : y = x\r\n");
    check(h.read(windows) && h.notes == "Notes" && h.view == "0,0,1,1" && h.expressions[0].text == "y = x", "ends of line of Windows");

    std::cout << passed << "/" << passed + failed << " passed, " << files << " examples in " << topics.size() << " topics" << std::endl;
    return failed != 0;
}
