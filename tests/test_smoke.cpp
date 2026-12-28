// The films of a gas: how they are saved, how a calculation stops and continues, and the walls that the pieces of a graph make
//   tests_smoke [group], or tests_smoke file.graph [sizes | look] to calculate it, or only to know how long it takes, or the largest values of what is saved
//   tests_smoke file.film [all] for its numbers: temperatures, forces, and how many times the force goes up and down each second
#include "physics/air/gas_room.h"
#include "document/graph.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <random>
#include <sstream>
#include <thread>

using glm::dvec3;
static int passed = 0, total = 0;
static void check(const std::string& name, double value, double expected, double tolerance) {
    total++;
    const bool good = std::fabs(value - expected) <= tolerance * std::max(std::fabs(expected), 1e-300);
    passed += good;
    std::printf("%s%s: %.8g, expected %.8g\n", good ? "" : "FAILED: ", name.c_str(), value, expected);
    std::fflush(stdout);
}
static double seconds() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static MaterialRequest request(const std::string& options, const std::vector<std::string>& lines) {
    Graph g;
    std::string all = "OpenGLGrapher 3\nMaterials study=5 " + options + "\n";
    for (const auto& l : lines) all += l + "\n";
    std::istringstream text(all);
    if (!g.read(text)) std::printf("The graph could not be read\n");
    g.materials = true;
    g.analyze();
    for (const Expression& e : g.expressions) if (!e.error.empty()) std::printf("%s: %s\n", e.text.c_str(), e.error.c_str());
    return g.pieces();
}

static void codec() {
    std::mt19937 random(3);
    const int width = 96, all = width * 70;
    for (int kind = 0; kind < 5; kind++) {
        std::vector<unsigned char> v(all), back(all);
        for (int i = 0; i < all; i++) {
            const double x = i % width / 20.0, y = i / width / 20.0;
            v[i] = (unsigned char)(kind == 0 ? 0 : kind == 1 ? 128 + 100 * std::sin(x) * std::cos(y) : kind == 2 ? random() : kind == 3 ? (random() % 50 ? 0 : 255) : 128 + 100 * std::sin(x * y) + random() % 3);
        }
        const auto small = squeeze(v, width);
        const bool good = expand(small.data(), small.size(), width, back) && back == v;
        static const char* const names[] = {"zeros", "a soft wave", "noise", "points", "a wave with some noise"};
        check(std::string("Without a loss, ") + names[kind], good, 1, 0);
        std::printf("   %.3f of its size\n", (double)small.size() / all);
        // A file that is damaged does not break the program
        bool safe = true;
        for (int t = 0; t < 200; t++) {
            auto bad = small;
            if (bad.empty()) break;
            bad[random() % bad.size()] ^= 1 << random() % 8;
            expand(bad.data(), t % 2 ? bad.size() : random() % bad.size(), width, back);
        }
        check("   A damaged one is not a problem", safe, 1, 0);
    }
}

static bool same(const GasFrame& a, const GasFrame& b) {
    bool good = a.time == b.time && !std::memcmp(a.high, b.high, sizeof a.high) && a.force == b.force && a.heat.size() == b.heat.size() && (a.heat.empty() || !std::memcmp(a.heat.data(), b.heat.data(), a.heat.size() * sizeof(GasHeat)));
    for (int c = 0; c < GAS_CHANNELS; c++) good = good && a.part[c] == b.part[c];
    return good;
}
static std::shared_ptr<GasFilm> filmOf(const MaterialRequest& r, const char* name) {
    GasFilmInfo info = roomOf(r, false).info;
    info.key = gasKey(r); info.name = name; info.graph = "OpenGLGrapher 3\n# two lines";
    std::string error;
    films::remove(films::pathOf(info.key, name));
    auto film = GasFilm::create(films::pathOf(info.key, name), info, error);
    if (!film) std::printf("FAILED: %s\n", error.c_str());
    return film;
}
static const char* const SMALL = "unit=0 arrives=3 detail=0 steps=24 span=0.2 sticky=30 x0=-1 x1=3 y0=-1 y1=1";

static void filmWith(const char* piece) {
    const MaterialRequest r = request(SMALL, {piece});
    GasRoom room = roomOf(r, true);
    auto f = filmOf(r, "Test film");
    if (!f) return;
    GasSolver solver(room.problem);
    std::vector<GasFrame> frames;
    for (int k = 0; k <= 5; k++) {
        while (solver.status().time < k * 0.004) solver.step(k * 0.004);
        frames.push_back(frameOf(solver, room.problem));
        solver.meanHeat(frames.back().heat);
        f->add(frames.back());
    }
    const std::string path = f->path;
    bool good = f->count() == 6;
    for (int k = 0; k < 6 && good; k++) good = same(*f->read(k), frames[k]);
    check("The pictures are the same after they are saved", good, 1, 0);
    // What is seen is almost what was calculated
    const auto v = solver.channel(SpeedX);
    double most = 0, wrong = 0;
    for (size_t n = 0; n < v.size(); n++) if (room.problem.body.empty() || room.problem.body[n] < 0) { most = std::max(most, (double)std::fabs(v[n])); wrong = std::max(wrong, std::fabs(frames[5].value(SpeedX, n) - v[n])); }
    check("Its largest error, part of the largest speed", wrong / most, 0.004, 1);
    std::printf("   %.0f KB each one, of %.0f KB\n", f->bytes() / 6 / 1024, frames[5].bytes() / 1024.0);
    f = nullptr;
    f = GasFilm::open(path);
    good = f && f->count() == 6 && f->info.key == gasKey(r) && f->info.name == "Test film" && f->info.graph == "OpenGLGrapher 3\n# two lines";
    for (int k = 0; k < 6 && good; k++) good = same(*f->read(k), frames[k]);
    check("Also after the file is closed and opened", good, 1, 0);
    check("It is found by its problem", films::find(gasKey(r)) == path, 1, 0);
    if (!f) return;
    f->cut(0.0085);
    check("After it is cut, its pictures", f->count(), 3, 0);
    f->add(frames[3]);
    good = f->count() == 4 && same(*f->read(3), frames[3]);
    check("   and it goes on from there", good, 1, 0);
    f = nullptr;
    // The program closed in the middle of a picture
    { std::error_code e; const auto size = std::filesystem::file_size(std::filesystem::u8path(path), e); std::filesystem::resize_file(std::filesystem::u8path(path), size - 1000, e); }
    f = GasFilm::open(path);
    check("A file without its end has the pictures that are whole", f ? f->count() : 0, 3, 0);
    if (f) { f->add(frames[3]); check("   and it can go on", f->count() == 4 && same(*f->read(3), frames[3]), 1, 0); }
    f = nullptr;
    { std::ofstream bad(std::filesystem::u8path(path), std::ios::binary); bad << "Something else"; }
    check("Another file is not a film", GasFilm::open(path) == nullptr, 1, 0);
    films::remove(path);
    check("It is removed", films::find(gasKey(r)).empty(), 1, 0);
}

static void film() {
    filmWith("color=1 at_of=steel : x^2 + y^2 < 0.1");
    std::printf("   With the temperature of the solid\n");
    filmWith("color=1 at_of=steel at_watts=500 : x^2 + y^2 < 0.1");
}

static void run() {
    // One without stops, and another one that is stopped and continued
    const MaterialRequest r = request(SMALL, {"color=1 at_of=steel : x^2 + y^2 < 0.1", "color=2 at_of=air at_hot=900 : (x-1)^2 + y^2 < 0.02"});
    const auto make = [r] { return std::move(roomOf(r, true).problem); };
    auto one = filmOf(r, "Test run");
    if (!one) return;
    GasRun a;
    double start = seconds();
    a.start(one, make);
    a.wait();
    const auto done = a.report();
    std::printf("   %ld steps in %.2f s, %.2f million bricks each second, %s\n", done.steps, seconds() - start, done.rate / 1e6, done.message.c_str());
    check("It finishes", done.state == GasRun::Finished && one->finished(), 1, 0);
    std::vector<std::shared_ptr<GasFrame>> frames;
    for (int k = 0; k < one->count(); k++) frames.push_back(one->read(k));
    a.forget();
    const std::string path = one->path;
    one = nullptr;
    films::remove(path);

    auto two = filmOf(r, "Test run");
    if (!two) return;
    int stops = 0;
    for (int turn = 0; turn < 50 && !two->finished(); turn++) {
        GasRun b;
        const int before = two->count();
        b.start(two, make);
        if (turn == 0) {
            while (b.report().state != GasRun::Running) std::this_thread::sleep_for(std::chrono::milliseconds(2));
            b.pause(true);
            while (b.report().state != GasRun::Paused) std::this_thread::sleep_for(std::chrono::milliseconds(2));
            const long steps = b.report().steps;
            std::this_thread::sleep_for(std::chrono::milliseconds(200));
            check("While it is paused nothing is calculated", (double)(b.report().steps - steps), 0, 0);
            b.pause(false);
        }
        while (b.busy() && two->count() < before + 6) std::this_thread::sleep_for(std::chrono::milliseconds(2));
        b.stop();
        start = seconds();
        b.wait();
        if (const double late = seconds() - start; turn < 2) { std::printf("   It stops after %.2f s\n", late); check("It stops soon", late < 1.5, 1, 0); }
        stops += b.report().state == GasRun::Stopped;
        const std::string where = two->path;
        two = nullptr;
        b.forget();
        two = GasFilm::open(where);               // as if the program was closed
        if (!two) break;
    }
    if (!two) { check("It opens again", 0, 1, 0); return; }
    check("It continued until the end", two->finished(), 1, 0);
    std::printf("   with %d stops\n", stops);
    bool good = two->count() == (int)frames.size();
    for (int k = 0; k < two->count() && good; k++) good = same(*two->read(k), *frames[k]);
    check("The film is exactly the same one", good, 1, 0);
    const std::string where = two->path;
    two = nullptr;
    films::remove(where);
}

// A shape that is written without z is the same along all the space, and it has the same space as in 2D
// How many times each second a force goes and returns
static double paceOf(double (*force)(double)) {
    std::vector<GasFilm::Moment> all(241);
    for (size_t k = 0; k < all.size(); k++) { all[k].time = 0.6 * k / 240; all[k].force = {{1, force(all[k].time), 0}}; }
    return GasFilm::pace(all, 0, {0, 1, 0});
}

static void slices() {
    check("pace of a wave", paceOf([](double t) { return 0.3 + 0.7 * std::sin(6.28318530718 * 9.2 * t); }), 9.2, 0.005);
    check("pace of a wave with small ones over it", paceOf([](double t) { return std::sin(6.28318530718 * 9.2 * t) + 0.2 * std::sin(400 * t); }), 9.2, 0.03);
    check("no pace without a wave", paceOf([](double) { return 0.4; }), 0, 0);
    check("no pace in one that only rises", paceOf([](double t) { return t; }), 0, 0);
    check("no pace in one without order", paceOf([](double t) { return std::sin(1e4 * t * t) + std::sin(700 * t * t * t); }), 0, 0);
    check("no pace of another solid", GasFilm::pace(std::vector<GasFilm::Moment>(50), 2, {0, 1, 0}), 0, 0);
    for (const std::string shape : {"color=0 at_of=steel : x^2 + y^2 < 0.25", "color=0 at_of=steel : -1 < x < 0.5 {-0.4 < y < 0.7}", "color=0 at_of=steel : |x| < 0.5 {|y| < 0.3}"}) {
        const GasRoom flat = roomOf(request("unit=1 arrives=0.4 detail=0", {shape}), true), deep = roomOf(request("unit=1 arrives=0.4 detail=0 space=1", {shape}), true);
        for (int k = 0; k < 2; k++) { check("from", deep.low[k], flat.low[k], 0.06); check("to", deep.high[k], flat.high[k], 0.06); }
        const GasProblem &p = deep.problem, &q = flat.problem;
        const size_t layer = (size_t)p.c[0] * p.c[1];
        size_t first = 0, different = 0, whole = 0;
        for (size_t n = 0; n < p.body.size(); n++) { if (n < layer) first += p.body[n] >= 0; different += (p.body[n] >= 0) != (p.body[n % layer] >= 0); }
        for (const short b : q.body) whole += b >= 0;
        check("bricks that are not as the ones of the first layer", (double)different, 0, 0);
        check("size of its cut", first * p.step * p.step, whole * q.step * q.step, 0.08);
        check("layers", p.c[2] >= 12, 1, 0);
        check("the air goes on at both sides of z", p.side[2][0] == GasProblem::Slip && p.side[2][1] == GasProblem::Slip, 1, 0);
    }
    // One with z has an end
    const GasRoom ball = roomOf(request("unit=1 arrives=0.4 detail=0 space=1", {"color=0 at_of=steel : x^2 + y^2 + z^2 < 0.25"}), true);
    const size_t layer = (size_t)ball.problem.c[0] * ball.problem.c[1];
    size_t border = 0, all = 0;
    for (size_t n = 0; n < ball.problem.body.size(); n++) { all += ball.problem.body[n] >= 0; if (n < layer) border += ball.problem.body[n] >= 0; }
    check("a ball does not touch the border", (double)border, 0, 0);
    check("volume of the ball", all * std::pow(ball.problem.step / 0.01, 3), 3.14159265 / 6, 0.08);
    // Air that blows goes where its angle says, also in 3D
    const GasRoom blow = roomOf(request("unit=1 detail=0 space=1", {"color=0 at_of=air at_speed=2 at_angle=90 : |x| < 0.5 {|y| < 0.3}"}), true);
    check("sources", (double)blow.problem.sources.size(), 1, 0);
    if (!blow.problem.sources.empty()) { check("up", blow.problem.sources[0].speed.y, 2, 1e-12); check("not to the side", 1 + std::fabs(blow.problem.sources[0].speed.x), 1, 1e-12); }
    // A draft is another film, and the other ones keep their names
    const auto key = [](const char* options) { return gasKey(request(options, {"color=0 at_of=steel : x^2 + y^2 < 0.25"})); };
    check("a draft is another film", key("arrives=1") != key("arrives=1 draft=1"), 1, 0);
    check("what is seen does not change it", key("arrives=1") == key("arrives=1 scale=5 cut=2 look_volume=1 show=2"), 1, 0);
}

static void rooms() {
    {
        const GasRoom room = roomOf(request("unit=1 arrives=5 detail=1", {"color=1 at_of=steel : (x-3)^2/4 + (y+1)^2 < 1"}), true);
        check("The space is around the piece: it has its left side", room.low.x < 1 && room.high.x > 5 && room.low.y < -2 && room.high.y > 0, 1, 0);
        double area = 0;
        for (const unsigned char c : room.cover) area += c / 255.0;
        area *= room.problem.step * room.problem.step * 1e4;
        check("Area of an ellipse, in cm2, from how much of each brick is solid", area, 2 * 3.14159265, 0.004);
        size_t walls = 0;
        for (const int b : room.problem.body) walls += b >= 0;
        check("   and from the bricks", walls * room.problem.step * room.problem.step * 1e4, 2 * 3.14159265, 0.02);
        double around = 0;
        for (const auto& l : room.lines) for (size_t i = 0; i + 1 < l.points.size(); i += 2) around += glm::length(l.points[i] - l.points[i + 1]);
        check("   and its border", around, 9.688448, 0.002);
        check("Its Reynolds number", room.reynolds, 5 * 0.02 / 1.5055e-5, 0.005);
        check("Its sound is slower", room.slowed, 1, 0);
    }
    {
        const GasRoom room = roomOf(request("unit=0 space=1 detail=0", {"color=1 at_of=steel : x^2 + y^2 + z^2 < 1", "color=2 at_of=air at_hot=600 at_part=block at_w=1 at_h=1 at_depth=1 at_y=-3"}), true);
        double volume = 0;
        for (const unsigned char c : room.cover) volume += c / 255.0;
        check("Volume of a ball", volume * std::pow(room.problem.step, 3), 4.18879, 0.02);
        check("Its bricks", (double)room.problem.bricks(), 260000, 0.2);
        check("What is hot goes up", room.problem.gravity.y, -9.80665, 1e-3);
        std::printf("   %d x %d x %d, %s\n", room.problem.c[0], room.problem.c[1], room.problem.c[2], room.error.c_str());
    }
    // Its color is known at once, also when it is not one of the usual ones
    const auto red = request("unit=0", {"color=1 custom=16711680 at_of=air at_smoke=1 at_speed=1 : x^2 + y^2 < 1"});
    check("Smoke of any color", red.pieces.size() == 1 && red.pieces[0].color == glm::vec3(1, 0, 0), 1, 0);
    // The restrictions of a region mean the same as in its drawing
    const auto areaOf = [&](const std::string& region) {
        const GasRoom room = roomOf(request("unit=0 arrives=1 detail=0", {"at_of=steel : " + region}), true);
        double area = 0;
        for (const unsigned char c : room.cover) area += c / 255.0;
        return area * room.problem.step * room.problem.step;
    };
    check("Area where one restriction or the other one is true", areaOf("x^2 + y^2 < 4 {x < 0, |y| < 1}"), 10.1096, 0.01);
    check("   where both are", areaOf("x^2 + y^2 < 4 {x < 0}{|y| < 1}"), 3.82645, 0.01);
    check("   and under a function with pieces", areaOf("y < {x < 0: 1, x < 2: 3 - x}{y > 0}{x > -1}"), 5, 0.01);
    const auto error = [&](const char* options, const std::vector<std::string>& lines) { return roomOf(request(options, lines), false).error; };
    check("Without wind nothing happens, and it says so", !error("unit=0", {"at_of=steel : x^2 + y^2 < 1"}).empty(), 1, 0);
    check("A space without a size", !error("unit=0 arrives=1 x0=2 x1=1", {"at_of=steel : x^2 + y^2 < 1"}).empty(), 1, 0);
    check("A burst does not need a wind", error("unit=0", {"at_of=air at_burst=20 : x^2 + y^2 < 1"}).empty(), 1, 0);
    // The solids have a temperature only when something changes it
    const auto heats = [&](const char* options, const std::vector<std::string>& lines) { return roomOf(request(options, lines), false).info.heats; };
    const std::string ball = "at_of=steel : x^2 + y^2 < 1", hot = "at_of=steel at_watts=100 : x^2 + y^2 < 1";
    check("In a wind they do not change", heats("unit=0 arrives=3 detail=0", {ball}), 0, 0);
    check("   nor in an explosion", heats("unit=0 detail=0", {ball, "at_of=air at_burst=20 : (x-3)^2 + y^2 < 1"}), 0, 0);
    check("   nor when all of them are fixed", heats("unit=0 detail=0", {"at_of=steel at_hot=90 : x^2 + y^2 < 1"}), 0, 0);
    check("   but they do with watts", heats("unit=0 detail=0", {hot}), 1, 0);
    check("   next to something hot", heats("unit=0 detail=0", {ball, "at_of=air at_hot=500 : (x-3)^2 + y^2 < 1"}), 1, 0);
    check("   with the sun", heats("unit=0 arrives=1 sun=900 detail=0", {ball}), 1, 0);
    check("   and when they are warm at the beginning", heats("unit=0 detail=0", {"at_of=steel at_begins=80 : x^2 + y^2 < 1"}), 1, 0);
    check("Something with watts moves the air", error("unit=0 detail=0", {hot}).empty(), 1, 0);
    {
        const GasRoom slow = roomOf(request("unit=0 detail=0 hurry=1", {hot}), false), usual = roomOf(request("unit=0 detail=0", {hot}), true);
        check("How much faster can be written", slow.problem.faster, 1, 0);
        check("   and if not it is chosen", usual.problem.faster > 100, 1, 0);
        const GasRoom deep = roomOf(request("unit=0 detail=0 depth=4", {hot}), true);
        check("The watts are for all the depth", deep.problem.bodies[0].watts, 25, 1e-9);
        check("   or for each metre", usual.problem.bodies[0].watts, 100, 1e-9);
        const GasRoom fan = roomOf(request("unit=1 detail=0", {"at_part=cylinder at_of=plastic at_axis=x at_radius=3 at_length=1 at_speed=2 at_pressure=20 : Fan"}), true);
        check("A fan blows along its axis", fan.problem.sources.size() == 1 && fan.problem.sources[0].speed.x == 2 && fan.problem.sources[0].stops == 20, 1, 0);
        const GasRoom thin = roomOf(request("unit=1 detail=0 arrives=1", {"at_part=block at_of=steel at_w=10 at_h=0.01 at_depth=10 : Sheet"}), true);
        check("It says when a wall is thinner than a brick", thin.thin >= 0, 1, 0);
    }
    // The film is another one only when the result is another one
    const std::string base = gasKey(request(SMALL, {"color=1 at_of=steel : x^2 + y^2 < 0.1"}));
    check("The same film with another view", base == gasKey(request(std::string(SMALL) + " show=3 bright=2 pace=20", {"color=4 at_of=steel : x^2 + y^2 < 0.1"})), 1, 0);
    check("Another film with another size", base == gasKey(request(SMALL, {"color=1 at_of=steel : x^2 + y^2 < 0.11"})), 0, 0);
    check("   with watts", base == gasKey(request(SMALL, {"color=1 at_of=steel at_watts=5 : x^2 + y^2 < 0.1"})), 0, 0);
    check("   but not with a number that is not used", base == gasKey(request(std::string(SMALL) + " hurry=50", {"color=1 at_of=steel at_emissivity=0.3 : x^2 + y^2 < 0.1"})), 1, 0);
    check("   with another wind", base == gasKey(request("unit=0 arrives=3.1 detail=0 steps=24 span=0.2 sticky=30 x0=-1 x1=3 y0=-1 y1=1", {"color=1 at_of=steel : x^2 + y^2 < 0.1"})), 0, 0);
}

static void calculate(const std::string& path, const std::string& only) {
    Graph g;
    if (!g.load(path)) { std::printf("%s could not be read\n", path.c_str()); return; }
    g.materials = true;
    g.analyze();
    const MaterialRequest r = g.pieces();
    const GasRoom room = roomOf(r, false);
    const auto& p = room.problem;
    std::printf("%d x %d x %d bricks of %.3g m, %.0f steps expected, span %.3g s, sound %.4g (real %.4g), Reynolds %.3g %s\n", p.c[0], p.c[1], p.c[2], p.step, room.steps, room.info.span, room.info.sound, room.info.realSound, room.reynolds, room.error.c_str());
    for (const Expression& e : g.expressions) if (!e.error.empty()) std::printf("   %s: %s\n", e.text.c_str(), e.error.c_str());
    if (room.info.heats) std::printf("   the solids become warm %g times faster\n", room.info.faster);
    if (room.thin >= 0) std::printf("   the line %d is thinner than its bricks: %g m\n", room.thin, room.thickness);
    std::printf("   x %.4g to %.4g, y %.4g to %.4g, z %.4g to %.4g, %d solids, about %.0f s\n", room.low.x, room.high.x, room.low.y, room.high.y, room.low.z, room.high.z, (int)room.info.bodies.size(), room.seconds(p.c[2] > 1 ? 1.3e6 : 3e6));
    if (!room.error.empty() || only == "sizes") return;
    GasFilmInfo info = room.info;
    info.key = gasKey(r); info.name = std::filesystem::u8path(path).stem().u8string();
    std::ostringstream text;
    g.write(text);
    info.graph = text.str();
    std::string error, where = films::find(info.key);
    auto film = where.empty() ? GasFilm::create(films::pathOf(info.key, info.name), info, error) : GasFilm::open(where);
    if (!film) { std::printf("%s\n", error.c_str()); return; }
    if (only == "look") {
        std::printf("%8s", "time");
        for (const char* name : {"smoke", "smoke", "smoke", "warm", "vx", "vy", "vz", "press", "whirls", "edges"}) std::printf("%10s", name);
        for (int k = 0; k < film->count(); k += std::max(1, film->count() / 15)) if (const auto f = film->read(k)) {
            std::printf("\n%8.3g", film->time(k));
            for (int c = 0; c < GAS_CHANNELS; c++) std::printf("%10.3g", f->high[c]);
        }
        std::printf("\n");
        return;
    }
    GasRun run;
    run.start(film, [r] { return std::move(roomOf(r, true).problem); });
    const double start = seconds();
    double said = 0;
    while (run.busy()) {
        std::this_thread::sleep_for(std::chrono::milliseconds(50));
        if (seconds() - said < 5) continue;
        said = seconds();
        const auto n = run.report();
        std::printf("   %5.1f s: state %d, time %.4g, picture %d, %ld steps of %.3g, Mach %.3g, mass %+.2g, rate %.2f M, left %.0f s, retries %d, repaired %ld\n", seconds() - start, n.state, n.time, film->count(), n.steps, n.last, n.mach, n.mass - 1, n.rate / 1e6, n.left, n.retries, n.repaired);
        std::fflush(stdout);
    }
    const auto n = run.report();
    for (const auto& m : film->moments()) if (!m.heat.empty() && (int)std::lround(m.time / film->info.span * film->info.frames) % std::max(1, film->info.frames / 12) == 0) {
        std::printf("   %8.3g s:", m.time);
        if (const auto f = film->read((int)std::lround(m.time / film->info.span * film->info.frames))) {
            double low = 1e9, high = -1e9, fast = 0; size_t where = 0, top = 0;
            for (size_t n = 0; n < film->info.bricks(); n++) { const double t = f->value(Warm, n); if (t < low) { low = t; where = n; } if (t > high) { high = t; top = n; } fast = std::max(fast, std::hypot(f->value(SpeedX, n), f->value(SpeedY, n))); }
            const int c = film->info.c[0];
            std::printf(" all %.2f at %d %d, to %.2f at %d %d, %.3g m/s;", low + film->info.kelvin - 273.15, (int)where % c, (int)where / c, high + film->info.kelvin - 273.15, (int)top % c, (int)top / c, fast);
        }
        for (const GasHeat& h : m.heat) std::printf("  %.2f C (%.2f to %.2f) gives %.4g radiates %.4g sun %.4g;", h.warm - 273.15, h.coldest - 273.15, h.hottest - 273.15, h.gives, h.radiates, h.sun);
        std::printf("\n");
    }
    std::printf("%.1f s, state %d %s, %ld steps, %d pictures, %.1f MB, retries %d\n", seconds() - start, n.state, n.message.c_str(), n.steps, film->count(), film->bytes() / 1048576, n.retries);
}

static void numbers(const std::string& path, bool all_) {
    const auto film = GasFilm::open(path);
    if (!film) { std::printf("%s could not be read\n", path.c_str()); return; }
    const GasFilmInfo& info = film->info;
    std::printf("%s: %d x %d x %d bricks of %.3g mm, %.3g s, %d of %d pictures, Reynolds %.4g\n", info.name.c_str(), info.c[0], info.c[1], info.c[2], info.step * 1000, info.span, film->count(), info.frames + 1, info.speed * info.size / info.viscosity);
    const auto all = film->moments();
    if (all_) for (const auto& m : all) { std::printf("%10.4g", m.time); for (const auto& f : m.force) std::printf("  %10.4g %10.4g", f.x, f.y); for (const auto& h : m.heat) std::printf("  %8.2f", h.warm - 273.15); std::printf("\n"); }
    for (size_t b = 0; b < info.bodies.size(); b++) {
        std::printf("   line %d:", info.bodies[b]);
        if (b < all.back().heat.size()) { const GasHeat &h = all.back().heat[b], &q = all[all.size() * 9 / 10].heat[b]; std::printf(" %.1f C at the end (%.1f to %.1f), %.1f before the last tenth, gives %.4g W, radiates %.4g W;", h.warm - 273.15, h.coldest - 273.15, h.hottest - 273.15, q.warm - 273.15, h.gives, h.radiates); }
        if (b < all.back().force.size()) {
            // Only the second half, when the beginning is forgotten
            const size_t from = all.size() / 2;
            glm::dvec3 mean(0), low(1e300), high(-1e300);
            for (size_t k = from; k < all.size(); k++) { mean += all[k].force[b] / double(all.size() - from); low = glm::min(low, all[k].force[b]); high = glm::max(high, all[k].force[b]); }
            std::printf(" force %.4g %.4g %.4g N, up from %.4g to %.4g", mean.x, mean.y, mean.z, low.y, high.y);
            if (const double pace = GasFilm::pace(all, b, {0, 1, 0}); pace > 0) std::printf(", %.4g times each second", pace);
        }
        std::printf("\n");
    }
    for (const double part : {0.25, 0.5, 0.75, 1.0}) if (const auto f = film->read((int)std::lround(part * (film->count() - 1)))) {
        double low = 0, high = 0, fast = 0, less = 0, more = 0;
        for (size_t n = 0; n < info.bricks(); n++) { const double t = f->value(Warm, n), q = f->value(Press, n); low = std::min(low, t); high = std::max(high, t); less = std::min(less, q); more = std::max(more, q); fast = std::max(fast, std::hypot(f->value(SpeedX, n), f->value(SpeedY, n))); }
        std::printf("   %.4g s: air from %.1f to %.1f C, up to %.4g m/s, pressure from %.4g to %.4g Pa, Mach %.3g\n", f->time, low + info.kelvin - 273.15, high + info.kelvin - 273.15, fast, less, more, f->mach);
    }
}

int main(int count, char** words) {
    std::setvbuf(stdout, nullptr, _IONBF, 0);      // if it crashes, the last line is the one before
    const std::string only = count > 1 ? words[1] : "";
    if (only.size() > 5 && only.substr(only.size() - 5) == ".film") { numbers(only, count > 2); return 0; }
    if (only.size() > 6 && only.substr(only.size() - 6) == ".graph") { calculate(only, count > 2 ? words[2] : ""); Background::finish(); return 0; }
    if (!std::getenv("OPENGL_GRAPHER_FILMS")) {
        // Not between the films of the user
        static const std::string place = "OPENGL_GRAPHER_FILMS=" + (std::filesystem::temp_directory_path() / "opengl-grapher-tests").u8string();
#ifdef _WIN32
        _putenv(place.c_str());
#else
        putenv(const_cast<char*>(place.c_str()));
#endif
    }
    const std::pair<const char*, void (*)()> groups[] = {{"codec", codec}, {"film", film}, {"run", run}, {"rooms", rooms}, {"slices", slices}};
    for (const auto& [name, group] : groups) if (only.empty() || only == name) group();
    std::printf("%d of %d checks passed\n", passed, total);
    Background::finish();
    return passed == total ? 0 : 1;
}
