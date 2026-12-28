// The study of the air of the parts: from their shapes to the bricks of flow.h, and back to what is drawn. See docs/FLOW.md
#include "physics/air/flow.h"
#include "physics/solid/solid.h"

#include <algorithm>
#include <cmath>

using glm::dvec3;

namespace {
struct Airy {
    MaterialRequest request;
    FemProblem problem;
    std::vector<double> lost;                    // watts of the currents of each part
    std::vector<double> speed;                   // of each fan, or 0
    std::vector<double> begins;
    dvec3 wind{0};
    double unit = 1;

    explicit Airy(const MaterialRequest& r) : request(r) {
        request.options.round = false;
        problem = problemOf(request, FemProblem::Air);
        unit = problem.unit;
        const MaterialOptions& o = request.options;
        wind = dvec3(std::cos(o.angle), std::sin(o.angle), 0) * o.strength;
        for (double& v : {std::ref(wind.x), std::ref(wind.y)}) if (std::fabs(v) < 1e-9 * std::fabs(o.strength)) v = 0;
        for (size_t i = 0; i < request.parts.size(); i++) {
            const auto& a = request.pieces[i].amounts;
            const auto it = a.find("speed");
            const int kind = request.parts[i].kind;
            speed.push_back(it != a.end() && std::isfinite(it->second) && (kind == BuildPart::Block || kind == BuildPart::Cylinder) ? it->second : 0);
        }
        lost.assign(request.parts.size(), 0);
    }
    double amount(size_t i, const char* name, double usual) const { const auto& a = request.pieces[i].amounts; const auto it = a.find(name); return it != a.end() && std::isfinite(it->second) ? it->second : usual; }
    // The air whose age is counted: the one inside of the rooms
    std::vector<char> inside() const {
        std::vector<char> in;
        const auto& r = request.parts;
        if (std::none_of(r.begin(), r.end(), [](const BuildPart& p) { return p.kind == BuildPart::Room; })) return in;
        for (size_t k = 0; k + 1 < lines[2].size(); k++) for (size_t j = 0; j + 1 < lines[1].size(); j++) for (size_t i = 0; i + 1 < lines[0].size(); i++) {
            const dvec3 p = dvec3(lines[0][i] + lines[0][i + 1], lines[1][j] + lines[1][j + 1], lines[2][k] + lines[2][k + 1]) / 2.0;
            in.push_back(std::any_of(r.begin(), r.end(), [&](const BuildPart& q) { return q.kind == BuildPart::Room && q.indoors(p); }));
        }
        return in;
    }
    int axis(const BuildPart& p) const { return p.kind == BuildPart::Cylinder ? p.axis : p.width <= p.height && p.width <= p.depth ? 0 : p.height <= p.depth ? 1 : 2; }

    std::vector<double> lines[3];
    FlowProblem make(int bricks, int gaps);
    std::shared_ptr<SolidSolution> picture(FlowSolver& solver, const FlowProblem& f, bool rooms = true) const;
};
}

FlowProblem Airy::make(int bricks, int gaps) {
    const auto& parts = request.parts;
    FlowProblem f;
    std::vector<double> faces[3];
    dvec3 low(1e300), high(-1e300);
    for (size_t i = 0; i < parts.size(); i++) {
        parts[i].planes(faces);
        if (speed[i] != 0) faces[axis(parts[i])].push_back(parts[i].at[axis(parts[i])]);
        dvec3 a, b;
        parts[i].bounds(a, b);
        low = glm::min(low, a); high = glm::max(high, b);
    }
    double span = 0;
    for (int k = 0; k < 3; k++) {
        std::sort(faces[k].begin(), faces[k].end());
        std::vector<double> once;
        for (const double x : faces[k]) if (once.empty() || x - once.back() > 1e-6 * (faces[k].back() - faces[k].front())) once.push_back(x);
        faces[k] = once;
        span = std::max(span, high[k] - low[k]);
    }
    // How many bricks each space needs: some of them between two fins, and across a round body
    std::vector<int> least[3];
    for (int k = 0; k < 3; k++) {
        least[k].assign(faces[k].size(), 1);
        for (const BuildPart& p : parts) {
            dvec3 a, b;
            p.bounds(a, b);
            for (size_t i = 0; i + 1 < faces[k].size(); i++) {
                const double l = faces[k][i + 1] - faces[k][i], x = (faces[k][i] + faces[k][i + 1]) / 2;
                if (x < a[k] || x > b[k]) continue;
                if (p.kind == BuildPart::Sink && k != 1 && k != p.axis) { dvec3 q = p.at; q.y = b.y - 0.25 * (b.y - a.y); q[k] = x; if (!p.inside(q)) least[k][i] = std::max(least[k][i], gaps); }
                if (p.kind == BuildPart::Cylinder && k != p.axis) least[k][i] = std::max(least[k][i], (int)std::ceil((gaps + 2) * l / (b[k] - a[k]) - 1e-6));
            }
        }
    }
    double extent[] = {high.x - low.x, high.y - low.y, high.z - low.z};
    std::sort(extent, extent + 3);
    const double around = 1.3 * std::max(extent[1], 0.3 * span);
    // A house is on the ground: there is no air under it, and no heat goes there
    bool ground = false;
    for (const BuildPart& p : parts) if (dvec3 a, b; p.kind == BuildPart::Room) { p.bounds(a, b); ground = ground || a.y < low.y + 1e-6 * span; }
    const auto margin = [&](int k, bool up) {
        const double w = wind[k] * (up ? 1 : -1);
        if (k == 1 && !up && ground) return 0.0;
        if (wind != dvec3(0)) return w > 0.2 * glm::length(wind) ? 2.2 * around : around;
        return k == 1 && up ? 1.8 * around : around;
    };
    const auto grid = [&](double step) {
        double all = 1;
        for (int k = 0; k < 3; k++) {
            const auto& x = faces[k];
            const double mine = step * std::sqrt((x.back() - x.front()) / span);         // a long side has longer steps
            std::vector<double> edge(x.size(), 0.5 * mine);
            for (size_t i = 0; i < x.size(); i++) for (const size_t s : {i, i - 1}) if (s + 1 < x.size()) edge[i] = std::min(edge[i], std::max((x[s + 1] - x[s]) / least[k][s], mine / 8));
            lines[k] = gridOf(x, std::vector<double>(x.size(), 0), edge, least[k], mine, span, margin(k, false), margin(k, true));
            all *= lines[k].size() - 1.0;
        }
        return all;
    };
    double few = span / 400, many = span;
    for (int k = 0; k < 24; k++) { const double step = std::sqrt(few * many); (grid(step) > bricks ? few : many) = step; }
    grid(many);

    int c[3];
    for (int k = 0; k < 3; k++) { c[k] = (int)lines[k].size() - 1; for (const double x : lines[k]) f.lines[k].push_back(x * unit); }
    const int cells = c[0] * c[1] * c[2];
    const auto middle = [&](int i, int j, int k) { return dvec3(lines[0][i] + lines[0][i + 1], lines[1][j] + lines[1][j + 1], lines[2][k] + lines[2][k + 1]) / 2.0; };
    std::vector<short> own(cells, -1);           // also the ones that are made of air
    f.begins.assign(cells, NAN);
    parallelFor(c[2], [&](int k) { for (int j = 0; j < c[1]; j++) for (int i = 0; i < c[0]; i++) {
        const dvec3 p = middle(i, j, k);
        const int q = i + c[0] * (j + c[1] * k);
        for (size_t n = parts.size(); n-- > 0;) if (parts[n].inside(p)) { own[q] = (short)n; break; }
        for (size_t n = parts.size(); n-- > 0;) if (std::isfinite(begins[n]) && (own[q] == (short)n || (parts[n].kind == BuildPart::Room && parts[n].indoors(p)))) { f.begins[q] = (float)begins[n]; break; }
    } });
    std::vector<char> airy;
    for (size_t n = 0; n < parts.size(); n++) {
        const FemPart& q = problem.parts[n];
        airy.push_back(speed[n] != 0 || parts[n].material == "air");
        FlowProblem::Body b;
        b.conduction = q.material.heat; b.capacity = q.material.capacity; b.watts = q.watts + lost[n]; b.fixed = q.fixed; b.temperature = q.temperature;
        b.emits = std::clamp(amount(n, "emissivity", findMaterial(parts[n].material).emits), 0.0, 1.0);
        b.takes = std::clamp(amount(n, "absorbs", findMaterial(parts[n].material).takes), 0.0, 1.0); b.clear = findMaterial(parts[n].material).clear;
        f.bodies.push_back(b);
    }
    f.body.assign(cells, -1); f.heat.assign(cells, 0);
    std::vector<double> volume(parts.size(), 0);
    const auto sized = [&](int q) { const int i = q % c[0], j = q / c[0] % c[1], k = q / c[0] / c[1]; return (f.lines[0][i + 1] - f.lines[0][i]) * (f.lines[1][j + 1] - f.lines[1][j]) * (f.lines[2][k + 1] - f.lines[2][k]); };
    for (int q = 0; q < cells; q++) if (own[q] >= 0) { if (airy[own[q]]) volume[own[q]] += sized(q); else f.body[q] = own[q]; }
    for (int q = 0; q < cells; q++) if (own[q] >= 0 && airy[own[q]]) f.heat[q] = (float)(f.bodies[own[q]].watts / volume[own[q]]);
    const int along[] = {1, c[0], c[0] * c[1]};
    for (size_t n = 0; n < parts.size(); n++) if (speed[n] != 0) {
        const int a = axis(parts[n]);
        int at = 1;
        for (int i = 1; i < c[a]; i++) if (std::fabs(lines[a][i] - parts[n].at[a]) < std::fabs(lines[a][at] - parts[n].at[a])) at = i;
        for (int q = 0; q < cells; q++) if (q / along[a] % c[a] == at && f.body[q] < 0) {
            dvec3 p = middle(q % c[0], q / c[0] % c[1], q / c[0] / c[1]);
            p[a] = parts[n].at[a];
            if (parts[n].inside(p)) f.fans.push_back({a, q, speed[n], std::max(amount(n, "pressure", 0), 0.0), (int)n});
        }
    }
    f.sun = request.options.light;
    f.wind = wind; f.air = problem.air; f.gravity = {0, -9.81, 0};
    f.density = 1.204 * 293.15 / std::max(f.air + 273.15, 50.0);
    f.viscosity = 1.516e-5 * std::pow(std::max(f.air + 273.15, 50.0) / 293.15, 1.75); f.conduction = 0.0257 * std::pow(std::max(f.air + 273.15, 50.0) / 293.15, 0.85); f.capacity = 1006 * f.density;
    f.model = request.options.airModel();
    if (wind != dvec3(0)) for (int k = 0; k < 3; k++) for (const int up : {0, 1}) {
        const double enters = wind[k] * (up ? -1 : 1);
        f.side[k][up] = enters > 0 ? FlowProblem::Wind : enters < 0 ? FlowProblem::Open : FlowProblem::Mirror;
    }
    if (ground) f.side[1][0] = FlowProblem::Mirror;
    return f;
}

// The velocity goes to the sides of the bricks, as the fields of the other studies. At the faces of the parts it is zero
std::shared_ptr<SolidSolution> Airy::picture(FlowSolver& solver, const FlowProblem& f, bool rooms) const {
    solver.results();
    const FlowState& v = solver.s;
    auto s = std::make_shared<SolidSolution>();
    s->air = true; for (const BuildPart& p : request.parts) if (p.kind == BuildPart::Room) s->rooms.push_back(p); s->request = request; s->problem = problem; s->error = v.error; s->rounds = v.rounds; s->steps = v.steps;
    const int c[] = {v.c[0], v.c[1], v.c[2]};
    for (int k = 0; k < 3; k++) { s->lines[k] = lines[k]; s->size[k] = c[k] + 1; }
    const size_t cells = (size_t)c[0] * c[1] * c[2];
    const int along[] = {1, c[0], c[0] * c[1]};
    s->part.resize(cells); s->degrees.resize(cells); s->pressure.resize(cells);
    if (!v.age.empty()) s->age.resize(cells, NAN);
    s->lowest = 1e300; s->coldest = 1e300; s->hottest = -1e300;
    double most = -1e300;
    for (int k = 0, q = 0; k < c[2]; k++) for (int j = 0; j < c[1]; j++) for (int i = 0; i < c[0]; i++, q++) {
        const int a = v.at(i, j, k);
        s->part[q] = f.body[q]; s->degrees[q] = (float)v.t[a]; s->pressure[q] = f.body[q] < 0 ? (float)v.p[a] : NAN;
        s->coldest = std::min(s->coldest, v.t[a]); s->hottest = std::max(s->hottest, v.t[a]);
        if (!v.age.empty() && f.body[q] < 0 && v.age[a] < 1e6) { s->age[q] = (float)v.age[a]; s->oldest = std::max(s->oldest, v.age[a]); }
        if (f.body[q] < 0) { s->lowest = std::min(s->lowest, v.p[a]); most = std::max(most, v.p[a]); }
    }
    s->pushes = most;
    if (s->coldest > s->hottest) s->coldest = s->hottest = f.air;
    const auto solid = [&](int i, int j, int k) { return f.body[std::clamp(i, 0, c[0] - 1) + c[0] * (std::clamp(j, 0, c[1] - 1) + c[1] * std::clamp(k, 0, c[2] - 1))] >= 0; };
    for (int d = 0; d < 3; d++) {
        const int e = (d + 1) % 3, g = (d + 2) % 3;
        const int size[] = {c[0] + (d != 0), c[1] + (d != 1), c[2] + (d != 2)};
        const size_t step[] = {1, (size_t)s->size[0], (size_t)s->size[0] * s->size[1]};
        s->h[d].assign((size_t)s->size[0] * s->size[1] * s->size[2], 0);
        s->mu[d].assign(cells, 1);
        parallelFor(size[2], [&](int k) { for (int j = 0; j < size[1]; j++) for (int i = 0; i < size[0]; i++) {
            const int at[] = {i, j, k};
            double sum = 0, all = 0;
            for (int n = 0; n < 4; n++) {
                int p[] = {i, j, k};
                p[e] -= n & 1; p[g] -= n >> 1;
                if (solid(p[0], p[1], p[2])) { sum = 0; break; }
                for (const int x : {e, g}) p[x] = std::clamp(p[x], 0, c[x] - 1);
                const auto wide = [&](int x) { const int near = std::clamp(at[x] - (x == e ? !(n & 1) : !(n >> 1)), 0, c[x] - 1); return lines[x][near + 1] - lines[x][near]; };     // the nearer one counts more
                const double w = wide(e) * wide(g);
                const int a = v.at(p[0], p[1], p[2]);
                sum += w * (v.u[d][a] + v.u[d][a + v.stride[d]]) / 2; all += w;
            }
            s->h[d][i * step[0] + j * step[1] + k * step[2]] = (float)(all > 0 ? sum / all : 0);
        } });
    }
    s->highest = v.fastest;
    s->parts.resize(request.parts.size());
    std::vector<double> volume(request.parts.size(), 0);
    const auto sized = [&](int i, int j, int k) { return (f.lines[0][i + 1] - f.lines[0][i]) * (f.lines[1][j + 1] - f.lines[1][j]) * (f.lines[2][k + 1] - f.lines[2][k]); };
    for (auto& p : s->parts) { p.coldest = 1e300; p.hottest = -1e300; }
    for (int k = 0, q = 0; k < c[2]; k++) for (int j = 0; j < c[1]; j++) for (int i = 0; i < c[0]; i++, q++) if (const int b = f.body[q]; b >= 0) {
        auto& p = s->parts[b];
        p.volume += sized(i, j, k); p.coldest = std::min(p.coldest, (double)s->degrees[q]); p.hottest = std::max(p.hottest, (double)s->degrees[q]);
    }
    dvec3 heavy(0);
    for (size_t n = 0; n < s->parts.size(); n++) {
        SolidSolution::Part& p = s->parts[n];
        const FlowState::Body& b = v.bodies[n];
        p.warm = b.warm; p.force = b.push + b.drag; p.gives = b.gives; p.radiates = b.radiates; p.sun = b.sun; s->sun += b.sun; p.lost = lost[n];
        if (n < v.fans.size() && speed[n] != 0) { p.blows = v.fans[n].flow; p.pressure = v.fans[n].pressure; }
        s->watts += f.bodies[n].watts; s->cooled += b.gives + b.radiates; s->radiates += b.radiates;
        s->force += p.force; s->torque += b.torque;
        if (p.volume > 0) {
            const auto it = request.pieces[n].amounts.find("density");
            const double kg = p.volume * (it != request.pieces[n].amounts.end() && std::isfinite(it->second) ? it->second : findMaterial(request.parts[n].material).density);
            dvec3 low, high;
            request.parts[n].bounds(low, high);
            s->partsLow = s->mass > 0 ? glm::min(s->partsLow, low) : low; s->partsHigh = s->mass > 0 ? glm::max(s->partsHigh, high) : high;
            s->mass += kg; heavy += kg * request.parts[n].center();
        }
    }
    s->balance = s->mass > 0 ? heavy / s->mass : dvec3(0);
    // The air inside of each room, and the one that enters in it
    if (rooms) for (size_t n = 0; n < request.parts.size(); n++) if (const BuildPart& r = request.parts[n]; r.kind == BuildPart::Room) {
        SolidSolution::Part& p = s->parts[n];
        const auto in = [&](int i, int j, int k) { return i >= 0 && j >= 0 && k >= 0 && i < c[0] && j < c[1] && k < c[2] && r.indoors({(lines[0][i] + lines[0][i + 1]) / 2, (lines[1][j] + lines[1][j + 1]) / 2, (lines[2][k] + lines[2][k + 1]) / 2}); };
        double sum = 0, moves = 0, ages = 0, low = 1e300, high = -1e300;
        for (int k = 0, q = 0; k < c[2]; k++) for (int j = 0; j < c[1]; j++) for (int i = 0; i < c[0]; i++, q++) {
            if (f.body[q] >= 0 || !in(i, j, k)) continue;
            const double w = sized(i, j, k);
            const int a = v.at(i, j, k), at[] = {i, j, k};
            double v2 = 0;
            for (int d = 0; d < 3; d++) {
                v2 += std::pow((v.u[d][a] + v.u[d][a + v.stride[d]]) / 2, 2);
                const double area = w / (f.lines[d][at[d] + 1] - f.lines[d][at[d]]);
                for (const int way : {-1, 1}) { int o[] = {i, j, k}; o[d] += way; if (!in(o[0], o[1], o[2])) p.breathes += std::max(-way * v.u[d][way > 0 ? a + v.stride[d] : a], 0.0) * area; }
            }
            p.room += w; sum += w * v.t[a]; moves += w * std::sqrt(v2); if (!v.age.empty()) ages += w * v.age[a];
            low = std::min(low, v.t[a]); high = std::max(high, v.t[a]);
        }
        if (p.room > 0) { p.indoors = sum / p.room; p.breeze = moves / p.room; p.age = ages / p.room; p.coldest = low; p.hottest = high; }
    }
    return s;
}

FlowProblem airProblem(const MaterialRequest& request, int bricks, int gaps) {
    Airy a(request);
    for (size_t i = 0; i < request.parts.size(); i++) a.begins.push_back(NAN);
    return a.make(bricks, gaps);
}

void solveSolidAir(const MaterialRequest& request, const std::function<void(SolidPicture)>& send) {
    using Clock = std::chrono::steady_clock;
    const MaterialOptions& o = request.options;
    SolidPicture picture;
    const auto fail = [&](const std::string& why) { auto s = std::make_shared<SolidSolution>(); s->request = request; s->error = picture.error = why; s->finished = true; picture.solution = s; send(picture); };
    Airy a(request);
    if (request.parts.empty()) return fail("There are no parts");
    for (size_t i = 0; i < request.parts.size(); i++) a.begins.push_back(a.problem.parts[i].start);
    // The heat of the currents
    const FemProblem magnetic = problemOf(request, FemProblem::Magnetic);
    if (std::any_of(request.pieces.begin(), request.pieces.end(), [](const MaterialPiece& p) { return p.amounts.count("feed") || (p.amounts.count("current") && p.amounts.at("current") != 0); })) {
        const SolidSolution field = solveSolid(request, 40000);
        if (field.error.empty()) for (size_t i = 0; i < a.lost.size(); i++) a.lost[i] = field.parts[i].lost + field.parts[i].core;
    }
    const int detail = std::clamp(o.detail, 0, 2);
    const bool moves = o.moves();
    static const int bricks[] = {45000, 130000, 350000};
    const double tolerance = 2e-4;
    if (moves) {
        const FlowProblem f = a.make(std::array<int, 3>{18000, 40000, 90000}[detail], 3);
        FlowSolver solver(f);
        const int steps = o.parts >= 1 ? (int)std::lround(o.parts) : std::array<int, 3>{100, 200, 400}[detail], frames = std::min(steps, 60);
        const auto movie = std::make_shared<SolidMovie>();
        movie->seconds = o.lapse; movie->steps = steps;
        const auto base = a.picture(solver, f);
        base->finished = true;
        movie->base = base;
        movie->cells.resize(base->part.size());
        for (size_t i = 0; i < movie->cells.size(); i++) movie->cells[i] = (int)i;
        const auto keep = [&](const SolidSolution& s) {
            const auto frame = std::make_shared<SolidFrame>();
            frame->time = solver.s.time;
            for (int d = 0; d < 3; d++) frame->h[d] = s.h[d];
            frame->degrees = s.degrees; frame->pressure = s.pressure; frame->parts = s.parts;
            frame->coldest = s.coldest; frame->hottest = s.hottest; frame->watts = s.watts; frame->cooled = s.cooled; frame->highest = s.highest; frame->lowest = s.lowest; frame->pushes = s.pushes;
            movie->frames.push_back(frame);
        };
        keep(*base);
        movie->times.push_back(0);
        auto last = Clock::now();
        for (int k = 1, kept = 0; k <= steps && solver.s.error.empty(); k++) {
            solver.advance(o.lapse / steps);
            Background::spend(1000);
            movie->times.push_back(solver.s.time);
            if ((long long)k * frames / steps > kept) { kept++; keep(*a.picture(solver, f)); }
            if (k == steps) movie->finished = true;
            if (k == steps || std::chrono::duration<double>(Clock::now() - last).count() > 1.5) {
                last = Clock::now();
                picture.movie = std::make_shared<SolidMovie>(*movie);
                picture.solution = picture.movie->at((int)picture.movie->frames.size() - 1);
                send(picture);
            }
        }
        if (!solver.s.error.empty()) fail(solver.s.error);
        return;
    }
    // First with large bricks, and then the small ones start from that result
    std::shared_ptr<SolidSolution> before;
    std::unique_ptr<FlowSolver> solver;
    FlowProblem f;
    for (const int pass : {0, 1}) {
        FlowProblem next = a.make(pass ? bricks[detail] : 12000, pass ? 4 : 2);
        auto fresh = std::make_unique<FlowSolver>(next);
        if (solver) fresh->start(solver->s, f);
        solver = std::move(fresh); f = std::move(next);
        auto last = Clock::now();
        const int most = pass ? 350 : 500;
        // It ends when the air is still, or when the temperature and the force have been the same for a while
        double hot = 0, force = 0;
        int same = 0;
        const auto settled = [&] {
            if (solver->still(tolerance)) return true;
            if (solver->s.rounds % 15 || solver->s.rounds < 30) return false;
            solver->results();
            double h = 0;
            dvec3 all(0);
            for (const double t : solver->s.t) h = std::max(h, std::fabs(t - f.air));
            for (const auto& b : solver->s.bodies) all += b.push + b.drag;
            const double limit = pass ? 1.5e-3 : 5e-3, now = glm::length(all);
            same = std::fabs(h - hot) <= limit * h && std::fabs(now - force) <= limit * now && solver->s.moved < 3e-3 && solver->s.leak < 2e-3 ? same + 1 : 0;
            hot = h; force = now;
            return same >= 2;
        };
        bool done = false;
        while (solver->s.rounds < most && solver->s.error.empty() && !done) {
            solver->round();
            done = solver->s.rounds >= 8 && settled();
            Background::spend(1000);
            if (std::chrono::duration<double>(Clock::now() - last).count() < (pass ? 3 : 1)) continue;
            picture.solution = a.picture(*solver, f);
            send(picture);
            last = Clock::now();
        }
        if (const auto in = a.inside(); pass && !in.empty() && solver->s.error.empty()) solver->ages(in);
        const auto s = a.picture(*solver, f);
        if (!s->error.empty()) return fail(s->error);
        if (!done && !solver->still(20 * tolerance)) s->warning = "The air does not become still: it keeps swirling, and this is one moment of it. Its mean values are near";
        if (pass) {
            s->finished = true;
            const double rise = std::max(before->hottest - f.air, f.air - before->coldest);
            // Of a house, the mean of its air. The hottest brick is over a heater, and it moves
            double here = 0, last = 0;
            for (size_t i = 0; i < s->parts.size(); i++) if (s->parts[i].room > 0) { here = std::max(here, std::fabs(s->parts[i].indoors - f.air)); last = std::max(last, std::fabs(before->parts[i].indoors - f.air)); }
            if (last > 0.05) s->change = std::fabs(here / last - 1);
            else if ((before->watts != 0 || before->sun != 0) && rise > 1e-6) s->change = std::fabs(std::max(s->hottest - f.air, f.air - s->coldest) / rise - 1);
            else if (glm::length(before->force) > 0) s->change = std::fabs(glm::length(s->force) / glm::length(before->force) - 1);
        }
        before = s;
        picture.solution = s;
        send(picture);
    }
}
