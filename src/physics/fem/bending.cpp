// The pieces of the list as solids that bend, with the heat and the fields that push them. See bend.h
#include "physics/fem/materials.h"
#include "physics/fem/fem_parts.h"

#include <cstdio>

using namespace fem;

static double amount(const MaterialPiece& p, const char* name, double usual) { const auto it = p.amounts.find(name); return it == p.amounts.end() || !std::isfinite(it->second) ? usual : it->second; }

BendProblem bendingOf(const MaterialRequest& request) {
    const MaterialOptions& o = request.options;
    BendProblem p;
    p.shape = o.round ? BendProblem::Round : o.thick ? BendProblem::Thick : BendProblem::Thin;
    p.unit = o.unit == 0 ? 1 : o.unit == 1 ? 0.01 : 0.001;
    p.depth = o.length > 0 ? o.length * p.unit : 1;
    p.falls = {0, -o.falls};
    p.large = o.large; p.damping = o.damped;
    if (o.moves()) p.floor = o.floor * p.unit;
    for (const MaterialPiece& piece : request.pieces) {
        const NamedMaterial& named = findMaterial(piece.material);
        BendPart q;
        q.solid = !named.flows;
        q.material = named.solid;
        q.material.young = std::max(amount(piece, "young", q.material.young / 1e9), 1e-9) * 1e9;
        q.material.poisson = std::clamp(amount(piece, "poisson", q.material.poisson), -0.95, 0.4999);
        q.material.density = std::max(amount(piece, "density", q.solid ? q.material.density : named.density), 0.0);
        q.material.expands = amount(piece, "expands", q.material.expands * 1e6) * 1e-6;
        q.material.strength = amount(piece, "strength", q.material.strength / 1e6) * 1e6;
        if (const double fill = amount(piece, "fill", 1); fill < 1) { q.material.young *= fill; q.material.density *= fill; }      // wires, and air between them
        if (q.solid) {
            if (piece.amounts.count("holdx")) q.stays[0] = amount(piece, "holdx", 0) * p.unit;
            if (piece.amounts.count("holdy")) q.stays[1] = amount(piece, "holdy", 0) * p.unit;
            q.force = {amount(piece, "pullx", 0), amount(piece, "pully", 0)};
        }
        q.pressure = amount(piece, "press", 0);
        const auto formula = [&](const char* name) -> std::function<double(double)> {
            const auto it = piece.formulas.find(name);
            if (it == piece.formulas.end() || !o.moves()) return nullptr;
            return [tape = it->second](double t) { const double* in[] = {&t}; double re = 0, im = 0; return tape->run(in, 1, &re, tape->complex() ? &im : nullptr) && std::isfinite(re) ? re : 0; };
        };
        q.forceX = formula("pullx"); q.forceY = formula("pully"); q.pressureAt = formula("press");
        p.parts.push_back(q);
    }
    return p;
}

// The temperatures of these triangles, with the currents that heat them. Hot copper has more resistance
static std::shared_ptr<FemSolution> warmed(const MaterialRequest& request, const std::shared_ptr<const Mesh>& mesh) {
    FemProblem heat = problemOf(request, FemProblem::Heat), currents = problemOf(request, FemProblem::Magnetic);
    const FemProblem cold = currents;
    if (std::none_of(currents.parts.begin(), currents.parts.end(), [](const FemPart& p) { return p.amperes != 0 || p.winding >= 0; })) return solveFem(heat, mesh);
    std::vector<double> given;
    for (const FemPart& p : heat.parts) given.push_back(p.watts);
    std::shared_ptr<FemSolution> s;
    for (int k = 0; k < 25; k++) {
        const auto field = solveFem(currents, mesh);
        if (!field->error.empty()) return field;
        for (size_t i = 0; i < given.size(); i++) heat.parts[i].watts = given[i] + field->parts[i].lost;
        s = solveFem(heat, mesh);
        if (!s->error.empty()) return s;
        bool changes = false;
        for (size_t i = 0; i < cold.parts.size(); i++) if (const double a = cold.parts[i].material.warmer; a > 0 && !mesh->empty[i] && field->parts[i].lost > 0) {
            const double before = currents.parts[i].material.conductivity, more = 1 + a * (s->parts[i].mean - 20);
            if (more > 20) { s->error = "It becomes hotter without end: the resistance grows faster than the cooling"; return s; }
            currents.parts[i].material.conductivity = cold.parts[i].material.conductivity / std::max(more, 0.05);
            changes = changes || std::fabs(before / currents.parts[i].material.conductivity - 1) > 1e-4;
        }
        if (!changes) break;
    }
    return s;
}

// The air is as a very soft solid, that is harder where its triangles are small
std::shared_ptr<Mesh> followed(const BendSolution& s) {
    auto out = std::make_shared<Mesh>(*s.mesh);
    const Mesh& m = *s.mesh;
    const size_t count = m.points.size();
    std::vector<char> firm(count, 0);
    std::vector<double> where[2] = {std::vector<double>(count, 0), std::vector<double>(count, 0)};
    for (size_t t = 0; t < m.triangles.size(); t++) if (s.smooth[t * 6] >= 0) for (const int v : m.triangles[t].v) firm[v] = 1;
    for (size_t v = 0; v < count; v++) if (firm[v]) for (int c = 0; c < 2; c++) where[c][v] = s.moved[v][c] / s.problem.unit;
    for (const auto& r : m.rim) for (const int v : {r.a, r.b, r.middle}) firm[v] = 1;
    parallelFor(2, [&](int c) {
        std::vector<char> known = firm;
        if (!c) for (const int v : m.axis) known[v] = 1;
        std::vector<int> number(count, -1);
        int n = 0;
        for (const auto& t : m.triangles) for (const int v : t.v) if (!known[v] && number[v] < 0) number[v] = n++;
        if (!n) return;
        std::vector<std::pair<int, int>> places;
        for (size_t t = 0; t < m.triangles.size(); t++) if (s.smooth[t * 6] < 0) for (const int a : m.triangles[t].v) for (const int b : m.triangles[t].v) if (number[a] >= 0 && number[b] >= 0 && a >= b) places.push_back({number[a], number[b]});
        Symmetric<double> k;
        k.pattern(n, places);
        std::vector<double> right(n, 0);
        for (size_t t = 0; t < m.triangles.size(); t++) if (s.smooth[t * 6] < 0) {
            const int* v = m.triangles[t].v;
            dvec2 p[6];
            for (int i = 0; i < 6; i++) p[i] = m.points[v[i]];
            double a[6][6] = {}, area = 0;
            for (int q = 0; q < 7; q++) { const Spot g = spot(p, QUAD[q][0], QUAD[q][1], QUAD[q][2]); area += g.w; for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) a[i][j] += g.w * glm::dot(g.g[i], g.g[j]); }
            for (int i = 0; i < 6; i++) if (number[v[i]] >= 0) for (int j = 0; j < 6; j++) {
                if (number[v[j]] < 0) right[number[v[i]]] -= a[i][j] / area * where[c][v[j]];
                else if (v[i] >= v[j]) k.add(k.position(number[v[i]], number[v[j]]), a[i][j] / area);
            }
        }
        if (!k.factor()) return;
        const std::vector<double> x = k.solve(right);
        for (size_t v = 0; v < count; v++) if (number[v] >= 0) where[c][v] = x[number[v]];
    });
    for (size_t v = 0; v < count; v++) out->points[v] += dvec2(where[0][v], where[1][v]);
    for (const auto& t : out->triangles) {
        dvec2 p[6];
        for (int i = 0; i < 6; i++) p[i] = out->points[t.v[i]];
        for (const auto& q : NODES) {
            double n[6], d[6][2];
            shapes(q[0], q[1], n, d);
            dvec2 a(0), b(0);
            for (int i = 0; i < 6; i++) { a += p[i] * d[i][0]; b += p[i] * d[i][1]; }
            const dvec2 e = m.points[t.v[0]] - m.points[t.v[2]], f = m.points[t.v[1]] - m.points[t.v[2]];
            if ((a.x * b.y - a.y * b.x) * (e.x * f.y - e.y * f.x) <= 0) return nullptr;       // something was pressed until nothing was left
        }
    }
    return out;
}

void solveBending(const MaterialRequest& request, const MeshRequest& shape, const std::function<void(MaterialPicture)>& send) {
    MaterialPicture picture;
    picture.request = request;
    const MaterialOptions& o = request.options;
    const auto fail = [&](const std::string& error) { picture.error = error; picture.finished = true; send(picture); };
    const auto show = [&](std::shared_ptr<const BendSolution> s, bool finished) { picture.bent = s; picture.error = s->error; picture.finished = finished; if (s->error.empty()) picture.solution = s->seen(0); send(picture); };
    Mesher mesher(shape);
    if (!mesher.error().empty()) return fail(mesher.error());
    const bool magnetic = o.pushes == MaterialOptions::MagneticField, blows = o.pushes == MaterialOptions::Wind, field = o.pushes != MaterialOptions::Nothing && !blows;
    const FemProblem push = problemOf(request, magnetic ? FemProblem::Magnetic : FemProblem::Electric);
    BendProblem problem = bendingOf(request);
    static const double errors[] = {0.04, 0.01, 0.0025};
    static const int most[] = {3000, 10000, 35000}, moving[] = {1200, 3000, 8000};
    const int limit = o.moves() ? moving[o.detail] : most[o.detail];
    std::shared_ptr<FemSolution> last;
    std::shared_ptr<Breeze> breeze;
    const dvec2 wind = o.strength * dvec2(std::cos(o.angle), std::sin(o.angle));
    const auto blow = [&](const Mesh& mesh, const std::vector<dvec2>& moved, std::vector<dvec2>& push) {
        breeze = breezeOf(problem, mesh, moved, wind, o.wet, o.detail, breeze.get());
        if (breeze->error.empty()) breeze->on(problem, mesh, moved, push, breeze->parts);
        picture.breeze = breeze;
        return breeze->error;
    };
    if (field) {
        FemProblem first = push;
        if (o.moves() && magnetic) {             // the strongest currents, without the ones that are induced
            first.frequency = 0;
            for (FemWinding& w : first.windings) if (!w.open && !(w.ohms > 0)) w.ohms = 1e-9;
        }
        last = solveFem(first, mesher, errors[o.detail], limit / 2);
        if (!last->error.empty()) return fail(last->error);
    }
    // What depends on the triangles
    const auto fill = [&](BendProblem& p, std::shared_ptr<const Mesh> mesh) -> std::string {
        if (field) {
            FemProblem f = last->problem;        // with the currents of its windings
            if (!f.windings.empty()) f = push, f.frequency = last->problem.frequency;
            last = solveFem(f, mesh, last.get());
            if (!last->error.empty()) return last->error;
            p.push = pushOf(*last);
        }
        if (blows && wind != dvec2(0)) {
            // The air is the same one with all the meshes
            if (!breeze) { if (const std::string wrong = blow(*mesh, {}, p.push); !wrong.empty()) return wrong; }
            else { auto same = std::make_shared<Breeze>(*breeze); same->on(p, *mesh, {}, p.push, same->parts); picture.breeze = breeze = same; }
        }
        if (o.warm) {
            const auto heat = warmed(request, mesh);
            if (!heat->error.empty()) return heat->error;
            picture.magnetic = heat;
            p.warmer.assign(mesh->points.size(), 0);
            for (const auto& t : mesh->triangles) if (t.region >= 0) for (const int v : t.v) p.warmer[v] = heat->value[v].real() - o.celsius;
        }
        return "";
    };
    const int ways = o.vibrates ? 6 : 0;
    auto s = solveBend(problem, mesher, errors[o.detail], limit, ways, fill, [&](std::shared_ptr<BendSolution> part) { if (!o.moves()) show(part, false); });
    if (!s->error.empty()) return show(s, true);
    problem = s->problem;
    if (!o.moves()) {
        // The field changes with the shape, and the shape with the field
        if (field && o.large) for (int k = 0; k < 40; k++) {
            const auto mesh = followed(*s);
            if (!mesh) { s = std::make_shared<BendSolution>(*s); s->warning = "The pieces touch. The field pulls more than what they can hold"; break; }
            const auto f = solveFem(push, mesh, last.get());
            if (!f->error.empty()) return fail(f->error);
            last = f;
            problem.push = pushOf(*f);
            const auto next = solveBend(problem, s->mesh, ways);
            if (!next->error.empty()) return show(next, true);
            next->wrong = s->wrong; next->error2 = s->error2;
            double change = 0;
            for (size_t v = 0; v < next->moved.size(); v++) change = std::max(change, glm::length(next->moved[v] - s->moved[v]));
            s = next;
            if (change < 1e-5 * std::max(s->farthest, 1e-300)) break;
            show(s, false);
            if (k == 39) s->warning = "The shape and the field did not settle";
        }
        // The air too. The new forces and the ones of before are mixed, because water is as heavy as what it pushes
        if (blows && o.large && wind != dvec2(0)) {
            double before = 1e300, mix = 1;
            for (int k = 0; k < 25; k++) {
                std::vector<dvec2> push;
                if (const std::string wrong = blow(*s->mesh, s->moved, push); !wrong.empty()) return fail(wrong);
                for (size_t v = 0; v < push.size(); v++) problem.push[v] += mix * (push[v] - problem.push[v]);
                const auto next = solveBend(problem, s->mesh, ways);
                if (!next->error.empty()) return show(next, true);
                next->wrong = s->wrong; next->error2 = s->error2;
                double change = 0;
                for (size_t v = 0; v < next->moved.size(); v++) change = std::max(change, glm::length(next->moved[v] - s->moved[v]));
                s = next;
                if (change < 0.004 * mix * std::max(s->farthest, 1e-300)) break;
                if (change > 0.7 * before) mix = std::max(0.6 * mix, 0.25);
                before = change;
                show(s, false);
                if (k == 24 && s->warning.empty()) s->warning = change < 0.02 * s->farthest ? "" : "The shape and the wind did not settle. A real one would move all the time, as a flag";
            }
        }
        show(s, true);
        return;
    }
    // In time. First how long
    double span = o.lapse;
    if (!(span > 0)) {
        const auto way = solveBend([&] { BendProblem q = problem; q.push.clear(); q.warmer.clear(); q.falls = dvec2(0); q.large = false; for (BendPart& p : q.parts) { p.force = dvec2(0); p.pressure = p.warmer = 0; } return q; }(), s->mesh, 1);
        const double hertz = way->modes.empty() ? 0 : way->modes[0].hertz;
        span = std::max(hertz > 0 ? 8 / hertz : 1, field && magnetic && o.hertz > 0 ? 5 / o.hertz : 0);
        const dvec2 g = problem.falls;
        if (s->loose > 0 && g != dvec2(0)) span = std::max(span, 2.5 * std::sqrt(2 * s->mesh->radius * problem.unit / glm::length(g)));
    }
    double steps = std::array<double, 3>{300, 600, 1500}[o.detail];
    const auto pushes = std::make_shared<std::vector<std::vector<glm::vec2>>>();
    if (field && magnetic) {
        const double turns = o.hertz * span;
        steps = std::max(steps, turns * std::array<double, 3>{40, 60, 120}[o.detail]);
        if (steps > 20000) return fail("There are too many turns in this time. Use a shorter one");
        FemMovie movie;
        std::shared_ptr<const FemMovie> all;
        moveFem(push, s->mesh, span, (int)std::clamp(steps / 2, 100.0, 4000.0), (int)std::clamp(turns * 24, 100.0, 1000.0), {}, [&](const FemMovie& m) { if (m.finished) all = std::make_shared<FemMovie>(m); });
        if (!all || !all->error.empty()) return fail(all ? all->error : "The field was not found");
        for (size_t k = 0; k < all->frames.size(); k++) {
            const auto now = all->at((int)k);
            now->problem.frequency = 0;
            const auto f = pushOf(*now);
            pushes->emplace_back(f.begin(), f.end());
        }
        picture.movie = all;
        problem.push.assign(s->mesh->points.size(), dvec2(0));
        problem.pushAt = [pushes, span](double t, std::vector<dvec2>& f) {
            const double at = std::clamp(t / span, 0.0, 1.0) * (pushes->size() - 1);
            const size_t k = std::min((size_t)at, pushes->size() - 2);
            const float part = (float)(at - k);
            for (size_t v = 0; v < f.size(); v++) f[v] = dvec2((*pushes)[k][v] * (1 - part) + (*pushes)[k + 1][v] * part);
        };
    }
    if (o.parts >= 1) steps = std::round(o.parts);
    if (steps > 20000) return fail("There are too many steps");
    picture.solution = s->seen(0);
    moveBend(problem, s->mesh, span, (int)steps, 250, [&](const BendMovie& m) {
        auto movie = std::make_shared<BendMovie>(m);
        picture.bending = movie; picture.error = m.frames.empty() ? m.error : ""; picture.finished = m.finished;
        send(picture);
    });
}
