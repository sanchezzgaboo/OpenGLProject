// Heat in the parts in 3D. Each brick has one temperature, and the heat that enters through its six faces is the one that leaves, or the one that
// it keeps while its temperature changes. The heat goes between parts that touch, and the air takes it from the surfaces
#include "physics/solid/solid_heat.h"
#include "physics/solid/solid_solver.h"

#include <algorithm>
#include <array>
#include <cmath>

using glm::dvec3;

template <class Work> static void each(const int (&c)[3], const Work& work) { for (int k = 0; k < c[2]; k++) for (int j = 0; j < c[1]; j++) for (int i = 0; i < c[0]; i++) work(i + c[0] * (j + c[1] * k), std::array<int, 3>{i, j, k}); }

SolidHeat::SolidHeat(SolidSolution& s) : f(problemOf(s.request, FemProblem::Heat)) {
    const std::vector<BuildPart>& parts = s.request.parts;
    for (int d = 0; d < 3; d++) c[d] = s.size[d] - 1;
    const int along[] = {1, c[0], c[0] * c[1]}, cells = c[0] * c[1] * c[2];
    std::vector<double> h[3];
    for (int d = 0; d < 3; d++) for (int i = 0; i < c[d]; i++) h[d].push_back((s.lines[d][i + 1] - s.lines[d][i]) * s.problem.unit);
    // A round part is made of the bricks that are mostly inside of it, and all its heat is in them
    own.assign(cells, -1); size.assign(cells, 0);
    volume.assign(parts.size(), 0);
    each(c, [&](int q, const std::array<int, 3>& i) {
        const int p = s.part[q];
        if (p < 0 || s.filled[q] < 0.5f) return;
        own[q] = (short)p;
        volume[p] += size[q] = h[0][i[0]] * h[1][i[1]] * h[2][i[2]];
    });
    for (const double v : volume) if (v <= 0 && s.warning.empty()) s.warning = "A part is thinner than the bricks, so its heat is not seen. Use Fine";
    m.n = cells;
    for (int d = 0; d < 3; d++) { m.stride[d] = along[d]; m.side[d].assign(cells, 0); }
    m.diagonal.assign(cells, 0);
    joined.assign(cells, 0);
    const auto fixed = [&](int q) { return f.parts[own[q]].fixed; };
    // The faces of a round part are steps, which are longer than its real surface. Each one only counts as what it covers of it
    const auto real = [&](int q, const std::array<int, 3>& i, int d) {
        const BuildPart& p = parts[own[q]];
        const bool pot = p.kind == BuildPart::Core && p.shape == BuildPart::Pot;
        if (!pot && p.kind != BuildPart::Cylinder && !(p.kind == BuildPart::Coil && p.around != BuildPart::Square)) return 1.0;
        const int axis = pot ? 1 : p.axis;
        if (d == axis) return 1.0;
        dvec3 r;
        for (int k = 0; k < 3; k++) r[k] = (s.lines[k][i[k]] + s.lines[k][i[k] + 1]) / 2 - p.at[k];
        r[axis] = 0;
        const double l = glm::length(r);
        return l > 0 ? std::fabs(r[d]) / l : 1.0;
    };
    loses.assign(cells, 0);
    each(c, [&](int q, const std::array<int, 3>& i) {
        if (own[q] < 0) { m.diagonal[q] = 1; return; }
        const double k = f.parts[own[q]].material.heat;
        for (int d = 0; d < 3; d++) for (const int way : {-1, 1}) {
            const double area = h[(d + 1) % 3][i[(d + 1) % 3]] * h[(d + 2) % 3][i[(d + 2) % 3]], half = h[d][i[d]] / 2;
            const bool ends = i[d] + way < 0 || i[d] + way >= c[d];
            const int next = q + way * along[d];
            if (ends || own[next] < 0) loses[q] += area * real(q, i, d) / (1 / f.exchange + half / k);
            else if (way > 0) m.side[d][q] = area / std::max((fixed(q) ? 0 : half / k) + (fixed(next) ? 0 : h[d][i[d] + 1] / 2 / f.parts[own[next]].material.heat), 1e-9);      // one with a fixed temperature has it also in its faces
        }
    });
    // The unknown is the difference with the air. The ones with a fixed temperature are known
    const std::vector<double> full[3] = {m.side[0], m.side[1], m.side[2]};
    each(c, [&](int q, const std::array<int, 3>&) {
        if (own[q] < 0) return;
        m.diagonal[q] += loses[q];
        for (int d = 0; d < 3; d++) if (const double g = full[d][q]; g > 0) {
            const int next = q + along[d];
            m.diagonal[q] += g; m.diagonal[next] += g;
            if (fixed(q) || fixed(next)) {
                m.side[d][q] = 0;
                if (!fixed(next)) joined[next] += g * (f.parts[own[q]].temperature - f.air);
                if (!fixed(q)) joined[q] += g * (f.parts[own[next]].temperature - f.air);
            }
        }
    });
    for (int q = 0; q < cells; q++) if (own[q] >= 0 && fixed(q)) { m.diagonal[q] = 1; joined[q] = f.parts[own[q]].temperature - f.air; }
}

// The round part has another volume than its bricks, and it keeps the heat of the real one
void SolidHeat::keep(const SolidSolution& s, double slope) {
    kept.assign(m.n, 0);
    for (int q = 0; q < m.n; q++) if (const int p = own[q]; p >= 0 && !f.parts[p].fixed) {
        const double real = s.parts[p].volume > 0 && !s.request.parts[p].aligned() ? s.parts[p].volume / volume[p] : 1;
        kept[q] = f.parts[p].material.capacity * size[q] * real;
        m.diagonal[q] += slope * kept[q];
    }
}

std::vector<double> SolidHeat::sources(SolidSolution& s) const {
    const size_t parts = volume.size();
    std::vector<double> right = joined, induced(parts, 0), watts(parts, 0);
    if (!s.heat.empty()) for (int q = 0; q < m.n; q++) if (own[q] >= 0) induced[own[q]] += s.heat[q] * size[q];
    s.watts = 0;
    for (size_t p = 0; p < parts; p++) {
        watts[p] = f.parts[p].watts + s.parts[p].lost + s.parts[p].core;
        if (volume[p] > 0) s.watts += watts[p];
    }
    for (int q = 0; q < m.n; q++) if (const int p = own[q]; p >= 0 && !f.parts[p].fixed) {
        const double lost = induced[p] > 0 ? s.parts[p].lost : 0;
        right[q] += (watts[p] - lost) * size[q] / volume[p] + (induced[p] > 0 ? lost * s.heat[q] * size[q] / induced[p] : 0);
    }
    return right;
}

void SolidHeat::write(SolidSolution& s, const std::vector<double>& x) const {
    s.degrees.assign(m.n, NAN);
    s.coldest = 1e300; s.hottest = -1e300; s.cooled = 0;
    for (SolidSolution::Part& p : s.parts) { p.coldest = 1e300; p.hottest = -1e300; p.warm = 0; }
    for (int q = 0; q < m.n; q++) if (own[q] >= 0) {
        SolidSolution::Part& p = s.parts[own[q]];
        const double t = f.air + x[q];
        s.degrees[q] = (float)t;
        p.coldest = std::min(p.coldest, t); p.hottest = std::max(p.hottest, t);
        p.warm += t * size[q] / volume[own[q]];
        s.cooled += loses[q] * x[q];
    }
    for (size_t p = 0; p < s.parts.size(); p++) {
        if (volume[p] <= 0) { s.parts[p].coldest = s.parts[p].hottest = s.parts[p].warm = f.air; continue; }
        s.coldest = std::min(s.coldest, s.parts[p].coldest); s.hottest = std::max(s.hottest, s.parts[p].hottest);
    }
    if (!(s.hottest >= s.coldest)) s.coldest = s.hottest = f.air;
}

SolidSolution solveSolidHeat(const MaterialRequest& request, int bricks, std::vector<double>& degrees) {
    Solids all(request);
    all.warm(degrees);
    const bool heated = all.prepare(bricks);
    SolidSolution& s = all.s;
    if (heated) all.solve();
    if (!s.error.empty()) return std::move(s);
    SolidHeat heat(s);
    heat.m.prepare();
    std::vector<double> x(heat.m.n, 0);
    for (int k = 0; k < 12; k++) {
        s.steps += heat.m.gradients(heat.sources(s), x, 1e-8);
        heat.write(s, x);
        // The metals have more resistance when they are hot
        bool changes = false;
        std::vector<double> next(request.parts.size(), 20);
        for (size_t p = 0; p < next.size(); p++) {
            const double a = s.problem.parts[p].material.warmer;
            if (!(a > 0) || !(s.parts[p].lost > 0)) continue;
            next[p] = s.parts[p].warm;
            const double before = degrees.empty() ? 20 : degrees[p];
            if (1 + a * (next[p] - 20) > 20) { s.error = "It becomes hotter without end: the resistance grows faster than the cooling"; return std::move(s); }
            changes = changes || std::fabs((1 + a * (next[p] - 20)) / std::max(1 + a * (before - 20), 0.05) - 1) > 2e-3;
        }
        degrees = next;
        if (!changes || !heated) return std::move(s);
        all.rewarm(degrees);
    }
    s.warning = "The temperature did not settle";
    return std::move(s);
}
