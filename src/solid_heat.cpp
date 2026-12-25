// Heat in the parts in 3D, when it does not change any more. Each brick has one temperature, and the heat that enters through its six faces
// is the one that leaves. The heat goes between parts that touch, and the air takes it from the surfaces
#include "solid.h"
#include "solid_matrix.h"

#include <algorithm>
#include <array>
#include <cmath>

using glm::dvec3;

void heatSolid(SolidSolution& s) {
    const int c[] = {s.size[0] - 1, s.size[1] - 1, s.size[2] - 1}, along[] = {1, c[0], c[0] * c[1]}, cells = c[0] * c[1] * c[2];
    const double unit = s.problem.unit;
    const FemProblem f = problemOf(s.request, FemProblem::Heat);
    const std::vector<BuildPart>& parts = s.request.parts;
    std::vector<double> h[3];
    for (int d = 0; d < 3; d++) for (int i = 0; i < c[d]; i++) h[d].push_back((s.lines[d][i + 1] - s.lines[d][i]) * unit);
    const auto each = [&](const auto& work) { for (int k = 0; k < c[2]; k++) for (int j = 0; j < c[1]; j++) for (int i = 0; i < c[0]; i++) work(i + along[1] * j + along[2] * k, std::array<int, 3>{i, j, k}); };
    // A round part is made of the bricks that are mostly inside of it, and all its heat is in them
    std::vector<short> own(cells, -1);
    std::vector<double> volume(parts.size(), 0), induced(parts.size(), 0), watts(parts.size(), 0);
    each([&](int q, const std::array<int, 3>& i) {
        const int p = s.part[q];
        if (p < 0 || s.filled[q] < 0.5f) return;
        own[q] = (short)p;
        const double v = h[0][i[0]] * h[1][i[1]] * h[2][i[2]];
        volume[p] += v;
        if (!s.heat.empty()) induced[p] += s.heat[q] * v;
    });
    s.watts = s.cooled = 0;
    for (size_t p = 0; p < parts.size(); p++) {
        watts[p] = f.parts[p].watts + s.parts[p].lost + s.parts[p].core;
        if (volume[p] <= 0 && s.warning.empty()) s.warning = "A part is thinner than the bricks, so its heat is not seen. Use Fine";
    }

    SolidMatrix m;
    m.n = cells;
    for (int d = 0; d < 3; d++) { m.stride[d] = along[d]; m.side[d].assign(cells, 0); }
    m.diagonal.assign(cells, 0);
    std::vector<double> right(cells, 0), x(cells, 0);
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
    std::vector<double> loses(cells, 0);         // W/K to the air
    each([&](int q, const std::array<int, 3>& i) {
        if (own[q] < 0) { m.diagonal[q] = 1; return; }
        const double k = f.parts[own[q]].material.heat, v = h[0][i[0]] * h[1][i[1]] * h[2][i[2]];
        const double before = induced[own[q]], lost = before > 0 ? s.parts[own[q]].lost : 0;
        right[q] += (watts[own[q]] - lost) * v / volume[own[q]] + (before > 0 ? lost * s.heat[q] * v / before : 0);
        for (int d = 0; d < 3; d++) for (const int way : {-1, 1}) {
            const double area = h[(d + 1) % 3][i[(d + 1) % 3]] * h[(d + 2) % 3][i[(d + 2) % 3]], half = h[d][i[d]] / 2;
            const bool ends = i[d] + way < 0 || i[d] + way >= c[d];
            const int next = q + way * along[d];
            if (ends || own[next] < 0) loses[q] += area * real(q, i, d) / (1 / f.exchange + half / k);
            else if (way > 0) m.side[d][q] = area / (half / k + h[d][i[d] + 1] / 2 / f.parts[own[next]].material.heat);
        }
    });
    // The unknown is the difference with the air. The ones with a fixed temperature are known
    const std::vector<double> full[3] = {m.side[0], m.side[1], m.side[2]};
    each([&](int q, const std::array<int, 3>&) {
        if (own[q] < 0) return;
        m.diagonal[q] += loses[q];
        for (int d = 0; d < 3; d++) if (const double g = full[d][q]; g > 0) {
            const int next = q + along[d];
            m.diagonal[q] += g; m.diagonal[next] += g;
            if (fixed(q) || fixed(next)) {
                m.side[d][q] = 0;
                if (!fixed(next)) right[next] += g * (f.parts[own[q]].temperature - f.air);
                if (!fixed(q)) right[q] += g * (f.parts[own[next]].temperature - f.air);
            }
        }
    });
    for (int q = 0; q < cells; q++) if (own[q] >= 0 && fixed(q)) { m.diagonal[q] = 1; right[q] = x[q] = f.parts[own[q]].temperature - f.air; }
    m.prepare();
    s.steps += m.gradients(right, x, 1e-8);

    s.degrees.assign(cells, NAN);
    s.coldest = 1e300; s.hottest = -1e300;
    for (SolidSolution::Part& p : s.parts) { p.coldest = 1e300; p.hottest = -1e300; p.warm = 0; }
    each([&](int q, const std::array<int, 3>& i) {
        if (own[q] < 0) return;
        SolidSolution::Part& p = s.parts[own[q]];
        const double t = f.air + x[q];
        s.degrees[q] = (float)t;
        p.coldest = std::min(p.coldest, t); p.hottest = std::max(p.hottest, t);
        p.warm += t * h[0][i[0]] * h[1][i[1]] * h[2][i[2]] / volume[own[q]];
        s.cooled += loses[q] * x[q];
    });
    for (size_t p = 0; p < s.parts.size(); p++) {
        if (volume[p] <= 0) { s.parts[p].coldest = s.parts[p].hottest = s.parts[p].warm = f.air; continue; }
        s.watts += watts[p];
        s.coldest = std::min(s.coldest, s.parts[p].coldest); s.hottest = std::max(s.hottest, s.parts[p].hottest);
    }
    if (!(s.hottest >= s.coldest)) s.coldest = s.hottest = f.air;
}

SolidSolution solveSolidHeat(const MaterialRequest& request, int bricks, std::vector<double>& degrees) {
    SolidSolution s;
    for (int k = 0; k < 12; k++) {
        s = solveSolid(request, bricks, degrees);
        if (!s.error.empty()) return s;
        heatSolid(s);
        // The metals have more resistance when they are hot
        bool changes = false;
        std::vector<double> next(request.parts.size(), 20);
        for (size_t p = 0; p < next.size(); p++) {
            const double a = s.problem.parts[p].material.warmer;
            if (!(a > 0) || !(s.parts[p].lost > 0)) continue;
            next[p] = s.parts[p].warm;
            const double before = degrees.empty() ? 20 : degrees[p];
            if (1 + a * (next[p] - 20) > 20) { s.error = "It becomes hotter without end: the resistance grows faster than the cooling"; return s; }
            changes = changes || std::fabs((1 + a * (next[p] - 20)) / std::max(1 + a * (before - 20), 0.05) - 1) > 2e-3;
        }
        degrees = next;
        if (!changes) return s;
    }
    s.warning = "The temperature did not settle";
    return s;
}
