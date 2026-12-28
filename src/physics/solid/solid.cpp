// The magnetic field of the parts in 3D: its grid, its equations and its drawing. See solid.h
#include "physics/solid/solid_solver.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <set>

using glm::dvec3;
using Complex = std::complex<double>;
static const double PI = 3.14159265358979323846, MU0 = 4e-7 * PI;

// ------------------------------------------------------------------ Grid

static std::vector<double> joined(std::vector<double> v) {
    std::sort(v.begin(), v.end());
    std::vector<double> out;
    const double all = v.back() - v.front();
    for (const double x : v) if (out.empty() || x - out.back() > 1e-4 * all) out.push_back(x);
    if (out.size() < 2) out.push_back(out[0] + 1);
    return out;
}

// From the faces of the parts: equal steps between two of them, and longer and longer ones outside. Near some faces the field changes in a short
// distance, and the steps start small there and grow. thin: for the space between two faces, where a current goes in a thin layer. edge: for each
// face, as the ones around a gap. 0: nothing special. least: steps between two faces, or 0
std::vector<double> gridOf(const std::vector<double>& faces, const std::vector<double>& thin, const std::vector<double>& edge, const std::vector<int>& least, double step, double span, double under, double over) {
    std::vector<double> in = {faces[0]};
    const auto start = [&](size_t face, double other) { const double v = edge[face] > 0 ? std::min(edge[face], step) : step; return other > 0 ? std::min(v, other) : v; };
    for (size_t i = 1; i < faces.size(); i++) {
        const double l = faces[i] - faces[i - 1], a = start(i - 1, thin[i - 1]), b = start(i, thin[i - 1]);
        if (std::min(a, b) < std::min(step, l / 2)) {
            // The number of steps until x is the integral of 1 / size, where the size grows with the distance to both faces
            const int many = 400;
            const double grow = thin[i - 1] > 0 ? 0.4 : 0.45;         // each step is 1.5 times the one before in a layer of current, and 1.57 at a gap
            std::vector<double> count(many + 1, 0);
            const double low = std::min(a, b), part = std::log1p(l / 2 / low);
            const auto place = [&](int k) { const double u = 2.0 * k / many; return u <= 1 ? low * std::expm1(part * u) : l - low * std::expm1(part * (2 - u)); };
            for (int k = 1; k <= many; k++) { const double x0 = place(k - 1), x1 = place(k), x = (x0 + x1) / 2; count[k] = count[k - 1] + (x1 - x0) / std::min({step, a + grow * x, b + grow * (l - x)}); }
            const int n = std::max({2, least[i - 1], (int)std::ceil(count[many] - 0.2)});
            for (int k = 1, at = 0; k < n; k++) {
                const double wanted = count[many] * k / n;
                while (count[at + 1] < wanted) at++;
                in.push_back(faces[i - 1] + place(at) + (place(at + 1) - place(at)) * (wanted - count[at]) / (count[at + 1] - count[at]));
            }
            in.push_back(faces[i]);
            continue;
        }
        const int n = std::max({l < 0.02 * span ? 1 : 2, least[i - 1], (int)std::ceil(l / step - 1e-6)});
        for (int k = 1; k <= n; k++) in.push_back(faces[i - 1] + l * k / n);
    }
    const auto away = [&](size_t face, double far) { std::vector<double> out; for (double d = start(face, 0), x = 0; x < far; d *= d < step ? 1.45 : 1.25) { x += d; out.push_back(x); } return out; };
    const std::vector<double> before = away(0, under), after = away(faces.size() - 1, over);
    std::vector<double> out;
    for (size_t i = before.size(); i-- > 0;) out.push_back(in.front() - before[i]);
    out.insert(out.end(), in.begin(), in.end());
    for (const double x : after) out.push_back(in.back() + x);
    return out;
}

// ------------------------------------------------------------------ Equations

Solids::Solids(const MaterialRequest& request) : parts(s.request.parts), problem(s.problem) {
    s.request = request;
    s.request.options.round = false;
    s.problem = problemOf(s.request, FemProblem::Magnetic);
    for (const FemPart& p : problem.parts) cold.push_back(p.material.conductivity);
    unit = problem.unit;
    fast = omega = 2 * PI * problem.frequency;
}

bool Solids::prepare(int bricks) {
    if (parts.empty()) { s.error = "There are no parts"; return false; }
    s.parts.resize(parts.size());
    std::vector<double> faces[3];
    for (const BuildPart& p : parts) p.planes(faces);
    span = 0;
    for (auto& f : faces) { f = joined(f); span = std::max(span, f.back() - f.front()); }
    double low = span / 400;
    high = span;
    // The currents of a metal go near its faces
    std::vector<double> thin[3];
    depth.assign(parts.size(), 0);
    for (size_t p = 0; p < parts.size(); p++) if (const FemPart& f = problem.parts[p]; fast > 0 && f.solid && parts[p].kind != BuildPart::Coil && f.material.conductivity > 0) {
        induces = s.parts[p].solid = true;
        depth[p] = std::sqrt(2 / (fast * MU0 * f.material.mu * cold[p])) / unit;
    }
    for (int k = 0; k < 3; k++) {
        thin[k].assign(faces[k].size(), 0);
        for (size_t p = 0; p < parts.size(); p++) if (depth[p] > 0 && (parts[p].aligned() || (parts[p].kind == BuildPart::Cylinder && parts[p].axis == k))) {
            dvec3 a, b;
            parts[p].bounds(a, b);
            for (size_t i = 0; i + 1 < faces[k].size(); i++) if (const double x = (faces[k][i] + faces[k][i + 1]) / 2; x > a[k] && x < b[k]) {
                const double here = std::max(depth[p] / 4, span / 4000);
                thin[k][i] = thin[k][i] > 0 ? std::min(thin[k][i], here) : here;
            }
        }
    }
    std::vector<double> edge[3];
    for (int k = 0; k < 3; k++) edge[k].assign(faces[k].size(), 0);
    for (const BuildPart& p : parts) {
        std::vector<double> sharp[3];
        p.edges(sharp);
        for (int k = 0; k < 3; k++) for (const double x : sharp[k]) {
            const size_t i = std::min_element(faces[k].begin(), faces[k].end(), [&](double a, double b) { return std::fabs(a - x) < std::fabs(b - x); }) - faces[k].begin();
            const double here = std::max(p.gap / 6, span / 5000);
            edge[k][i] = edge[k][i] > 0 ? std::min(edge[k][i], here) : here;
        }
    }
    // Inside of a wire the field is a ramp, and its square needs some bricks. It is what makes the leakage and the losses between the turns
    std::vector<int> least[3];
    for (int k = 0; k < 3; k++) least[k].assign(faces[k].size(), 0);
    for (size_t p = 0; p < parts.size(); p++) if (const BuildPart& b = parts[p]; b.kind == BuildPart::Coil && b.around != BuildPart::Ring && (problem.parts[p].fill > 0 || exact < 1e-6)) for (const int k : {b.first(), b.second()}) {
        const double inner = b.around == BuildPart::Round ? b.hole : k == b.first() ? b.width / 2 : b.depth / 2;
        for (size_t i = 0; i + 1 < faces[k].size(); i++) if (const double x = std::fabs((faces[k][i] + faces[k][i + 1]) / 2 - b.at[k]); x > inner && x < inner + b.thick)
            least[k][i] = std::max(least[k][i], (int)std::ceil(6 * (faces[k][i + 1] - faces[k][i]) / b.thick - 1e-6));
    }
    const auto share = [&](int k) { return std::sqrt((faces[k].back() - faces[k].front()) / span); };      // a long side has longer steps
    for (int k = 0; k < 40; k++) {
        const double step = std::sqrt(low * high);
        double all = 1;
        for (int d = 0; d < 3; d++) all *= gridOf(faces[d], thin[d], edge[d], least[d], step * share(d), span, 2.6 * span, 2.6 * span).size() - 1.0;
        (all > bricks ? low : high) = step;
    }
    for (int k = 0; k < 3; k++) {
        s.lines[k] = gridOf(faces[k], thin[k], edge[k], least[k], high * share(k), span, 2.6 * span, 2.6 * span);
        n[k] = s.size[k] = (int)s.lines[k].size();
        c[k] = n[k] - 1;
        for (int i = 0; i < c[k]; i++) h[k].push_back((s.lines[k][i + 1] - s.lines[k][i]) * unit);
    }
    m.n = n[0] * n[1] * n[2];
    if (m.n > 6000000) { s.error = "The parts have too many different sizes"; return false; }
    m.stride[0] = 1; m.stride[1] = n[0]; m.stride[2] = n[0] * n[1];
    cells = c[0] * c[1] * c[2];

    // What each brick has. When a round face passes through it, each one of its twelve sides carries the flux of a quarter of its section, and what
    // matters is how much of this quarter is iron
    s.part.assign(cells, -1);
    fraction.assign(cells, 0);
    cut.assign(cells, -1);
    std::mutex mutex;
    for (int d = 0; d < 3; d++) s.mu[d].assign(cells, (float)MU0);
    std::vector<dvec3> lows(parts.size()), highs(parts.size());
    for (size_t p = 0; p < parts.size(); p++) parts[p].bounds(lows[p], highs[p]);
    std::vector<size_t> order;                   // the last ones are over the first ones, and a coil is only where there is nothing else
    for (const bool coil : {false, true}) for (size_t p = parts.size(); p-- > 0;) if ((parts[p].kind == BuildPart::Coil) == coil) order.push_back(p);
    parallelFor(c[2], [&](int k) {
        for (int j = 0; j < c[1]; j++) for (int i = 0; i < c[0]; i++) {
            const dvec3 at = middle(i, j, k), half(h[0][i] / unit / 2, h[1][j] / unit / 2, h[2][k] / unit / 2);
            const int here = cell(i, j, k);
            for (const size_t p : order) {
                bool near = true;
                for (int d = 0; d < 3; d++) near = near && at[d] + half[d] > lows[p][d] && at[d] - half[d] < highs[p][d];
                if (!near) continue;
                const int side = 4;
                int filled = 0;
                if (parts[p].aligned()) { if (!parts[p].inside(at)) continue; filled = 64; }
                else {
                    for (int z = 0; z < side; z++) for (int y = 0; y < side; y++) for (int x = 0; x < side; x++) filled += parts[p].inside(at + half * (dvec3(x, y, z) * 0.5 - 0.75));
                    if (!filled) continue;
                }
                fraction[here] = filled / 64.0f;
                if (filled < 64) {
                    std::array<float, 12> w;
                    double all = 0;
                    for (int d = 0; d < 3; d++) for (int q = 0; q < 4; q++) {
                        int count = 0;
                        for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) {
                            dvec3 x(0);
                            x[(d + 1) % 3] = (q & 1 ? 0.125 : -0.875) + a * 0.25; x[(d + 2) % 3] = (q & 2 ? 0.125 : -0.875) + b * 0.25;
                            count += parts[p].inside(at + half * x);
                        }
                        w[d * 4 + q] = count / 16.0f;
                        all += count / 192.0;
                    }
                    fraction[here] = (float)all;
                    std::lock_guard<std::mutex> lock(mutex);
                    cut[here] = (int)quarters.size();
                    quarters.push_back(w);
                }
                s.part[here] = (short)p;
                break;
            }
        }
    });
    s.filled = fraction;
    bool magnets = false;
    for (const FemPart& p : problem.parts) { iron.emplace_back(p.material); saturates = saturates || iron.back().a > 0; magnets = magnets || p.material.remanence != glm::dvec2(0); }
    if (magnets) for (int d = 0; d < 3; d++) {
        s.own[d].assign(cells, 0);
        if (d < 2) for (int q = 0; q < cells; q++) if (s.part[q] >= 0) s.own[d][q] = (float)(problem.parts[s.part[q]].material.remanence[d] * fraction[q]);
    }

    // The coils that are in series are only one
    turns.assign(parts.size(), 0);
    for (size_t p = 0; p < parts.size(); p++) {
        if (parts[p].kind != BuildPart::Coil) continue;
        const FemPart& f = problem.parts[p];
        turns[p] = f.turns * (f.winding >= 0 ? f.sense : 1);
        size_t k = s.coils.size();
        if (f.winding >= 0) for (k = 0; k < s.coils.size() && s.coils[k].winding != f.winding; k++) {}
        if (k == s.coils.size()) { s.coils.emplace_back(); s.coils[k].winding = f.winding; }
        SolidSolution::Coil& coil = s.coils[k];
        coil.parts.push_back((int)p);
        if (f.winding < 0) coil.amperes = f.all(omega > 0) / f.turns;
    }
    resist();
    coils = (int)s.coils.size(); sources = coils + magnets;
    for (size_t p = 0; p < parts.size(); p++) if (problem.parts[p].wound.mu != 1.0) iron[p].mu = problem.parts[p].wound.mu.real();
    for (int q = 0; q < cells; q++) if (const int p = s.part[q]; p >= 0 && problem.parts[p].wound.mu != 1.0) wounds.push_back(q);
    // Magnetic voltage of each coil with 1 A along each side: the integral of its potential
    for (auto& g : given) g.resize(coils);
    parallelFor(coils * 3, [&](int job) {
        const int d = job % 3, coil = job / 3;
        std::vector<float>& out = given[d][coil];
        out.assign(m.n, 0);
        const int e = (d + 1) % 3, f = (d + 2) % 3;
        for (const int p : s.coils[coil].parts) {
            dvec3 a, b;
            parts[p].bounds(a, b);
            const bool ring = parts[p].around == BuildPart::Ring;
            if (!ring && d != parts[p].axis) continue;
            const double slack = parts[p].around != BuildPart::Ring ? 0 : std::min(0.6 * high, 0.6 * parts[p].thick);
            int i[3];
            for (i[f] = 0; i[f] < n[f]; i[f]++) {
                if (s.lines[f][i[f]] < a[f] || s.lines[f][i[f]] > b[f]) continue;
                for (i[e] = 0; i[e] < n[e]; i[e]++) {
                    if (s.lines[e][i[e]] < a[e] || s.lines[e][i[e]] > b[e]) continue;
                    for (i[d] = 0; i[d] < c[d]; i[d]++) {
                        const double x0 = s.lines[d][i[d]], x1 = s.lines[d][i[d] + 1];
                        if (x1 < a[d] || x0 > b[d]) continue;
                        dvec3 q;
                        q[e] = s.lines[e][i[e]]; q[f] = s.lines[f][i[f]];
                        double sum = 0;
                        for (const double g : {-0.774596669241483, 0.0, 0.774596669241483}) { q[d] = (x0 + x1) / 2 + g * (x1 - x0) / 2; sum += (g == 0 ? 8 : 5) / 18.0 * parts[p].potential(q, slack)[d]; }
                        out[node(i[0], i[1], i[2])] += (float)(turns[p] * sum * (x1 - x0));
                    }
                }
            }
        }
    });

    if (s.request.options.study == FemProblem::Heat && coils == 0) {        // nothing makes a field that has losses
        for (int d = 0; d < 3; d++) s.h[d].assign(m.n, 0);
        for (int k = 0; k < c[2]; k++) for (int j = 0; j < c[1]; j++) for (int i = 0; i < c[0]; i++) if (const int q = cell(i, j, k); s.part[q] >= 0) s.parts[s.part[q]].volume += fraction[q] * h[0][i] * h[1][j] * h[2][k];
        return false;
    }

    // Permeance of each side, from the bricks around it
    border.assign(m.n, 0);
    {   // Far away the potential is the one of a small magnet, W ~ 1/r^2, so dW/dn = -2 W (n r) / r^2
        const dvec3 center = (s.low() + s.high()) / 2.0;
        for (int d = 0; d < 3; d++) for (const int end : {0, n[d] - 1}) {
            const int e = (d + 1) % 3, f = (d + 2) % 3;
            int i[3];
            i[d] = end;
            for (i[f] = 0; i[f] < n[f]; i[f]++) for (i[e] = 0; i[e] < n[e]; i[e]++) {
                const auto width = [&](int k) { return ((i[k] > 0 ? h[k][i[k] - 1] : 0) + (i[k] < c[k] ? h[k][i[k]] : 0)) / 2; };
                const dvec3 r = (dvec3(s.lines[0][i[0]], s.lines[1][i[1]], s.lines[2][i[2]]) - center) * unit;
                border[node(i[0], i[1], i[2])] += MU0 * 2 * std::fabs(r[d]) / glm::dot(r, r) * width(e) * width(f);
            }
        }
    }
    for (auto& v : metal) v.assign(cells, (float)MU0);
    strong.assign(cells, 0);
    // The two halves of a core never touch in all their face: a very thin gap, much thinner than a brick
    joint.clear(); eased.clear();
    for (size_t p = 0; p < parts.size(); p++) if (const BuildPart& b = parts[p]; b.kind == BuildPart::Core && b.contact > 0) {
        if (joint.empty()) { joint.assign(cells, 0); eased.assign(cells, 1); }
        const auto& y = s.lines[1];
        const int j = std::clamp((int)(std::upper_bound(y.begin(), y.end(), b.at.y + 1e-9 * span) - y.begin()) - 1, 0, c[1] - 1);
        for (int k = 0; k < c[2]; k++) for (int i = 0; i < c[0]; i++) if (const int q = cell(i, j, k); s.part[q] == (short)p) joint[q] = (float)std::min(b.contact / (y[j + 1] - y[j]), 0.9);
    }
    if (magnets) for (int d = 0; d < 3; d++) { brought[d].assign(m.n, 0); around(d, [&](int q, double, double area, const std::array<int, 4>& on) { if (s.part[q] >= 0 && d < 2) for (int e = 0; e < 4; e++) brought[d][on[e]] += problem.parts[s.part[q]].material.remanence[d] * filled(q, d, e) * area / 4; }); }
    if (induces) conduct();
    return true;
}

// Warm metals have more resistance
void Solids::resist() {
    for (SolidSolution::Coil& coil : s.coils) {
        coil.resistance = coil.direct = 0;
        for (const int p : coil.parts) {
            const FemPart& f = problem.parts[p];
            const double area = parts[p].wireArea() * unit * unit, conductivity = f.material.conductivity;
            if (conductivity > 0 && area > 0) { const double ohms = f.turns * f.turns * parts[p].turnLength() * unit / (conductivity * area); coil.resistance += ohms; coil.direct += ohms / f.wound.skin; }
        }
    }
}
void Solids::conduct() {
    sigma.assign(cells, 0);
    for (int q = 0; q < cells; q++) if (const int p = s.part[q]; p >= 0 && s.parts[p].solid) sigma[q] = (float)(problem.parts[p].material.conductivity * fraction[q]);
}
void Solids::warm(const std::vector<double>& degrees) {
    for (size_t p = 0; p < degrees.size() && p < problem.parts.size(); p++) if (FemMaterial& f = problem.parts[p].material; f.warmer > 0) f.conductivity = cold[p] / std::max(1 + f.warmer * (degrees[p] - 20), 0.05);
}

void Solids::build(bool inverse) {
    for (int d = 0; d < 3; d++) m.side[d].assign(m.n, 0);
    parallelFor(3, [&](int d) { around(d, [&, d](int q, double l, double area, const std::array<int, 4>& on) { for (int e = 0; e < 4; e++) { const double w = filled(q, d, e); m.side[d][on[e]] += (w * metal[d][q] + (1 - w) * MU0) * area / (4 * l); } }); });
    m.diagonal = border;
    for (int d = 0; d < 3; d++) for (int i = 0; i + m.stride[d] < m.n; i++) if (const double v = m.side[d][i]; v != 0) { m.diagonal[i] += v; m.diagonal[i + m.stride[d]] += v; }
    if (inverse) m.prepare();
}

// One solution for each source with 1 A, and the last one for the magnets
void Solids::potential(int source, double tolerance) {
    std::vector<double> right(m.n, 0);
    for (int d = 0; d < 3; d++) for (int i = 0; i + m.stride[d] < m.n; i++) {
        const double flux = source < coils ? m.side[d][i] * given[d][source][i] : brought[d][i];
        if (flux != 0) { right[i] -= flux; right[i + m.stride[d]] += flux; }
    }
    steps[source] += m.gradients(right, w[source], tolerance);
}
void Solids::respond(int source, double tolerance) {
    if (!induces || source >= coils) { potential(source, tolerance); return; }
    const std::vector<float>* const from[] = {&given[0][source], &given[1][source], &given[2][source]};
    const int k = metals->solve(from, x[source], tolerance);
    if (k < 0) converges = false;
    steps[source] += std::abs(k);
}
// Magnetic voltage of a side with 1 A
Complex Solids::voltage(int source, int d, int q) const {
    const double own = source < coils ? given[d][source][q] : 0;
    return induces && source < coils ? own + metals->voltage(x[source], d, q) : Complex(own + w[source][q] - w[source][q + m.stride[d]]);
}
void Solids::linkages() {                          // flux of each source through each coil
    for (int a = 0; a < coils; a++) for (int b = 0; b <= a; b++) {
        Complex sum = 0;
        for (int d = 0; d < 3; d++) for (int i = 0; i + m.stride[d] < m.n; i++) if (given[d][a][i] != 0) sum += given[d][a][i] * m.side[d][i] * voltage(b, d, i);
        inductance[a * coils + b] = inductance[b * coils + a] = sum;
    }
    near.assign(wounds.empty() ? 0 : parts.size(), std::vector<Complex>(coils * coils, 0));
    std::vector<Complex> field(coils);
    for (const int q : wounds) {
        const int p = s.part[q], k = q / (c[0] * c[1]), j = q / c[0] % c[1], i = q % c[0], at = node(i, j, k), place[] = {i, j, k};
        const double lag = -MU0 * problem.parts[p].wound.mu.imag() * h[0][i] * h[1][j] * h[2][k];
        for (int d = 0; d < 3; d++) for (int e = 0; e < 4; e++) {
            for (int a = 0; a < coils; a++) field[a] = voltage(a, d, at + (e & 1) * m.stride[(d + 1) % 3] + (e >> 1) * m.stride[(d + 2) % 3]) / h[d][place[d]];
            for (int a = 0; a < coils; a++) for (int b = 0; b < coils; b++) {
                const double w = lag * filled(q, d, e) / 4;
                inductance[a * coils + b] -= Complex(0, w) * field[a] * field[b];
                near[p][a * coils + b] += w * field[a] * std::conj(field[b]);
            }
        }
    }
}
void Solids::circuits() {
    std::vector<int> on;
    for (int k = 0; k < coils; k++) if (const int q = s.coils[k].winding; q >= 0 && !problem.windings[q].open) on.push_back(k);
    const size_t many = on.size();
    std::vector<Complex> a(many * many), v(many);
    for (size_t i = 0; i < many; i++) {
        const FemWinding& q = problem.windings[s.coils[on[i]].winding];
        v[i] = omega > 0 ? std::polar(q.volts, q.phase) : q.volts;
        for (size_t j = 0; j < many; j++) a[i * many + j] = Complex(0, omega) * inductance[on[i] * coils + on[j]];
        for (int k = 0; k < coils; k++) if (std::find(on.begin(), on.end(), k) == on.end()) v[i] -= Complex(0, omega) * inductance[on[i] * coils + k] * amperes[k];
        a[i * many + i] += std::max(s.coils[on[i]].resistance + q.ohms, 1e-12);
        if (q.farads > 0) a[i * many + i] += omega > 0 ? 1.0 / Complex(0, omega * q.farads) : Complex(1e30);
    }
    for (size_t i = 0; i < many; i++) {      // Gauss, with the largest pivot
        size_t best = i;
        for (size_t j = i + 1; j < many; j++) if (std::abs(a[j * many + i]) > std::abs(a[best * many + i])) best = j;
        for (size_t j = 0; j < many; j++) std::swap(a[i * many + j], a[best * many + j]);
        std::swap(v[i], v[best]);
        for (size_t j = 0; j < many; j++) if (j != i) {
            const Complex f = a[j * many + i] / a[i * many + i];
            for (size_t k = i; k < many; k++) a[j * many + k] -= f * a[i * many + k];
            v[j] -= f * v[i];
        }
    }
    for (size_t i = 0; i < many; i++) amperes[on[i]] = v[i] / a[i * many + i];
}
void Solids::combine() {
    parallelFor(3, [&](int d) {
        int i[3];
        for (i[2] = 0; i[2] < n[2]; i[2]++) for (i[1] = 0; i[1] < n[1]; i[1]++) for (i[0] = 0; i[0] < n[0]; i[0]++) {
            if (i[d] >= c[d]) continue;
            const int q = node(i[0], i[1], i[2]);
            Complex sum = 0;
            for (int k = 0; k < sources; k++) if (amperes[k] != 0.0) sum += amperes[k] * voltage(k, d, q);
            s.h[d][q] = (float)(sum.real() / h[d][i[d]]);
            if (omega > 0) s.hi[d][q] = (float)(sum.imag() / h[d][i[d]]);
        }
    });
}
// Permeability of iron with a thin part of air, one after the other
static double across(double mu, double air) { return 1 / ((1 - air) / mu + air / MU0); }
void Solids::magnetize() {
    for (int d = 0; d < 3; d++) std::fill(d ? strong.end() : strong.begin(), strong.end(), 0.0f);
    for (int d = 0; d < 3; d++) around(d, [&](int q, double, double, const std::array<int, 4>& on) {
        if (s.part[q] < 0 || fraction[q] <= 0) return;
        for (int e = 0; e < 4; e++) strong[q] += (d == 1 && !eased.empty() ? eased[q] * eased[q] : 1) * filled(q, d, e) / fraction[q] * (s.h[d][on[e]] * s.h[d][on[e]] + (omega > 0 ? s.hi[d][on[e]] * s.hi[d][on[e]] : 0)) / 4;
    });
    for (int q = 0; q < cells; q++) if (s.part[q] >= 0) {
        const double f = fraction[q], mu = iron[s.part[q]].permeability(std::sqrt((double)strong[q]));
        for (int d = 0; d < 3; d++) { metal[d][q] = (float)mu; s.mu[d][q] = (float)(f * mu + (1 - f) * MU0); }
        if (!joint.empty() && joint[q] > 0) { const double all = across(mu, joint[q]); eased[q] = (float)(all / mu); metal[1][q] = (float)all; s.mu[1][q] = (float)(f * all + (1 - f) * MU0); }
    }
}
// Integral of B dH, without the part of the magnets
double Solids::coenergy() const {
    double size = 0;
    for (int k = 0; k < c[2]; k++) for (int j = 0; j < c[1]; j++) for (int i = 0; i < c[0]; i++) {
        const int q = cell(i, j, k), p = s.part[q], at = node(i, j, k);
        double air = 0;
        if (p < 0 || cut[q] >= 0) for (int d = 0; d < 3; d++) for (int e = 0; e < 4; e++) {
            const double x = s.h[d][at + (e & 1) * m.stride[(d + 1) % 3] + (e >> 1) * m.stride[(d + 2) % 3]];
            air += (1 - filled(q, d, e)) * x * x / 4;
        }
        double density = MU0 * air / 2;
        if (p >= 0) {
            const Iron& own = iron[p];
            const double x = strong[q], r = std::sqrt(x);
            density += fraction[q] * (own.a > 0 ? MU0 * x / 2 + own.a * (r * std::atan(own.c * r) - std::log1p(own.c * own.c * x) / (2 * own.c)) : MU0 * own.mu * x / 2);
            if (!joint.empty() && joint[q] > 0) { const double b2 = std::pow(own.permeability(r), 2) * x; density += joint[q] * b2 / (2 * MU0); }      // almost all of it goes across
        }
        size += density * h[0][i] * h[1][j] * h[2][k];
    }
    return size;
}
// Along the field the iron resists more than its permeability says: its slope is dB/dH
void Solids::steepen() {
    for (int q = 0; q < cells; q++) if (const int p = s.part[q]; p >= 0 && iron[p].a > 0 && strong[q] > 0) {
        const double x = std::sqrt((double)strong[q]), mu = iron[p].permeability(x), slope = MU0 + iron[p].a * iron[p].c / (1 + iron[p].c * iron[p].c * x * x);
        const int k = q / (c[0] * c[1]), j = q / c[0] % c[1], i = q % c[0], at = node(i, j, k);
        for (int d = 0; d < 3; d++) {
            const int a = m.stride[(d + 1) % 3], b = m.stride[(d + 2) % 3];
            double along = 0;
            for (const int e : {at, at + a, at + b, at + a + b}) along += s.h[d][e] * (double)s.h[d][e] / 4;
            metal[d][q] = (float)(mu + (slope - mu) * std::min(along / strong[q], 1.0));
            if (d == 1 && !joint.empty() && joint[q] > 0) metal[d][q] = (float)across(metal[d][q], joint[q]);
        }
    }
}
void Solids::newton() {
    if (follow == 0 || (int)total.size() != m.n) total.assign(m.n, 0); else for (double& v : total) v *= follow;
    std::vector<double> source[3], step(m.n), before(m.n), wrong(m.n);
    for (int d = 0; d < 3; d++) {
        source[d].assign(m.n, 0);
        for (int k = 0; k < coils; k++) if (const double a = amperes[k].real(); a != 0) for (int i = 0; i < m.n; i++) source[d][i] += a * given[d][k][i];
    }
    const auto field = [&] {
        parallelFor(3, [&](int d) {
            int i[3];
            for (i[2] = 0; i[2] < n[2]; i[2]++) for (i[1] = 0; i[1] < n[1]; i[1]++) for (i[0] = 0; i[0] < n[0]; i[0]++) if (i[d] < c[d]) {
                const int q = node(i[0], i[1], i[2]);
                s.h[d][q] = (float)((source[d][q] + total[q] - total[q + m.stride[d]]) / h[d][i[d]]);
            }
        });
        magnetize();
        build(false);
        // The flux that does not leave each point
        for (int i = 0; i < m.n; i++) wrong[i] = -border[i] * total[i];
        for (int d = 0; d < 3; d++) for (int i = 0; i + m.stride[d] < m.n; i++) if (m.side[d][i] != 0) {
            const double flux = m.side[d][i] * (source[d][i] + total[i] - total[i + m.stride[d]]) + (magnets() ? brought[d][i] : 0);
            wrong[i] -= flux; wrong[i + m.stride[d]] += flux;
        }
        double size = 0;
        for (int i = 0; i < m.n; i++) size += border[i] * total[i] * total[i] / 2;
        if (magnets()) for (int d = 0; d < 3; d++) for (int i = 0; i + m.stride[d] < m.n; i++) if (brought[d][i] != 0) size += brought[d][i] * (total[i] - total[i + m.stride[d]]);
        size += coenergy();
        return size;
    };
    double now = field();
    bool done = false;
    for (s.rounds = 1; s.rounds < 60; s.rounds++) {
        if (s.rounds > 1) steepen();
        build(true);
        const std::vector<double> right = wrong;
        std::fill(step.begin(), step.end(), 0.0);
        steps[0] += m.gradients(right, step, s.rounds == 1 ? 1e-3 : 1e-2);
        double expected = 0;                 // of the change, when the step is very small
        for (int i = 0; i < m.n; i++) expected += right[i] * step[i];
        if (!(expected > 0)) { done = true; break; }
        before = total;
        double next = 0;
        for (double part = 1; ; part /= 2) {
            for (int i = 0; i < m.n; i++) total[i] = before[i] + part * step[i];
            next = field();
            if (next <= now - 0.1 * part * expected || part < 0.02) break;
        }
        now = next;
        if (expected < 2e-6 * std::fabs(now)) { done = true; break; }
    }
    if (!done) s.warning = "The iron is very saturated, and its state is not exact";
}

void Solids::solve(bool again) {
    if (!again) w.assign(sources, std::vector<double>(m.n, 0));
    steps.assign(sources, 0);
    if (induces) metals = std::make_unique<SolidCurrents>(n, h, sigma, Complex(0, -1 / omega));
    if (!again) x.assign(induces ? coils : 0, {});
    amperes.assign(sources, 0);
    if (sources > coils) amperes[coils] = 1;
    for (int k = 0; k < coils; k++) amperes[k] = s.coils[k].amperes;
    const bool joined = std::any_of(problem.windings.begin(), problem.windings.end(), [](const FemWinding& q) { return !q.open; });
    inductance.assign((size_t)coils * coils, 0);
    for (int d = 0; d < 3; d++) { s.h[d].assign(m.n, 0); if (omega > 0) s.hi[d].assign(m.n, 0); }
    const auto energy = [&] {
        double all = 0;
        for (int d = 0; d < 3; d++) for (int i = 0; i < m.n; i++) all += m.side[d][i] != 0 ? s.h[d][i] * (double)s.h[d][i] * m.side[d][i] : 0;
        return all;
    };
    magnetize();
    if (joined && !(omega > 0)) circuits();      // a constant current does not know the inductances
    const bool one = saturates && !(omega > 0);
    if (one) { newton(); build(); }
    const int most = one ? 0 : saturates ? 30 : 1;
    double before = -1;
    std::vector<Complex> last;
    for (int round = 0; round < most; round++) {
        s.rounds = round + 1;
        build();
        if (induces) metals->prepare(m.side, border);
        const double tolerance = induces ? (saturates && round == 0 ? 1e-4 : 1e-5) : saturates ? (round == 0 ? 1e-3 : 1e-4) : 1e-7;
        // Only the sources that are used, until the iron does not change
        std::vector<int> needed;
        for (int k = 0; k < sources; k++) if (joined || amperes[k] != 0.0) needed.push_back(k);
        parallelFor((int)needed.size(), [&](int i) { respond(needed[i], tolerance); });
        if (joined) { linkages(); circuits(); }
        combine();
        if (!saturates) break;
        const double now = energy();
        bool same = round > 0 && std::fabs(now - before) <= 1e-3 * std::fabs(now);
        for (size_t k = 0; k < last.size(); k++) same = same && std::abs(amperes[k] - last[k]) <= 1e-3 * std::abs(amperes[k]) + 1e-300;
        before = now; last = amperes;
        if (same || now == 0) break;
        magnetize();
        if (round + 1 == most && std::fabs(now - before) > 0.02 * now) s.warning = "The iron is very saturated, and its state still changes a little";
    }
    parallelFor(sources, [&](int k) { if (!(joined || amperes[k] != 0.0) || saturates || (joined && !(omega > 0))) respond(k, exact); });
    linkages();
    s.inductance.clear();
    for (const Complex& v : inductance) s.inductance.push_back(v.real());
    s.nearby.clear();
    for (const auto& all : near) for (const Complex& v : all) s.nearby.push_back(omega * v.real());
    s.unknowns = induces ? metals->unknowns() : m.n;
    if (!converges) s.warning = "The induced currents did not settle, so they are not exact";
    for (const int k : steps) s.steps += k;

    coilResults();
    std::vector<Complex> together(induces ? metals->unknowns() : 0, 0);
    for (int k = 0; induces && k < coils; k++) if (amperes[k] != 0.0) for (size_t i = 0; i < together.size(); i++) together[i] += amperes[k] * x[k][i];
    results([&](std::vector<double>& watts) { metals->results(together, s.j, s.ji, watts); });
}

void Solids::reset() {
    for (SolidSolution::Part& p : s.parts) { SolidSolution::Part q; q.solid = p.solid; p = q; }
    for (SolidSolution::Coil& coil : s.coils) { coil.linkage = 0; coil.near = 0; }
    s.induced = s.dense = s.energy = s.core = s.lost = s.highest = 0;
}

void Solids::rewarm(const std::vector<double>& degrees) {
    warm(degrees);
    resist();
    if (induces || saturates) {
        if (induces) conduct();
        reset();
        solve(true);
        return;
    }
    // Only the wires have currents, so the field of 1 A in each coil is the same one
    for (SolidSolution::Part& p : s.parts) p.lost = 0;
    for (SolidSolution::Coil& coil : s.coils) { coil.linkage = 0; coil.near = 0; }
    s.lost = s.core;
    if (std::any_of(problem.windings.begin(), problem.windings.end(), [](const FemWinding& q) { return !q.open; })) circuits();
    coilResults();
}

SolidSolution solveSolid(const MaterialRequest& request, int bricks, const std::vector<double>& degrees) {
    Solids all(request);
    all.warm(degrees);
    if (all.prepare(bricks)) all.solve();
    return std::move(all.s);
}

void solveSolids(const MaterialRequest& request, const std::function<void(SolidPicture)>& send) {
    if (request.options.study == FemProblem::Wave) { solveSolidWaves(request, send); return; }
    if (request.options.study == FemProblem::Air) { solveSolidAir(request, send); return; }
    if (request.options.moves()) { moveSolids(request, send); return; }
    static const int bricks[] = {60000, 220000, 700000};
    const bool heat = request.options.study == FemProblem::Heat;
    // The induced currents have more unknowns in each brick, and they need more steps
    const FemProblem problem = problemOf(request, FemProblem::Magnetic);
    double share = 1;
    for (size_t p = 0; p < request.parts.size(); p++) if (problem.frequency > 0 && problem.parts[p].solid && request.parts[p].kind != BuildPart::Coil) share = 0.55;
    const int many = (int)(share * bricks[std::clamp(request.options.detail, 0, 2)]);
    std::vector<double> degrees;
    SolidPicture picture;
    const auto quick = std::make_shared<SolidSolution>(heat ? solveSolidHeat(request, (int)(share * 40000), degrees) : solveSolid(request, (int)(share * 40000)));
    picture.error = quick->error;
    picture.solution = quick;
    if (!quick->error.empty()) { quick->finished = true; send(picture); return; }
    send(picture);
    const auto fine = std::make_shared<SolidSolution>(heat ? solveSolidHeat(request, many, degrees) : solveSolid(request, many));
    fine->finished = true;
    picture.error = fine->error;
    if (heat) { if (const double rise = quick->hottest - request.options.celsius; std::fabs(rise) > 1e-9) fine->change = std::fabs((fine->hottest - request.options.celsius) / rise - 1); }
    else if (quick->energy > 0) fine->change = std::fabs(fine->energy / quick->energy - 1);
    picture.solution = fine;
    send(picture);
}

// ------------------------------------------------------------------ Field

// Across the sides H is continuous, and along them B is. So each part of the field is taken between four sides of a brick, and then between
// two bricks that follow each other
void SolidSolution::both(const dvec3& p, dvec3& re, dvec3& im) const {
    re = im = dvec3(0);
    int i[3];
    double t[3];
    for (int k = 0; k < 3; k++) {
        const auto& l = lines[k];
        if (!(p[k] >= l.front() && p[k] <= l.back())) return;
        i[k] = std::clamp((int)(std::upper_bound(l.begin(), l.end(), p[k]) - l.begin()) - 1, 0, size[k] - 2);
        t[k] = (p[k] - l[i[k]]) / (l[i[k] + 1] - l[i[k]]);
    }
    const int stride[] = {1, size[0], size[0] * size[1]}, along[] = {1, size[0] - 1, (size[0] - 1) * (size[1] - 1)};
    for (int d = 0; d < 3; d++) {
        const int e = (d + 1) % 3, f = (d + 2) % 3;
        const auto value = [&](int k, double& x, double& y) {
            const int q = k * stride[d] + i[e] * stride[e] + i[f] * stride[f], b = k * along[d] + i[e] * along[e] + i[f] * along[f];
            const auto mix = [&](const std::vector<float>& v) { return (1 - t[f]) * ((1 - t[e]) * v[q] + t[e] * v[q + stride[e]]) + t[f] * ((1 - t[e]) * v[q + stride[f]] + t[e] * v[q + stride[e] + stride[f]]); };
            x = mix(h[d]) * mu[d][b] + (own[d].empty() ? 0 : own[d][b]);
            y = hi[d].empty() ? 0 : mix(hi[d]) * mu[d][b];
        };
        const auto& l = lines[d];
        double x, y;
        value(i[d], x, y);
        const int next = t[d] < 0.5 ? i[d] - 1 : i[d] + 1;
        if (next >= 0 && next < size[d] - 1) {
            double u, v;
            value(next, u, v);
            const double here = (l[i[d]] + l[i[d] + 1]) / 2, there = (l[next] + l[next + 1]) / 2, part = (p[d] - here) / (there - here);
            x += part * (u - x); y += part * (v - y);
        }
        re[d] = x; im[d] = y;
    }
    // Each brick has one permeability, the one of its mean field. In iron that saturates it is corrected with the field of this place, so B does not jump
    // from one brick to the next one
    const int cell = i[0] + i[1] * along[1] + i[2] * along[2];
    if (part[cell] < 0) return;
    const Iron metal(problem.parts[part[cell]].material);
    if (metal.a <= 0) return;
    double here = 0, middle = 0;
    for (int d = 0; d < 3; d++) {
        const int e = (d + 1) % 3, f = (d + 2) % 3, q = i[0] + i[1] * stride[1] + i[2] * stride[2];
        for (const auto* v : {&h[d], &hi[d]}) if (!v->empty()) {
            const double a = (*v)[q], b = (*v)[q + stride[e]], c = (*v)[q + stride[f]], g = (*v)[q + stride[e] + stride[f]];
            here += std::pow((1 - t[f]) * ((1 - t[e]) * a + t[e] * b) + t[f] * ((1 - t[e]) * c + t[e] * g), 2);
            middle += (a * a + b * b + c * c + g * g) / 4;
        }
    }
    const double change = metal.permeability(std::sqrt(here)) / metal.permeability(std::sqrt(middle));
    re *= change; im *= change;
}
// Between the middles of the eight nearest bricks of the same part. Next to a face, along the line that the two last ones have
bool SolidSolution::around(const dvec3& p, const std::function<void(int, double)>& add, dvec3& a, dvec3& b) const {
    a = b = dvec3(0);
    int i[3], next[3];
    double t[3] = {};
    for (int k = 0; k < 3; k++) {
        const auto& l = lines[k];
        if (!(p[k] >= l.front() && p[k] <= l.back())) return false;
        next[k] = i[k] = std::clamp((int)(std::upper_bound(l.begin(), l.end(), p[k]) - l.begin()) - 1, 0, size[k] - 2);
    }
    const auto place = [&](int x, int y, int z) { return x + (size[0] - 1) * (y + (size[1] - 1) * z); };
    const auto good = [&](int q) { return (part[q] >= 0 || air) && (degrees.empty() || !std::isnan(degrees[q])); };
    int home = place(i[0], i[1], i[2]);
    if (!good(home)) {                           // the border of a round part
        if (part[home] < 0 || air) return false;
        for (int d = 0; d < 3 && !good(home); d++) { int c[] = {i[0], i[1], i[2]}; for (const int way : {-1, 1}) { c[d] = std::clamp(i[d] + way, 0, size[d] - 2); if (good(place(c[0], c[1], c[2]))) { home = place(c[0], c[1], c[2]); break; } } }
        if (!good(home)) return false;
        add(home, 1);
        return true;
    }
    for (int k = 0; k < 3; k++) {
        const auto& l = lines[k];
        const double here = (l[i[k]] + l[i[k] + 1]) / 2;
        for (const int way : {p[k] < here ? -1 : 1, p[k] < here ? 1 : -1}) {
            int c[] = {i[0], i[1], i[2]};
            c[k] += way;
            if (c[k] < 0 || c[k] > size[k] - 2) continue;
            if (const int q = place(c[0], c[1], c[2]); part[q] != part[home] || !good(q) || (!filled.empty() && filled[q] < 1)) continue;
            next[k] = c[k];
            t[k] = (p[k] - here) / ((l[c[k]] + l[c[k] + 1]) / 2 - here);
            break;
        }
    }
    double all = 0;
    std::array<std::pair<int, double>, 8> on;
    for (int e = 0; e < 8; e++) {
        const int q = place(e & 1 ? next[0] : i[0], e & 2 ? next[1] : i[1], e & 4 ? next[2] : i[2]);
        const double w = (e & 1 ? t[0] : 1 - t[0]) * (e & 2 ? t[1] : 1 - t[1]) * (e & 4 ? t[2] : 1 - t[2]);
        on[e] = {q, part[q] == part[home] && good(q) ? w : 0};
        all += on[e].second;
    }
    if (std::fabs(all) < 0.3) { add(home, 1); return true; }
    for (const auto& [q, w] : on) if (w != 0) add(q, w / all);
    return true;
}
dvec3 SolidSolution::at(const dvec3& p) const { dvec3 a, b; both(p, a, b); return a; }
dvec3 SolidSolution::at(const dvec3& p, double turn) const { dvec3 a, b; both(p, a, b); return a * std::cos(turn) - b * std::sin(turn); }
dvec3 SolidSolution::sizes(const dvec3& p) const { dvec3 a, b; both(p, a, b); return glm::sqrt(a * a + b * b); }
double SolidSolution::strength(const dvec3& p) const {
    dvec3 a, b;
    both(p, a, b);
    if (hi[0].empty()) return glm::length(a);
    const double x = glm::dot(a, a), y = glm::dot(b, b), z = glm::dot(a, b);
    return std::sqrt((x + y + std::hypot(x - y, 2 * z)) / 2);
}
dvec3 SolidSolution::current(const dvec3& p, double turn) const {
    if (j[0].empty()) return dvec3(0);
    dvec3 a, b;
    around(p, [&](int q, double w) { for (int d = 0; d < 3; d++) { a[d] += w * j[d][q]; if (!ji[d].empty()) b[d] += w * ji[d][q]; } }, a, b);
    return a * std::cos(turn) - b * std::sin(turn);
}
double SolidSolution::value(Quantity q, const dvec3& p, double turn) const {
    if (q == Field) return std::isnan(turn) ? strength(p) : glm::length(at(p, turn));
    if (q == Heat) {
        if (degrees.empty()) return NAN;
        double sum = 0;
        dvec3 a, b;
        return around(p, [&](int c, double w) { sum += w * degrees[c]; }, a, b) ? sum : NAN;
    }
    if (q == Pressure || q == Age) {
        const std::vector<float>& of = q == Age ? age : pressure;
        double sum = 0;
        dvec3 a, b;
        return !of.empty() && partAt(p) < 0 && around(p, [&](int c, double w) { sum += w * of[c]; }, a, b) ? sum : NAN;
    }
    if (const int here = partAt(p); here < 0 || !parts[here].solid || j[0].empty()) return NAN;
    if (!std::isnan(turn)) return glm::length(current(p, turn));
    const dvec3 a = current(p), b = current(p, 1.5707963267948966);
    const double x = glm::dot(a, a), y = glm::dot(b, b), z = glm::dot(a, b);
    return std::sqrt((x + y + std::hypot(x - y, 2 * z)) / 2);
}
int SolidSolution::partAt(const dvec3& p) const {
    int i[3];
    for (int k = 0; k < 3; k++) {
        const auto& l = lines[k];
        if (!(p[k] >= l.front() && p[k] <= l.back())) return -1;
        i[k] = std::clamp((int)(std::upper_bound(l.begin(), l.end(), p[k]) - l.begin()) - 1, 0, size[k] - 2);
    }
    return part[i[0] + (size[0] - 1) * (i[1] + (size[1] - 1) * i[2])];
}

// ------------------------------------------------------------------ Drawing

std::shared_ptr<FieldPicture> pictureOf(const std::shared_ptr<const SolidSolution>& solution, const FieldOptions& o, double range, double turn, SolidSolution::Quantity quantity) {
    const SolidSolution& s = *solution;
    const auto at = [&](const dvec3& p) { return quantity == SolidSolution::Current ? s.current(p, std::isnan(turn) ? s.densest : turn) : std::isnan(turn) ? s.at(p) : s.at(p, turn); };
    const auto strength = [&](const dvec3& p) { const double v = s.value(quantity, p, turn); return std::isnan(v) ? s.least(quantity) : v; };
    const auto out = std::make_shared<FieldPicture>();
    FieldPicture& f = *out;
    f.options = o; f.range = range; f.linear = true;
    f.measure = [solution](const dvec3& p) { return solution->at(p); };
    f.high = s.most(quantity); f.low = s.least(quantity);
    if (o.slice) {
        f.size = 201;
        const auto slice = std::make_shared<std::vector<float>>(f.size * f.size);
        parallelFor(f.size, [&](int j) { for (int i = 0; i < f.size; i++) (*slice)[j * f.size + i] = [&] {
            const dvec3 p = o.place(range * (2.0 * i / (f.size - 1) - 1), range * (2.0 * j / (f.size - 1) - 1));
            if ((s.wave || s.air) && (glm::any(glm::lessThan(p, s.low())) || glm::any(glm::greaterThan(p, s.high())))) return -1e9f;       // nothing is known there
            const double v = s.value(quantity, p, turn);
            return std::isnan(v) ? -1e9f : (float)v;
        }(); });
        f.slice = slice;
    }
    if (o.volume) {
        f.depth = 57;
        const auto cloud = std::make_shared<std::vector<float>>(f.depth * f.depth * f.depth);
        const auto place = [&](int i) { return range * (2.0 * i / (f.depth - 1) - 1); };
        parallelFor(f.depth, [&](int k) { for (int j = 0; j < f.depth; j++) for (int i = 0; i < f.depth; i++) (*cloud)[(k * f.depth + j) * f.depth + i] = (float)strength({place(i), place(j), place(k)}); });
        f.cloud = cloud;
    }
    const bool follows = s.air || (quantity != SolidSolution::Heat && quantity != SolidSolution::Pressure && quantity != SolidSolution::Age);
    const double strongest = s.air ? s.highest : f.high;
    if (o.arrows && follows) {
        const double apart = 2 * range / (o.space ? std::min(o.density, 12) : o.density * 1.5);
        const int half = (int)std::floor(range * 0.99 / apart);
        for (int i = -half; i <= half; i++) for (int j = -half; j <= half; j++) for (int k = o.space ? -half : 0; k <= (o.space ? half : 0); k++) {
            const dvec3 p = o.space ? dvec3(i, j, k) * apart : o.place(i * apart, j * apart), b = at(p);
            if (const double l = glm::length(b); l > (s.air ? 1e-2 : 1e-4) * strongest) f.arrows.push_back({p - b / l * (0.42 * apart), p + b / l * (0.42 * apart), strength(p)});
        }
    }
    const auto lines = std::make_shared<std::vector<FieldLine>>();
    if (o.lines && strongest > 0 && follows) {
        // They start where the field is strongest, so the ones of the iron are the first ones, and never next to another one
        const double apart = 2 * range / std::clamp(o.density, 2, 60) * (s.rooms.empty() ? 0.7 : s.request.options.strength != 0 ? 0.9 : 0.45), step = 0.12 * apart;
        const int half = (int)std::floor(range * 0.98 / (apart / 2));
        std::vector<std::pair<double, dvec3>> seeds;
        for (int i = -half; i <= half; i++) for (int j = -half; j <= half; j++) for (int k = o.space ? -half : 0; k <= (o.space ? half : 0); k++) {
            const dvec3 p = o.space ? dvec3(i, j, k) * (apart / 2) : o.place(i * apart / 2, j * apart / 2);
            if (const double b = glm::length(at(p)); b > (s.rooms.empty() ? s.air ? 2e-2 : 4e-3 : 2e-3) * strongest) if (s.rooms.empty() || std::any_of(s.rooms.begin(), s.rooms.end(), [&](const BuildPart& r) { return r.indoors(p); })) seeds.push_back({b, p});
        }
        std::stable_sort(seeds.begin(), seeds.end(), [](const auto& a, const auto& b) { return a.first > b.first * 1.02; });
        const int side = (int)std::ceil(2 * range / apart) + 2;
        std::vector<int> taken((size_t)side * side * side, 0);
        const auto cellOf = [&](const dvec3& p) {
            size_t at = 0;
            for (int k = 2; k >= 0; k--) { const int q = (int)std::floor((p[k] + range) / apart) + 1; if (q < 0 || q >= side) return (size_t)-1; at = at * side + q; }
            return at;
        };
        // Two lines that arrive to the same narrow place, such as the edge of a window: the second one ends there
        const double narrow = apart / 5;
        std::set<std::array<int, 3>> crowded;
        const auto spot = [&](const dvec3& p) { return std::array<int, 3>{(int)std::floor(p.x / narrow), (int)std::floor(p.y / narrow), (int)std::floor(p.z / narrow)}; };
        for (const auto& [b0, seed] : seeds) {
            if (lines->size() >= (o.space ? 260u : 160u)) break;
            const size_t home = cellOf(seed);
            if (home == (size_t)-1 || taken[home]) continue;
            FieldLine line;
            std::vector<dvec3> halves[2];
            for (const int way : {1, -1}) {
                dvec3 p = seed;
                double travelled = 0;
                std::vector<dvec3>& path = halves[way < 0];
                path.push_back(p);
                for (int k = 0; k < 4000; k++) {
                    const auto go = [&](const dvec3& q) { const dvec3 b = at(q); const double l = glm::length(b); return l > 0 ? b * (way / l) : dvec3(0); };
                    const dvec3 a = go(p), m = go(p + a * (step / 2)), d = go(p + m * (step / 2));
                    const dvec3 next = p + (a + m * 2.0 + d * 2.0 + go(p + d * step)) * (step / 6);
                    if (glm::length(next - p) < 0.05 * step) break;
                    p = next; travelled += step;
                    if (std::max({std::fabs(p.x), std::fabs(p.y), std::fabs(p.z)}) > range) break;
                    if (crowded.count(spot(p))) break;
                    if (s.air) if (const int body = s.partAt(p); body >= 0) break;       // the air ends at a wall
                    path.push_back(p);
                    if (travelled > 4 * step && glm::length(p - seed) < step) { path.push_back(seed); line.closed = true; break; }
                }
                if (line.closed) break;
            }
            for (size_t i = halves[1].size(); i-- > 1;) line.points.push_back(halves[1][i]);
            line.points.insert(line.points.end(), halves[0].begin(), halves[0].end());
            if (line.points.size() < 8) continue;
            for (const dvec3& p : line.points) { line.strength.push_back(strength(p)); if (const size_t q = cellOf(p); q != (size_t)-1) taken[q] = 1; crowded.insert(spot(p)); }
            lines->push_back(std::move(line));
        }
    }
    f.lines = lines;
    return out;
}
