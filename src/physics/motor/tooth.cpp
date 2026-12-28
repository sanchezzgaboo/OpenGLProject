// Finite elements of one tooth of a stepper motor
#include "physics/motor/tooth.h"
#include "base/background.h"
#include "physics/motor/tooth_table.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <mutex>

#ifdef _MSC_VER
#pragma warning(push, 0)
#endif
#include <Eigen/SparseCholesky>
#ifdef _MSC_VER
#pragma warning(pop)
#endif

static const double PI = 3.14159265358979323846, MU0 = 4e-7 * PI;

std::string ToothShape::key() const {
    char t[300];
    std::snprintf(t, sizeof t, "%.9g %.9g %.6g %.6g %.9g %.6g %.6g %d", pitch, gap, stator, rotor, depth, iron.mu, iron.saturation, across);
    return t;
}

ToothMesh meshTooth(const ToothShape& s) {
    ToothMesh m;
    m.across = std::max(16, s.across / 4 * 4);
    const auto columns = [&](double part) { return std::clamp((int)std::lround(part * m.across / 2) * 2, 2, m.across - 2); };
    m.stator = columns(s.stator); m.rotor = columns(s.rotor);
    // Rows between two heights. They are smaller near the ends that have corners, and grow from there
    const double cell = s.pitch / m.across, least = std::min(cell / 2, s.gap / 6);
    const auto rows = [&](double height, bool low, bool high) {
        std::vector<double> sizes;
        const double part = low && high ? height / 2 : height;
        double size = least, sum = 0;
        while (sum + size < part) { sizes.push_back(size); sum += size; size = std::min(size * 1.6, 3 * cell); }
        if (sizes.empty()) sizes.push_back(part), sum = part;
        for (double& v : sizes) v *= part / sum;
        std::vector<double> all = sizes;
        if (low && high) all.insert(all.end(), sizes.rbegin(), sizes.rend());
        else if (high) std::reverse(all.begin(), all.end());
        return all;
    };
    m.y = {0};
    const auto add = [&](double height, bool low, bool high) { for (const double v : rows(height, low, high)) m.y.push_back(m.y.back() + v); return (int)m.y.size() - 1; };
    const double inside = 0.35 * s.pitch;                    // iron behind the teeth, where the field is already even
    m.root = add(inside, false, true);
    m.face = add(s.depth, true, true);
    m.front = add(s.gap, true, true);
    m.top = add(s.depth, true, true);
    add(inside, true, false);
    return m;
}

namespace {
struct Curve {                                   // the same one of magnetize, in fem.cpp, from H to B
    double a = 0, c = 0, mu = MU0;
    explicit Curve(const FemMaterial& m) {
        if (m.saturation > 0 && m.mu > 1) { a = 2 * m.saturation / PI; c = MU0 * (m.mu - 1) / a; } else mu = MU0 * m.mu;
    }
    double over(double h) const { return h * c > 1e-6 ? mu + a * std::atan(c * h) / h : mu + a * c; }       // B/H
    double slope(double h) const { return mu + a * c / (1 + c * c * h * h); }
    double coenergy(double h) const { const double z = c * h; return mu * h * h / 2 + (c > 0 ? z > 1e-4 ? a * (h * std::atan(z) - std::log1p(z * z) / (2 * c)) : a * c * h * h / 2 : 0); }
};
struct Cell {
    const ToothMesh& m;
    int moved;
    bool iron(int column, int row) const {
        if (row < m.root || row >= m.top) return true;
        if (row >= m.face && row < m.front) return false;
        const int wide = row < m.face ? m.rotor : m.stator, middle = m.across / 2 + (row < m.face ? moved : 0);
        return ((column - middle + wide / 2) % m.across + m.across) % m.across < wide;
    }
};
using Sparse = Eigen::SparseMatrix<double>;
}

ToothState solveTooth(const ToothShape& s, const ToothMesh& m, int moved, double mmf, const std::vector<double>& start) {
    const int nx = m.across, ny = (int)m.y.size() - 1, count = nx * (ny - 1);
    const double dx = s.pitch / nx;
    const Curve curve(s.iron);
    const Cell cell{m, moved};
    const auto node = [&](int i, int j) { return j * nx + (i == nx ? 0 : i); };
    ToothState out;
    out.potential.resize((size_t)nx * (ny + 1));
    if (start.size() == out.potential.size()) out.potential = start;
    else for (int j = 0; j <= ny; j++) {                     // all the potential is lost in the gap
        const double part = std::clamp((m.y[j] - m.y[m.face]) / (m.y[m.front] - m.y[m.face]), 0.0, 1.0);
        for (int i = 0; i < nx; i++) out.potential[node(i, j)] = part * mmf;
    }
    for (int i = 0; i < nx; i++) { out.potential[node(i, 0)] = 0; out.potential[node(i, ny)] = mmf; }

    // The matrix has always the same places: each node with the 8 around it
    thread_local struct { int nx = 0, ny = 0; Sparse matrix; std::vector<std::array<int, 16>> places; Eigen::SimplicialLLT<Sparse, Eigen::Lower> factor; } work;
    if (work.nx != nx || work.ny != ny) {
        work.nx = nx; work.ny = ny;
        std::vector<Eigen::Triplet<double>> all;
        for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
            const int n[4] = {node(i, j), node(i + 1, j), node(i, j + 1), node(i + 1, j + 1)};
            for (const int a : n) for (const int b : n) if (a >= b && a >= nx && b >= nx && a < nx * ny && b < nx * ny) all.emplace_back(a - nx, b - nx, 0);
        }
        work.matrix.resize(count, count);
        work.matrix.setFromTriplets(all.begin(), all.end());
        work.places.assign((size_t)nx * ny, {});
        for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
            const int n[4] = {node(i, j), node(i + 1, j), node(i, j + 1), node(i + 1, j + 1)};
            for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) {
                int& place = work.places[j * nx + i][a * 4 + b];
                place = -1;
                if (n[a] < n[b] || n[a] < nx || n[b] < nx || n[a] >= nx * ny || n[b] >= nx * ny) continue;
                const int* first = work.matrix.innerIndexPtr() + work.matrix.outerIndexPtr()[n[b] - nx], * last = work.matrix.innerIndexPtr() + work.matrix.outerIndexPtr()[n[b] - nx + 1];
                place = (int)(std::lower_bound(first, last, n[a] - nx) - work.matrix.innerIndexPtr());
            }
        }
        work.factor.analyzePattern(work.matrix);
    }
    static const double G = 0.5 / std::sqrt(3.0);
    // Newton over the flux, and not over the potential: each place of the iron remembers its H, a line that touches the curve there
    // says the flux that goes with the new potential, and the curve says the H of that flux. The result is the same, but the line is
    // always at the same side of the curve, so it does not jump from one side of the knee to the other one
    std::vector<glm::dvec2> state((size_t)nx * ny * 4);
    const auto gradient = [&](int i, int j, double u, double v) {
        const double dy = m.y[j + 1] - m.y[j], a = out.potential[node(i, j)], b = out.potential[node(i + 1, j)], c = out.potential[node(i, j + 1)], d = out.potential[node(i + 1, j + 1)];
        return glm::dvec2(((b - a) * (1 - v) + (d - c) * v) / dx, ((c - a) * (1 - u) + (d - b) * u) / dy);
    };
    static const double spots[4][2] = {{0.5 - G, 0.5 - G}, {0.5 + G, 0.5 - G}, {0.5 - G, 0.5 + G}, {0.5 + G, 0.5 + G}};
    if (!start.empty()) for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) if (cell.iron(i, j)) for (int g = 0; g < 4; g++) state[((size_t)j * nx + i) * 4 + g] = gradient(i, j, spots[g][0], spots[g][1]);
    Eigen::VectorXd force(count), step;
    double before = 0;
    for (int turn = 0; turn < 60; turn++) {
        out.steps = turn + 1;
        force.setZero();
        double* values = work.matrix.valuePtr();
        std::fill(values, values + work.matrix.nonZeros(), 0.0);
        for (int j = 0; j < ny; j++) {
            const double dy = m.y[j + 1] - m.y[j], w = dx * dy / 4;
            for (int i = 0; i < nx; i++) {
                const int n[4] = {node(i, j), node(i + 1, j), node(i, j + 1), node(i + 1, j + 1)};
                double k[16] = {}, r[4] = {};
                const bool iron = cell.iron(i, j);
                for (int g = 0; g < 4; g++) {
                    const double u = spots[g][0], v = spots[g][1];
                    const double gx[4] = {-(1 - v) / dx, (1 - v) / dx, -v / dx, v / dx}, gy[4] = {-(1 - u) / dy, -u / dy, (1 - u) / dy, u / dy};
                    const glm::dvec2 q = iron ? state[((size_t)j * nx + i) * 4 + g] : glm::dvec2(0);
                    const double h2 = q.x * q.x + q.y * q.y, h = std::sqrt(h2), mu = iron ? curve.over(h) : MU0, more = h2 > 0 ? (curve.slope(h) - mu) / h2 : 0;
                    for (int a = 0; a < 4; a++) {
                        const double along = q.x * gx[a] + q.y * gy[a];
                        r[a] -= w * more * h2 * along;       // B - slope * H of the line
                        for (int b = 0; b < 4; b++) k[a * 4 + b] += w * (mu * (gx[a] * gx[b] + gy[a] * gy[b]) + more * along * (q.x * gx[b] + q.y * gy[b]));
                    }
                }
                const auto& places = work.places[(size_t)j * nx + i];
                for (int a = 0; a < 4; a++) {
                    if (n[a] >= nx && n[a] < nx * ny) {
                        force[n[a] - nx] -= r[a];
                        for (int b = 0; b < 4; b++) if (n[b] >= nx * ny) force[n[a] - nx] -= k[a * 4 + b] * mmf;
                    }
                    for (int b = 0; b < 4; b++) if (places[a * 4 + b] >= 0) values[places[a * 4 + b]] += k[a * 4 + b];
                }
            }
        }
        work.factor.factorize(work.matrix);
        step = work.factor.solve(force);
        std::copy(step.data(), step.data() + count, out.potential.begin() + nx);
        // The new flux of each place, and the H that goes with it
        double flux = 0;
        for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) if (cell.iron(i, j)) for (int g = 0; g < 4; g++) {
            glm::dvec2& q = state[((size_t)j * nx + i) * 4 + g];
            const glm::dvec2 now = gradient(i, j, spots[g][0], spots[g][1]);
            const double h2 = q.x * q.x + q.y * q.y, h = std::sqrt(h2), mu = curve.over(h), more = h2 > 0 ? (curve.slope(h) - mu) / h2 : 0;
            const glm::dvec2 b = mu * now + more * (q.x * (now.x - q.x) + q.y * (now.y - q.y)) * q;
            const double size = std::hypot(b.x, b.y);
            if (j == ny - 1) flux += b.y * dx * (m.y[j + 1] - m.y[j]) / 4 / (m.y[j + 1] - m.y[j]);
            if (curve.a == 0) { q = now; continue; }
            // From the last H. The curve bends down, so from below it does not pass over the solution
            double x = std::min(h, size / (curve.mu + curve.a * curve.c));
            if (curve.mu * h + curve.a * std::atan(curve.c * h) < size) x = h;
            for (int turns = 0; turns < 60; turns++) {
                const double move = (curve.over(x) * x - size) / curve.slope(x);
                x -= move;
                if (std::fabs(move) < 1e-9 * x) break;
            }
            q = size > 0 ? b * (x / size) : glm::dvec2(0);
        }
        out.flux = flux;
        if (turn && std::fabs(flux - before) < 1e-7 * std::fabs(flux)) break;
        before = flux;
    }
    out.coenergy = 0;
    for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) for (int g = 0; g < 4; g++) {
        const glm::dvec2 q = gradient(i, j, spots[g][0], spots[g][1]);
        const double h = std::hypot(q.x, q.y);
        out.coenergy += dx * (m.y[j + 1] - m.y[j]) / 4 * (cell.iron(i, j) ? curve.coenergy(h) : MU0 * h * h / 2);
    }
    return out;
}

// ------------------------------------------------------------------ All of them

std::shared_ptr<const ToothTable> ToothTable::make(const ToothShape& s, double most, bool again) {
    static std::mutex mutex;
    static std::vector<std::pair<std::string, std::shared_ptr<const ToothTable>>> known;
    const std::string key = s.key() + " " + std::to_string((int)most);
    {
        std::lock_guard<std::mutex> lock(mutex);
        if (!again) for (const auto& [name, t] : known) if (name == key) return t;
    }
    const auto begin = std::chrono::steady_clock::now();
    auto t = std::make_shared<ToothTable>();
    t->shape = s;
    t->mesh = meshTooth(s);
    const int each = std::max(1, t->mesh.across / 48), positions = t->mesh.across / 2 / each + 1, levels = 20;
    t->positions_ = positions;
    for (int k = 0; k < levels; k++) t->levels_.push_back(most * std::pow(k / (levels - 1.0), 1.4));
    std::vector<double>& flux = t->flux_;
    if (!again && key == TOOTH_KEY && sizeof TOOTH_FLUX / sizeof(double) == (size_t)positions * levels) flux.assign(std::begin(TOOTH_FLUX), std::end(TOOTH_FLUX));
    else {
        flux.assign((size_t)positions * levels, 0);
        parallelFor(positions, [&](int p) {
            ToothState state, last;
            for (int k = 1; k < levels; k++) {
                // It starts in the line of the last two
                std::vector<double> from = state.potential;
                const double far = k > 1 ? (t->levels_[k] - t->levels_[k - 1]) / (t->levels_[k - 1] - t->levels_[k - 2]) : 0;
                for (size_t i = 0; i < from.size(); i++) from[i] += far * (from[i] - (last.potential.empty() ? 0 : last.potential[i]));
                last = std::move(state);
                state = solveTooth(s, t->mesh, p * each, t->levels_[k], from);
                flux[p * levels + k] = state.flux;
                Background::spend(2000);
            }
        });
    }
    // Cosines that go through all the positions
    const int n = positions - 1;
    t->harmonics_ = positions;
    t->value_.assign((size_t)positions * levels, 0);
    for (int k = 0; k < levels; k++) for (int h = 0; h <= n; h++) {
        double sum = 0;
        for (int p = 0; p <= n; p++) sum += (p == 0 || p == n ? 0.5 : 1) * flux[p * levels + k] * std::cos(PI * h * p / n);
        t->value_[h * levels + k] = sum * 2 / n * (h == 0 || h == n ? 0.5 : 1);
    }
    // Cubic curves between the levels. In 0 they do not bend, because the flux changes its sign with the potential
    t->bend_.assign(t->value_.size(), 0);
    t->sum_.assign(t->value_.size(), 0);
    const std::vector<double>& x = t->levels_;
    for (int h = 0; h <= n; h++) {
        const double* y = &t->value_[h * levels];
        double* bend = &t->bend_[h * levels];
        std::vector<double> u(levels), z(levels);
        for (int k = 1; k + 1 < levels; k++) {
            const double a = x[k] - x[k - 1], b = x[k + 1] - x[k], pivot = 2 * (a + b) - a * u[k - 1];
            u[k] = b / pivot;
            z[k] = (6 * ((y[k + 1] - y[k]) / b - (y[k] - y[k - 1]) / a) - a * z[k - 1]) / pivot;
        }
        for (int k = levels - 2; k > 0; k--) bend[k] = z[k] - u[k] * bend[k + 1];
        for (int k = 1; k < levels; k++) {
            const double w = x[k] - x[k - 1];
            t->sum_[h * levels + k] = t->sum_[h * levels + k - 1] + w * (y[k] + y[k - 1]) / 2 - w * w * w * (bend[k] + bend[k - 1]) / 24;
        }
    }
    t->seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
    std::lock_guard<std::mutex> lock(mutex);
    known.emplace_back(key, t);
    if (known.size() > 6) known.erase(known.begin());
    return t;
}

std::vector<double> ToothTable::together(int teeth, double each) const {
    std::vector<double> keeps(harmonics_);
    for (int h = 0; h < harmonics_; h++) for (int k = 0; k < teeth; k++) keeps[h] += std::cos(h * each * (k - (teeth - 1) / 2.0));
    return keeps;
}

ToothTable::Value ToothTable::at(double angle, double mmf) const {
    static const std::vector<double> one;
    return at(angle, mmf, one);
}

ToothTable::Value ToothTable::at(double angle, double mmf, const std::vector<double>& keeps) const {
    const int levels = (int)levels_.size();
    const double size = std::fabs(mmf), sign = mmf < 0 ? -1 : 1;
    // Beyond the last level the flux continues as a straight line
    const int k = std::clamp((int)(std::upper_bound(levels_.begin(), levels_.end(), size) - levels_.begin()), 1, levels - 1);
    const double low = levels_[k - 1], w = levels_[k] - low, f = std::min(size, levels_[k]) - low, more = std::max(0.0, size - levels_[k]);
    const double a = (w - f) / w, b = f / w;
    const double pa = (a * a * a - a) * w * w / 6, pb = (b * b * b - b) * w * w / 6;
    const double da = -(3 * a * a - 1) * w / 6, db = (3 * b * b - 1) * w / 6;
    // Integrals of a, b, pa and pb from the last level
    const double ia = w * (1 - a * a) / 2, ib = w * b * b / 2, ja = w * w * w / 6 * ((1 - a * a * a * a) / 4 - (1 - a * a) / 2), jb = w * w * w / 6 * (b * b * b * b / 4 - b * b / 2);
    Value v{};
    const double c1 = std::cos(angle), s1 = std::sin(angle);
    double c = 1, s = 0;
    for (int h = 0; h < harmonics_; h++) {
        const double keep = keeps.empty() ? 1 : keeps[h];
        const double* y = &value_[h * levels + k - 1], * m = &bend_[h * levels + k - 1];
        const double slope = keep * ((y[1] - y[0]) / w + da * m[0] + db * m[1]);
        const double flux = keep * (a * y[0] + b * y[1] + pa * m[0] + pb * m[1]) + slope * more;
        const double coenergy = keep * (sum_[h * levels + k - 1] + ia * y[0] + ib * y[1] + ja * m[0] + jb * m[1]) + (flux - slope * more / 2) * more;
        v.coenergy += coenergy * c; v.flux += flux * c; v.slope += slope * c;
        v.force -= h * coenergy * s; v.stiff -= (double)h * h * coenergy * c; v.cross -= h * flux * s;
        const double next = c * c1 - s * s1;
        s = s * c1 + c * s1; c = next;
    }
    v.flux *= sign; v.cross *= sign;
    return v;
}

int ToothTable::level(double mmf) const {
    const double size = std::fabs(mmf);
    const int k = (int)(std::lower_bound(levels_.begin(), levels_.end(), size) - levels_.begin());
    return k == (int)levels_.size() || (k && size - levels_[k - 1] < levels_[k] - size) ? k - 1 : k;
}

std::vector<glm::vec2> ToothTable::field(int position, int level) const {
    const int nx = mesh.across, ny = (int)mesh.y.size() - 1, moved = std::clamp(position, 0, positions_ - 1) * std::max(1, mesh.across / 48);
    std::vector<glm::vec2> out((size_t)nx * ny, glm::vec2(0));
    if (level <= 0) return out;
    const auto state = solveTooth(shape, mesh, moved, levels_[std::min(level, (int)levels_.size() - 1)]);
    const Curve curve(shape.iron);
    const Cell cell{mesh, moved};
    for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
        const int next = i + 1 == nx ? 0 : i + 1;
        const double a = state.potential[j * nx + i], b = state.potential[j * nx + next], c = state.potential[(j + 1) * nx + i], d = state.potential[(j + 1) * nx + next];
        const double hx = (b + d - a - c) / 2 * nx / shape.pitch, hy = (c + d - a - b) / 2 / (mesh.y[j + 1] - mesh.y[j]);
        out[j * nx + i] = glm::vec2(hx, hy) * (float)(cell.iron(i, j) ? curve.over(std::hypot(hx, hy)) : MU0);
    }
    return out;
}
