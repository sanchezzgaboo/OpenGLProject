#include "fem.h"
#include "background.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <set>

#ifdef _MSC_VER
#pragma warning(push, 0)
#endif
#include <Eigen/SparseCore>
#include <Eigen/OrderingMethods>
#ifdef _MSC_VER
#pragma warning(pop)
#endif

using glm::dvec2;
using Complex = std::complex<double>;

static const double PI = 3.14159265358979323846, MU0 = 4e-7 * PI, EPS0 = 8.8541878128e-12;

// ---- Material that saturates: B = mu0 H + (2 J / pi) atan(pi mu0 (mu - 1) H / (2 J)), a curve that always grows
void magnetize(const FemMaterial& m, double b, double& h, double& slope) {
    if (!(m.saturation > 0) || m.mu <= 1) { slope = 1 / (MU0 * m.mu); h = b * slope; return; }
    const double a = 2 * m.saturation / PI, c = MU0 * (m.mu - 1) / a, sign = b < 0 ? -1 : 1;
    b = std::fabs(b);
    // The curve bends down, so from below Newton does not pass over the solution
    double x = b / (MU0 * m.mu);
    double grow = MU0 * m.mu;
    for (int k = 0; k < 60; k++) {
        const double f = MU0 * x + a * std::atan(c * x) - b;
        grow = MU0 + a * c / (1 + c * c * x * x);
        const double step = f / grow;
        x -= step;
        if (std::fabs(step) < 1e-14 * x + 1e-300) break;
    }
    grow = MU0 + a * c / (1 + c * c * x * x);
    h = sign * x; slope = 1 / grow;
}

namespace {

// The same curve in a table, because each step needs it a hundred thousand times
struct Curve {
    double nu = 1 / MU0, top = 0, step = 1;
    std::vector<std::array<double, 2>> table;    // H and its slope
    explicit Curve(const FemMaterial& m) {
        nu = 1 / (MU0 * m.mu);
        if (!(m.saturation > 0) || m.mu <= 1) return;
        const int N = 1500;
        top = 2.5 * m.saturation;
        step = top / N;
        table.resize(N + 1);
        for (int i = 0; i <= N; i++) magnetize(m, i * step, table[i][0], table[i][1]);
    }
    void operator()(double b, double& h, double& slope) const {
        if (table.empty()) { h = nu * b; slope = nu; return; }
        if (b >= top) { slope = table.back()[1]; h = table.back()[0] + (b - top) * slope; return; }
        const int i = std::min((int)(b / step), (int)table.size() - 2);
        const double t = b / step - i, d = step;
        const auto &p = table[i], &q = table[i + 1];
        const double t2 = t * t, t3 = t2 * t;
        h = (2 * t3 - 3 * t2 + 1) * p[0] + (t3 - 2 * t2 + t) * d * p[1] + (3 * t2 - 2 * t3) * q[0] + (t3 - t2) * d * q[1];
        slope = ((6 * t2 - 6 * t) * (p[0] - q[0])) / d + (3 * t2 - 4 * t + 1) * p[1] + (3 * t2 - 2 * t) * q[1];
    }
};

// ---- Triangle of second order. The corners are (1, 0), (0, 1) and (0, 0), and N3 is in front of the first one
const double QUAD[7][3] = {{1 / 3.0, 1 / 3.0, 0.225},
    {0.059715871789770, 0.470142064105115, 0.132394152788506}, {0.470142064105115, 0.059715871789770, 0.132394152788506}, {0.470142064105115, 0.470142064105115, 0.132394152788506},
    {0.797426985353087, 0.101286507323456, 0.125939180544827}, {0.101286507323456, 0.797426985353087, 0.125939180544827}, {0.101286507323456, 0.101286507323456, 0.125939180544827}};
const double NODES[6][2] = {{1, 0}, {0, 1}, {0, 0}, {0, 0.5}, {0.5, 0}, {0.5, 0.5}};
void shapes(double a, double b, double* n, double (*d)[2]) {
    const double c = 1 - a - b;
    n[0] = a * (2 * a - 1); n[1] = b * (2 * b - 1); n[2] = c * (2 * c - 1); n[3] = 4 * b * c; n[4] = 4 * a * c; n[5] = 4 * a * b;
    d[0][0] = 4 * a - 1; d[0][1] = 0; d[1][0] = 0; d[1][1] = 4 * b - 1; d[2][0] = d[2][1] = 1 - 4 * c;
    d[3][0] = -4 * b; d[3][1] = 4 * (c - b); d[4][0] = 4 * (c - a); d[4][1] = -4 * a; d[5][0] = 4 * b; d[5][1] = 4 * a;
}
struct Spot { double n[6]; dvec2 g[6]; double w; dvec2 p; };     // values, gradients, weight and place
Spot spot(const dvec2* p, double a, double b, double weight) {
    Spot s;
    double d[6][2];
    shapes(a, b, s.n, d);
    dvec2 u(0), v(0);
    s.p = dvec2(0);
    for (int i = 0; i < 6; i++) { u += p[i] * d[i][0]; v += p[i] * d[i][1]; s.p += p[i] * s.n[i]; }
    const double det = u.x * v.y - u.y * v.x;
    for (int i = 0; i < 6; i++) s.g[i] = dvec2(v.y * d[i][0] - u.y * d[i][1], u.x * d[i][1] - v.x * d[i][0]) / det;
    s.w = weight * std::fabs(det) / 2;
    return s;
}

// ---- L D L^T of a symmetric matrix, also when it is complex (then without conjugates). It goes row by row, and each row only
// visits the columns that it needs, which are found in the elimination tree (Liu; T. Davis, "Direct Methods for Sparse Linear Systems")
template <class T> class Symmetric {
public:
    // The lower part of row i has these columns
    void pattern(int n, const std::vector<std::pair<int, int>>& places) {
        n_ = n;
        Eigen::SparseMatrix<double> full(n, n);
        std::vector<Eigen::Triplet<double>> all;
        all.reserve(places.size() + n);
        for (const auto& [i, j] : places) all.emplace_back(i, j, 1.0);
        for (int i = 0; i < n; i++) all.emplace_back(i, i, 1.0);
        full.setFromTriplets(all.begin(), all.end());
        Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic, int> order;
        Eigen::AMDOrdering<int>()(full, order);
        where_.resize(n);
        const auto& index = order.indices();
        for (int k = 0; k < n; k++) where_[index[k]] = k;
        // Upper part, by columns
        std::vector<std::vector<int>> columns(n);
        for (int c = 0; c < full.outerSize(); c++) for (Eigen::SparseMatrix<double>::InnerIterator it(full, c); it; ++it) {
            const int i = where_[it.row()], j = where_[it.col()];
            columns[std::max(i, j)].push_back(std::min(i, j));
        }
        start_.assign(n + 1, 0);
        rows_.clear();
        for (int c = 0; c < n; c++) {
            std::sort(columns[c].begin(), columns[c].end());
            columns[c].erase(std::unique(columns[c].begin(), columns[c].end()), columns[c].end());
            rows_.insert(rows_.end(), columns[c].begin(), columns[c].end());
            start_[c + 1] = (int)rows_.size();
        }
        a_.assign(rows_.size(), T(0));
        // Tree and size of each column of L
        parent_.assign(n, -1);
        std::vector<int> flag(n, -1), count(n, 0);
        for (int k = 0; k < n; k++) {
            flag[k] = k;
            for (int p = start_[k]; p < start_[k + 1]; p++) for (int i = rows_[p]; i < k && flag[i] != k; i = parent_[i]) {
                if (parent_[i] < 0) parent_[i] = k;
                count[i]++;
                flag[i] = k;
            }
        }
        lp_.assign(n + 1, 0);
        for (int k = 0; k < n; k++) lp_[k + 1] = lp_[k] + count[k];
        li_.resize(lp_[n]); lx_.resize(lp_[n]); d_.resize(n);
    }
    int position(int i, int j) const {           // of a value, for add
        const int a = where_[i], b = where_[j], c = std::max(a, b), r = std::min(a, b);
        return (int)(std::lower_bound(rows_.begin() + start_[c], rows_.begin() + start_[c + 1], r) - rows_.begin());
    }
    void clear() { std::fill(a_.begin(), a_.end(), T(0)); }
    void add(int position, T v) { a_[position] += v; }
    size_t fill() const { return li_.size(); }

    bool factor() {
        std::vector<T> y(n_, T(0));
        std::vector<int> flag(n_, -1), stack(n_), path(n_), used(n_, 0);
        for (int k = 0; k < n_; k++) {
            if (k % 1024 == 0) Background::spend(1024 * 20);
            int top = n_;
            flag[k] = k;
            T d(0);
            for (int p = start_[k]; p < start_[k + 1]; p++) {
                int i = rows_[p];
                if (i == k) { d = a_[p]; continue; }
                y[i] = a_[p];
                int length = 0;
                for (; flag[i] != k; i = parent_[i]) { path[length++] = i; flag[i] = k; }
                while (length > 0) stack[--top] = path[--length];
            }
            for (; top < n_; top++) {
                const int i = stack[top];
                const T v = y[i];
                y[i] = T(0);
                const int from = lp_[i], to = from + used[i];
                const T* x = lx_.data();
                const int* r = li_.data();
                for (int p = from; p < to; p++) y[r[p]] -= x[p] * v;
                const T l = v / d_[i];
                d -= l * v;
                li_[to] = k; lx_[to] = l;
                used[i]++;
            }
            if (!(std::abs(d) > 0) || !std::isfinite(std::abs(d))) return false;
            d_[k] = d;
        }
        return true;
    }
    std::vector<T> solve(const std::vector<T>& b) const {
        std::vector<T> x(n_), out(n_);
        for (int i = 0; i < n_; i++) x[where_[i]] = b[i];
        for (int k = 0; k < n_; k++) { const T v = x[k]; for (int p = lp_[k]; p < lp_[k + 1]; p++) x[li_[p]] -= lx_[p] * v; }
        for (int k = 0; k < n_; k++) x[k] /= d_[k];
        for (int k = n_ - 1; k >= 0; k--) { T v = x[k]; for (int p = lp_[k]; p < lp_[k + 1]; p++) v -= lx_[p] * x[li_[p]]; x[k] = v; }
        for (int i = 0; i < n_; i++) out[i] = x[where_[i]];
        return out;
    }

private:
    int n_ = 0;
    std::vector<int> where_, start_, rows_, parent_, lp_, li_;
    std::vector<T> a_, lx_, d_;
};

double re(double v) { return v; }
double re(const Complex& v) { return v.real(); }

// ---- One problem in one mesh. T: double, or complex for alternating fields
template <class T> struct Solver {
    const FemProblem& p;
    const Mesh& mesh;
    FemSolution& out;
    const bool axial, magnetic, electric, heat;
    const double omega;
    std::vector<dvec2> points;                   // in metres
    std::vector<Spot> spots;                     // 7 of each triangle
    std::vector<double> size;                    // volume of each spot: depth or 2 pi r times its area
    std::vector<int> number;                     // unknown of each point, or -1
    std::vector<T> known;                        // value of the points that are not unknowns
    std::vector<char> active;                    // triangles of the problem
    int n = 0;
    // Metals with an unknown voltage, or solid conductors: one unknown more
    std::vector<int> extra;
    Symmetric<T> matrix;
    std::vector<std::array<int, 36>> positions;
    std::vector<T> right;
    std::vector<int> group;                      // of each point, the floating metal that has it
    struct Harmonic { double weight; std::vector<double> b; };
    std::vector<int> rimPoints;
    std::vector<Harmonic> harmonics;
    std::vector<Curve> curves;
    bool saturates = false;
    const FemSolution* before = nullptr;         // of another mesh, to start from it

    Solver(const FemProblem& problem, const Mesh& m, FemSolution& o) : p(problem), mesh(m), out(o), axial(problem.axial), magnetic(problem.kind == FemProblem::Magnetic),
        electric(problem.kind == FemProblem::Electric), heat(problem.kind == FemProblem::Heat), omega(magnetic ? 2 * PI * problem.frequency : 0) {}

    const FemPart* part(int triangle) const { const int r = mesh.triangles[triangle].region; return r < 0 ? nullptr : &p.parts[r]; }
    bool eddy(const FemPart* q) const { return omega > 0 && q && q->solid && q->material.conductivity > 0; }

    // d/dx and d/dy of A, or of r A divided by r
    dvec2 slope(const Spot& s, int i) const { return magnetic && axial ? dvec2(s.g[i].x + s.n[i] / s.p.x, s.g[i].y) : s.g[i]; }

    void geometry() {
        points.resize(mesh.points.size());
        for (size_t i = 0; i < points.size(); i++) points[i] = mesh.points[i] * p.unit;
        const int count = (int)mesh.triangles.size();
        spots.resize((size_t)count * 7); size.resize((size_t)count * 7);
        parallelFor((count + 511) / 512, [&](int block) {
            for (int t = block * 512; t < std::min(count, (block + 1) * 512); t++) {
                dvec2 c[6];
                for (int i = 0; i < 6; i++) c[i] = points[mesh.triangles[t].v[i]];
                for (int k = 0; k < 7; k++) {
                    Spot& s = spots[(size_t)t * 7 + k] = spot(c, QUAD[k][0], QUAD[k][1], QUAD[k][2]);
                    size[(size_t)t * 7 + k] = s.w * (axial ? 2 * PI * s.p.x : p.depth);
                }
            }
        });
        active.assign(count, 1);
        if (heat) for (int t = 0; t < count; t++) active[t] = mesh.triangles[t].region >= 0;
    }

    void unknowns() {
        const size_t count = points.size();
        std::vector<char> used(count, 0);
        known.assign(count, T(0));
        group.assign(count, -1);
        std::vector<char> fixed(count, 0);
        extra.assign(p.parts.size(), -1);
        for (size_t t = 0; t < mesh.triangles.size(); t++) if (active[t]) {
            const FemPart* q = part((int)t);
            for (const int v : mesh.triangles[t].v) {
                used[v] = 1;
                if (electric && q && q->metal) { if (q->floating) group[v] = mesh.triangles[t].region; else { fixed[v] = 1; known[v] = T(q->volts); } }
                if (heat && q && q->fixed) { fixed[v] = 1; known[v] = T(q->temperature); }
            }
        }
        if (magnetic && axial) for (const int v : mesh.axis) fixed[v] = 1;
        number.assign(count, -1);
        n = 0;
        for (size_t r = 0; r < p.parts.size(); r++) {
            if (electric && p.parts[r].metal && p.parts[r].floating && !mesh.empty[r]) extra[r] = n++;
            // In a section, the current of a piece that is not connected is 0. Around the axis it is a closed ring
            if (eddy(&p.parts[r]) && !mesh.empty[r] && (p.parts[r].driven || !axial)) extra[r] = n++;
        }
        for (size_t i = 0; i < count; i++) if (used[i] && !fixed[i]) number[i] = group[i] >= 0 ? extra[group[i]] : n++;
        out.unknowns = n;
    }

    // The space without end, see fem.h
    void farAway() {
        if (heat) return;
        const double R = mesh.radius * p.unit;
        const dvec2 center = mesh.center * p.unit;
        std::vector<int> index(points.size(), -1);
        for (const Mesh::Side& s : mesh.rim) for (const int v : {s.a, s.b, s.middle}) if (index[v] < 0) { index[v] = (int)rimPoints.size(); rimPoints.push_back(v); }
        const int most = std::clamp((int)mesh.rim.size() * 2 / 3, 4, 40), count = axial ? most : 2 * most + 1;
        const double inside = magnetic ? 1 / MU0 : EPS0;
        harmonics.resize(count);
        for (Harmonic& h : harmonics) h.b.assign(rimPoints.size(), 0);
        static const double G[4][2] = {{0.0694318442029737, 0.1739274225687269}, {0.3300094782075719, 0.3260725774312731}, {0.6699905217924281, 0.3260725774312731}, {0.9305681557970263, 0.1739274225687269}};
        for (const Mesh::Side& s : mesh.rim) for (const auto& [t, w] : G) {
            const double shape[3] = {(1 - t) * (1 - 2 * t), t * (2 * t - 1), 4 * t * (1 - t)}, d[3] = {4 * t - 3, 4 * t - 1, 4 - 8 * t};
            const int v[3] = {s.a, s.b, s.middle};
            dvec2 q(0), along(0);
            for (int i = 0; i < 3; i++) { q += points[v[i]] * shape[i]; along += points[v[i]] * d[i]; }
            q -= center;
            const double length = glm::length(along) * w;
            std::vector<double> f(count);
            if (!axial) {
                const double a = std::atan2(q.y, q.x);
                f[0] = 1;
                for (int k = 1; k <= most; k++) { f[2 * k - 1] = std::cos(k * a); f[2 * k] = std::sin(k * a); }
            } else {
                // Legendre: P for the voltage and P1 for the potential of the magnetic field
                const double c = std::clamp(q.y / R, -1.0, 1.0), sine = std::sqrt(1 - c * c);
                double before = magnetic ? 0 : 1, now = magnetic ? sine : c;
                if (magnetic) for (int k = 1; k <= most; k++) { f[k - 1] = now; const double next = ((2 * k + 1) * c * now - (k + 1) * before) / k; before = now; now = next; }
                else { f[0] = 1; for (int k = 1; k < most; k++) { f[k] = now; const double next = ((2 * k + 1) * c * now - k * before) / (k + 1); before = now; now = next; } }
            }
            const double volume = length * (axial ? 2 * PI * (q.x + center.x) : p.depth);
            for (int h = 0; h < count; h++) for (int i = 0; i < 3; i++) harmonics[h].b[index[v[i]]] += f[h] * shape[i] * volume;
        }
        for (int h = 0; h < count; h++) {
            if (!axial) {
                const int k = (h + 1) / 2;
                // With k = 0 the field does not depend on the constant of A, so any value fixes it. For V it is the charge, which has to be 0
                harmonics[h].weight = k ? k / R / (PI * R * p.depth) * inside : magnetic ? 1 / R / (2 * PI * R * p.depth) * inside : 0;
            } else if (magnetic) { const int k = h + 1; harmonics[h].weight = inside * k / R / (2 * PI * R * R * 2 * k * (k + 1) / (2.0 * k + 1)); }
            else harmonics[h].weight = inside * (h + 1) / R / (2 * PI * R * R * 2 / (2.0 * h + 1));
        }
    }

    double alone(const dvec2& q) const {         // potential of the field that already existed
        return magnetic ? axial ? p.outside.y * q.x / 2 : p.outside.x * q.y - p.outside.y * q.x : axial ? -p.outside.y * q.y : -glm::dot(p.outside, q);
    }

    void prepare() {
        std::vector<std::pair<int, int>> places;
        for (size_t t = 0; t < mesh.triangles.size(); t++) if (active[t]) {
            const auto& v = mesh.triangles[t].v;
            for (int i = 0; i < 6; i++) for (int j = 0; j <= i; j++) if (number[v[i]] >= 0 && number[v[j]] >= 0) places.push_back({number[v[i]], number[v[j]]});
            const int r = mesh.triangles[t].region;
            if (magnetic && r >= 0 && extra[r] >= 0) for (int i = 0; i < 6; i++) if (number[v[i]] >= 0) places.push_back({number[v[i]], extra[r]});
        }
        if (!harmonics.empty()) for (const int a : rimPoints) for (const int b : rimPoints) if (a >= b && number[a] >= 0 && number[b] >= 0) places.push_back({number[a], number[b]});
        matrix.pattern(n, places);
        positions.resize(mesh.triangles.size());
        for (size_t t = 0; t < mesh.triangles.size(); t++) if (active[t]) {
            const auto& v = mesh.triangles[t].v;
            for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) positions[t][i * 6 + j] = number[v[i]] >= 0 && number[v[j]] >= 0 ? matrix.position(number[v[i]], number[v[j]]) : -1;
        }
        for (const FemPart& q : p.parts) { curves.emplace_back(q.material); saturates = saturates || (magnetic && omega == 0 && !curves.back().table.empty()); }
    }

    dvec2 gradient(int t, int k, const std::vector<T>& x) const {      // real part, see slope
        const Spot& s = spots[(size_t)t * 7 + k];
        dvec2 g(0);
        for (int i = 0; i < 6; i++) g += slope(s, i) * re(x[mesh.triangles[t].v[i]]);
        return g;
    }

    // Matrix and right side. x: the last values, for Newton. Then "right" is what is missing
    void assemble(const std::vector<T>* x) {
        const int count = (int)mesh.triangles.size();
        struct Local { T k[36]; T f[6]; };
        std::vector<Local> local(count);
        parallelFor((count + 255) / 256, [&](int block) {
            for (int t = block * 256; t < std::min(count, (block + 1) * 256); t++) {
                Local& l = local[t];
                std::fill(l.k, l.k + 36, T(0)); std::fill(l.f, l.f + 6, T(0));
                if (!active[t]) continue;
                const FemPart* q = part(t);
                const int region = mesh.triangles[t].region;
                const FemMaterial air, &m = q ? q->material : air;
                const double area = q ? areas[region] : 1;
                for (int k = 0; k < 7; k++) {
                    const Spot& s = spots[(size_t)t * 7 + k];
                    const double w = size[(size_t)t * 7 + k];
                    dvec2 g[6];
                    for (int i = 0; i < 6; i++) g[i] = slope(s, i);
                    double c = heat ? m.heat : electric ? EPS0 * m.epsilon : 1 / (MU0 * m.mu), bend = 0;
                    dvec2 now(0);
                    if (x) {
                        now = gradient(t, k, *x);
                        if (q && saturates && !curves[region].table.empty()) {
                            const double b = std::max(glm::length(now), 1e-9);
                            double h, grow;
                            curves[region](b, h, grow);
                            c = h / b;
                            bend = (grow - c) / (b * b);
                        }
                    }
                    for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) l.k[i * 6 + j] += T(w * (c * glm::dot(g[i], g[j]) + bend * glm::dot(now, g[i]) * glm::dot(now, g[j])));
                    if constexpr (std::is_same_v<T, Complex>) if (eddy(q)) for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) l.k[i * 6 + j] += Complex(0, w * omega * m.conductivity * s.n[i] * s.n[j]);
                    // What produces the field
                    double source = 0;
                    if (magnetic && q && !eddy(q)) source = q->amperes / area;
                    if (heat && q) source = q->watts / volumes[region];
                    const dvec2 magnet = magnetic && q ? m.remanence * c : dvec2(0);
                    for (int i = 0; i < 6; i++) l.f[i] += T(w * (source * s.n[i] + (axial ? -1 : 1) * (magnet.x * g[i].y - magnet.y * g[i].x) - (x ? c * glm::dot(now, g[i]) : 0)));
                }
            }
        });
        matrix.clear();
        right.assign(n, T(0));
        for (int t = 0; t < count; t++) if (active[t]) {
            const auto& v = mesh.triangles[t].v;
            for (int i = 0; i < 6; i++) if (const int a = number[v[i]]; a >= 0) {
                right[a] += local[t].f[i];
                for (int j = 0; j < 6; j++) {
                    const int b = number[v[j]];
                    // Each pair is stored once, but two points of a floating metal are the same unknown
                    if (b >= 0) { if (a >= b) matrix.add(positions[t][i * 6 + j], local[t].k[i * 6 + j]); }
                    else if (!x) right[a] -= local[t].k[i * 6 + j] * known[v[j]];
                }
            }
        }
        if (!harmonics.empty()) edge(x);
        if (heat) surfaces();
        extras();
    }

    void edge(const std::vector<T>* x) {
        const int m = (int)rimPoints.size();
        std::vector<double> dense((size_t)m * m, 0);
        for (const Harmonic& h : harmonics) if (h.weight) for (int i = 0; i < m; i++) { const double f = h.weight * h.b[i]; for (int j = 0; j < m; j++) dense[(size_t)i * m + j] += f * h.b[j]; }
        // The field that already existed grows with the distance, and only what the materials add vanishes. See the text of docs/FEM.md
        std::vector<T> before(m, T(0));
        const dvec2 center = mesh.center * p.unit;
        if (p.outside != dvec2(0)) for (int i = 0; i < m; i++) {
            const dvec2 q = points[rimPoints[i]] - center;
            const double f = magnetic ? axial ? 3 * p.outside.y * q.x / 2 : 2 * (p.outside.x * q.y - p.outside.y * q.x) : axial ? -1.5 * p.outside.y * q.y : -2 * glm::dot(p.outside, q);
            before[i] = T(f);
        }
        for (int i = 0; i < m; i++) if (const int a = number[rimPoints[i]]; a >= 0) {
            T sum(0);
            for (int j = 0; j < m; j++) {
                const T k(dense[(size_t)i * m + j]);
                const int b = number[rimPoints[j]];
                sum += k * before[j];
                if (x) sum -= k * (*x)[rimPoints[j]];
                else if (b < 0) sum -= k * known[rimPoints[j]];
                if (b >= 0 && a >= b) matrix.add(matrix.position(a, b), k);
            }
            right[a] += sum;
        }
        // All the current leaves through the circle
        if (magnetic && !axial) {
            double total = 0;
            for (size_t r = 0; r < p.parts.size(); r++) if (!mesh.empty[r]) total += p.parts[r].amperes;
            for (int i = 0; i < m; i++) if (const int a = number[rimPoints[i]]; a >= 0) right[a] -= T(total / (2 * PI * mesh.radius * p.unit) * harmonics[0].b[i]);
        }
    }

    // Air that cools the borders
    template <class F> void surface(F f) const {
        static const double G[3][2] = {{0.1127016653792583, 5 / 18.0}, {0.5, 8 / 18.0}, {0.8872983346207417, 5 / 18.0}};
        const auto one = [&](const Mesh::Side& s, int region) {
            for (const auto& [t, w] : G) {
                const double shape[3] = {(1 - t) * (1 - 2 * t), t * (2 * t - 1), 4 * t * (1 - t)}, d[3] = {4 * t - 3, 4 * t - 1, 4 - 8 * t};
                const int v[3] = {s.a, s.b, s.middle};
                dvec2 q(0), along(0);
                for (int i = 0; i < 3; i++) { q += points[v[i]] * shape[i]; along += points[v[i]] * d[i]; }
                f(v, shape, glm::length(along) * w * (axial ? 2 * PI * q.x : p.depth), region);
            }
        };
        for (const Mesh::Border& b : mesh.borders) if (b.left < 0 || b.right < 0) one(b.side, std::max(b.left, b.right));
        std::vector<int> owner(points.size(), -1);
        for (const auto& t : mesh.triangles) for (int i = 3; i < 6; i++) owner[t.v[i]] = t.region;
        for (const Mesh::Side& s : mesh.rim) if (owner[s.middle] >= 0) one(s, owner[s.middle]);
    }
    void surfaces() {
        surface([&](const int* v, const double* shape, double w, int) {
            for (int i = 0; i < 3; i++) if (const int a = number[v[i]]; a >= 0) {
                right[a] += T(p.exchange * p.air * w * shape[i]);
                for (int j = 0; j < 3; j++) {
                    const int b = number[v[j]];
                    const double k = p.exchange * w * shape[i] * shape[j];
                    if (b < 0) right[a] -= T(k) * known[v[j]];
                    else if (a >= b) matrix.add(matrix.position(a, b), T(k));
                }
            }
        });
    }

    void extras() {
        if (electric) for (size_t r = 0; r < p.parts.size(); r++) if (extra[r] >= 0) right[extra[r]] += T(p.parts[r].charge);
        if constexpr (std::is_same_v<T, Complex>) {
            // J = sigma (V - j w A), where V is the voltage for each metre, and the sum of J is the current
            for (size_t r = 0; r < p.parts.size(); r++) if (magnetic && extra[r] >= 0) right[extra[r]] += p.parts[r].amperes / Complex(0, omega);
            for (size_t t = 0; t < mesh.triangles.size(); t++) {
                const int r = mesh.triangles[t].region;
                if (!magnetic || r < 0 || extra[r] < 0) continue;
                const auto& v = mesh.triangles[t].v;
                for (int k = 0; k < 7; k++) {
                    const Spot& s = spots[t * 7 + k];
                    const double w = s.w * p.parts[r].material.conductivity;        // without the depth: V is of all of it, or of the turn
                    const double each = axial ? 1 / (2 * PI * s.p.x) : 1 / p.depth;
                    matrix.add(matrix.position(extra[r], extra[r]), w * each / Complex(0, omega));
                    for (int i = 0; i < 6; i++) if (number[v[i]] >= 0) matrix.add(matrix.position(number[v[i]], extra[r]), Complex(-w * s.n[i]));
                }
            }
        }
    }

    std::vector<double> areas, volumes;
    std::vector<T> x;                            // of each point

    void spread(const std::vector<T>& solved) { x = known; for (size_t i = 0; i < x.size(); i++) if (number[i] >= 0) x[i] = solved[number[i]]; }

    double energyDensity(const FemPart* q, int region, double b) const {     // of iron: the integral of H dB
        if (!q) return b * b / (2 * MU0);
        if (!saturates || curves[region].table.empty()) return b * b / (2 * MU0 * q->material.mu);
        double sum = 0, h, g;
        static const double G[5][2] = {{0.0469100770306680, 0.1184634425280945}, {0.2307653449471585, 0.2393143352496832}, {0.5, 0.2844444444444444}, {0.7692346550528415, 0.2393143352496832}, {0.9530899229693320, 0.1184634425280945}};
        const int parts = 6;
        for (int k = 0; k < parts; k++) for (const auto& [t, w] : G) { curves[region]((k + t) * b / parts, h, g); sum += h * w * b / parts; }
        return sum;
    }

    bool run() {
        geometry();
        areas.assign(p.parts.size(), 0); volumes.assign(p.parts.size(), 0);
        for (size_t t = 0; t < mesh.triangles.size(); t++) if (const int r = mesh.triangles[t].region; r >= 0) for (int k = 0; k < 7; k++) { areas[r] += spots[t * 7 + k].w; volumes[r] += size[t * 7 + k]; }
        unknowns();
        if (!n && !heat) { out.error = "There is nothing to calculate"; return false; }
        farAway();
        prepare();
        std::vector<T> solved(n, T(0));
        if (n) {
            assemble(nullptr);
            if (!matrix.factor()) { out.error = heat ? "Some piece cannot lose its heat" : "This problem has no single solution"; return false; }
            solved = matrix.solve(right);
        }
        spread(solved);
        if (saturates) newton(solved);
        results(solved);
        return true;
    }

    // Iron that saturates. The energy is a convex function of A, so there is only one solution, and going down always arrives.
    // Each step of Newton goes until the energy stops going down in its direction
    void newton(std::vector<T>& solved) {
        const auto norm = [&] { double s = 0; for (const T& v : right) s += std::norm(v); return std::sqrt(s); };
        std::vector<T> zero(n, T(0)), start = zero;
        spread(zero); assemble(&x);
        const double whole = norm();
        if (before && before->value.size() == before->mesh->points.size()) {     // the solution of the last mesh
            for (size_t i = 0; i < points.size(); i++) if (number[i] >= 0) {
                Complex v; FemSolution::Field f; int region;
                if (before->at(mesh.points[i], v, f, region)) start[number[i]] = T(v.real());
            }
        } else start = solved;
        solved = start;
        spread(solved); assemble(&x);
        double wrong = norm();
        for (out.steps = 0; out.steps < 80 && wrong > 1e-8 * whole; out.steps++) {
            if (!matrix.factor()) break;
            const std::vector<T> step = matrix.solve(right);
            const auto slope = [&] { double s = 0; for (int i = 0; i < n; i++) s += re(step[i]) * re(right[i]); return s; };       // positive: the energy goes down
            const double first = slope();
            if (!(first > 0)) break;
            std::vector<T> trial(n);
            const auto go = [&](double part) { for (int i = 0; i < n; i++) trial[i] = solved[i] + step[i] * part; spread(trial); assemble(&x); return slope(); };
            double part = 1, now = go(1);
            if (now < -0.3 * first) {
                double low = 0, high = 1, atLow = first, atHigh = now;
                for (int k = 0; k < 30 && std::fabs(now) > 0.3 * first; k++) {
                    part = std::clamp(low + (high - low) * atLow / (atLow - atHigh), low + 0.1 * (high - low), high - 0.1 * (high - low));
                    now = go(part);
                    if (now > 0) { low = part; atLow = now; } else { high = part; atHigh = now; }
                }
            }
            solved = trial;
            const double next = norm();
            if (next < 1e-6 * whole && next > 0.5 * wrong) { wrong = next; break; }      // only rounding is left
            wrong = next;
        }
        if (wrong > 1e-5 * whole) out.warning = "The iron saturates too much, and the result is not precise";
    }

    void results(const std::vector<T>& solved) {
        const int count = (int)mesh.triangles.size();
        out.value.assign(points.size(), 0);
        for (size_t i = 0; i < points.size(); i++) out.value[i] = x[i];
        if (heat) {                              // the air is not calculated
            std::vector<char> used(points.size(), 0);
            for (int t = 0; t < count; t++) if (active[t]) for (const int v : mesh.triangles[t].v) used[v] = 1;
            for (size_t i = 0; i < points.size(); i++) if (!used[i]) out.value[i] = p.air;
        }
        out.flux = out.value;
        if (magnetic && axial) for (size_t i = 0; i < points.size(); i++) out.flux[i] *= 2 * PI * points[i].x;

        const auto fieldOf = [&](const Spot& s, int t) {
            Complex gx(0), gy(0);
            for (int i = 0; i < 6; i++) { const dvec2 g = magnetic && axial && s.p.x < 1e-12 * mesh.radius * p.unit ? dvec2(2 * s.g[i].x, s.g[i].y) : slope(s, i); const Complex v = x[mesh.triangles[t].v[i]]; gx += g.x * v; gy += g.y * v; }
            if (magnetic) return axial ? FemSolution::Field{-gy, gx} : FemSolution::Field{gy, -gx};
            const double k = heat ? part(t) ? part(t)->material.heat : 0 : 1;
            return FemSolution::Field{-k * gx, -k * gy};
        };
        const auto strength = [&](const FemSolution::Field& f) { return std::sqrt(std::norm(f.x) + std::norm(f.y)); };

        // The field is a little different in each triangle. The mean of the ones around a point is better
        std::map<std::pair<int, int>, int> places;
        std::vector<int> seen(points.size(), -1), slot(points.size(), -1);
        out.smooth.assign((size_t)count * 6, 0);
        std::vector<double> weights;
        std::vector<FemSolution::Field> raw((size_t)count * 6);
        parallelFor((count + 255) / 256, [&](int block) {
            for (int t = block * 256; t < std::min(count, (block + 1) * 256); t++) {
                dvec2 c[6];
                for (int i = 0; i < 6; i++) c[i] = points[mesh.triangles[t].v[i]];
                for (int i = 0; i < 6; i++) raw[(size_t)t * 6 + i] = fieldOf(spot(c, NODES[i][0], NODES[i][1], 1), t);
            }
        });
        for (int t = 0; t < count; t++) {
            double area = 0;
            for (int k = 0; k < 7; k++) area += spots[(size_t)t * 7 + k].w;
            for (int i = 0; i < 6; i++) {
                const int v = mesh.triangles[t].v[i], r = mesh.triangles[t].region;
                int at;
                if (seen[v] == -1) { seen[v] = r + 2; at = slot[v] = (int)out.field.size(); out.field.push_back({0, 0}); weights.push_back(0); }
                else if (seen[v] == r + 2) at = slot[v];
                else {
                    const auto [it, isNew] = places.try_emplace({v, r}, (int)out.field.size());
                    if (isNew) { out.field.push_back({0, 0}); weights.push_back(0); }
                    at = it->second;
                }
                out.smooth[(size_t)t * 6 + i] = at;
                out.field[at].x += raw[(size_t)t * 6 + i].x / area; out.field[at].y += raw[(size_t)t * 6 + i].y / area;
                weights[at] += 1 / area;
            }
        }
        for (size_t i = 0; i < out.field.size(); i++) { out.field[i].x /= weights[i]; out.field[i].y /= weights[i]; }

        // Energy, error, losses and flux
        out.parts.assign(p.parts.size(), {});
        out.wrong.assign(count, 0);
        double all = 0, sumWrong = 0;
        const double half = omega > 0 ? 0.5 : 1;
        for (size_t r = 0; r < p.parts.size(); r++) { out.parts[r].area = areas[r]; out.parts[r].volume = volumes[r]; out.parts[r].coldest = 1e300; out.parts[r].hottest = -1e300; }
        for (size_t r = 0; r < p.parts.size(); r++) if (magnetic) {
            if (extra[r] >= 0) out.parts[r].volts = solved[extra[r]];
            out.parts[r].amperes = p.parts[r].amperes;
        }
        std::vector<Complex> through(p.parts.size(), 0);
        for (int t = 0; t < count; t++) if (active[t]) {
            const FemPart* q = part(t);
            const int r = mesh.triangles[t].region;
            FemSolution::Part none, &sum = q ? out.parts[r] : none;
            const FemMaterial air, &m = q ? q->material : air;
            if (magnetic && eddy(q)) {           // a current that changes inside of the triangle: it is larger than the skin depth
                Complex mean(0);
                double squares = 0, area = 0, volume = 0;
                for (int k = 0; k < 7; k++) {
                    const Spot& s = spots[(size_t)t * 7 + k];
                    Complex a(0);
                    for (int i = 0; i < 6; i++) a += s.n[i] * Complex(x[mesh.triangles[t].v[i]]);
                    const Complex j = m.conductivity * (sum.volts * (axial ? 1 / (2 * PI * s.p.x) : 1 / p.depth) - Complex(0, omega) * a);
                    mean += j * s.w; squares += std::norm(j) * s.w; area += s.w; volume += size[(size_t)t * 7 + k];
                }
                const double e = 0.02 * MU0 * m.mu * area * std::max(squares / area - std::norm(mean / area), 0.0) * volume;
                sumWrong += e; out.wrong[t] += e;
            }
            for (int k = 0; k < 7; k++) {
                const Spot& s = spots[(size_t)t * 7 + k];
                const double w = size[(size_t)t * 7 + k];
                const FemSolution::Field f = fieldOf(s, t);
                FemSolution::Field g{0, 0};
                Complex a(0);
                for (int i = 0; i < 6; i++) { const auto& e = out.field[out.smooth[(size_t)t * 6 + i]]; g.x += s.n[i] * e.x; g.y += s.n[i] * e.y; a += s.n[i] * Complex(x[mesh.triangles[t].v[i]]); }
                const double b = strength(f), c = heat ? 1 / m.heat : electric ? EPS0 * m.epsilon : 1 / (MU0 * m.mu);
                const double d = std::norm(f.x - g.x) + std::norm(f.y - g.y);
                sumWrong += w * c * d; all += w * c * b * b;
                // Near the axis there is little volume, but the field has to be good there too
                out.wrong[t] += w * c * d * (axial ? std::max(1.0, 0.3 * mesh.radius * p.unit / s.p.x) : 1);
                sum.highest = std::max(sum.highest, b); sum.mean += b * w;
                if (magnetic) {
                    if (m.remanence != dvec2(0)) out.energy += w * c * 0.5 * (std::norm(f.x - m.remanence.x) + std::norm(f.y - m.remanence.y));
                    else {
                        const double e = half * energyDensity(q, r, b);
                        out.energy += w * e;
                        if (q && saturates && !curves[r].table.empty()) { double h, grow; curves[r](b, h, grow); out.coenergy += w * (h * b - e); } else out.coenergy += w * e;
                    }
                    if (!q) continue;
                    Complex j = q->amperes / areas[r];
                    if (eddy(q)) {
                        j = m.conductivity * (sum.volts * (axial ? 1 / (2 * PI * s.p.x) : 1 / p.depth) - Complex(0, omega) * a);
                        sum.lost += half * std::norm(j) / m.conductivity * w;
                        through[r] += j * s.w;
                    } else if (m.conductivity > 0) sum.lost += half * std::norm(j) / m.conductivity * w;
                    sum.linkage += q->turns * a * w / areas[r];          // each turn has the same area
                    sum.push += dvec2(-(j * std::conj(f.y)).real(), (j * std::conj(f.x)).real()) * (axial ? dvec2(-1, -1) : dvec2(1, 1)) * (half * w);
                } else if (electric) out.energy += 0.5 * w * c * b * b;
            }
        }
        for (size_t r = 0; r < p.parts.size(); r++) {
            auto& q = out.parts[r];
            if (q.volume > 0) q.mean /= q.volume;
            if (eddy(&p.parts[r])) q.amperes = through[r];
            out.lost += q.lost;
        }
        // And outside of the circle
        if (p.outside == dvec2(0)) for (size_t h = 0; h < harmonics.size(); h++) if (h || axial || electric) {
            Complex c(0);
            for (size_t i = 0; i < rimPoints.size(); i++) c += harmonics[h].b[i] * Complex(x[rimPoints[i]]);
            const double e = 0.5 * half * harmonics[h].weight * std::norm(c);
            out.energy += e; out.coenergy += magnetic ? e : 0;
        }
        for (double& w : out.wrong) w /= std::max(all, 1e-300);
        out.error2 = sumWrong / std::max(all, 1e-300);
        for (const auto& f : out.field) out.highest = std::max(out.highest, strength(f));
        if (axial) for (auto& q : out.parts) q.push.x = 0;
        // For the places outside of the mesh
        for (size_t h = 0; h < harmonics.size(); h++) {
            const double R = mesh.radius * p.unit, k = axial ? magnetic ? h + 1 : h : (h + 1) / 2;
            const double size = axial ? 2 * PI * R * R * (magnetic ? 2 * k * (k + 1) : 2) / (2 * k + 1) : (h ? PI : 2 * PI) * R * p.depth;
            Complex c(0);
            for (size_t i = 0; i < rimPoints.size(); i++) c += harmonics[h].b[i] * (Complex(x[rimPoints[i]]) - alone(points[rimPoints[i]] - mesh.center * p.unit));
            out.far.push_back(c / size);
        }
        if (magnetic && !axial) for (size_t r = 0; r < p.parts.size(); r++) if (!mesh.empty[r]) out.net += p.parts[r].amperes;
        if (electric) charges();
        if (heat) for (int t = 0; t < count; t++) if (const int r = mesh.triangles[t].region; r >= 0) for (const int v : mesh.triangles[t].v) { out.parts[r].coldest = std::min(out.parts[r].coldest, re(x[v])); out.parts[r].hottest = std::max(out.parts[r].hottest, re(x[v])); }
        if (heat) { for (int r = 0; r < (int)p.parts.size(); r++) out.parts[r].mean = 0; for (int t = 0; t < count; t++) if (active[t]) for (int k = 0; k < 7; k++) { double v = 0; for (int i = 0; i < 6; i++) v += spots[(size_t)t * 7 + k].n[i] * re(x[mesh.triangles[t].v[i]]); const int r = mesh.triangles[t].region; out.parts[r].mean += v * size[(size_t)t * 7 + k] / volumes[r]; } }
        else forces(fieldOf);
        locator();
    }

    void charges() {                             // what is missing at the points of each metal
        std::vector<double> q(points.size(), 0);
        for (size_t t = 0; t < mesh.triangles.size(); t++) {
            const FemPart* a = part((int)t);
            if (a && a->metal) continue;
            const double c = EPS0 * (a ? a->material.epsilon : 1);
            for (int k = 0; k < 7; k++) {
                const Spot& s = spots[t * 7 + k];
                const dvec2 g = gradient((int)t, k, x);
                for (int i = 0; i < 6; i++) q[mesh.triangles[t].v[i]] += c * size[t * 7 + k] * glm::dot(g, s.g[i]);
            }
        }
        std::vector<int> owner(points.size(), -1);
        for (size_t t = 0; t < mesh.triangles.size(); t++) if (const FemPart* a = part((int)t); a && a->metal) for (const int v : mesh.triangles[t].v) owner[v] = mesh.triangles[t].region;
        for (size_t i = 0; i < points.size(); i++) if (owner[i] >= 0) out.parts[owner[i]].charge += q[i];
    }

    // The tension of the field in the layer of air around each body, which is the same as moving it a little (Coulomb, 1983)
    template <class F> void forces(const F& fieldOf) {
        const int parts = (int)p.parts.size();
        std::vector<int> root(parts);
        std::iota(root.begin(), root.end(), 0);
        const std::function<int(int)> find = [&](int a) { return root[a] == a ? a : root[a] = find(root[a]); };
        std::vector<int> owner(points.size(), -1);
        for (const auto& t : mesh.triangles) if (t.region >= 0) for (const int v : t.v) { if (owner[v] >= 0 && find(owner[v]) != find(t.region)) root[find(owner[v])] = find(t.region); owner[v] = t.region; }
        for (int r = 0; r < parts; r++) { out.parts[r].body = find(r); }
        for (int r = 0; r < parts; r++) for (int s = 0; s < r; s++) if (!mesh.empty[r] && !mesh.empty[s] && find(r) == find(s)) out.parts[r].alone = out.parts[s].alone = false;
        std::vector<dvec2> force(parts, dvec2(0));
        std::vector<double> torque(parts, 0);
        const double c = (electric ? EPS0 : 1 / MU0) * (omega > 0 ? 0.5 : 1);
        for (size_t t = 0; t < mesh.triangles.size(); t++) if (mesh.triangles[t].region < 0) {
            std::set<int> bodies;
            for (const int v : mesh.triangles[t].v) if (owner[v] >= 0) bodies.insert(find(owner[v]));
            for (const int body : bodies) for (int k = 0; k < 7; k++) {
                const Spot& s = spots[t * 7 + k];
                dvec2 g(0);
                double inside = 0;
                for (int i = 0; i < 6; i++) if (const int o = owner[mesh.triangles[t].v[i]]; o >= 0 && find(o) == body) { g += s.g[i]; inside += s.n[i]; }
                const FemSolution::Field f = fieldOf(s, (int)t);
                const double xx = std::norm(f.x), yy = std::norm(f.y), xy = (f.x * std::conj(f.y)).real(), half = 0.5 * (xx + yy), w = size[t * 7 + k] * c;
                const dvec2 one = -w * dvec2((xx - half) * g.x + xy * g.y, xy * g.x + (yy - half) * g.y);
                force[body] += one;
                torque[body] += s.p.x * one.y - s.p.y * one.x;
            }
        }
        for (int r = 0; r < parts; r++) { out.parts[r].force = axial ? dvec2(0, force[find(r)].y) : force[find(r)]; out.parts[r].torque = axial ? 0 : torque[find(r)]; }
    }

    void locator() {
        const int count = (int)mesh.triangles.size();
        out.side = std::clamp((int)std::sqrt(count / 2.0), 4, 300);
        std::vector<std::vector<int>> lists((size_t)out.side * out.side);
        const double R = mesh.radius * 1.001;
        for (int t = 0; t < count; t++) {
            dvec2 a(1e300), b(-1e300);
            for (const int v : mesh.triangles[t].v) { a = glm::min(a, mesh.points[v]); b = glm::max(b, mesh.points[v]); }
            const auto cell = [&](double v, double c) { return std::clamp((int)((v - c + R) / (2 * R) * out.side), 0, out.side - 1); };
            for (int j = cell(a.y, mesh.center.y); j <= cell(b.y, mesh.center.y); j++) for (int i = cell(a.x, mesh.center.x); i <= cell(b.x, mesh.center.x); i++) lists[(size_t)j * out.side + i].push_back(t);
        }
        out.first = {0};
        for (const auto& l : lists) { out.cells.insert(out.cells.end(), l.begin(), l.end()); out.first.push_back((int)out.cells.size()); }
    }
};

} // namespace

bool FemSolution::at(const dvec2& place, Complex& v, Field& f, int& region) const {
    if (!mesh || !side || value.empty()) return false;
    const double R = mesh->radius * 1.001;
    const dvec2 c = (place - mesh->center + R) / (2 * R) * (double)side;
    if (!(c.x >= 0 && c.y >= 0 && c.x < side && c.y < side)) return false;
    const size_t cell = (size_t)c.y * side + (size_t)c.x;
    int best = -1;
    double inside = -0.05, u = 0, w = 0;
    for (int k = first[cell]; k < first[cell + 1]; k++) {
        const auto& t = mesh->triangles[cells[k]];
        dvec2 p[6];
        for (int i = 0; i < 6; i++) p[i] = mesh->points[t.v[i]];
        const dvec2 e = p[0] - p[2], g = p[1] - p[2], q = place - p[2];
        const double det = e.x * g.y - e.y * g.x;
        double a = (q.x * g.y - q.y * g.x) / det, b = (e.x * q.y - e.y * q.x) / det;
        if (std::min({a, b, 1 - a - b}) < -0.3) continue;
        for (int n = 0; n < 4; n++) {            // its sides can be curved
            double s[6], d[6][2];
            shapes(a, b, s, d);
            dvec2 here(0), da(0), db(0);
            for (int i = 0; i < 6; i++) { here += p[i] * s[i]; da += p[i] * d[i][0]; db += p[i] * d[i][1]; }
            const dvec2 off = place - here;
            const double dd = da.x * db.y - da.y * db.x;
            const double ma = (off.x * db.y - off.y * db.x) / dd, mb = (da.x * off.y - da.y * off.x) / dd;
            a += ma; b += mb;
            if (std::fabs(ma) + std::fabs(mb) < 1e-10) break;
        }
        const double least = std::min({a, b, 1 - a - b});
        if (least > inside) { inside = least; best = cells[k]; u = a; w = b; }
        if (least >= 0) break;
    }
    if (best < 0) return false;
    double s[6], d[6][2];
    shapes(u, w, s, d);
    v = 0; f = {0, 0};
    region = mesh->triangles[best].region;
    for (int i = 0; i < 6; i++) { const Field& e = field[smooth[(size_t)best * 6 + i]]; v += s[i] * value[mesh->triangles[best].v[i]]; f.x += s[i] * e.x; f.y += s[i] * e.y; }
    return true;
}

void FemSolution::outside(const dvec2& place, Complex& v, Field& f) const {
    v = 0; f = {0, 0};
    const bool magnetic = problem.kind == FemProblem::Magnetic;
    if (problem.kind == FemProblem::Heat || far.empty()) { v = problem.air; return; }
    const double R = mesh->radius * problem.unit;
    const auto potential = [&](const dvec2& q) {
        const double r = std::max(glm::length(q), 1e-300), s = R / r;
        const dvec2& o = problem.outside;
        const int count = (int)far.size();
        Complex sum(0);
        if (!problem.axial) {
            sum = magnetic ? o.x * q.y - o.y * q.x - MU0 * net / (2 * PI) * std::log(r / R) : -glm::dot(o, q);
            sum += far[0];
            const Complex turn(q.x / r * s, q.y / r * s);
            Complex now = turn;
            for (int k = 1; 2 * k < count; k++, now *= turn) sum += far[2 * k - 1] * now.real() + far[2 * k] * now.imag();
            return sum;
        }
        const double c = q.y / r, sine = q.x / r;
        double before = magnetic ? 0 : 1, now = magnetic ? sine : c, part = magnetic ? s * s : s * s;
        if (magnetic) {
            sum = o.y * q.x / 2;
            for (int k = 1; k <= count; k++, part *= s) { sum += far[k - 1] * now * part; const double next = ((2 * k + 1) * c * now - (k + 1) * before) / k; before = now; now = next; }
        } else {
            sum = -o.y * q.y + far[0] * s;
            for (int k = 1; k < count; k++, part *= s) { sum += far[k] * now * part; const double next = ((2 * k + 1) * c * now - k * before) / (k + 1); before = now; now = next; }
        }
        return sum;
    };
    const dvec2 q = (place - mesh->center) * problem.unit;
    const double h = 1e-5 * glm::length(q);
    v = potential(q);
    const Complex dy = (potential(q + dvec2(0, h)) - potential(q - dvec2(0, h))) / (2 * h);
    const bool axis = problem.axial && q.x < h;
    const Complex dx = axis ? magnetic ? potential(dvec2(h, q.y)) / h : Complex(0) : (potential(q + dvec2(h, 0)) - potential(q - dvec2(h, 0))) / (2 * h);
    if (!magnetic) f = {-dx, -dy};
    else if (problem.axial) f = {-dy, axis ? 2.0 * dx : dx + v / q.x};
    else f = {dy, -dx};
}

Complex FemSolution::current(const dvec2& place, int region, Complex a) const {
    if (region < 0 || problem.kind != FemProblem::Magnetic) return 0;
    const FemPart& q = problem.parts[region];
    if (!(problem.frequency > 0 && q.solid && q.material.conductivity > 0)) return q.amperes / parts[region].area;
    return q.material.conductivity * (parts[region].volts * (problem.axial ? 1 / (2 * PI * std::max(place.x, 1e-12) * problem.unit) : 1 / problem.depth) - Complex(0, 2 * PI * problem.frequency) * a);
}

std::shared_ptr<FemSolution> solveFem(const FemProblem& problem, std::shared_ptr<const Mesh> mesh, const FemSolution* before) {
    auto s = std::make_shared<FemSolution>();
    s->mesh = mesh;
    s->problem = problem;
    s->problem.parts.resize(mesh->empty.size());
    if (problem.kind == FemProblem::Magnetic && problem.frequency > 0) Solver<Complex>(s->problem, *mesh, *s).run();
    else { Solver<double> one(s->problem, *mesh, *s); one.before = before; one.run(); }
    return s;
}

std::shared_ptr<FemSolution> solveFem(const FemProblem& problem, Mesher& mesher, double error, int most, const std::function<void(std::shared_ptr<FemSolution>)>& each) {
    std::shared_ptr<FemSolution> last;
    for (int pass = 0;; pass++) {
        const auto mesh = std::make_shared<Mesh>(mesher.mesh());
        auto s = solveFem(problem, mesh, last.get());
        last = s;
        if (!s->error.empty() || std::sqrt(s->error2) < error || (int)mesh->triangles.size() > 0.8 * most || pass > 24) return s;
        if (each) each(s);
        // The triangles with most of the error
        std::vector<int> order(s->wrong.size());
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](int a, int b) { return s->wrong[a] > s->wrong[b]; });
        std::vector<char> chosen(order.size(), 0);
        double sum = 0;
        const double whole = std::accumulate(s->wrong.begin(), s->wrong.end(), 0.0);
        const size_t limit = std::min(order.size() * 2 / 5, (size_t)std::max(most - (int)order.size(), 0) / 2);
        for (size_t k = 0; k < limit && sum < 0.85 * whole; k++) { chosen[order[k]] = 1; sum += s->wrong[order[k]]; }
        const size_t before = order.size();
        mesher.refine(chosen);
        if (mesher.mesh().triangles.size() <= before) return s;
    }
}
