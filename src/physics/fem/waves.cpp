// Electromagnetic waves of one frequency in the plane, with the triangles of fem.h
//
//     div(a grad u) + k^2 b u = j k source
//
// E along z: u = E, a = 1/mu, b = epsilon. H along z: u = 377 H, a = 1/epsilon, b = mu. epsilon is complex when there are losses.
// Metals reflect everything: E along z is 0 in them, and H along z has no slope at their surface.
//
// Outside of the circle the waves that go away are a sum of H_n(k r) e^(j n a), with the functions of Hankel of the second kind.
// Each one has its own quotient between slope and value, so the circle lets all of them go, for any angle and at any distance.
#include "physics/fem/fem_parts.h"

using glm::dvec2;
using Complex = std::complex<double>;
using namespace fem;

static const double PI = 3.14159265358979323846, LIGHT = 299792458.0, OHM = 4e-7 * PI * LIGHT;

bool reflects(const FemMaterial& m) { return m.conductivity > 1e4 || m.mu < 1e-3; }

Complex waveIndex(const FemMaterial& m, double frequency, Complex* epsilon) {
    const Complex e(m.epsilon, -m.conductivity / (2 * PI * frequency * 8.8541878128e-12));
    if (epsilon) *epsilon = e;
    return std::sqrt(e * m.mu);
}

// H_(n+1) / H_n for n = 0, 1... It is stable upwards, and it does not overflow as the functions do
static std::vector<Complex> hankel(double x, int count, Complex& first) {
    first = Complex(std::cyl_bessel_j(0.0, x), -std::cyl_neumann(0.0, x));
    std::vector<Complex> q(count);
    q[0] = Complex(std::cyl_bessel_j(1.0, x), -std::cyl_neumann(1.0, x)) / first;
    for (int n = 1; n < count; n++) q[n] = 2.0 * n / x - 1.0 / q[n - 1];
    return q;
}

namespace {
struct Waves {
    const FemProblem& p;
    const Mesh& mesh;
    FemSolution& out;
    const double k;                              // 1/m
    const dvec2 center, along;                   // direction of the wave that arrives
    std::vector<dvec2> points;
    std::vector<Spot> spots;

    Complex arriving(const dvec2& q) const { return std::polar(p.arrives, -k * glm::dot(q, along)); }

    struct Matter { Complex a, b; bool metal, source; };
    std::vector<Matter> matter;                  // of each part, and of the air at the end
    const Matter& of(int t) const { const int r = mesh.triangles[t].region; return matter[r < 0 ? matter.size() - 1 : r]; }

    void run() {
        for (const FemPart& q : p.parts) {
            Complex e;
            waveIndex(q.material, p.frequency, &e);
            const bool source = q.driven;        // a current in the air. Its material does not count
            matter.push_back({source ? 1.0 : p.flat ? 1.0 / e : 1 / q.material.mu, source ? 1.0 : p.flat ? Complex(q.material.mu) : e, !source && reflects(q.material), source});
        }
        matter.push_back({1, 1, false, false});
        const int count = (int)mesh.triangles.size();
        points.resize(mesh.points.size());
        for (size_t i = 0; i < points.size(); i++) points[i] = mesh.points[i] * p.unit;
        spots.resize((size_t)count * 7);
        parallelFor((count + 511) / 512, [&](int block) {
            for (int t = block * 512; t < std::min(count, (block + 1) * 512); t++) {
                dvec2 c[6];
                for (int i = 0; i < 6; i++) c[i] = points[mesh.triangles[t].v[i]];
                for (int n = 0; n < 7; n++) spots[(size_t)t * 7 + n] = spot(c, QUAD[n][0], QUAD[n][1], QUAD[n][2]);
            }
        });
        std::vector<double> areas(p.parts.size(), 0);
        for (int t = 0; t < count; t++) if (const int r = mesh.triangles[t].region; r >= 0) for (int n = 0; n < 7; n++) areas[r] += spots[(size_t)t * 7 + n].w;

        // Unknowns
        std::vector<int> number(points.size(), -1);
        std::vector<char> used(points.size(), 0), zero(points.size(), 0);
        for (int t = 0; t < count; t++) for (const int v : mesh.triangles[t].v) { if (!of(t).metal) used[v] = 1; else if (!p.flat) zero[v] = 1; }
        int n = 0;
        for (size_t i = 0; i < points.size(); i++) if (used[i] && !zero[i]) number[i] = n++;
        out.unknowns = n;
        if (!n) { out.error = "There is nothing to calculate"; return; }

        // The circle
        const double R = mesh.radius * p.unit, x = k * R;
        const int most = std::min((int)std::ceil(x + 5 * std::cbrt(x) + 8), std::max((int)mesh.rim.size() * 9 / 10, 4)), waves = 2 * most + 1;
        Complex first;
        const std::vector<Complex> next = hankel(x, most + 1, first);
        std::vector<int> rim, index(points.size(), -1);
        for (const Mesh::Side& s : mesh.rim) for (const int v : {s.a, s.b, s.middle}) if (index[v] < 0) { index[v] = (int)rim.size(); rim.push_back(v); }
        const int m = (int)rim.size();
        std::vector<double> shape((size_t)waves * m, 0);
        std::vector<Complex> pushed(m, 0), arrived(waves, 0);         // of the wave that arrives: its slope, and its part in each function
        static const double G[4][2] = {{0.0694318442029737, 0.1739274225687269}, {0.3300094782075719, 0.3260725774312731}, {0.6699905217924281, 0.3260725774312731}, {0.9305681557970263, 0.1739274225687269}};
        for (const Mesh::Side& s : mesh.rim) for (const auto& [t, w] : G) {
            const double f[3] = {(1 - t) * (1 - 2 * t), t * (2 * t - 1), 4 * t * (1 - t)}, d[3] = {4 * t - 3, 4 * t - 1, 4 - 8 * t};
            const int v[3] = {s.a, s.b, s.middle};
            dvec2 q(0), way(0);
            for (int i = 0; i < 3; i++) { q += points[v[i]] * f[i]; way += points[v[i]] * d[i]; }
            const double length = glm::length(way) * w, angle = std::atan2(q.y - center.y, q.x - center.x);
            const dvec2 normal(std::cos(angle), std::sin(angle));
            const Complex in = arriving(q), slope = Complex(0, -k * glm::dot(normal, along)) * in;
            for (int h = 0; h < waves; h++) {
                const double value = h % 2 ? std::cos((h + 1) / 2 * angle) : std::sin(h / 2 * angle) + (h == 0);
                arrived[h] += value * in * length;
                for (int i = 0; i < 3; i++) shape[(size_t)h * m + index[v[i]]] += value * f[i] * length;
            }
            for (int i = 0; i < 3; i++) pushed[index[v[i]]] += slope * f[i] * length;
        }
        std::vector<Complex> weight(waves);      // slope / value, by 1 / the integral of the square of the function
        for (int h = 0; h < waves; h++) { const int o = (h + 1) / 2; weight[h] = k * ((double)o / x - next[o]) / ((h ? PI : 2 * PI) * R); }

        // Matrix
        std::vector<std::pair<int, int>> places;
        for (int t = 0; t < count; t++) if (!of(t).metal) { const auto& v = mesh.triangles[t].v; for (int i = 0; i < 6; i++) for (int j = 0; j <= i; j++) if (number[v[i]] >= 0 && number[v[j]] >= 0) places.push_back({number[v[i]], number[v[j]]}); }
        for (const int a : rim) for (const int b : rim) if (a >= b && number[a] >= 0 && number[b] >= 0) places.push_back({number[a], number[b]});
        Symmetric<Complex> matrix;
        matrix.pattern(n, places);
        matrix.clear();
        std::vector<Complex> right(n, 0);
        for (int t = 0; t < count; t++) if (!of(t).metal) {
            const auto& v = mesh.triangles[t].v;
            const Matter& q = of(t);
            const int r = mesh.triangles[t].region;
            const Complex source = q.source ? -Complex(0, k) * (p.flat ? 1 : OHM) * std::polar(p.parts[r].amperes / areas[r], p.parts[r].phase) : 0;
            Complex local[6][6] = {};
            for (int g = 0; g < 7; g++) {
                const Spot& s = spots[(size_t)t * 7 + g];
                for (int i = 0; i < 6; i++) {
                    for (int j = 0; j <= i; j++) local[i][j] += s.w * (q.a * glm::dot(s.g[i], s.g[j]) - k * k * q.b * s.n[i] * s.n[j]);
                    if (number[v[i]] >= 0) right[number[v[i]]] += source * s.n[i] * s.w;
                }
            }
            for (int i = 0; i < 6; i++) for (int j = 0; j <= i; j++) if (number[v[i]] >= 0 && number[v[j]] >= 0) matrix.add(matrix.position(number[v[i]], number[v[j]]), local[i][j]);
        }
        parallelRim(m, waves, shape, weight, rim, number, matrix);
        for (int i = 0; i < m; i++) if (const int a = number[rim[i]]; a >= 0) {
            right[a] += pushed[i];
            for (int h = 0; h < waves; h++) right[a] -= weight[h] * shape[(size_t)h * m + i] * arrived[h];
        }
        if (!matrix.factor()) { out.error = "This problem has no single solution"; return; }
        std::vector<Complex> solved = matrix.solve(right);
        double wrong = matrix.refine(right, solved);
        for (int i = 0; i < 4 && wrong > 1e-9; i++) wrong = matrix.refine(right, solved);
        if (!(wrong < 1e-6)) out.warning = "The equations were not solved well";
        out.value.assign(points.size(), 0);
        for (size_t i = 0; i < points.size(); i++) if (number[i] >= 0) out.value[i] = solved[number[i]];
        out.flux = out.value;

        // The other field: 377 H, or E when H is along z
        const auto fieldOf = [&](const Spot& s, int t) -> FemSolution::Field {
            const Matter& q = of(t);
            if (q.metal) return {0, 0};
            Complex x(0), y(0);
            for (int i = 0; i < 6; i++) { const Complex v = out.value[mesh.triangles[t].v[i]]; x += s.g[i].x * v; y += s.g[i].y * v; }
            const Complex c = Complex(0, (p.flat ? -1 : 1) / k) * q.a;
            return {c * y, -c * x};
        };
        smoothField(out, points, spots, fieldOf);
        out.parts.assign(p.parts.size(), {});
        for (size_t r = 0; r < areas.size(); r++) out.parts[r].area = out.parts[r].volume = areas[r];
        out.wrong.assign(count, 0);
        double all = 0, sum = 0;
        for (int t = 0; t < count; t++) if (!of(t).metal) {
            const Matter& q = of(t);
            const int r = mesh.triangles[t].region;
            for (int g = 0; g < 7; g++) {
                const Spot& s = spots[(size_t)t * 7 + g];
                const FemSolution::Field f = fieldOf(s, t);
                FemSolution::Field smooth{0, 0};
                Complex u(0);
                for (int i = 0; i < 6; i++) { const auto& e = out.field[out.smooth[(size_t)t * 6 + i]]; smooth.x += s.n[i] * e.x; smooth.y += s.n[i] * e.y; u += s.n[i] * out.value[mesh.triangles[t].v[i]]; }
                const double d = s.w * (std::norm(f.x - smooth.x) + std::norm(f.y - smooth.y)) / std::abs(q.a), strength = std::norm(f.x) + std::norm(f.y);
                out.wrong[t] += d; sum += d;
                all += s.w * strength / std::abs(q.a);
                if (r < 0) continue;
                auto& part = out.parts[r];
                part.highest = std::max(part.highest, std::sqrt(p.flat ? strength : std::norm(u)));
                part.mean += s.w * std::sqrt(p.flat ? strength : std::norm(u));
                if (q.source) {                  // - E J* / 2
                    const Complex j = std::polar(p.parts[r].amperes / areas[r], p.parts[r].phase);
                    part.linkage += u * s.w / areas[r];
                    out.entered -= 0.5 * s.w * (u * std::conj(j)).real() / (p.flat ? OHM : 1);
                } else {
                    const double loss = p.flat ? (1.0 / q.a).imag() * strength : q.b.imag() * std::norm(u);
                    part.lost -= 0.5 * k / OHM * loss * s.w;
                }
            }
        }
        for (auto& part : out.parts) { if (part.area > 0) part.mean /= part.area; out.absorbed += part.lost; }
        out.lost = out.absorbed;
        for (double& w : out.wrong) w /= std::max(all, 1e-300);
        out.error2 = sum / std::max(all, 1e-300);
        for (const Complex& v : out.value) out.highest = std::max(out.highest, std::abs(v));

        // The waves that go away
        out.far.assign(waves, 0); out.beam.assign(waves, 0);
        Complex size = first;                    // H_o(x), which grows without end
        for (int h = 0; h < waves; h++) {
            const int o = (h + 1) / 2;
            if (h % 2) size *= next[o - 1];
            Complex c = -arrived[h];
            for (int i = 0; i < m; i++) c += shape[(size_t)h * m + i] * out.value[rim[i]];
            const double square = (h ? PI : 2 * PI) * R;
            out.far[h] = c /= square;
            if (!std::isfinite(std::abs(size))) continue;
            static const Complex turn[4] = {1, {0, 1}, -1, {0, -1}};
            out.beam[h] = c / size * turn[o % 4];
            out.radiated += std::norm(c / size) * (h ? PI : 2 * PI) / (PI * k * OHM);
        }
        locate(out);
    }

    static void parallelRim(int m, int waves, const std::vector<double>& shape, const std::vector<Complex>& weight, const std::vector<int>& rim, const std::vector<int>& number, Symmetric<Complex>& matrix) {
        parallelFor(m, [&](int i) {
            const int a = number[rim[i]];
            if (a < 0) return;
            std::vector<Complex> row(m, 0);
            for (int h = 0; h < waves; h++) { const Complex w = weight[h] * shape[(size_t)h * m + i]; const double* s = &shape[(size_t)h * m]; for (int j = 0; j < m; j++) row[j] += w * s[j]; }
            for (int j = 0; j < m; j++) if (const int b = number[rim[j]]; b >= 0 && a >= b) matrix.add(matrix.position(a, b), -row[j]);
        });
    }
};
} // namespace

std::shared_ptr<FemSolution> solveWave(const FemProblem& problem, std::shared_ptr<const Mesh> mesh) {
    auto s = std::make_shared<FemSolution>();
    s->mesh = mesh;
    s->problem = problem;
    Waves{s->problem, *mesh, *s, 2 * PI * problem.frequency / LIGHT, mesh->center * problem.unit, dvec2(std::cos(problem.angle), std::sin(problem.angle)), {}, {}, {}}.run();
    return s;
}

void FemSolution::waveOutside(const dvec2& place, Complex& v, Field& f) const {
    v = 0; f = {0, 0};
    if (far.empty()) return;
    const double k = 2 * PI * problem.frequency / LIGHT, R = mesh->radius * problem.unit;
    const dvec2 q = (place - mesh->center) * problem.unit, along(std::cos(problem.angle), std::sin(problem.angle));
    const double r = std::max(glm::length(q), R * 0.99);
    const int most = (int)far.size() / 2;
    Complex a, b;
    const std::vector<Complex> here = hankel(k * r, most + 1, a), there = hankel(k * R, most + 1, b);
    const Complex turn(q.x / r, q.y / r);
    Complex size = a / b, now = 1, out(0), around(0);        // slopes along r, and along the circle
    for (int o = 0; o <= most; o++) {
        const Complex c = o ? far[2 * o - 1] : far[0], s = o ? far[2 * o] : 0;
        const Complex value = (c * now.real() + s * now.imag()) * size;
        v += value;
        out += value * k * ((double)o / (k * r) - here[o]);
        around += (s * now.real() - c * now.imag()) * size * (double)o / r;
        size *= here[o] / there[o];
        now *= turn;
    }
    const Complex in = std::polar(problem.arrives, -k * glm::dot(q + mesh->center * problem.unit, along)), dx = out * turn.real() - around * turn.imag() - Complex(0, k * along.x) * in, dy = out * turn.imag() + around * turn.real() - Complex(0, k * along.y) * in;
    v += in;
    const Complex c(0, (problem.flat ? -1 : 1) / k);
    f = {c * dy, -c * dx};
}

std::vector<Complex> FemSolution::waveCircle(double radius, int count, double from, double step) const {
    const double k = 2 * PI * problem.frequency / LIGHT, r = radius * problem.unit;
    const int most = (int)far.size() / 2;
    Complex a, b;
    const std::vector<Complex> here = hankel(k * r, most + 1, a), there = hankel(k * mesh->radius * problem.unit, most + 1, b);
    std::vector<Complex> size(most + 1), all(count);
    size[0] = a / b;
    for (int o = 1; o <= most; o++) size[o] = size[o - 1] * here[o - 1] / there[o - 1];
    const dvec2 along(std::cos(problem.angle), std::sin(problem.angle));
    parallelFor(count, [&](int i) {
        const Complex turn = std::polar(1.0, from + i * step);
        const dvec2 q = mesh->center * problem.unit + r * dvec2(turn.real(), turn.imag());
        Complex now = 1, v = std::polar(problem.arrives, -k * glm::dot(q, along));
        for (int o = 0; o <= most; o++, now *= turn) v += size[o] * (o ? far[2 * o - 1] * now.real() + far[2 * o] * now.imag() : far[0]);
        all[i] = v;
    });
    return all;
}

double FemSolution::pattern(double angle) const {
    Complex sum(0);
    double all = 0;
    for (size_t h = 0; h < beam.size(); h++) {
        const int o = (int)(h + 1) / 2;
        sum += beam[h] * (h % 2 ? std::cos(o * angle) : h ? std::sin(o * angle) : 1.0);
        all += std::norm(beam[h]) * (h ? 0.5 : 1);
    }
    return all > 0 ? std::norm(sum) / all : 0;
}
