// A field that does not change, or that alternates: iron that saturates, forces, inductances and heat. See fem.h
#include "physics/fem/fem_solver.h"

using glm::dvec2;
using Complex = std::complex<double>;
using namespace fem;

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

void fem::smoothField(FemSolution& out, const std::vector<dvec2>& points, const std::vector<Spot>& spots, const std::function<FemSolution::Field(const Spot&, int)>& fieldOf) {
    const Mesh& mesh = *out.mesh;
    const int count = (int)mesh.triangles.size();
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
}

void fem::locate(FemSolution& out) {
    const Mesh& mesh = *out.mesh;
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

bool FemSolution::at(const dvec2& place, Complex& v, Field& f, int& region, Complex* change) const {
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
    if (change && !rate.empty()) { *change = 0; for (int i = 0; i < 6; i++) *change += s[i] * rate[mesh->triangles[best].v[i]]; }
    for (int i = 0; i < 6; i++) { const Field& e = field[smooth[(size_t)best * 6 + i]]; v += s[i] * value[mesh->triangles[best].v[i]]; f.x += s[i] * e.x; f.y += s[i] * e.y; }
    return true;
}

void FemSolution::outside(const dvec2& place, Complex& v, Field& f) const {
    if (problem.kind == FemProblem::Wave) return waveOutside(place, v, f);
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

Complex FemSolution::current(const dvec2& place, int region, Complex a, Complex change) const {
    if (region < 0 || problem.kind != FemProblem::Magnetic) return 0;
    const FemPart& q = problem.parts[region];
    if (!((problem.frequency > 0 || !rate.empty()) && q.solid && q.material.conductivity > 0)) return q.all(problem.frequency > 0) / parts[region].area;
    return q.material.conductivity * (parts[region].volts * (problem.axial ? 1 / (2 * PI * std::max(place.x, 1e-12) * problem.unit) : 1 / problem.depth) - (rate.empty() ? Complex(0, 2 * PI * problem.frequency) * a : change));
}

// The currents of the windings. With 1 A in each one, the flux through all of them gives the inductances L, and then
// (R + j w L + 1/(j w C)) I = V - j w (flux of everything else)
static void solveWindings(FemProblem& p, const std::shared_ptr<const Mesh>& mesh, FemSolution& out) {
    const size_t n = p.windings.size();
    const double omega = 2 * PI * p.frequency;
    out.windings.assign(n, {});
    for (FemPart& q : p.parts) if (q.winding >= 0) { q.amperes = 0; q.phase = 0; q.driven = true; q.solid = false; }
    // The flux through each winding
    const auto linkages = [&](const FemProblem& problem) {
        FemSolution s;
        s.mesh = mesh; s.problem = problem;
        omega > 0 ? Solver<Complex>(s.problem, *mesh, s).run() : Solver<double>(s.problem, *mesh, s).run();
        if (!s.error.empty()) out.error = s.error;
        std::vector<Complex> flux(n, 0);
        for (size_t r = 0; r < p.parts.size(); r++) {
            const FemPart& q = p.parts[r];
            if (q.winding < 0 || mesh->empty[r]) continue;
            flux[q.winding] += q.sense * s.parts[r].linkage;
            // The current is the same in all its section
            if (const double area = s.parts[r].area; q.material.conductivity > 0 && problem.parts[r].amperes != 0) out.windings[q.winding].resistance += q.turns * q.turns * s.parts[r].volume / (q.material.conductivity * area * area);
        }
        return flux;
    };
    Eigen::MatrixXcd Z = Eigen::MatrixXcd::Zero(n, n);
    Eigen::VectorXcd V = Eigen::VectorXcd::Zero(n);
    if (omega > 0) {
        out.inductance.assign(n * n, 0);
        FemProblem one = p;
        one.outside = dvec2(0);
        for (size_t k = 0; k < n; k++) {
            for (FemPart& q : one.parts) { q.amperes = q.winding == (int)k ? q.sense * q.turns : 0; q.material.remanence = dvec2(0); }
            const auto flux = linkages(one);
            for (size_t i = 0; i < n; i++) { out.inductance[i * n + k] = flux[i]; Z(i, k) = Complex(0, omega) * flux[i]; }
        }
        if (p.outside != dvec2(0) || std::any_of(p.parts.begin(), p.parts.end(), [](const FemPart& q) { return q.amperes != 0; })) {
            const auto flux = linkages(p);
            for (size_t i = 0; i < n; i++) V(i) -= Complex(0, omega) * flux[i];
        }
    } else {                                                       // only the resistances matter. Any current gives them
        FemProblem one = p;
        one.outside = dvec2(0);
        for (FemPart& q : one.parts) { q.amperes = q.winding >= 0 ? 1 : 0; q.material.saturation = 0; }
        linkages(one);
    }
    const Eigen::VectorXcd others = V;
    for (size_t k = 0; k < n; k++) {
        const FemWinding& w = p.windings[k];
        if (w.open || (w.farads > 0 && omega == 0)) { Z.row(k).setZero(); Z(k, k) = 1; V(k) = 0; continue; }       // open: no current
        Z(k, k) += w.ohms + out.windings[k].resistance;
        if (w.farads > 0) Z(k, k) += 1.0 / Complex(0, omega * w.farads);
        V(k) += omega > 0 ? std::polar(1.0, w.phase) * w.volts : w.volts;
        if (std::abs(Z(k, k)) == 0) { out.error = "The winding " + std::to_string(w.number) + " has no resistance, and its current would have no end"; return; }
    }
    const Eigen::VectorXcd I = Z.fullPivLu().solve(V);
    const double half = omega > 0 ? 0.5 : 1;
    for (size_t k = 0; k < n; k++) {
        const FemWinding& w = p.windings[k];
        auto& r = out.windings[k];
        r.amperes = I(k);
        if (!std::isfinite(std::abs(r.amperes))) { out.error = "The circuit of the windings has no solution"; return; }
        const Complex source = omega > 0 ? std::polar(1.0, w.phase) * w.volts : w.volts;
        r.volts = source - r.amperes * (w.ohms + (w.farads > 0 && omega > 0 ? 1.0 / Complex(0, omega * w.farads) : Complex(0)));
        r.gives = half * (source * std::conj(r.amperes)).real();
        r.load = half * w.ohms * std::norm(r.amperes);
    }
    // An open one still has a voltage
    if (omega > 0) for (size_t i = 0; i < n; i++) if (p.windings[i].open) {
        Complex sum = 0;
        for (size_t k = 0; k < n; k++) sum += Complex(0, omega) * out.inductance[i * n + k] * I(k);
        out.windings[i].volts = sum - others(i);
    }
    for (FemPart& q : p.parts) if (q.winding >= 0) { const Complex i = I(q.winding) * q.sense * q.turns; q.amperes = omega > 0 ? std::abs(i) : i.real(); q.phase = omega > 0 ? std::arg(i) : 0; }
}

std::shared_ptr<FemSolution> solveFem(const FemProblem& problem, std::shared_ptr<const Mesh> mesh, const FemSolution* before) {
    auto s = std::make_shared<FemSolution>();
    s->mesh = mesh;
    s->problem = problem;
    s->problem.parts.resize(mesh->empty.size());
    if (problem.kind == FemProblem::Magnetic && !problem.windings.empty()) { solveWindings(s->problem, mesh, *s); if (!s->error.empty()) return s; }
    if (problem.kind == FemProblem::Wave) return solveWave(s->problem, mesh);
    if (problem.kind == FemProblem::Magnetic && problem.frequency > 0) Solver<Complex>(s->problem, *mesh, *s).run();
    else { Solver<double> one(s->problem, *mesh, *s); one.before = before; one.run(); }
    if (problem.kind == FemProblem::Magnetic && problem.frequency > 0 && s->warning.empty()) for (size_t r = 0; r < problem.parts.size(); r++)
        if (const FemMaterial& m = problem.parts[r].material; m.saturation > 0 && s->parts[r].mean > 0.8 * m.saturation) s->warning = "The iron would saturate. With one frequency this is not calculated, and the real currents are larger. In time it is";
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
