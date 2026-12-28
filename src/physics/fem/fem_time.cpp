// Magnetic fields and heat that change with time, with iron that saturates at each moment.
//
// Each step is implicit and of second order: dA/dt = (3 A - 4 A1 + A2) / (2 h), and the first one is dA/dt = (A - A0) / h. The field
// gives a large sparse matrix K. The current of each winding and the voltage of each solid conductor are a few unknowns more, e:
//     K(A) A - C e = sources          the field
//     B A + D e = g                   v = R i + d(flux)/dt + q / C of a winding, or the sum of the current of a solid piece
// Only K is factored, and then the few unknowns are found with a small matrix.
#include "physics/fem/fem_solver.h"

using namespace fem;

std::shared_ptr<FemSolution> FemMovie::at(int k) const {
    if (frames.empty() || !base) return nullptr;
    const FemFrame& f = *frames[std::clamp(k, 0, (int)frames.size() - 1)];
    auto s = std::make_shared<FemSolution>(*base);
    const bool turns = s->problem.kind == FemProblem::Magnetic && s->problem.axial;
    s->value.assign(f.value.begin(), f.value.end());
    s->rate.assign(f.rate.begin(), f.rate.end());
    s->flux = s->value;
    if (turns) for (size_t i = 0; i < s->flux.size(); i++) s->flux[i] *= 2 * PI * s->mesh->points[i].x * s->problem.unit;
    for (size_t i = 0; i < s->field.size(); i++) s->field[i] = {(double)f.field[i].x, (double)f.field[i].y};
    s->parts = f.parts; s->windings = f.windings;
    s->far.assign(f.far.begin(), f.far.end());
    for (size_t i = 0; i < f.amperes.size(); i++) s->problem.parts[i].amperes = f.amperes[i];
    s->energy = f.energy; s->coenergy = f.coenergy; s->lost = f.lost; s->highest = f.highest; s->net = f.net;
    return s;
}

int FemMovie::nearest(double time) const {
    int best = 0;
    for (size_t i = 1; i < frames.size(); i++) if (std::fabs(frames[i]->time - time) < std::fabs(frames[best]->time - time)) best = (int)i;
    return best;
}

namespace {

struct Unknown {                                 // a winding, or a solid conductor
    bool winding;
    int index;
    std::vector<double> column, row;             // of C, and of the flux in the equation. They are different only when the currents do not cancel
    double own = 0;                              // resistance of the wire, or conductance of the solid
    double charge = 0, before = 0;               // of the capacitor, in the last two steps
    double value = 0;
};

struct March {
    FemProblem problem;
    std::shared_ptr<const Mesh> mesh;
    FemSolution out;
    Solver<double> solver;
    std::vector<Unknown> few;
    const double step, omega;
    std::vector<double> x, solved, last, older;
    double scale = 0;
    bool factored = false;
    int tries = 0;                               // of Newton, in all the steps

    March(const FemProblem& p, const std::shared_ptr<const Mesh>& m, double h) : problem(still(p)), mesh(m), solver(problem, *mesh, out), step(h), omega(2 * PI * p.frequency) {
        out.mesh = mesh;
        solver.step = h;
    }
    static FemProblem still(FemProblem p) { p.frequency = 0; return p; }

    // A formula can have jumps, and then its value at one moment of each step would change its mean. This is the mean around t
    double mean(const std::function<double(double)>& f, double t) const {
        double sum = 0;
        for (int i = 0; i < 32; i++) sum += f(std::max(t + ((i + 0.5) / 32 - 0.5) * step, 0.0));
        return sum / 32;
    }
    double source(const FemWinding& w, double t) const { return w.voltsAt ? mean(w.voltsAt, t) : w.volts * std::cos(omega * t + w.phase); }
    double ohms(const FemWinding& w, double t) const { return std::max(w.ohmsAt ? mean(w.ohmsAt, t) : w.ohms, 0.0); }

    // The currents that are known. on: false before the first moment
    void currents(double t, bool on) {
        for (FemPart& q : problem.parts) if (q.winding < 0) q.amperes = !on ? 0 : q.amperesAt ? mean(q.amperesAt, t) : known_[&q - problem.parts.data()] * std::cos(omega * t + q.phase);
    }
    std::vector<double> known_;

    void apply() {                               // the currents of the windings
        for (const Unknown& u : few) if (u.winding) { for (FemPart& q : problem.parts) if (q.winding == u.index) q.amperes = u.value * q.sense * q.turns; }
            else solver.voltages[u.index] = u.value;
    }
    void residual() {
        apply();
        solver.spread(solved);
        solver.assemble(&solver.x);
        for (const Unknown& u : few) if (!u.winding && u.value != 0) for (int i = 0; i < solver.n; i++) solver.right[i] += u.column[i] * u.value;
    }
    double norm(const std::vector<double>& v) const { double s = 0; for (const double a : v) s += a * a; return std::sqrt(s); }

    bool prepare() {
        auto& s = solver;
        const size_t parts = problem.parts.size();
        for (FemPart& q : problem.parts) { known_.push_back(q.amperes); if (q.winding >= 0) { q.solid = false; q.driven = true; q.amperes = 0; } }
        s.voltages.assign(parts, 0);
        s.geometry();
        s.areas.assign(parts, 0); s.volumes.assign(parts, 0);
        for (size_t t = 0; t < mesh->triangles.size(); t++) if (const int r = mesh->triangles[t].region; r >= 0) for (int k = 0; k < 7; k++) { s.areas[r] += s.spots[t * 7 + k].w; s.volumes[r] += s.size[t * 7 + k]; }
        s.stepping = true;
        s.unknowns();
        if (!s.n) { out.error = "There is nothing to calculate"; return false; }
        s.farAway();
        s.prepare();
        s.stepping = false;
        // The first state: magnets and outside fields, without currents
        s.past.assign(s.points.size(), 0);
        if (s.heat) {
            x.assign(s.points.size(), problem.air);
            for (size_t t = 0; t < mesh->triangles.size(); t++) if (const int r = mesh->triangles[t].region; r >= 0 && std::isfinite(problem.parts[r].start)) for (const int v : mesh->triangles[t].v) x[v] = problem.parts[r].start;
            solved.assign(s.n, 0);
            for (size_t i = 0; i < x.size(); i++) if (s.number[i] >= 0) solved[s.number[i]] = x[i];
            s.spread(solved);
            x = s.x;
        } else {
            currents(0, false);
            s.assemble(nullptr);
            if (!s.matrix.factor()) { out.error = "This problem has no single solution"; return false; }
            solved = s.matrix.solve(s.right);
            s.spread(solved);
            if (s.saturates) s.newton(solved);
            x = s.x;
        }
        s.stepping = true;
        last = older = x;
        if (s.magnetic) columns();
        return true;
    }

    void columns() {
        const auto& s = solver;
        for (size_t k = 0; k < problem.windings.size(); k++) if (!problem.windings[k].open) { Unknown u{true, (int)k}; few.push_back(u); }
        for (size_t r = 0; r < problem.parts.size(); r++) if (s.eddy(&problem.parts[r]) && !mesh->empty[r] && (problem.parts[r].driven || !s.axial)) few.push_back({false, (int)r});
        for (Unknown& u : few) {
            u.column.assign(s.n, 0);
            double total = 0;
            for (size_t t = 0; t < mesh->triangles.size(); t++) {
                const int r = mesh->triangles[t].region;
                if (r < 0) continue;
                const FemPart& q = problem.parts[r];
                if (u.winding ? q.winding != u.index : r != u.index) continue;
                const double each = u.winding ? q.sense * q.turns / s.areas[r] : q.material.conductivity;
                for (int k = 0; k < 7; k++) {
                    const Spot& p = s.spots[t * 7 + k];
                    const double w = u.winding ? s.size[t * 7 + k] : p.w;
                    for (int i = 0; i < 6; i++) if (const int a = s.number[mesh->triangles[t].v[i]]; a >= 0) u.column[a] += w * each * p.n[i];
                    if (!u.winding) u.own += p.w * each * (s.axial ? 1 / (2 * PI * p.p.x) : 1 / problem.depth);
                }
            }
            u.row = u.column;
            if (u.winding) for (size_t r = 0; r < problem.parts.size(); r++) if (const FemPart& q = problem.parts[r]; q.winding == u.index && !mesh->empty[r]) {
                total += q.sense * q.turns;
                if (q.material.conductivity > 0) u.own += q.turns * q.turns * s.volumes[r] / (q.material.conductivity * s.areas[r] * s.areas[r]);
            }
            // A current that does not return leaves through the circle, see Solver::edge
            if (u.winding && !s.axial && total != 0) for (size_t i = 0; i < s.rimPoints.size(); i++) if (const int a = s.number[s.rimPoints[i]]; a >= 0) u.column[a] -= total / (2 * PI * mesh->radius * problem.unit) * s.harmonics[0].b[i];
        }
    }

    double along(const std::vector<double>& row, const std::vector<double>& v) const {       // v: of each point
        double sum = 0;
        for (size_t i = 0; i < v.size(); i++) if (const int a = solver.number[i]; a >= 0) sum += row[a] * v[i];
        return sum;
    }

    // From t - step to t
    bool advance(double t, bool first) {
        auto& s = solver;
        s.rise = first ? 1 : 1.5;
        for (size_t i = 0; i < x.size(); i++) s.past[i] = first ? last[i] : 2 * last[i] - 0.5 * older[i];
        currents(t, true);
        const int m = (int)few.size();
        Eigen::MatrixXd D = Eigen::MatrixXd::Zero(m, m);
        std::vector<double> g(m);
        const auto pastCharge = [&](const Unknown& u) { return first ? u.charge : 2 * u.charge - 0.5 * u.before; };
        for (int k = 0; k < m; k++) {
            const Unknown& u = few[k];
            const double old = along(u.row, s.past) / step;
            if (u.winding) {
                const FemWinding& w = problem.windings[u.index];
                D(k, k) = u.own + ohms(w, t);
                g[k] = source(w, t) + old;
                if (w.farads > 0) { D(k, k) += step / (s.rise * w.farads); g[k] -= pastCharge(u) / (s.rise * w.farads); }
            } else { D(k, k) = u.own; g[k] = problem.parts[u.index].amperes - old; }
        }
        const double slope = s.rise / step;
        const auto sign = [&](int k) { return few[k].winding ? slope : -slope; };
        // The start is what it would be if it kept changing in the same way
        for (int i = 0; i < (int)x.size(); i++) if (const int a = s.number[i]; a >= 0) solved[a] = first || s.saturates ? last[i] : 2 * last[i] - older[i];
        residual();
        std::vector<std::vector<double>> Z(m);
        std::vector<double> more(s.n), start(s.n), from(m);
        double wrong = norm(s.right);
        scale = std::max(scale * 0.999, wrong);
        int k = 0;
        for (; k < 40; k++) {
            const bool again = s.saturates || !factored;
            if (again) { if (!s.matrix.factor()) return false; factored = true; }
            std::vector<double> y = s.matrix.solve(s.right);
            Eigen::VectorXd missing(m), change(m);
            if (m) {
                Eigen::MatrixXd small = D;
                for (int i = 0; i < m; i++) if (again || Z[i].empty()) Z[i] = s.matrix.solve(few[i].column);
                for (int i = 0; i < m; i++) {
                    double now = 0, next = 0;
                    for (int a = 0; a < s.n; a++) { now += few[i].row[a] * solved[a]; next += few[i].row[a] * y[a]; }
                    missing(i) = g[i] - sign(i) * (now + next) - D(i, i) * few[i].value;
                    for (int j = 0; j < m; j++) { double sum = 0; for (int a = 0; a < s.n; a++) sum += few[i].row[a] * Z[j][a]; small(i, j) += sign(i) * sum; }
                }
                change = small.partialPivLu().solve(missing);
                for (int j = 0; j < m; j++) for (int a = 0; a < s.n; a++) y[a] += Z[j][a] * change(j);
            }
            start = solved;
            for (int j = 0; j < m; j++) from[j] = few[j].value;
            // The energy goes down in this direction until "downhill" is 0
            const auto downhill = [&] { double sum = 0; for (int a = 0; a < s.n; a++) sum += y[a] * s.right[a]; return sum; };
            const auto go = [&](double part) {
                for (int a = 0; a < s.n; a++) solved[a] = start[a] + part * y[a];
                for (int j = 0; j < m; j++) few[j].value = from[j] + part * change(j);
                residual();
                return downhill();
            };
            double begin = downhill(), now = go(1);
            if (!s.saturates) { wrong = norm(s.right); break; }
            if (k > 0 && begin > 0 && now < -0.5 * begin) {
                double low = 0, high = 1, atLow = begin, atHigh = now;
                for (int j = 0; j < 20 && std::fabs(now) > 0.3 * begin; j++) {
                    const double part = std::clamp(low + (high - low) * atLow / (atLow - atHigh), low + 0.1 * (high - low), high - 0.1 * (high - low));
                    now = go(part);
                    if (now > 0) { low = part; atLow = now; } else { high = part; atHigh = now; }
                }
            }
            const double next = norm(s.right);
            scale = std::max(scale, k ? 0.0 : next);
            tries++;
            const bool small = next < 1e-7 * scale || (next < 1e-5 * scale && next > 0.5 * wrong);
            wrong = next;
            if (small) break;
        }
        if (k == 40 && wrong > 1e-3 * scale) out.warning = "The iron saturates too much in some steps, and they are not precise";
        for (const double v : solved) if (!std::isfinite(v)) return false;
        for (Unknown& u : few) if (u.winding) if (const FemWinding& w = problem.windings[u.index]; w.farads > 0) { const double q = (step * u.value + pastCharge(u)) / s.rise; u.before = u.charge; u.charge = q; }
        older = last; last = s.x; x = s.x;
        if (first) factored = false;             // the next one has another matrix
        return true;
    }

    // The voltage at the ends of each winding
    double ends(size_t k, double t, bool on) const {
        const FemWinding& w = problem.windings[k];
        if (!on) return 0;
        for (const Unknown& u : few) if (u.winding && u.index == (int)k) return source(w, t) - u.value * ohms(w, t) - (w.farads > 0 ? u.charge / w.farads : 0);
        double sum = 0;                          // open: only the change of its flux
        for (size_t t2 = 0; t2 < mesh->triangles.size(); t2++) if (const int r = mesh->triangles[t2].region; r >= 0 && problem.parts[r].winding == (int)k) for (int q = 0; q < 7; q++) {
            const Spot& p = solver.spots[t2 * 7 + q];
            double change = 0;
            for (int i = 0; i < 6; i++) { const int v = mesh->triangles[t2].v[i]; change += p.n[i] * (solver.rise * x[v] - solver.past[v]) / step; }
            sum += problem.parts[r].sense * problem.parts[r].turns / solver.areas[r] * solver.size[t2 * 7 + q] * change;
        }
        return sum;
    }

    std::shared_ptr<FemFrame> frame(double t, bool on, const std::vector<double>& volts) {
        const std::string warning = out.warning;
        const int unknowns = out.unknowns;
        out = FemSolution();
        out.mesh = mesh; out.warning = warning; out.unknowns = unknowns;
        apply();
        solver.x = x;
        if (!on) for (size_t i = 0; i < x.size(); i++) solver.past[i] = solver.rise * x[i];
        solver.results(solved);
        auto f = std::make_shared<FemFrame>();
        f->time = t; f->energy = out.energy; f->coenergy = out.coenergy; f->lost = out.lost; f->highest = out.highest; f->net = out.net.real();
        for (const auto& v : out.value) f->value.push_back((float)v.real());
        for (const auto& v : out.rate) f->rate.push_back((float)v.real());
        for (const auto& v : out.field) f->field.push_back({(float)v.x.real(), (float)v.y.real()});
        for (const auto& v : out.far) f->far.push_back(v.real());
        f->parts = out.parts;
        for (const FemPart& q : problem.parts) f->amperes.push_back(q.amperes);
        f->windings.assign(problem.windings.size(), {});
        for (size_t k = 0; k < volts.size(); k++) f->windings[k].volts = volts[k];
        for (const Unknown& u : few) if (u.winding) {
            auto& w = f->windings[u.index];
            w.amperes = u.value; w.resistance = u.own;
            w.gives = on ? source(problem.windings[u.index], t) * u.value : 0; w.load = ohms(problem.windings[u.index], t) * u.value * u.value;
        }
        return f;
    }
};

} // namespace

void moveFem(const FemProblem& given, std::shared_ptr<const Mesh> mesh, double seconds, int steps, int frames, const FemWatts& heats, const std::function<void(const FemMovie&)>& send) {
    FemProblem p = given;
    p.parts.resize(mesh->empty.size());
    FemMovie movie;
    movie.seconds = seconds; movie.steps = steps;
    March march(p, mesh, seconds / steps);
    const auto fail = [&](const std::string& error) { movie.error = error; movie.finished = true; send(movie); };
    if (!march.prepare()) return fail(march.out.error);
    const size_t n = p.windings.size();
    movie.amperes.resize(n); movie.volts.resize(n);
    std::vector<double> volts(n, 0);
    const auto note = [&](double t, bool on) {
        movie.times.push_back(t);
        for (size_t k = 0; k < n; k++) { double i = 0; for (const Unknown& u : march.few) if (u.winding && u.index == (int)k) i = u.value; movie.amperes[k].push_back(i); movie.volts[k].push_back(volts[k] = march.ends(k, t, on)); }
    };
    note(0, false);
    movie.frames.push_back(march.frame(0, false, volts));
    {
        auto base = std::make_shared<FemSolution>(march.out);
        base->problem = march.problem;
        movie.base = base;
    }
    std::vector<double> degrees(p.parts.size(), p.air), watts(p.parts.size(), 0);
    const int every = std::max(1, (steps + frames - 1) / frames);
    auto sent = std::chrono::steady_clock::now();
    for (int k = 1; k <= steps; k++) {
        const double t = seconds * k / steps;
        if (heats) {
            for (size_t r = 0; r < degrees.size(); r++) degrees[r] = movie.frames.back()->parts[r].mean;
            if (heats(degrees, watts)) for (size_t r = 0; r < watts.size(); r++) march.problem.parts[r].watts = watts[r];
        }
        if (!march.advance(t, k == 1)) return fail("The calculation did not find the next step. Use a shorter time or more detail");
        note(t, true);
        if (k % every == 0 || k == steps) movie.frames.push_back(march.frame(t, true, volts));
        Background::progress(k / (double)steps);
        if (k < steps && std::chrono::steady_clock::now() - sent > std::chrono::milliseconds(400)) { send(movie); sent = std::chrono::steady_clock::now(); }
    }
    movie.tries = march.tries;
    movie.warning = march.out.warning;
    movie.finished = true;
    send(movie);
}
