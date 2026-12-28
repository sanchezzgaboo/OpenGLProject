// The parts in 3D while something changes: currents that are switched on, metals that oppose to it, iron that saturates, and temperatures.
//
// Each step is implicit and of second order: dB/dt = (3 B - 4 B1 + B2) / (2 h), and the first one is dB/dt = (B - B0) / h. With the unknowns
// of solid_currents.h, and the current of each coil that has a circuit, all the equations of a step are the ones of a minimum:
//     integral of (B dH) + (slowness / 2) (resistance by current^2) - (what the flux was) by H - slowness volts amperes
// where the slowness is 2 h / 3. So the matrix is symmetric and positive, and the method of Newton always goes down.
#include "physics/solid/solid_heat.h"
#include "physics/solid/solid_solver.h"

#include <Eigen/Dense>

#include <algorithm>
#include <atomic>
#include <array>
#include <chrono>
#include <cmath>

static const double PI = 3.14159265358979323846;

// ------------------------------------------------------------------ Moments

std::shared_ptr<SolidSolution> SolidMovie::at(int k) const {
    if (frames.empty() || !base) return nullptr;
    const SolidFrame& f = *frames[std::clamp(k, 0, (int)frames.size() - 1)];
    auto s = std::make_shared<SolidSolution>(*base);
    const size_t all = s->part.size();
    const auto spread = [&](const std::vector<float>& from, std::vector<float>& to, float nothing) {
        if (from.empty()) return;
        to.assign(all, nothing);
        for (size_t i = 0; i < cells.size(); i++) to[cells[i]] = from[i];
    };
    for (int d = 0; d < 3; d++) {
        if (!f.h[d].empty()) s->h[d] = f.h[d];
        spread(f.j[d], s->j[d], 0);
        if (!f.mu.empty()) for (size_t i = 0; i < cells.size(); i++) s->mu[d][cells[i]] = f.mu[i];
    }
    spread(f.heat, s->heat, 0); spread(f.degrees, s->degrees, NAN); spread(f.pressure, s->pressure, NAN);
    s->parts = f.parts; s->coils = f.coils;
    s->radiates = s->sun = 0; for (const auto& p : s->parts) { s->radiates += p.radiates; s->sun += p.sun; }
    s->induced = f.induced; s->dense = f.dense; s->coldest = f.coldest; s->hottest = f.hottest; s->watts = f.watts; s->cooled = f.cooled;
    s->energy = f.energy; s->core = f.core; s->lost = f.lost; s->highest = f.highest; s->lowest = f.lowest; s->pushes = f.pushes;
    return s;
}

int SolidMovie::nearest(double time) const {
    int best = 0;
    for (size_t i = 1; i < frames.size(); i++) if (std::fabs(frames[i]->time - time) < std::fabs(frames[best]->time - time)) best = (int)i;
    return best;
}

double SolidMovie::most(SolidSolution::Quantity q) const {
    double most = q == SolidSolution::Heat ? -1e300 : 0;
    for (const auto& f : frames) most = std::max(most, q == SolidSolution::Heat ? f->hottest : q == SolidSolution::Pressure ? f->pushes : q == SolidSolution::Current ? f->dense : f->highest);
    return most;
}
double SolidMovie::least(SolidSolution::Quantity q) const {
    if (q != SolidSolution::Heat && q != SolidSolution::Pressure) return 0;
    double least = 1e300;
    for (const auto& f : frames) least = std::min(least, q == SolidSolution::Heat ? f->coldest : f->lowest);
    return least;
}

static std::shared_ptr<SolidFrame> frameOf(const SolidSolution& s, const std::vector<int>& cells, double time) {
    auto f = std::make_shared<SolidFrame>();
    const auto pick = [&](const std::vector<float>& from, std::vector<float>& to) { if (!from.empty()) { to.reserve(cells.size()); for (const int q : cells) to.push_back(from[q]); } };
    f->time = time;
    f->parts = s.parts; f->coils = s.coils;
    f->induced = s.induced; f->dense = s.dense; f->coldest = s.coldest; f->hottest = s.hottest; f->watts = s.watts; f->cooled = s.cooled;
    f->energy = s.energy; f->core = s.core; f->lost = s.lost; f->highest = s.highest;
    if (!s.degrees.empty()) { pick(s.degrees, f->degrees); return f; }
    for (int d = 0; d < 3; d++) { f->h[d] = s.h[d]; pick(s.j[d], f->j[d]); }
    pick(s.mu[0], f->mu); pick(s.heat, f->heat);
    return f;
}

// ------------------------------------------------------------------ The field

namespace {

struct March {
    using Side = std::vector<double>[3];
    Solids& a;
    const double step, hertz;
    double rise = 1, slow = 0;                   // slow: step / rise
    std::unique_ptr<SolidSteps> metals;
    std::vector<int> open;                       // coils whose current is unknown
    std::vector<double> x, last, older, amperes; // unknowns: the ones of the metals, and then these currents. amperes: of all the coils
    Side flux, flux1, flux2, past, volts;        // through each side of the bricks, and its magnetic voltage
    std::vector<double> right;                   // what is missing in each equation
    std::vector<double> link, link1, link2, charge, charge1, charge2;     // of each coil
    std::vector<double> owns;                    // the resistance of each coil of "open", by the slowness
    std::vector<char> inside;                    // points where all the sides around have currents. There the equations repeat each other: the flux
                                                 // that enters is the one of the last step, or its small error would have no solution
    std::vector<std::vector<double>> column, answer;         // flux of 1 A of each one in all the equations, and what the field does against it
    bool ready = false;
    std::vector<double> mutual;                  // the inductances that the coils of "open" have in a step
    // The last changes, which make a good start for the next one: P. Fischer, "Projection techniques for iterative solution of Ax = b with
    // successive right-hand sides" (1998). The matrix by two different ones is 0, and by the same one it is 1
    std::vector<std::vector<double>> known;
    double strongest = 0, largest = 0;           // energy, and right side, to know what is small
    long tries = 0;
    std::atomic<long> turns{0};

    March(Solids& s, double h, double f) : a(s), step(h), hertz(f) {
        if (a.sigma.empty()) a.sigma.assign(a.cells, 0);
        metals = std::make_unique<SolidSteps>(a.n, a.h, a.sigma, 1.0);
        for (int k = 0; k < a.coils; k++) if (const int w = a.s.coils[k].winding; w >= 0 && !a.problem.windings[w].open) open.push_back(k);
        x.assign(metals->unknowns() + open.size(), 0);
        inside.assign(a.m.n, 1);
        for (int d = 0; d < 3; d++) for (int q = 0; q < a.m.n; q++) if (q < a.m.stride[d] || metals->edge(d, q) < 0 || metals->edge(d, q - a.m.stride[d]) < 0) inside[q] = 0;
        answer.assign(open.size(), std::vector<double>(metals->unknowns(), 0));
        for (int d = 0; d < 3; d++) { flux[d].assign(a.m.n, 0); past[d] = flux1[d] = flux2[d] = flux[d]; }
        for (auto* v : {&amperes, &link, &link1, &link2, &charge, &charge1, &charge2}) v->assign(a.coils, 0);
    }
    // A formula can have jumps, so this is its mean around t
    double mean(const std::function<double(double)>& f, double t) const {
        double sum = 0;
        for (int i = 0; i < 32; i++) sum += f(std::max(t + ((i + 0.5) / 32 - 0.5) * step, 0.0));
        return sum / 32;
    }
    const FemWinding& winding(int k) const { return a.problem.windings[a.s.coils[k].winding]; }
    double source(const FemWinding& w, double t) const { return w.voltsAt ? mean(w.voltsAt, t) : w.volts * std::cos(2 * PI * hertz * t + w.phase); }
    double ohms(const FemWinding& w, double t) const { return std::max(w.ohmsAt ? mean(w.ohmsAt, t) : w.ohms, 0.0); }
    double given(int k, double t) const {        // the current of a coil without a circuit
        const FemPart& q = a.problem.parts[a.s.coils[k].parts[0]];
        return q.winding >= 0 ? 0 : (q.amperesAt ? mean(q.amperesAt, t) : q.amperes * std::cos(2 * PI * hertz * t + q.phase)) / q.turns;
    }
    double before(const std::vector<double>& one, const std::vector<double>& two, int k) const { return rise == 1 ? one[k] : (2 * one[k] - 0.5 * two[k]) / 1.5; }

    // The flux and what is missing with these unknowns. nothing: as if the field did not answer to the currents. Returns what has to be the smallest one
    double look(double t, bool nothing = false) {
        const int first = metals->unknowns();
        for (size_t i = 0; i < open.size(); i++) amperes[open[i]] = x[first + i];
        parallelFor(3, [&](int d) {
            volts[d].assign(a.m.n, 0);
            for (int k = 0; k < a.coils; k++) if (const double i = amperes[k]; i != 0) { const std::vector<float>& g = a.given[d][k]; for (int q = 0; q < a.m.n; q++) volts[d][q] += i * g[q]; }
            int i[3];
            for (i[2] = 0; i[2] < a.n[2]; i[2]++) for (i[1] = 0; i[1] < a.n[1]; i[1]++) for (i[0] = 0; i[0] < a.n[0]; i[0]++) if (i[d] < a.c[d]) {
                const int q = a.node(i[0], i[1], i[2]);
                if (!nothing) volts[d][q] += metals->voltage(x, d, q);
                if (!nothing) a.s.h[d][q] = (float)(volts[d][q] / a.h[d][i[d]]);
            }
        });
        if (a.saturates && !nothing) { a.magnetize(); a.build(false); }
        right.assign(x.size(), 0);
        double size = 0;
        for (int k = 0; k < a.coils; k++) link[k] = 0;
        for (int d = 0; d < 3; d++) for (int q = 0; q + a.m.stride[d] < a.m.n; q++) if (a.m.side[d][q] != 0) {
            const double v = volts[d][q], own = a.magnets() ? a.brought[d][q] : 0, f = a.m.side[d][q] * v + own;
            flux[d][q] = f;
            right[metals->node(q)] -= f; right[metals->node(q + a.m.stride[d])] += f;
            if (const int e = metals->edge(d, q); e >= 0) { right[e] += past[d][q] - f; if (!nothing) size -= past[d][q] * x[e]; }
            size += own * v;
            for (const int end : {0, 1}) if (const int at = q + end * a.m.stride[d]; inside[at]) {
                const double old = end ? -past[d][q] : past[d][q];
                right[metals->node(at)] += old;
                if (!nothing) size -= old * x[metals->node(at)];
            }
        }
        for (int k = 0; k < a.coils; k++) for (int d = 0; d < 3; d++) for (int q = 0; q < a.m.n; q++) link[k] += a.given[d][k][q] * flux[d][q];
        if (!nothing) {
            for (int q = 0; q < a.m.n; q++) { const double w = x[metals->node(q)]; right[metals->node(q)] -= a.border[q] * w; size += a.border[q] * w * w / 2; }
            std::vector<double> loss(x.size(), 0);
            metals->resist(x, loss);
            for (int i = 0; i < first; i++) { right[i] += loss[i]; size -= loss[i] * x[i] / 2; }
        }
        for (size_t i = 0; i < open.size(); i++) {
            const int k = open[i];
            const FemWinding& w = winding(k);
            const double all = slow * (source(w, t) - (w.farads > 0 ? before(charge1, charge2, k) / w.farads : 0)) + before(link1, link2, k);
            right[first + i] = all - link[k] - owns[i] * amperes[k];
            size += owns[i] * amperes[k] * amperes[k] / 2 - all * amperes[k];
        }
        return size + (a.saturates && !nothing ? a.coenergy() : 0);
    }

    // Magnets have their field since the beginning
    void begin() {
        a.steps.assign(std::max(a.sources, 1), 0);
        a.amperes.assign(a.sources, 0);
        for (int d = 0; d < 3; d++) a.s.h[d].assign(a.m.n, 0);
        a.magnetize();
        if (a.magnets()) {
            a.newton();
            for (int q = 0; q < a.m.n; q++) x[metals->node(q)] = a.total[q];
        }
        a.build(false);
        owns.assign(open.size(), 0);
        look(0);
        for (int d = 0; d < 3; d++) flux1[d] = flux2[d] = flux[d];
        link1 = link2 = link;
        last = older = x;
    }

    // The matrix of the field, with the permeances that it has now
    void prepare(double tolerance) {
        metals->slow(slow);
        metals->prepare(a.m.side, a.border);
        known.clear();
        column.assign(open.size(), {});
        parallelFor((int)open.size(), [&](int i) {
            std::vector<double>& out = column[i];
            out.assign(metals->unknowns(), 0);
            for (int d = 0; d < 3; d++) { const std::vector<float>& g = a.given[d][open[i]]; for (int q = 0; q + a.m.stride[d] < a.m.n; q++) if (g[q] != 0) {
                const double f = a.m.side[d][q] * g[q];
                out[metals->node(q)] += f; out[metals->node(q + a.m.stride[d])] -= f;
                if (const int e = metals->edge(d, q); e >= 0) out[e] += f;
            } }
            turns += std::abs(metals->gradients(out, answer[i], tolerance));
        });
        const size_t many = open.size();
        mutual.assign(many * many, 0);
        for (size_t i = 0; i < many; i++) for (size_t j = 0; j <= i; j++) {
            double sum = 0;
            for (int d = 0; d < 3; d++) for (int q = 0; q < a.m.n; q++) sum += (double)a.given[d][open[i]][q] * a.given[d][open[j]][q] * a.m.side[d][q];
            for (size_t q = 0; q < answer[i].size(); q++) sum -= (column[i][q] * answer[j][q] + column[j][q] * answer[i][q]) / 2;
            mutual[i * many + j] = sum;
        }
        ready = true;
    }
    // What has to be added to the unknowns. First the field with these currents, and then the currents with a small matrix
    bool solve(std::vector<double>& change, double tolerance, double least) {
        const size_t first = metals->unknowns(), many = open.size();
        const auto dot = [first](const std::vector<double>& u, const std::vector<double>& v) { double sum = 0; for (size_t i = 0; i < first; i++) sum += u[i] * v[i]; return sum; };
        std::vector<double> y(first, 0), side(right.begin(), right.begin() + first), start, back;
        for (const auto& u : known) { const double part = dot(u, side); for (size_t i = 0; i < first; i++) y[i] += part * u[i]; }
        start = y;
        const int k = metals->gradients(side, y, tolerance, least);
        turns += std::abs(k);
        if (k > 0) {             // what was not in the last ones
            if (known.size() >= 16) { known.clear(); std::fill(start.begin(), start.end(), 0.0); }
            for (size_t i = 0; i < first; i++) start[i] = y[i] - start[i];
            metals->times(start, back);
            for (const auto& u : known) { const double part = dot(u, back); for (size_t i = 0; i < first; i++) start[i] -= part * u[i]; }
            metals->times(start, back);
            if (const double size = dot(start, back); size > 0) { for (double& v : start) v /= std::sqrt(size); known.push_back(std::move(start)); }
        }
        Eigen::MatrixXd small(many, many);
        Eigen::VectorXd missing(many);
        for (size_t i = 0; i < many; i++) {
            missing(i) = right[first + i] - dot(column[i], y);
            for (size_t j = 0; j <= i; j++) {
                small(i, j) = small(j, i) = mutual[i * many + j] + (i == j ? owns[i] : 0);
            }
        }
        const Eigen::VectorXd currents = small.ldlt().solve(missing);
        change.assign(first + many, 0);
        for (size_t i = 0; i < first; i++) change[i] = y[i];
        for (size_t j = 0; j < many; j++) { change[first + j] = currents(j); for (size_t i = 0; i < first; i++) change[i] -= currents(j) * answer[j][i]; }
        return k >= 0;
    }

    bool advance(double t, bool first) {
        if (rise != (first ? 1 : 1.5) || first) ready = false;
        rise = first ? 1 : 1.5;
        slow = step / rise;
        for (int d = 0; d < 3; d++) for (int q = 0; q < a.m.n; q++) past[d][q] = before(flux1[d], flux2[d], q);
        for (int k = 0; k < a.coils; k++) amperes[k] = given(k, t);
        owns.clear();
        for (const int k : open) { const FemWinding& w = winding(k); owns.push_back(slow * (std::max(a.s.coils[k].resistance + ohms(w, t), 1e-12) + (w.farads > 0 ? slow / w.farads : 0))); }
        // The start is what it would be if it kept changing in the same way
        if (!first) for (size_t i = 0; i < x.size(); i++) x[i] = 2 * last[i] - older[i];
        std::vector<double> change(x.size()), start;
        bool fine = true;
        if (!a.saturates) {
            if (!ready) prepare(1e-6);
            look(t, true);
            largest = std::max(metals->sizeOf({right.begin(), right.begin() + metals->unknowns()}), 0.01 * largest);
            look(t);
            fine = solve(change, 1e-9, 1e-6 * largest);
            for (size_t i = 0; i < x.size(); i++) x[i] += change[i];
            look(t);
        } else {
            double size = look(t);
            bool done = false;
            double earlier = 0;
            for (int round = 0; round < 40 && !done; round++) {
                tries++;
                if (!ready) {
                    a.steepen();
                    a.build(false);
                    prepare(1e-3);
                }
                fine = solve(change, 1e-2, 0) && fine;
                double expected = 0;             // of the change, when the step is very small
                for (size_t i = 0; i < x.size(); i++) expected += right[i] * change[i];
                strongest = std::max(strongest, a.coenergy());
                if (!(expected > 0)) break;
                start = x;
                for (double part = 1; ; part /= 2) {
                    for (size_t i = 0; i < x.size(); i++) x[i] = start[i] + part * change[i];
                    const double next = look(t);
                    if (next <= size - 0.1 * part * expected + 1e-9 * strongest || part < 0.02) { size = next; break; }
                }
                done = expected < 1e-7 * strongest;
                if (round > 0 && expected > 0.02 * earlier) ready = false;      // the iron is not the one of this matrix any more
                earlier = expected;
            }
        }
        for (const double v : x) if (!std::isfinite(v)) return false;
        if (!fine) a.converges = false;
        for (int k = 0; k < a.coils; k++) charge[k] = slow * amperes[k] + before(charge1, charge2, k);
        return true;
    }
    void next() {
        for (int d = 0; d < 3; d++) { flux2[d].swap(flux1[d]); flux1[d] = flux[d]; }
        link2 = link1; link1 = link;
        charge2 = charge1; charge1 = charge;
        older = last; last = x;
    }

    // Before "next". on: false at the first moment, when nothing is connected
    void coils(double t, bool on) {
        a.s.lost = 0;
        for (SolidSolution::Part& p : a.s.parts) p.lost = 0;
        for (int k = 0; k < a.coils; k++) {
            SolidSolution::Coil& coil = a.s.coils[k];
            const double i = amperes[k];
            coil.amperes = i; coil.linkage = link[k];
            coil.volts = on ? coil.resistance * i + (link[k] - before(link1, link2, k)) / slow : 0;
            if (coil.winding >= 0 && !winding(k).open) { coil.gives = on ? source(winding(k), t) * i : 0; coil.load = ohms(winding(k), t) * i * i; }
            a.s.lost += i * i * coil.resistance;
            for (const int p : coil.parts) if (const double area = a.parts[p].wireArea() * a.unit * a.unit, sigma = a.problem.parts[p].material.conductivity; sigma > 0 && area > 0)
                a.s.parts[p].lost += i * i * std::pow(a.problem.parts[p].turns, 2) * a.parts[p].turnLength() * a.unit / (sigma * area);
        }
    }
    void results(double t, bool on) {
        a.reset();
        coils(t, on);
        for (int k = 0; k < a.coils; k++) a.amperes[k] = amperes[k];
        a.results([&](std::vector<double>& watts) { std::vector<float> none[3]; metals->results(x, a.s.j, none, watts); });
    }
};

} // namespace

// ------------------------------------------------------------------ All the steps

void moveSolids(const MaterialRequest& request, const std::function<void(SolidPicture)>& send, int bricks, int steps) {
    const MaterialOptions& o = request.options;
    const bool heat = o.study == FemProblem::Heat;
    const int detail = std::clamp(o.detail, 0, 2);
    SolidPicture picture;
    auto movie = std::make_shared<SolidMovie>();
    movie->seconds = o.lapse;
    const auto fail = [&](const std::string& error) { auto s = std::make_shared<SolidSolution>(); s->error = picture.error = error; s->finished = true; picture.solution = s; picture.movie = nullptr; send(picture); };
    if (!(o.lapse > 0)) return fail("Write how much time has to pass");
    Solids a(request);
    // A magnetic field that alternates is also followed step by step, and the heat only needs its mean losses
    const double hertz = a.problem.frequency, turns = heat ? 0 : hertz * o.lapse;
    if (!steps) {
        const bool formulas = std::any_of(request.pieces.begin(), request.pieces.end(), [](const MaterialPiece& p) { return !p.formulas.empty(); });
        const double most = std::max((heat ? std::array<double, 3>{100, 150, 300} : std::array<double, 3>{60, 100, 200})[detail] * (formulas ? 1.5 : 1), turns * std::array<double, 3>{20, 30, 60}[detail]);
        if (most > 5000) return fail("There are too many turns in this time. Use a shorter one");
        steps = o.parts >= 1 ? (int)std::min(std::round(o.parts), 20000.0) : (int)std::ceil(most);
    }
    if (steps < 8 * turns) return fail("These steps are too long for this frequency: there have to be 8 or more in each turn");
    movie->steps = steps;
    const double step = o.lapse / steps;
    if (!heat) { a.problem.frequency = 0; a.omega = 0; a.fast = 2 * PI * std::max(hertz, 1 / o.lapse); }
    if (!bricks) {
        bool solids = false;
        for (size_t p = 0; p < request.parts.size(); p++) solids = solids || (a.problem.parts[p].solid && request.parts[p].kind != BuildPart::Coil && (!heat || hertz > 0));
        bricks = (heat ? solids ? std::array<int, 3>{20000, 60000, 200000} : std::array<int, 3>{40000, 120000, 400000} : std::array<int, 3>{15000, 45000, 150000})[detail];
    }
    const bool field = a.prepare(bricks);
    SolidSolution& s = a.s;
    if (!s.error.empty()) return fail(s.error);
    std::unique_ptr<March> march;
    std::unique_ptr<SolidHeat> warm;
    std::vector<double> x, last, older, degrees(request.parts.size(), 20), used;
    if (heat) {
        warm = std::make_unique<SolidHeat>(s);
        x.assign(warm->m.n, 0);
        for (int q = 0; q < warm->m.n; q++) if (const int p = warm->own[q]; p >= 0) if (const FemPart& f = warm->f.parts[p]; f.fixed || std::isfinite(f.start)) x[q] = (f.fixed ? f.temperature : f.start) - warm->f.air;
        for (size_t p = 0; p < degrees.size(); p++) if (const FemPart& f = warm->f.parts[p]; true) degrees[p] = f.fixed ? f.temperature : std::isfinite(f.start) ? f.start : warm->f.air;
        used = degrees;
        a.warm(degrees);
        a.resist();
        if (field) { if (a.induces) a.conduct(); a.solve(); }
        last = older = x;
        warm->keep(s, 1 / step);
        warm->m.prepare();
    } else {
        march = std::make_unique<March>(a, step, hertz);
        march->begin();
    }
    s.unknowns = heat ? a.m.n : march->metals->unknowns();
    movie->amperes.resize(a.coils); movie->volts.resize(a.coils);
    const auto note = [&](double t, bool on) {
        movie->times.push_back(t);
        if (march) { march->coils(t, on); for (int k = 0; k < a.coils; k++) { movie->amperes[k].push_back(s.coils[k].amperes.real()); movie->volts[k].push_back(s.coils[k].volts.real()); } }
    };
    const auto frame = [&](double t, bool on) {
        if (march) march->results(t, on);
        else { warm->sources(s); warm->write(s, x); }
        movie->frames.push_back(frameOf(s, movie->cells, t));
    };
    for (int q = 0; q < a.cells; q++) if (const int p = s.part[q]; p >= 0 && (heat ? warm->own[q] >= 0 : s.parts[p].solid || a.iron[p].a > 0)) movie->cells.push_back(q);
    note(0, false);
    frame(0, false);
    // About 400 MB for all the moments
    const double each = heat ? 4.0 * movie->cells.size() : 12.0 * a.m.n + 20.0 * movie->cells.size();
    const int frames = (int)std::clamp(4e8 / each, 20.0, 150.0), every = std::max(1, (steps + frames - 1) / frames);
    {
        auto base = std::make_shared<SolidSolution>(s);
        base->finished = true;
        movie->base = base;
    }
    auto sent = std::chrono::steady_clock::now();
    const auto show = [&](bool finished) {
        auto copy = std::make_shared<SolidMovie>(*movie);
        copy->finished = finished;
        if (finished || !s.warning.empty()) { auto base = std::make_shared<SolidSolution>(*movie->base); base->warning = s.warning; base->steps = heat ? s.steps : (int)march->turns; base->rounds = march ? (int)march->tries : 0; copy->base = base; }
        picture.movie = copy;
        picture.solution = copy->at((int)copy->frames.size() - 1);
        send(picture);
        sent = std::chrono::steady_clock::now();
    };
    for (int k = 1; k <= steps; k++) {
        const double t = o.lapse * k / steps;
        const bool first = k == 1, wanted = k % every == 0 || k == steps;
        if (heat) {
            const SolidSolution::Part* parts = movie->frames.back()->parts.data();
            bool changes = false;
            for (size_t p = 0; p < degrees.size(); p++) if (const double r = s.problem.parts[p].material.warmer; field && r > 0 && s.parts[p].lost > 0) {
                degrees[p] = parts[p].warm;
                if (1 + r * (degrees[p] - 20) > 20) return fail("It becomes hotter without end: the resistance grows faster than the cooling. Use a shorter time");
                changes = changes || std::fabs((1 + r * (degrees[p] - 20)) / std::max(1 + r * (used[p] - 20), 0.05) - 1) > (a.induces ? 0.02 : 0.002);
            }
            if (changes) { a.rewarm(degrees); used = degrees; }
            std::vector<double> right = warm->sources(s);
            if (k == 2) { warm->keep(s, 0.5 / step); warm->m.prepare(); }       // the first step has another matrix
            for (int q = 0; q < warm->m.n; q++) if (const double c = warm->kept[q]; c > 0) { right[q] += c / step * (first ? last[q] : 2 * last[q] - 0.5 * older[q]); if (!first) x[q] = 2 * last[q] - older[q]; }
            s.steps += warm->m.gradients(right, x, 1e-7);
            older = last; last = x;
            note(t, true);
            if (wanted) frame(t, true);
        } else {
            if (!march->advance(t, first)) return fail("The calculation did not find the next step. Use a shorter time");
            note(t, true);
            if (wanted) frame(t, true);
            march->next();
            if (!a.converges) s.warning = "The induced currents did not settle in some steps, so they are not exact";
        }
        Background::progress(k / (double)steps);
        if (k < steps && std::chrono::steady_clock::now() - sent > std::chrono::milliseconds(600)) show(false);
    }
    show(true);
}
