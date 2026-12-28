// From the field to the circuit: inductances, resistances, losses, and the text for SPICE. See design.h
#include "physics/solid/design.h"
#include "physics/solid/solid_solver.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

using Complex = std::complex<double>;
static const double PI = 3.14159265358979323846;

static double amount(const MaterialPiece& p, const char* name, double usual) { const auto it = p.amounts.find(name); return it == p.amounts.end() || !std::isfinite(it->second) ? usual : it->second; }

// The coils: the ones with a number are joined in series, and the others are alone
namespace {
struct Coils {
    struct One { int number = 0; std::vector<size_t> pieces; double feed = 0, phase = 0, ohms = 0, farads = 0, current = 0; bool feeds = false, loads = false; };
    std::vector<One> all;
    std::string error;
    explicit Coils(const MaterialRequest& r) {
        for (size_t i = 0; i < r.parts.size(); i++) if (r.parts[i].kind == BuildPart::Coil) {
            const MaterialPiece& p = r.pieces[i];
            const int number = (int)std::lround(amount(p, "winding", 0));
            size_t k = all.size();
            if (number) for (k = 0; k < all.size() && all[k].number != std::abs(number); k++) {}
            if (k == all.size()) { all.emplace_back(); all[k].number = std::abs(number); }
            One& c = all[k];
            c.pieces.push_back(i);
            c.feeds = c.feeds || p.amounts.count("feed"); c.loads = c.loads || p.amounts.count("ohms");
            c.feed += amount(p, "feed", 0); c.ohms += std::max(amount(p, "ohms", 0), 0.0); c.current += number ? 0 : amount(p, "current", 0);
            if (const double f = amount(p, "farads", 0); f > 0) c.farads = f;
        }
        if (all.empty()) error = "Add a coil to have its circuit";
        else if (all.size() > 2) error = "The circuit is for one coil or for two. Join the ones that are in series with the same number of winding";
        if (all.size() == 2 && !all[0].feeds && all[1].feeds) std::swap(all[0], all[1]);
    }
};
}

// With a source of current in this coil, and nothing in the others: a voltage behind a resistance that is much larger than the one of the coil
static MaterialRequest drive(const MaterialRequest& request, const Coils& coils, size_t which, double amperes) {
    MaterialRequest r = request;
    for (size_t k = 0; k < coils.all.size(); k++) for (size_t n = 0; n < coils.all[k].pieces.size(); n++) {
        auto& a = r.pieces[coils.all[k].pieces[n]].amounts;
        for (const char* name : {"feed", "ohms", "farads", "phase"}) a.erase(name);
        if (!coils.all[k].number) a["current"] = k == which ? amperes : 0;
        else if (k == which && n == 0) { a["feed"] = amperes * 1e9; a["ohms"] = 1e9; }
    }
    return r;
}

// Section of the iron inside of the coil
static double ironOf(const MaterialRequest& r, double unit, double& limit) {
    double area = 0;
    for (size_t i = 0; i < r.parts.size(); i++) {
        const BuildPart& p = r.parts[i];
        const double top = problemOf(r, FemProblem::Magnetic).parts[i].material.saturation;
        if (!(top > 0)) continue;
        double here = 0;
        if (p.kind == BuildPart::Core) here = p.shape == BuildPart::Pot ? PI * p.leg * p.leg / 4 : p.leg * p.depth;
        else if (p.kind == BuildPart::Cylinder) here = p.hole > 0 ? (p.radius - p.hole) * p.length : PI * p.radius * p.radius;
        else if (p.kind == BuildPart::Block) here = p.width * p.depth;
        if (here * unit * unit > area) { area = here * unit * unit; limit = top; }
    }
    return area;
}

// The field between the layers of each coil, and between two coils when one is around the other
static void capacitances(Design& d, const MaterialRequest& r, const Coils& coils, double unit) {
    struct Coat { const BuildPart* part; size_t coil; double inner, outer, around; };       // around: its hole
    std::vector<Coat> all;
    for (size_t k = 0; k < coils.all.size() && k < 2; k++) {
        double sum = 0;
        bool known = true;
        for (const size_t i : coils.all[k].pieces) {
            const BuildPart& p = r.parts[i];
            if (p.around == BuildPart::Ring || !(p.wire.copper > 0) || p.layers.each < 1) { known = false; continue; }
            const bool round = p.around == BuildPart::Round;
            const double in = (round ? p.hole : (p.width + p.depth) / 4) * unit, hole = round ? 2 * PI * in : 2 * (p.width + p.depth) * unit;
            all.push_back({&p, k, in, in + p.thick * unit, hole});
            sum += layerCapacitance(p.wire, p.turns, p.layers.each, hole) * std::pow(p.turns / d.coil[k].turns, 2);
        }
        d.coil[k].farads = known ? sum : 0;
    }
    for (const Coat& b : all) {
        const Coat* a = nullptr;                 // the one just under it
        const int e = b.part->first(), g = b.part->second(), k = b.part->axis;
        for (const Coat& c : all) if (&c != &b && c.part->axis == k && std::fabs(c.part->at[e] - b.part->at[e]) + std::fabs(c.part->at[g] - b.part->at[g]) < 1e-3 * b.outer / unit && c.outer <= b.inner * (1 + 1e-6) && (!a || c.outer > a->outer)) a = &c;
        if (!a || a->coil == b.coil) continue;
        const auto tall = [&](const BuildPart& p) { return p.wire.wide > 0 ? p.length / 2 : std::min(p.length, std::min<double>(p.layers.each, p.turns) * p.wire.outer() / unit) / 2; };
        const double up = std::min(a->part->at[k] + tall(*a->part), b.part->at[k] + tall(*b.part)), down = std::max(a->part->at[k] - tall(*a->part), b.part->at[k] - tall(*b.part));
        const double gap = std::max(b.inner - a->outer, 0.0), half = gap / 2 / (b.part->over >= 0 ? 3 : 1);
        if (up > down) d.between += 8.8541878128e-12 * (up - down) * unit * (a->around + 2 * PI * (a->outer - a->inner + gap / 2)) / (rowDistance(a->part->wire, half) + rowDistance(b.part->wire, half));
    }
}
double Design::resonance() const {
    const double c = coil[0].farads + (transformer ? coil[1].farads / (ratio * ratio) : 0);
    return c > 0 && coil[0].inductance > 0 ? 1 / (2 * PI * std::sqrt(coil[0].inductance * c)) : 0;
}

static SolidSolution exactly(const MaterialRequest& r, int bricks) {
    Solids all(r);
    all.exact = 1e-7;                            // the leakage is a small difference between large inductances
    if (all.prepare(bricks)) all.solve();
    return std::move(all.s);
}

// The field is a triangle with a flat top. iGSE: ki |dB/dt|^a (top to top)^(b - a), on average. The number b is not here, because the largest field is the same
double squareLoss(double a, double on) {
    double around = 0;
    const int many = 4000;
    for (int i = 0; i < many; i++) around += std::pow(std::fabs(std::cos(2 * PI * (i + 0.5) / many)), a) * 2 * PI / many;
    return std::pow(4, a) * std::pow(on, 1 - a) / (std::pow(2 * PI, a - 1) * around);
}

Design designOf(const MaterialRequest& given, int bricks) {
    Design d;
    MaterialRequest request = given;
    request.options.study = FemProblem::Magnetic; request.options.evolves = false; request.options.round = false;
    Coils coils(request);
    const auto fail = [&](const std::string& error) { d.error = error; return d; };
    if (!coils.error.empty()) return fail(coils.error);
    const auto& parts = request.parts;
    for (const BuildPart& p : parts) for (const BuildPart& q : parts) {
        if (q.kind == BuildPart::Core && p.hits(q)) return fail("A coil does not fit in the core. Use a thinner wire, fewer turns or a larger core");
        if (&p != &q && q.kind == BuildPart::Coil && p.hits(q)) return fail("Two coils are in the same place. Put one over the other one, or in another leg");
    }
    d.hertz = request.options.hertz;
    d.transformer = coils.all.size() == 2;
    Coils::One& first = coils.all[0];
    // The field is calculated with the first sine of a square voltage
    const bool square = request.options.square && d.hertz > 0 && first.feeds && first.feed != 0;
    const double height = std::fabs(first.feed), on = std::clamp(request.options.on, 0.01, 1.0), part = 4 / PI * std::sin(PI * on / 2);
    if (square) { d.on = on; first.feed *= part; for (const size_t i : first.pieces) if (const auto it = request.pieces[i].amounts.find("feed"); it != request.pieces[i].amounts.end()) it->second *= part; }
    if (d.transformer && !(d.hertz > 0)) return fail("Write the frequency of the transformer");
    if (d.transformer && !(first.feeds && first.feed != 0)) return fail("Write the voltage of the source of the first winding. The iron depends on it");
    const FemProblem problem = problemOf(request, FemProblem::Magnetic);
    const double omega = 2 * PI * d.hertz, unit = problem.unit;
    // Without its load, so all the current of the source magnetizes the core
    MaterialRequest open = request;
    if (first.feeds) for (size_t k = 0; k < coils.all.size(); k++) for (const size_t i : coils.all[k].pieces) {
        auto& a = open.pieces[i].amounts;
        for (const char* name : {"ohms", "farads", "phase"}) a.erase(name);
        if (k) a.erase("feed");
    }
    // With a constant voltage only the resistance limits the current, so there the resistance of the circuit stays
    if (first.feeds && !(d.hertz > 0) && first.ohms > 0) open.pieces[first.pieces[0]].amounts["ohms"] = first.ohms;
    const SolidSolution s = exactly(open, bricks);
    if (!s.error.empty()) return fail(s.error);
    d.warning = s.warning;
    if (first.feeds && !(d.hertz > 0)) d.warning = "Without a frequency, this voltage is a constant one and only the resistance limits the current. Write the frequency, or a current in place of the voltage";
    const auto position = [&](size_t k) { for (size_t i = 0; i < s.coils.size(); i++) if (std::find(s.coils[i].parts.begin(), s.coils[i].parts.end(), (int)coils.all[k].pieces[0]) != s.coils[i].parts.end()) return i; return size_t(0); };
    const size_t many = s.coils.size(), at[2] = {position(0), d.transformer ? position(1) : 0};
    const auto L = [&](int i, int j) { return s.inductance[at[i] * many + at[j]]; };
    for (int k = 0; k < (d.transformer ? 2 : 1); k++) {
        Design::Coil& c = d.coil[k];
        const SolidSolution::Coil& from = s.coils[at[k]];
        c.id = request.pieces[coils.all[k].pieces[0]].id; c.number = coils.all[k].number;
        for (const size_t i : coils.all[k].pieces) { const FemPart& q = problem.parts[i]; c.turns += q.turns * (amount(request.pieces[i], "winding", 1) < 0 ? -1 : 1); if (q.fill > 0) c.area = q.wire.area(); }
        c.turns = std::fabs(c.turns);
        c.direct = from.direct; c.ohms = from.resistance;
        c.inductance = L(k, k);
    }
    if (!(d.coil[0].turns > 0) || (d.transformer && !(d.coil[1].turns > 0))) return fail("The turns of a coil cancel each other");
    d.ratio = d.transformer ? d.coil[0].turns / d.coil[1].turns : 1;
    capacitances(d, request, coils, unit);
    // The losses that the field makes in the wires, when both coils have the same ampere-turns, one against the other
    const double sign = d.transformer && L(0, 1) < 0 ? -1 : 1, back = d.transformer ? -d.ratio * sign : 0;
    std::vector<double> near(parts.size(), 0);
    // The same for the sine of n times the frequency. The field has the same shape, and only what it loses in each wire changes
    const auto ohmsAt = [&](int k, int n) {
        double all = 0, own = 0, others = 0;
        for (const size_t i : coils.all[k].pieces) {
            const FemPart& q = problem.parts[i];
            const double length = q.turns * parts[i].turnLength() * unit;
            if (!(q.fill > 0)) { const double r = q.turns * length / parts[i].wireArea(); all += r; own += r; others += near[i]; continue; }
            const Wound w = woundOf(q.wire, q.fill, q.material.conductivity * q.wound.skin / q.fill, n * d.hertz);
            const double r = length / q.wire.area() * unit * unit;
            all += r; own += r * w.skin;
            if (q.wound.mu.imag() != 0) others += near[i] * n * w.mu.imag() / q.wound.mu.imag();
        }
        return d.coil[k].direct * (all > 0 ? own / all : 1) + others;
    };
    if (!s.nearby.empty()) for (int k = 0; k < (d.transformer ? 2 : 1); k++) {
        double ohms = 0;
        for (const size_t p : coils.all[k].pieces) {
            const double old = ohms;
            const double* m = &s.nearby[p * many * many];
            ohms += m[at[0] * many + at[0]] + (d.transformer ? 2 * back * m[at[0] * many + at[1]] + back * back * m[at[1] * many + at[1]] : 0);
            near[p] = (ohms - old) / (k ? back * back : 1);
        }
        d.coil[k].ohms += k ? ohms / (back * back) : ohms;
    }
    const double area = ironOf(request, unit, d.limit), squares = d.hertz > 0 ? 0.5 : 1;
    const double flux = std::abs(s.coils[at[0]].linkage) / d.coil[0].turns;
    if (area > 0) d.field = flux / area;
    d.coreWatts = s.core;
    const double across = omega * std::abs(s.coils[at[0]].linkage);
    if (s.core > 0) d.coreOhms = across * across / (2 * s.core);
    d.volts = std::fabs(first.feed);
    if (square) {
        // The largest flux is the voltage during half of the time that it is on
        const double more = on / 4 * 2 * PI / part;
        d.field *= more;
        for (const FemPart& p : problem.parts) if (p.material.lossK > 0) { d.coreWatts *= std::pow(more, p.material.lossB) * squareLoss(p.material.lossF, on); break; }
        d.volts = height * std::sqrt(2 * on);
        if (d.coreWatts > 0) d.coreOhms = d.volts * d.volts / (2 * d.coreWatts);
    }
    d.current = std::abs(s.coils[at[0]].amperes);
    if (!d.transformer) {
        d.coil[0].amperes = d.current;
        if (square && first.feeds && d.coil[0].inductance > 0) {
            // The current is a triangle: the sum of the ones of all the sines
            double sum = 0, watts = 0;
            for (int n = 1; n < 400; n += 2) {
                const double r = ohmsAt(0, n), i = 4 / (PI * n) * std::sin(n * PI * on / 2) * height / std::abs(Complex(r + first.ohms, n * omega * d.coil[0].inductance));
                sum += i * i; watts += 0.5 * i * i * r;
            }
            d.current = std::sqrt(sum); d.coil[0].amperes = d.current;
            if (sum > 0) d.coil[0].ohms = 2 * watts / sum;
        }
        d.coil[0].watts = squares * d.current * d.current * d.coil[0].ohms;
        return d;
    }
    d.mutual = std::fabs(L(0, 1));
    d.main = d.ratio * d.mutual;
    d.leak1 = d.coil[0].inductance - d.main;
    d.leak2 = d.coil[1].inductance - d.mutual / d.ratio;
    d.joined = d.mutual / std::sqrt(d.coil[0].inductance * d.coil[1].inductance);
    // The circuit with its load
    const Coils::One& second = coils.all[1];
    if (square) {
        // Each sine of the voltage has its own circuit. The powers are added, and each one has its own resistance
        double open = 0, loaded = 0, one = 0, two = 0, taken = 0, given = 0, core = 0, lost1 = 0, lost2 = 0;
        for (int n = 1; n < 400; n += 2) {
            const Complex w(0, n * omega);
            const double r1 = ohmsAt(0, n), r2 = ohmsAt(1, n);
            const double v = 4 / (PI * n) * std::sin(n * PI * on / 2) * height, a = d.ratio;
            const Complex main = 1.0 / (1.0 / (w * d.main) + (d.coreOhms > 0 ? 1 / d.coreOhms : 0)), own = first.ohms + (first.farads > 0 ? 1.0 / (w * first.farads) : 0.0), before = own + r1 + w * d.leak1;
            open += std::norm(v * main / (before + main)) / (a * a);
            Complex both = main, i2 = 0;
            if (coils.all[1].loads) {
                const Complex load = coils.all[1].ohms + (coils.all[1].farads > 0 ? 1.0 / (w * coils.all[1].farads) : 0.0), after = a * a * (r2 + w * d.leak2 + load);
                both = main * after / (main + after);
                i2 = v / (before + both) * both / after * a;
                loaded += std::norm(i2 * load); given += 0.5 * std::norm(i2) * coils.all[1].ohms;
            }
            const Complex i1 = v / (before + both);
            one += std::norm(i1); two += std::norm(i2); lost1 += 0.5 * std::norm(i1) * r1; lost2 += 0.5 * std::norm(i2) * r2;
            taken += 0.5 * (v * std::conj(i1)).real() - 0.5 * std::norm(i1) * first.ohms;
            if (d.coreOhms > 0) core += std::norm(i1 * both) / (2 * d.coreOhms);
        }
        d.open = std::sqrt(open); d.loaded = std::sqrt(loaded); d.given = given; d.taken = taken;
        if (coils.all[1].loads) { d.load = coils.all[1].ohms; d.coreWatts = core; }
        d.coil[0].amperes = std::sqrt(one); d.coil[1].amperes = std::sqrt(two);
        d.coil[0].watts = lost1; d.coil[1].watts = lost2;
        if (one > 0) d.coil[0].ohms = 2 * lost1 / one;
        if (two > 0) d.coil[1].ohms = 2 * lost2 / two;
        if (s.induced > 0) d.warning = "The currents of the other metals are not in this circuit";
        return d;
    }
    const Complex j(0, 1), main = 1.0 / (1.0 / (j * omega * d.main) + (d.coreOhms > 0 ? 1 / d.coreOhms : 0));
    const Complex before = d.coil[0].ohms + j * omega * d.leak1, own = first.ohms + (first.farads > 0 ? 1.0 / (j * omega * first.farads) : 0.0);
    const double a = d.ratio;
    d.open = std::abs(d.volts * main / (own + before + main)) / a;
    if (second.loads) {
        d.load = second.ohms;
        const Complex load = second.ohms + (second.farads > 0 ? 1.0 / (j * omega * second.farads) : 0.0), after = a * a * (d.coil[1].ohms + j * omega * d.leak2 + load);
        const Complex both = main * after / (main + after), i1 = d.volts / (own + before + both), middle = i1 * both, i2 = middle / after;       // i2: seen from the first coil
        d.coil[0].amperes = i1; d.coil[1].amperes = i2 * a;
        d.loaded = std::abs(i2 * a * load);
        d.given = 0.5 * std::norm(i2 * a) * second.ohms;
        d.taken = 0.5 * (d.volts * std::conj(i1)).real() - 0.5 * std::norm(i1) * first.ohms;
        if (d.coreOhms > 0) d.coreWatts = std::norm(middle) / (2 * d.coreOhms);
    } else { d.coil[0].amperes = d.volts / (own + before + main); d.taken = 0.5 * (d.volts * std::conj(d.coil[0].amperes)).real() - 0.5 * std::norm(d.coil[0].amperes) * first.ohms; }
    for (Design::Coil& c : d.coil) c.watts = 0.5 * std::norm(c.amperes) * c.ohms;
    if (s.induced > 0) d.warning = "The currents of the other metals are not in this circuit";
    return d;
}

// The flux for some constant currents. Its slope is the inductance for the small changes of a converter, as the makers of cores measure it
void bend(Design& d, const MaterialRequest& given, int bricks, const std::function<void()>& send) {
    if (d.transformer || !d.error.empty()) return;
    MaterialRequest request = given;
    MaterialOptions& o = request.options;
    o.study = FemProblem::Magnetic; o.evolves = false; o.round = false; o.hertz = 0;
    const Coils coils(request);
    double limit = 0;
    const FemProblem problem = problemOf(request, FemProblem::Magnetic);
    const double area = ironOf(request, problem.unit, limit), turns = d.coil[0].turns;
    if (!(area > 0 && limit > 0)) return;
    // The iron does not change with a small current, and there "saturation" does not matter
    const double small = 1e-3 * limit * area * turns / std::max(d.coil[0].inductance, 1e-300);
    const MaterialRequest first = drive(request, coils, 0, small);
    Solids all(first);
    if (!all.prepare(bricks)) return;
    double last = 0;
    const auto flux = [&](double amperes) {
        for (FemWinding& w : all.problem.windings) if (!w.open) w.volts *= last > 0 ? amperes / last : 1;
        for (SolidSolution::Coil& c : all.s.coils) if (c.winding < 0) c.amperes *= last > 0 ? amperes / last : 1;
        all.follow = last > 0 ? amperes / last : 0;
        if (last > 0) all.reset();
        all.solve(last > 0);
        last = amperes;
        return std::abs(all.s.coils[0].linkage);
    };
    const double start = flux(small) / small;
    const double knee = limit * area * turns / start;
    d.curve = {{0, start}};
    double x = 0, y = 0;
    for (const double part : {0.25, 0.45, 0.6, 0.72, 0.84, 0.96, 1.08, 1.25, 1.5}) {
        const double here = part * knee, value = flux(here), slope = (value - y) / (here - x), middle = (here + x) / 2;
        if (!std::isfinite(value)) break;
        const glm::dvec2 old = d.curve.back();
        d.curve.push_back({middle, slope});
        if (!(d.saturates > 0) && slope < 0.9 * start && old.y >= 0.9 * start) d.saturates = old.x + (middle - old.x) * (old.y - 0.9 * start) / (old.y - slope);
        x = here; y = value;
        send();
        if (slope < 0.3 * start) break;
    }
}

void solveDesign(const MaterialRequest& request, const std::function<void(DesignPicture)>& send) {
    static const int bricks[] = {60000, 220000, 700000};
    const auto show = [&](Design d, bool finished) { d.finished = finished; send({std::make_shared<Design>(std::move(d))}); };
    const Design quick = designOf(request, 40000);
    if (!quick.error.empty()) { show(quick, true); return; }
    show(quick, false);
    Design fine = designOf(request, bricks[std::clamp(request.options.detail, 0, 2)]);
    fine.change = std::fabs((fine.transformer ? fine.leakage() / quick.leakage() : fine.coil[0].inductance / quick.coil[0].inductance) - 1);
    if (fine.transformer) { show(fine, true); return; }
    show(fine, false);
    bend(fine, request, 40000, [&] { show(fine, false); });
    show(fine, true);
}

std::string Design::spice() const {
    std::string out;
    const auto line = [&](const char* format, double a = 0, double b = 0) { char t[200]; std::snprintf(t, sizeof t, format, a, b); out += t; out += '\n'; };
    if (!transformer) {
        line("* Inductor of %g turns, at %g Hz", coil[0].turns, hertz);
        out += ".subckt inductor 1 2\n";
        line("R1 1 3 %.6g", coil[0].ohms); line("L1 3 2 %.6g", coil[0].inductance);
        if (coreOhms > 0) line("Rc 3 2 %.6g", coreOhms);
        if (coil[0].farads > 0) line("C1 1 2 %.6g", coil[0].farads);
    } else {
        // As two coils that are joined, because any simulator has them, and it is the same circuit
        line("* Transformer of %g : %g turns", coil[0].turns, coil[1].turns);
        line("* At %g Hz. The same as leakages of %g H", hertz, leak1);
        line("* and %g H, with a main inductance of %g H", leak2, main);
        out += ".subckt transformer p1 p2 s1 s2\n";
        line("R1 p1 1 %.6g", coil[0].ohms); line("L1 1 p2 %.6g", coil[0].inductance);
        if (coreOhms > 0) line("Rc 1 p2 %.6g", coreOhms);
        line("L2 2 s2 %.6g", coil[1].inductance); line("R2 2 s1 %.6g", coil[1].ohms);
        line("K1 L1 L2 %.9g", joined);
        if (coil[0].farads > 0) line("C1 p1 p2 %.6g", coil[0].farads);
        if (coil[1].farads > 0) line("C2 s1 s2 %.6g", coil[1].farads);
        if (between > 0) { line("* Half of the capacitance between the coils at each end"); line("C3 p1 s1 %.6g", between / 2); line("C4 p2 s2 %.6g", between / 2); }
    }
    return out + ".ends\n";
}
