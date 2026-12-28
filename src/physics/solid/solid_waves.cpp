// The parts of build.h with a wave, or as antennas: it prepares the grid of yee.h, and gives its result as the one of solid.h
#include "physics/solid/solid.h"
#include "physics/fields/yee.h"

#include <algorithm>
#include <array>
#include <cmath>

using glm::dvec3;
static const double PI = 3.14159265358979323846, C0 = 299792458.0;

// A source that is thinner than the cubes needs one of their sides
static void thicken(BuildPart& p, double cubes) {
    const double step = 1.001 * cubes;
    const auto least = [&](double& v, double size) { v = std::max(v, size); };
    if (p.kind == BuildPart::Block) { least(p.width, step); least(p.height, step); least(p.depth, step); }
    else if (p.kind == BuildPart::Cylinder) {
        least(p.length, step);
        if (p.hole > 0) { if (p.radius - p.hole < step) p.hole = std::max(0.0, p.radius - step); }
        else least(p.radius, 0.71 * step);
    }
}
static double thinnest(const BuildPart& p) {
    if (p.kind == BuildPart::Block) return std::min({p.width, p.height, p.depth});
    if (p.kind == BuildPart::Cylinder) return std::min(p.length, p.hole > 0 ? p.radius - p.hole : 2 * p.radius);
    if (p.kind == BuildPart::Core) return std::min(p.leg, p.depth);
    return p.around == BuildPart::Ring ? p.radius - p.hole : std::min(p.length, p.thick);
}

static SolidSolution solveWaves(const MaterialRequest& request, int cubes, double finer) {
    SolidSolution s;
    s.wave = true;
    s.request = request;
    s.request.options.round = false;
    s.problem = problemOf(s.request, FemProblem::Wave);
    s.parts.resize(request.parts.size());
    if (request.parts.empty()) { s.error = "There are no parts"; return s; }
    const double unit = s.problem.unit, wave = C0 / s.problem.frequency / unit;        // in the graph
    std::vector<double> faces[3];
    dvec3 low(1e300), high(-1e300);
    double index = 1, thin = 1e300;
    bool sources = false;
    for (size_t i = 0; i < request.parts.size(); i++) {
        const BuildPart& p = request.parts[i];
        const FemPart& q = s.problem.parts[i];
        dvec3 a, b;
        p.bounds(a, b);
        low = glm::min(low, a); high = glm::max(high, b);
        p.planes(faces);
        thin = std::min(thin, thinnest(p));
        if (q.driven) sources = true;
        else if (!reflects(q.material)) index = std::max(index, waveIndex(q.material, s.problem.frequency).real());
    }
    if (!sources && s.problem.arrives == 0) { s.error = "Nothing sends a wave. Write a current in a part, or the strength of a wave that arrives"; return s; }

    // The cubes: as small as the wave and the parts need, if there are not too many
    const double margin = 0.35 * wave, target = std::max(std::min(wave / (20 * index), thin / 4), wave / 250) / finer;
    const auto cost = [&](double step) { double all = 1; for (int k = 0; k < 3; k++) all *= (high[k] - low[k] + 2 * margin) / step + 22; return all; };
    double step = target;
    if (cost(step) > cubes) {
        double few = target, many = 1e3 * target;
        for (int k = 0; k < 50; k++) { const double x = std::sqrt(few * many); (cost(x) > cubes ? few : many) = x; }
        step = many;
    }
    if (step > wave / (5 * index)) { s.error = "The wave is too small for these parts, and it would need too many cubes. Use a lower frequency"; return s; }
    // The size with more faces at the points of the grid
    double best = 1e300, chosen = step;
    for (int k = 0; k <= 60; k++) {
        const double x = step * (1 + 0.003 * k);
        double wrong = 0.002 * k;
        for (const auto& f : faces) for (const double v : f) wrong += std::pow(v / x - std::round(v / x), 2);
        if (wrong < best) { best = wrong; chosen = x; }
    }
    step = chosen;

    YeeProblem y;
    y.frequency = s.problem.frequency; y.step = step * unit;
    for (int k = 0; k < 3; k++) { const double more = std::max(margin, 7 * step); y.low[k] = (int)std::floor((low[k] - more) / step); y.high[k] = (int)std::ceil((high[k] + more) / step); }
    y.tolerance = finer > 0.8 ? 0.01 : 0.03;
    y.arrives = s.problem.arrives;
    y.towards = {std::cos(s.problem.angle), std::sin(s.problem.angle), 0};
    y.electric = s.problem.flat ? dvec3(-y.towards.y, y.towards.x, 0) : dvec3(0, 0, 1);
    y.matter.push_back({});
    std::vector<BuildPart> solid, gaps;          // the ones with a material, and the sources, that are over them. The last one is over the others
    bool thickened = false;
    std::vector<int> sourceOf(request.parts.size(), -1);
    for (size_t i = 0; i < request.parts.size(); i++) {
        BuildPart p = request.parts[i];
        const FemPart& q = s.problem.parts[i];
        if (q.driven) {
            YeeProblem::Source source;
            source.amperes = q.all(true);
            if (p.kind == BuildPart::Coil) {
                source.potential = [p, unit](const dvec3& r) { return p.potential(r / unit) / unit; };
                p.bounds(source.low, source.high);
                source.low *= unit; source.high *= unit;
                source.samples = std::clamp((int)std::ceil(60 * step / thinnest(p)), 30, 300);
            }
            else {
                source.axis = p.kind == BuildPart::Cylinder ? p.axis : p.height >= p.width && p.height >= p.depth ? 1 : p.width >= p.depth ? 0 : 2;
                thicken(p, step);
                gaps.push_back(p);
                source.inside = [p, unit](const dvec3& r) { return p.inside(r / unit); };
            }
            sourceOf[i] = (int)y.sources.size();
            y.sources.push_back(source);
        } else if (p.kind != BuildPart::Coil) {  // without a current, a coil does nothing
            const bool metal = reflects(q.material);
            YeeProblem::Matter m;
            if (metal && thinnest(p) < 0.6 * step) thickened = true;
            m.metal = metal; m.epsilon = std::max(q.material.epsilon, 1.0); m.conductivity = q.material.conductivity; m.mu = std::max(q.material.mu, 1.0);
            y.matter.push_back(m);
            solid.push_back(p);
        }
    }
    const double little = 1e-7 * step;           // a face that is at a point of the grid belongs to its part
    y.at = [&](const dvec3& r) {
        const dvec3 q = r / unit;
        for (const BuildPart& p : gaps) if (p.inside(q)) return 0;
        for (size_t i = solid.size(); i-- > 0;) if (solid[i].inside(q - glm::sign(q - solid[i].at) * little)) return (int)i + 1;
        return 0;
    };
    const YeeResult r = solveYee(y);

    // Its place in the graph
    for (int k = 0; k < 3; k++) {
        s.size[k] = r.size[k];
        for (int i = 0; i < r.size[k]; i++) s.lines[k].push_back((y.low[k] + i) * step);
        s.h[k] = r.re[k]; s.hi[k] = r.im[k];
    }
    const int c[] = {s.size[0] - 1, s.size[1] - 1, s.size[2] - 1};
    for (auto& m : s.mu) m.assign((size_t)c[0] * c[1] * c[2], 1);
    s.part.assign((size_t)c[0] * c[1] * c[2], -1);
    // The drawing of the mesh has the cubes with their center in a part, and for the thin ones all the cubes that they touch
    std::vector<BuildPart> drawn = request.parts;
    std::vector<char> narrow(drawn.size(), 0);
    std::vector<dvec3> from(drawn.size()), to(drawn.size());
    for (size_t q = 0; q < drawn.size(); q++) {
        narrow[q] = thinnest(drawn[q]) < 1.5 * step;
        if (narrow[q] && drawn[q].kind != BuildPart::Coil) thicken(drawn[q], 0.3 * step);
        drawn[q].bounds(from[q], to[q]);
    }
    const auto touches = [&](size_t q, const dvec3& p) {
        if (drawn[q].inside(p)) return true;
        if (!narrow[q] || glm::any(glm::lessThan(p + 0.5 * step, from[q])) || glm::any(glm::greaterThan(p - 0.5 * step, to[q]))) return false;
        for (int n = 0; n < 125; n++) if (drawn[q].inside(p + (dvec3(n % 5, n / 5 % 5, n / 25) / 4.0 - 0.5) * 0.98 * step)) return true;
        return false;
    };
    std::vector<std::vector<float>> strong(c[2]);
    parallelFor(c[2], [&](int k) {
        for (int j = 0; j < c[1]; j++) for (int i = 0; i < c[0]; i++) {
            const dvec3 p = (dvec3(y.low) + dvec3(i, j, k) + 0.5) * step;
            for (size_t q = request.parts.size(); q-- > 0;) if (touches(q, p)) { s.part[i + c[0] * (j + (size_t)c[1] * k)] = (short)q; break; }
            if ((i + j + k) % 5 == 0) if (const double v = s.strength(p); v > 0) strong[k].push_back((float)v);
        }
    });
    // Next to a wire and to an edge there is no limit, so the colors are for almost all the places
    std::vector<float> all;
    for (const auto& v : strong) all.insert(all.end(), v.begin(), v.end());
    if (!all.empty()) { const auto at = all.begin() + (size_t)(0.99 * (all.size() - 1)); std::nth_element(all.begin(), at, all.end()); s.highest = *at; }
    s.radiated = r.radiated; s.absorbed = r.absorbed; s.directivity = r.directivity; s.best = r.best; s.shadow = r.shadow; s.radar = r.radar;
    s.steps = r.steps; s.rounds = r.turns; s.cube = step;
    s.impedance.assign(request.parts.size(), 0);
    for (size_t i = 0; i < sourceOf.size(); i++) if (sourceOf[i] >= 0) if (const auto a = s.problem.parts[i].all(true); a != 0.0) s.impedance[i] = r.volts[sourceOf[i]] / a;
    if (!r.steady) s.warning = "It keeps some energy for a long time, as a closed box, and it was still changing";
    else if (wave / step < 9 * index) s.warning = "There are few cubes in each wave, so this is only an idea of it";
    else if (thickened) s.warning = "Some metal is thinner than the cubes, and it was calculated with their size";
    return s;
}

void solveSolidWaves(const MaterialRequest& request, const std::function<void(SolidPicture)>& send) {
    static const int cubes[] = {250000, 700000, 2200000};
    const int detail = std::clamp(request.options.detail, 0, 2);
    SolidPicture picture;
    const auto quick = std::make_shared<SolidSolution>(solveWaves(request, 110000, 0.6));
    // Perhaps the wave only needs more cubes
    if (quick->error.empty()) { picture.solution = quick; send(picture); }
    const auto fine = std::make_shared<SolidSolution>(solveWaves(request, cubes[detail], std::array<double, 3>{0.8, 1, 1.4}[detail]));
    fine->finished = true;
    if (quick->error.empty() && quick->radiated > 0) fine->change = std::fabs(fine->radiated / quick->radiated - 1);
    picture.error = fine->error;
    picture.solution = fine;
    send(picture);
}
