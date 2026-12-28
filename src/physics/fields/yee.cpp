// The steps of the fields E and H, the materials, and the borders that absorb. See yee.h
#include "physics/fields/yee.h"

#include "base/background.h"

#include <algorithm>
#include <array>
#include <cmath>
#if defined(_M_X64) || defined(__SSE2__)
#include <emmintrin.h>
#endif

using glm::dvec3;
using Complex = std::complex<double>;
static const double PI = 3.14159265358979323846, C0 = 299792458.0, ETA = 376.730313668;
static const int LAYER = 10;                     // cubes that absorb

// Waves that almost disappeared become numbers that are too small for a float, and the processor is many times slower with them. Here they are 0
struct NoTiny {
#if defined(_M_X64) || defined(__SSE2__)
    unsigned int before = _mm_getcsr();
    NoTiny() { _mm_setcsr(before | 0x8040); }
    ~NoTiny() { _mm_setcsr(before); }
#endif
};

namespace {
// H is multiplied by 377 ohm, so both fields have V/m. All the arrays have one place for each point of the grid
struct Grid {
    int n[3], stride[3];
    size_t all = 0;
    float s = 0;                                 // c dt / step
    bool lossy = false, magnetic = false;
    std::vector<float> e[3], h[3], keep[3], gain[3], weak[3];      // E = keep E + gain curl H.  H -= s weak curl E
    // What the layer adds to each derivative. First index: E or H. Then the field, and which one of its two derivatives
    std::vector<float> memory[2][3][2];
    std::vector<float> decay[2], add[2];         // of the 2 LAYER places of the layer, at the points and between them

    // Position in the layer, or -1
    int layerOf(int axis, int i) const { return i < LAYER ? i : i >= n[axis] - LAYER ? i - (n[axis] - 2 * LAYER) : -1; }

    void line(int which, int a, int part, int axis, int j, int k, float sign) {
        // F += coefficient * (what is remembered of the derivative of G along "axis")
        const int g = 3 - a - axis;
        std::vector<float>& m = memory[which][a][part];
        const float* const G = which ? e[g].data() : h[g].data();
        float* const F = which ? h[a].data() : e[a].data();
        const float* const w = which ? (magnetic ? weak[a].data() : nullptr) : gain[a].data();
        const int back = which ? 0 : stride[axis], next = which ? stride[axis] : 0;
        const size_t row = (size_t)j * stride[1] + (size_t)k * stride[2];
        const float* const d = decay[which].data(); const float* const c = add[which].data();
        const auto go = [&](size_t q, size_t p, int l) {
            m[p] = d[l] * m[p] + c[l] * (G[q + next] - G[q - back]);
            F[q] += sign * (w ? w[q] * (which ? s : 1.0f) : s) * m[p];
        };
        const int first = which ? 0 : 1;
        if (axis == 0) {
            const size_t base = ((size_t)k * n[1] + j) * 2 * LAYER;
            for (int i = first; i < LAYER; i++) go(row + i, base + i, i);
            for (int l = LAYER; l < 2 * LAYER - 1; l++) go(row + n[0] - 2 * LAYER + l, base + l, l);
            return;
        }
        const int l = layerOf(axis, axis == 1 ? j : k);
        if (l < 0 || l == 2 * LAYER - 1) return;
        const size_t base = axis == 1 ? ((size_t)k * 2 * LAYER + l) * n[0] : ((size_t)l * n[1] + j) * n[0];
        const float x = d[l], y = c[l], z = sign * (which ? s : 1.0f), z1 = sign * s;
        float* __restrict M = m.data() + base; float* __restrict R = F + row;
        const float* const G1 = G + row + next; const float* const G0 = G + row - back;
        if (w) { const float* const v = w + row; for (int i = first; i < n[0] - 1; i++) { M[i] = x * M[i] + y * (G1[i] - G0[i]); R[i] += z * v[i] * M[i]; } }
        else for (int i = first; i < n[0] - 1; i++) { M[i] = x * M[i] + y * (G1[i] - G0[i]); R[i] += z1 * M[i]; }
    }
    void electric(int k) {
        for (int a = 0; a < 3; a++) {
            const int b = (a + 1) % 3, c = (a + 2) % 3;
            const size_t sb = stride[b], sc = stride[c];
            for (int j = 1; j < n[1] - 1; j++) {
                const size_t row = (size_t)j * stride[1] + (size_t)k * stride[2];
                float* __restrict E = e[a].data() + row;
                const float* const Hc = h[c].data() + row; const float* const Hb = h[b].data() + row; const float* const g = gain[a].data() + row;
                const float* const Hc1 = Hc - sb; const float* const Hb1 = Hb - sc;
                if (lossy) { const float* const w = keep[a].data() + row; for (int i = 1; i < n[0] - 1; i++) E[i] = w[i] * E[i] + g[i] * (Hc[i] - Hc1[i] - Hb[i] + Hb1[i]); }
                else for (int i = 1; i < n[0] - 1; i++) E[i] += g[i] * (Hc[i] - Hc1[i] - Hb[i] + Hb1[i]);
                line(0, a, 0, b, j, k, 1); line(0, a, 1, c, j, k, -1);
            }
        }
    }
    void magnets(int k) {
        for (int a = 0; a < 3; a++) {
            const int b = (a + 1) % 3, c = (a + 2) % 3;
            const size_t sb = stride[b], sc = stride[c];
            for (int j = 0; j < n[1] - 1; j++) {
                const size_t row = (size_t)j * stride[1] + (size_t)k * stride[2];
                float* __restrict H = h[a].data() + row;
                const float* const Ec = e[c].data() + row; const float* const Eb = e[b].data() + row;
                const float* const Ec1 = Ec + sb; const float* const Eb1 = Eb + sc;
                const float t = s;
                if (magnetic) { const float* const w = weak[a].data() + row; for (int i = 0; i < n[0] - 1; i++) H[i] -= t * w[i] * (Ec1[i] - Ec[i] - Eb1[i] + Eb[i]); }
                else for (int i = 0; i < n[0] - 1; i++) H[i] -= t * (Ec1[i] - Ec[i] - Eb1[i] + Eb[i]);
                line(1, a, 0, b, j, k, -1); line(1, a, 1, c, j, k, 1);
            }
        }
    }
};
// A place where something is added in each step: value cos(w t) + other sin(w t)
struct Push { size_t q; float value, other; };
}

YeeResult solveYee(const YeeProblem& p) {
    YeeResult out;
    Grid g;
    for (int d = 0; d < 3; d++) g.n[d] = p.high[d] - p.low[d] + 1 + 2 * LAYER;
    g.stride[0] = 1; g.stride[1] = g.n[0]; g.stride[2] = g.n[0] * g.n[1];
    g.all = (size_t)g.stride[2] * g.n[2];
    const double omega = 2 * PI * p.frequency, k0 = omega / C0, step = p.step;
    const int turn = 4 * std::max(3, (int)std::ceil(1 / p.frequency / (0.99 * step / (C0 * std::sqrt(3.0))) / 4));       // steps
    const double dt = 1 / p.frequency / turn, s = C0 * dt / step;
    g.s = (float)s;
    const auto place = [&](int i, int j, int k) { return dvec3(p.low.x - LAYER + i, p.low.y - LAYER + j, p.low.z - LAYER + k) * step; };
    const auto spot = [&](int i, int j, int k) { return (size_t)i + (size_t)j * g.stride[1] + (size_t)k * g.stride[2]; };
    const auto half = [&](int a) { dvec3 v(0); v[a] = 0.5 * step; return v; };
    for (const YeeProblem::Matter& m : p.matter) { g.lossy = g.lossy || (!m.metal && m.conductivity > 0); g.magnetic = g.magnetic || (!m.metal && m.mu != 1); }

    // The layer: a conductivity that grows, for E and for H, and that forgets
    for (const int w : {0, 1}) for (int l = 0; l < 2 * LAYER; l++) {
        const double x = l < LAYER ? l + 0.5 * w : l + 0.5 * w - LAYER, deep = std::clamp(l < LAYER ? (LAYER - x) / LAYER : (x + 1) / LAYER, 0.0, 1.0);
        const double sigma = 0.8 * 4 / step * std::pow(deep, 3), alpha = 0.15 * k0 * (1 - deep);        // both multiplied by 377 ohm
        const double d = std::exp(-(sigma + alpha) * C0 * dt);
        g.decay[w].push_back((float)d);
        g.add[w].push_back((float)(sigma > 0 ? sigma / (sigma + alpha) * (d - 1) : 0));
    }
    for (int a = 0; a < 3; a++) {
        g.e[a].assign(g.all, 0); g.h[a].assign(g.all, 0); g.gain[a].assign(g.all, (float)s);
        if (g.lossy) g.keep[a].assign(g.all, 1);
        if (g.magnetic) g.weak[a].assign(g.all, 1);
        for (int w = 0; w < 2; w++) for (int part = 0; part < 2; part++) g.memory[w][a][part].assign(g.all / g.n[(a + 1 + part) % 3] * 2 * LAYER, 0);
    }

    // Matter. Each side of a cube has the mean of what is around it
    const auto arrive = [&](const dvec3& r) { return std::polar(1.0, -k0 * glm::dot(p.towards, r)); };
    const dvec3 magneticWay = glm::cross(p.towards, p.electric);
    std::vector<std::vector<Push>> fixed(g.n[2]), pushE(g.n[2]), pushH(g.n[2]);         // of each plane. fixed: the metals
    const bool metals = std::any_of(p.matter.begin(), p.matter.end(), [](const YeeProblem::Matter& m) { return m.metal; });
    std::vector<char> solid(metals ? g.all : 0, 0);              // points with metal at less than half a cube
    if (metals) parallelFor(g.n[2] - 2 * LAYER, [&](int plane) {
        const int k = plane + LAYER;
        for (int j = LAYER; j < g.n[1] - LAYER; j++) for (int i = LAYER; i < g.n[0] - LAYER; i++) {
            const dvec3 r = place(i, j, k);
            bool in = p.matter[p.at(r)].metal;
            for (int c = 0; c < 6 && !in; c++) { dvec3 v = r; v[c / 2] += (c % 2 ? 0.499 : -0.499) * step; in = p.matter[p.at(v)].metal; }
            solid[spot(i, j, k)] = in;
        }
    });
    std::array<std::vector<std::vector<Push>>, 3> onMetal, onE, onH;
    for (int a = 0; a < 3; a++) { onMetal[a].resize(g.n[2]); onE[a].resize(g.n[2]); onH[a].resize(g.n[2]); }
    parallelFor(g.n[2] - 2 * LAYER, [&](int plane) {
        const int k = plane + LAYER;
        for (int j = LAYER; j < g.n[1] - LAYER; j++) for (int i = LAYER; i < g.n[0] - LAYER; i++) for (int a = 0; a < 3; a++) {
            const size_t q = spot(i, j, k);
            const dvec3 r = place(i, j, k) + half(a);
            const int middle = p.at(r);
            bool metal = metals && solid[q] && solid[q + g.stride[a]];
            if (metal && !p.matter[middle].metal) {              // perhaps something is between two metals, and if not they are a thin sheet
                metal = false;
                for (int c = 0; c < 4 && !metal; c++) { dvec3 v = r; v[(a + 1 + c / 2) % 3] += (c % 2 ? 0.499 : -0.499) * step; metal = p.matter[p.at(v)].metal; }
            }
            // Pieces that follow each other along the field are as capacitors in series, and the ones at its sides in parallel
            double eps = 0, sigma = 0;
            if (!metal) {
                double series = 0;
                int pieces = 0;
                for (int c = 0; c < 4; c++) {
                    double beside = 0;
                    int count = 0;
                    for (int u = 0; u < 4; u++) {
                        dvec3 q = r;
                        q[a] += (c - 1.5) / 4 * step; q[(a + 1) % 3] += (u & 1 ? 0.25 : -0.25) * step; q[(a + 2) % 3] += (u & 2 ? 0.25 : -0.25) * step;
                        const YeeProblem::Matter& m = p.matter[p.at(q)];
                        if (m.metal) continue;
                        beside += m.epsilon; sigma += m.conductivity / 16; count++;
                    }
                    if (count) { series += count / beside; pieces++; }
                }
                eps = pieces ? pieces / series : 1;
                if (std::fabs(eps - 1) < 1e-9) eps = 1;
            }
            const Complex wave = p.arrives * arrive(r);
            if (metal) {
                g.gain[a][q] = 0; if (g.lossy) g.keep[a][q] = 0;
                if (const Complex v = -wave * p.electric[a]; v != 0.0) onMetal[a][k].push_back({q, (float)v.real(), (float)-v.imag()});
            } else if (eps != 1 || sigma != 0) {
                const double loss = sigma * ETA * C0 * dt / (2 * eps);
                g.gain[a][q] = (float)(s / eps / (1 + loss));
                if (g.lossy) g.keep[a][q] = (float)((1 - loss) / (1 + loss));
                // The wave that arrives also moves the charges of the matter
                const Complex v = -wave * p.electric[a] * (Complex(0, omega) * dt * (eps - 1) + sigma * ETA * C0 * dt) / eps / (1 + loss);
                if (v != 0.0) onE[a][k].push_back({q, (float)v.real(), (float)-v.imag()});
            }
            if (!g.magnetic) continue;
            const dvec3 f = place(i, j, k) + half((a + 1) % 3) + half((a + 2) % 3);
            double mu = 0;
            for (int c = 0; c < 8; c++) { const YeeProblem::Matter& m = p.matter[p.at(f + dvec3(c & 1 ? 0.25 : -0.25, c & 2 ? 0.25 : -0.25, c & 4 ? 0.25 : -0.25) * step)]; mu += (m.metal ? 1 : m.mu) / 8; }
            if (mu == 1) continue;
            g.weak[a][q] = (float)(1 / mu);
            const Complex v = -p.arrives * arrive(f) * magneticWay[a] * Complex(0, omega) * dt * (mu - 1) / mu;
            if (v != 0.0) onH[a][k].push_back({q, (float)v.real(), (float)-v.imag()});
        }
    });
    // Currents. A coil is the curl of its potential, so no charge appears in it
    struct Flow { size_t q; int axis; double density; };                  // of 1 A, by step^2
    std::vector<std::vector<Flow>> flows(p.sources.size());
    std::vector<std::vector<Flow>> some(g.n[2]);
    for (size_t which = 0; which < p.sources.size(); which++) for (int a = 0; a < 3; a++) {
        const YeeProblem::Source& source = p.sources[which];
        const int b = (a + 1) % 3, c = (a + 2) % 3;
        if (source.potential) {
            // The potential goes through the faces of the cubes, and each face has the mean one of its surroundings. So a wire that is thinner than
            // the cubes has the correct current too
            std::vector<dvec3> around;                 // not in rows, because a thin coil could be between two of them
            for (int x = 0; x < source.samples; x++) around.push_back((glm::fract(0.5 + (x + 1.0) * dvec3(0.8191725133961645, 0.6710436067037893, 0.5497004779019703)) - 0.5) * step);
            const auto mean = [&](std::vector<float>& t, int d) {
                t.assign(g.all, 0);
                parallelFor(g.n[2] - 2 * LAYER + 2, [&](int plane) {
                    const int k = plane + LAYER - 1;
                    for (int j = LAYER - 1; j < g.n[1] - LAYER; j++) for (int i = LAYER - 1; i < g.n[0] - LAYER; i++) {
                        const dvec3 r = place(i, j, k) + half((d + 1) % 3) + half((d + 2) % 3);
                        if (glm::any(glm::lessThan(r + step, source.low)) || glm::any(glm::greaterThan(r - step, source.high))) continue;
                        double sum = 0;
                        for (const dvec3& x : around) sum += source.potential(r + x)[d];
                        t[spot(i, j, k)] = (float)(sum / around.size());
                    }
                });
            };
            std::vector<float> tb, tc;
            mean(tb, b); mean(tc, c);
            parallelFor(g.n[2] - 2 * LAYER, [&](int plane) {
                const int k = plane + LAYER;
                for (int j = LAYER; j < g.n[1] - LAYER; j++) for (int i = LAYER; i < g.n[0] - LAYER; i++) {
                    const size_t q = spot(i, j, k);
                    const double density = ((double)tc[q] - tc[q - g.stride[b]] - tb[q] + tb[q - g.stride[c]]) / step;
                    if (std::fabs(density) * step * step < 1e-9) continue;
                    some[k].push_back({q, a, density * step * step});
                    const Complex v = -source.amperes * density * ETA * step * (double)g.gain[a][q];
                    onE[a][k].push_back({q, (float)v.real(), (float)-v.imag()});
                }
            });
            for (auto& x : some) { flows[which].insert(flows[which].end(), x.begin(), x.end()); x.clear(); }
        } else if (a == source.axis) {
            // The same current through all its sections
            std::vector<std::vector<size_t>> sections(g.n[a]);
            for (int k = LAYER; k < g.n[2] - LAYER; k++) for (int j = LAYER; j < g.n[1] - LAYER; j++) for (int i = LAYER; i < g.n[0] - LAYER; i++)
                if (source.inside(place(i, j, k) + half(a))) sections[a == 0 ? i : a == 1 ? j : k].push_back(spot(i, j, k));
            for (const auto& section : sections) for (const size_t q : section) {
                const Complex v = -source.amperes / (double)section.size() / step * ETA * (double)g.gain[a][q];
                flows[which].push_back({q, a, 1.0 / section.size()});
                onE[a][q / g.stride[2]].push_back({q, (float)v.real(), (float)-v.imag()});
            }
        }
    }

    // Steps
    std::vector<float> re[3], im[3], before[3], other[3];
    for (int a = 0; a < 3; a++) { re[a].assign(g.all, 0); im[a].assign(g.all, 0); before[a].assign(g.all, 0); other[a].assign(g.all, 0); }
    const auto rise = [&](double t) { const double x = t * p.frequency / 2; return x >= 1 ? 1 : 0.5 - 0.5 * std::cos(PI * x); };
    const auto put = [&](std::array<std::vector<std::vector<Push>>, 3>& list, std::vector<float> (&f)[3], int k, double t, bool replace) {
        const float c = (float)(rise(t) * std::cos(omega * t)), z = (float)(rise(t) * std::sin(omega * t));
        for (int a = 0; a < 3; a++) { float* const F = f[a].data(); if (replace) for (const Push& x : list[a][k]) F[x.q] = x.value * c + x.other * z; else for (const Push& x : list[a][k]) F[x.q] += x.value * c + x.other * z; }
    };
    const int block = 4, blocks = (g.n[2] + block - 1) / block;
    const int across = (int)std::ceil((g.n[0] + g.n[1] + g.n[2]) / s / turn / 2);        // turns that a wave needs to arrive everywhere
    int count = 0;
    for (int t = 0; t < p.turns; t++) {
        for (int i = 0; i < turn; i++, count++) {
            if (const int quarter = turn / 4; i % quarter == 0) {
                // Two values that are half a turn apart, so a constant field does not count
                const int which = i / quarter;
                const float sign = which < 2 ? 0.5f : -0.5f;
                parallelFor(blocks, [&](int b) {
                    const size_t from = (size_t)b * block * g.stride[2], to = std::min(g.all, (size_t)(b + 1) * block * g.stride[2]);
                    for (int a = 0; a < 3; a++) {
                        float* const x = which % 2 ? other[a].data() : before[a].data(); const float* const E = g.e[a].data();
                        if (which < 2) for (size_t q = from; q < to; q++) x[q] = sign * E[q]; else for (size_t q = from; q < to; q++) x[q] += sign * E[q];
                    }
                });
            }
            const double now = count * dt;
            // H from E at this moment, and then E of the next one
            parallelFor(blocks, [&](int b) { const NoTiny quick; for (int k = b * block; k < std::min(g.n[2] - 1, (b + 1) * block); k++) { g.magnets(k); if (g.magnetic) put(onH, g.h, k, now, false); } });
            parallelFor(blocks, [&](int b) { const NoTiny quick; for (int k = std::max(1, b * block); k < std::min(g.n[2] - 1, (b + 1) * block); k++) { g.electric(k); put(onE, g.e, k, now + dt / 2, false); put(onMetal, g.e, k, now + dt, true); } });
            Background::spend(2000);
        }
        // before: the real part. other: the one of a quarter of a turn later, which is the imaginary part with its sign changed
        double size = 0, difference = 0;
        std::vector<std::array<double, 2>> sums(blocks, {0, 0});
        parallelFor(blocks, [&](int b) {
            const size_t from = (size_t)b * block * g.stride[2], to = std::min(g.all, (size_t)(b + 1) * block * g.stride[2]);
            double u = 0, v = 0;
            for (int a = 0; a < 3; a++) for (size_t q = from; q < to; q++) {
                const float x = before[a][q], y = -other[a][q], dx = x - re[a][q], dy = y - im[a][q];
                u += x * x + y * y; v += dx * dx + dy * dy;
                re[a][q] = x; im[a][q] = y;
            }
            sums[b] = {u, v};
        });
        for (const auto& b : sums) { size += b[0]; difference += b[1]; }
        out.turns = t + 1;
        out.difference = size > 0 ? std::sqrt(difference / size) : 0;
        Background::progress(std::min(0.95, (t + 1.0) / (across + 5)));
        if (t >= 2 + across && out.difference < p.tolerance) { out.steady = true; break; }
        if (!std::isfinite(size)) break;
    }
    out.steps = count;

    // Power that goes through a box around everything, and the far field from the currents that would be on it
    const double curl = s / (2 * std::sin(omega * dt / 2));
    const auto E = [&](int a, size_t q) { return Complex(re[a][q], im[a][q]); };
    const auto H = [&](int a, size_t q) {
        const int b = (a + 1) % 3, c = (a + 2) % 3;
        return Complex(0, curl) * (E(c, q + g.stride[b]) - E(c, q) - E(b, q + g.stride[c]) + E(b, q));
    };
    for (const auto& flow : flows) { Complex v = 0; for (const Flow& f : flow) v -= E(f.axis, f.q) * f.density * step; out.volts.push_back(v); }
    struct Tile { dvec3 place; Complex j[3], m[3]; };                // j: n x H (377 ohm), m: -n x E
    std::vector<Tile> tiles;
    double mixed = 0;
    const int first = LAYER + 2;
    for (int d = 0; d < 3; d++) for (const int side : {0, 1}) {
        const int b = (d + 1) % 3, c = (d + 2) % 3;
        const double sign = side ? 1 : -1;
        int i[3];
        i[d] = side ? g.n[d] - 1 - first : first;
        for (i[c] = first; i[c] < g.n[c] - 1 - first; i[c]++) for (i[b] = first; i[b] < g.n[b] - 1 - first; i[b]++) {
            const size_t q = spot(i[0], i[1], i[2]), B = g.stride[b], K = g.stride[c], D = g.stride[d];
            const Complex eb = 0.5 * (E(b, q) + E(b, q + K)), ec = 0.5 * (E(c, q) + E(c, q + B));
            const Complex hb = 0.25 * (H(b, q) + H(b, q + B) + H(b, q - D) + H(b, q + B - D)), hc = 0.25 * (H(c, q) + H(c, q + K) + H(c, q - D) + H(c, q + K - D));
            Tile t;
            t.place = place(i[0], i[1], i[2]) + half(b) + half(c);
            const auto flow = [&](Complex x, Complex y, Complex u, Complex v) { return sign * (x * std::conj(v) - y * std::conj(u)).real() / (2 * ETA) * step * step; };
            out.radiated += flow(eb, ec, hb, hc);
            if (p.arrives != 0) {
                const Complex w = p.arrives * arrive(t.place);
                mixed += flow(w * p.electric[b], w * p.electric[c], hb, hc) + flow(eb, ec, w * magneticWay[b], w * magneticWay[c]);
            }
            t.j[d] = 0; t.j[b] = -sign * hc; t.j[c] = sign * hb;
            t.m[d] = 0; t.m[b] = sign * ec; t.m[c] = -sign * eb;
            tiles.push_back(t);
        }
    }
    // W for each stereoradian
    const auto far = [&](const dvec3& way) {
        const dvec3 u = glm::normalize(std::fabs(way.z) < 0.9 ? glm::cross(dvec3(0, 0, 1), way) : glm::cross(dvec3(1, 0, 0), way)), v = glm::cross(way, u);
        Complex a = 0, b = 0;
        for (const Tile& t : tiles) {
            const Complex turned = std::polar(step * step, k0 * glm::dot(way, t.place));
            const auto dot = [](const Complex (&x)[3], const dvec3& y) { return x[0] * y.x + x[1] * y.y + x[2] * y.z; };
            a += (dot(t.j, u) + dot(t.m, v)) * turned;
            b += (dot(t.j, v) - dot(t.m, u)) * turned;
        }
        return k0 * k0 / (32 * PI * PI * ETA) * (std::norm(a) + std::norm(b));
    };
    if (out.radiated > 0) {
        const int rings = 12, around = 24;
        std::vector<double> value((rings + 1) * around, 0);
        const auto wayOf = [&](int r, int a) { const double x = PI * r / rings, y = 2 * PI * a / around; return dvec3(std::sin(x) * std::cos(y), std::sin(x) * std::sin(y), std::cos(x)); };
        parallelFor((int)value.size(), [&](int i) { value[i] = far(wayOf(i / around, i % around)); });
        const int most = (int)(std::max_element(value.begin(), value.end()) - value.begin());
        out.best = wayOf(most / around, most % around);
        out.directivity = 4 * PI * value[most] / out.radiated;
    }
    if (p.arrives != 0) {
        const double density = p.arrives * p.arrives / (2 * ETA);
        out.shadow = out.radiated / density;
        out.radar = 4 * PI * far(-p.towards) / density;
        out.absorbed = std::max(0.0, -(out.radiated + mixed));
    }

    // All the field, without the layer
    for (int d = 0; d < 3; d++) out.size[d] = g.n[d] - 2 * LAYER;
    for (int a = 0; a < 3; a++) { out.re[a].resize((size_t)out.size[0] * out.size[1] * out.size[2]); out.im[a].resize(out.re[a].size()); }
    parallelFor(out.size[2], [&](int k) {
        for (int j = 0; j < out.size[1]; j++) for (int i = 0; i < out.size[0]; i++) for (int a = 0; a < 3; a++) {
            const size_t q = spot(i + LAYER, j + LAYER, k + LAYER), to = i + (size_t)out.size[0] * (j + (size_t)out.size[1] * k);
            const Complex w = p.arrives != 0 ? p.arrives * p.electric[a] * arrive(place(i + LAYER, j + LAYER, k + LAYER) + half(a)) : Complex(0);
            const bool metal = g.gain[a][q] == 0;
            out.re[a][to] = metal ? 0 : re[a][q] + (float)w.real();
            out.im[a][to] = metal ? 0 : im[a][q] + (float)w.imag();
        }
    });
    return out;
}
