// What is calculated from the field in 3D: the coils, the energy, the losses and the forces
#include "physics/solid/solid_solver.h"

#include <algorithm>
#include <array>
#include <cmath>

using glm::dvec3;
using Complex = std::complex<double>;
static const double PI = 3.14159265358979323846, MU0 = 4e-7 * PI;

void Solids::coilResults() {
    for (int k = 0; k < coils; k++) {
        SolidSolution::Coil& coil = s.coils[k];
        coil.amperes = amperes[k];
        for (int j = 0; j < sources; j++) {
            if (j < coils) coil.linkage += inductance[k * coils + j] * amperes[j];
            else for (int d = 0; d < 3; d++) for (int i = 0; i + m.stride[d] < m.n; i++) if (given[d][k][i] != 0) coil.linkage += given[d][k][i] * (m.side[d][i] * (w[j][i] - w[j][i + m.stride[d]]) + brought[d][i]);
        }
        const double squares = omega > 0 ? 0.5 : 1;
        s.lost += squares * std::norm(coil.amperes) * coil.resistance;
        for (const int p : coil.parts) if (const double area = parts[p].wireArea() * unit * unit, sigma = problem.parts[p].material.conductivity; sigma > 0 && area > 0)
            s.parts[p].lost += squares * std::norm(coil.amperes) * std::pow(problem.parts[p].turns, 2) * parts[p].turnLength() * unit / (sigma * area);
        for (const int p : coil.parts) if (!near.empty()) {
            double watts = 0;
            for (int i = 0; i < coils; i++) for (int j = 0; j < coils; j++) watts += omega / 2 * (near[p][i * coils + j] * amperes[i] * std::conj(amperes[j])).real();
            coil.near += watts; s.parts[p].lost += watts; s.lost += watts;
        }
        const FemWinding* q = coil.winding >= 0 ? &problem.windings[coil.winding] : nullptr;
        const Complex source = q && !q->open ? (omega > 0 ? std::polar(q->volts, q->phase) : Complex(q->volts)) : 0.0;
        if (q && !q->open) {
            coil.volts = source - coil.amperes * q->ohms - (q->farads > 0 && omega > 0 ? coil.amperes / Complex(0, omega * q->farads) : 0.0);
            coil.load = squares * std::norm(coil.amperes) * q->ohms;
            coil.gives = squares * (source * std::conj(coil.amperes)).real();
        } else coil.volts = coil.amperes * coil.resistance + (omega > 0 ? Complex(0, omega) * coil.linkage : 0.0);
    }
}

// Of the field that is in s. The energy of the iron is the integral of H dB. flows: gives the currents of the metals, and their watts in each brick
void Solids::results(const std::function<void(std::vector<double>&)>& flows) {
    const double mean = omega > 0 ? 0.5 : 1;
    std::vector<dvec3> at(cells);                // of the middle of each brick
    std::vector<float> size(cells);
    std::vector<dvec3> other(omega > 0 ? cells : 0);
    std::vector<float> stored(cells, 0);         // J/m3 without the iron that saturates
    for (int d = 0; d < 3; d++) around(d, [&](int q, double, double, const std::array<int, 4>& on) {
        double re = 0, im = 0, squares = 0;
        for (int k = 0; k < 4; k++) {
            const int e = on[k];
            const double w = filled(q, d, k), mu = w * metal[d][q] + (1 - w) * MU0;
            re += s.h[d][e] / 4; squares += mu * s.h[d][e] * s.h[d][e] / 4;
            if (omega > 0) { im += s.hi[d][e] / 4; squares += mu * s.hi[d][e] * s.hi[d][e] / 4; }
        }
        stored[q] += (float)(squares / 2);
        at[q][d] = re * s.mu[d][q] + (magnets() ? s.own[d][q] : 0);
        if (omega > 0) other[q][d] = im * s.mu[d][q];
    });
    const auto volume = [&](int i, int j, int k) { return h[0][i] * h[1][j] * h[2][k]; };
    double re = 0, im = 0, cross = 0;
    for (int k = 0; k < c[2]; k++) for (int j = 0; j < c[1]; j++) for (int i = 0; i < c[0]; i++) {
        const int q = cell(i, j, k);
        const double v = volume(i, j, k);
        double b2 = glm::dot(at[q], at[q]);
        if (omega > 0) { b2 += glm::dot(other[q], other[q]); const double mu = (s.mu[0][q] + s.mu[1][q] + s.mu[2][q]) / 3.0; re += glm::dot(at[q], at[q]) * v / mu; im += glm::dot(other[q], other[q]) * v / mu; cross += glm::dot(at[q], other[q]) * v / mu; }
        size[q] = (float)std::sqrt(b2);
        const int p = s.part[q];
        double density = 0;
        const Iron* own = p >= 0 ? &iron[p] : nullptr;
        if (own && own->a > 0) {
            const double f = std::sqrt((double)strong[q]), b = own->permeability(f) * f;
            const double inside = b * f - MU0 * f * f / 2 - own->a * (f * std::atan(own->c * f) - std::log1p(own->c * own->c * f * f) / (2 * own->c));
            density = fraction[q] * inside + (1 - fraction[q]) * MU0 * f * f / 2;
        } else density = stored[q];
        if (own && own->a > 0 && !joint.empty() && joint[q] > 0) density += joint[q] * (std::pow(at[q].y, 2) + (omega > 0 ? std::pow(other[q].y, 2) : 0)) / (2 * MU0);
        s.energy += density * v;
        if (p < 0) continue;
        SolidSolution::Part& part = s.parts[p];
        part.volume += fraction[q] * v;
        part.mean += size[q] * fraction[q] * v;
        if (fraction[q] == 1) part.highest = std::max(part.highest, (double)size[q]);
        if (const FemMaterial& f = problem.parts[p].material; omega > 0 && f.lossK > 0) part.core += f.lossK * std::pow(problem.frequency, f.lossF) * std::pow(size[q], f.lossB) * fraction[q] * v;
    }
    for (size_t p = 0; p < parts.size(); p++) {
        SolidSolution::Part& part = s.parts[p];
        if (part.volume > 0) part.mean /= part.volume;
        s.core += part.core;
        s.highest = std::max(s.highest, part.highest);
        const FemMaterial& f = problem.parts[p].material;
        part.body = f.mu != 1 || f.remanence != glm::dvec2(0);
    }
    const auto free = [&](size_t p) { return s.parts[p].solid && std::fabs(problem.parts[p].material.mu - 1) < 0.1 && problem.parts[p].material.remanence == glm::dvec2(0); };
    if (induces) {
        std::vector<double> watts;
        flows(watts);
        s.heat.assign(cells, 0);
        for (int k = 0; k < c[2]; k++) for (int j = 0; j < c[1]; j++) for (int i = 0; i < c[0]; i++) if (const int q = cell(i, j, k), p = s.part[q]; p >= 0 && watts[q] > 0) {
            s.parts[p].lost += watts[q]; s.induced += watts[q];
            s.heat[q] = (float)(watts[q] / volume(i, j, k));
            double x2 = 0, y2 = 0, xy = 0;
            for (int d = 0; d < 3; d++) { x2 += (double)s.j[d][q] * s.j[d][q]; if (omega > 0) { y2 += (double)s.ji[d][q] * s.ji[d][q]; xy += (double)s.j[d][q] * s.ji[d][q]; } }
            // Without iron, only the currents matter
            if (free(p)) s.parts[p].force += mean * volume(i, j, k) * (glm::cross(dvec3(s.j[0][q], s.j[1][q], s.j[2][q]), at[q]) + (omega > 0 ? glm::cross(dvec3(s.ji[0][q], s.ji[1][q], s.ji[2][q]), other[q]) : dvec3(0)));
            if (fraction[q] == 1) s.parts[p].dense = std::max(s.parts[p].dense, std::sqrt((x2 + y2 + std::hypot(x2 - y2, 2 * xy)) / 2));
        }
        for (size_t p = 0; p < parts.size(); p++) {
            s.dense = std::max(s.dense, s.parts[p].dense);
            if (!s.parts[p].solid) continue;
            s.parts[p].body = true;
            if (s.warning.empty() && !parts[p].aligned() && depth[p] < 0.5 * high) s.warning = "The currents go in a layer that is thinner than the bricks, so their heat is only an idea. Use Fine, or a lower frequency";
        }
        s.lost += s.induced;
    }
    s.lost += s.core;
    if (omega > 0) {                              // both parts as they are when the energy is the largest one, and a quarter of a turn after it
        const double angle = 0.5 * std::atan2(2 * cross, re - im), a = std::cos(angle), b = std::sin(angle);
        for (int d = 0; d < 3; d++) for (int i = 0; i < m.n; i++) { const float x = s.h[d][i], y = s.hi[d][i]; s.h[d][i] = (float)(a * x + b * y); s.hi[d][i] = (float)(a * y - b * x); }
        s.phase = angle;
        if (induces) {
            double p = 0, r = 0, t = 0;
            for (int d = 0; d < 3; d++) for (int i = 0; i < cells; i++) { const float x = s.j[d][i], y = s.ji[d][i], u = (float)(a * x + b * y), v = (float)(a * y - b * x); s.j[d][i] = u; s.ji[d][i] = v; p += u * (double)u; r += v * (double)v; t += u * (double)v; }
            s.densest = -0.5 * std::atan2(2 * t, p - r);
        }
    }
    // Force: the stress of the field through the air that touches the part, with a weight that goes from 1 at the part to 0
    for (size_t p = 0; p < parts.size(); p++) {
        SolidSolution::Part& part = s.parts[p];
        if (parts[p].kind == BuildPart::Coil) {
            for (int k = 0; k < c[2]; k++) for (int j = 0; j < c[1]; j++) for (int i = 0; i < c[0]; i++) if (const int q = cell(i, j, k); s.part[q] == (int)p) {
                const Complex current = turns[p] * [&] { for (const auto& coil : s.coils) if (std::find(coil.parts.begin(), coil.parts.end(), (int)p) != coil.parts.end()) return coil.amperes; return Complex(0); }();
                const dvec3 density = parts[p].density(middle(i, j, k)) / (unit * unit) * volume(i, j, k);
                part.force += mean * glm::cross(density, at[q] * current.real() + (omega > 0 ? other[q] * current.imag() : dvec3(0)));
            }
            continue;
        }
        if (!part.body) continue;
        if (free(p)) continue;                   // it is already known
        // In three layers of points when there is space, and nothing at the points of other pieces of iron
        std::vector<float> on(m.n, 0);
        std::vector<char> others(m.n, 0);
        for (int k = 0; k < c[2]; k++) for (int j = 0; j < c[1]; j++) for (int i = 0; i < c[0]; i++) if (const int o = s.part[cell(i, j, k)]; o >= 0 && s.parts[o].body)
            for (int e = 0; e < 8; e++) (o == (int)p ? on[node(i + (e & 1), j + (e >> 1 & 1), k + (e >> 2))] = 1 : others[node(i + (e & 1), j + (e >> 1 & 1), k + (e >> 2))] = 1);
        for (const float weight : {0.6667f, 0.3333f}) {
            const std::vector<float> old = on;
            for (int k = 1; k + 1 < n[2]; k++) for (int j = 1; j + 1 < n[1]; j++) for (int i = 1; i + 1 < n[0]; i++) {
                const int q = node(i, j, k);
                if (old[q] > 0 || others[q]) continue;
                for (int a = -1; a <= 1 && on[q] == 0; a++) for (int b = -1; b <= 1; b++) for (int e = -1; e <= 1; e++) if (old[q + a * m.stride[2] + b * m.stride[1] + e] > 0) on[q] = weight;
            }
        }
        for (int k = 0; k < c[2]; k++) for (int j = 0; j < c[1]; j++) for (int i = 0; i < c[0]; i++) {
            const int q = cell(i, j, k);
            if (s.part[q] == (int)p) continue;
            float least = 1, largest = 0;
            dvec3 slope(0);
            const dvec3 l(h[0][i], h[1][j], h[2][k]);
            for (int e = 0; e < 8; e++) { const float v = on[node(i + (e & 1), j + (e >> 1 & 1), k + (e >> 2))]; least = std::min(least, v); largest = std::max(largest, v); for (int d = 0; d < 3; d++) slope[d] += ((e >> d & 1) ? v : -v) / (4 * l[d]); }
            if (least == largest) continue;
            if (const int o = s.part[q]; o >= 0 && s.parts[o].body) { part.alone = false; continue; }
            const auto push = [&](const dvec3& b) { part.force -= mean * (b * glm::dot(b, slope) - 0.5 * glm::dot(b, b) * slope) / MU0 * volume(i, j, k); };
            push(at[q]);
            if (omega > 0) push(other[q]);
        }
    }
}
