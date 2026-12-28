// The heat inside of the solids of a gas, see gas_heat.h and docs/GAS.md
#include "physics/air/gas_heat.h"

#include <algorithm>
#include <cmath>

using glm::dvec3;

GasSolids::GasSolids(const GasProblem& p) : faster(std::max(p.faster, 1e-9)) {
    const int c[] = {p.c[0], p.c[1], p.c[2]};
    const bool flat = c[2] == 1;
    const long long along[] = {1, c[0], (long long)c[0] * c[1]};
    // In the plane everything is for one metre
    const double deep = flat ? 1 : p.step, area = p.step * deep, volume = area * p.step;
    slot.assign(p.bricks(), -1);
    bodies.resize(p.bodies.size());
    for (size_t n = 0; n < p.body.size(); n++) if (const short b = p.body[n]; b >= 0) { slot[n] = (int)body.size(); body.push_back(b); bodies[b].bricks++; }
    const double air = p.airConduction();
    for (size_t b = 0; b < bodies.size(); b++) {
        const GasProblem::Body& from = p.bodies[b];
        Body& to = bodies[b];
        to.fixed = std::isfinite(from.kelvin);
        to.watts = to.bricks ? from.watts / to.bricks : 0;
        to.capacity = std::max(from.capacity, 1.0) * volume;
        to.half = 2 * std::max(from.conduction, 1e-9) * area / p.step;
    }
    const size_t all = body.size();
    kelvin.resize(all); arrived.assign(all, 0); share.resize(all);
    for (size_t i = 0; i < all; i++) {
        const GasProblem::Body& from = p.bodies[body[i]];
        kelvin[i] = std::isfinite(from.kelvin) ? from.kelvin : std::isfinite(from.begins) ? from.begins : p.kelvin;
        share[i] = std::isfinite(from.kelvin) ? 0.0f : (float)(air / (air + std::max(from.conduction, 1e-9)));
    }
    for (int k = 0; k < 3; k++) { next[k].assign(all, -1); joins[k].assign(all, 0); }
    for (size_t n = 0; n < slot.size(); n++) if (const int i = slot[n]; i >= 0) {
        const int x[] = {(int)(n % c[0]), (int)(n / c[0] % c[1]), (int)(n / c[0] / c[1])};
        for (int k = 0; k < (flat ? 2 : 3); k++) if (x[k] + 1 < c[k]) if (const int j = slot[n + along[k]]; j >= 0) {
            // From the center of one to its border, and from there to the center of the other one
            const double a = bodies[body[i]].half, b = bodies[body[j]].half;
            next[k][i] = j; joins[k][i] = (float)(a * b / (a + b));
        }
    }
    if (std::any_of(p.bodies.begin(), p.bodies.end(), [](const GasProblem::Body& b) { return b.emits > 0; }) || p.sun != dvec3(0)) {
        std::vector<double> lines[3], emits, takes, clear;
        for (int k = 0; k < 3; k++) for (int i = 0; i <= c[k]; i++) lines[k].push_back(k == 2 && flat ? i : i * p.step);
        for (const auto& b : p.bodies) { emits.push_back(b.emits); takes.push_back(b.takes); clear.push_back(b.clear); }
        Radiation::Side sides[3][2];
        for (int k = 0; k < 3; k++) for (int up = 0; up < 2; up++) { sides[k][up].kind = (k == 2 && flat) || p.side[k][up] == GasProblem::Wall ? Radiation::Mirrors : Radiation::Shines; sides[k][up].kelvin = p.kelvin; }
        light = std::make_unique<Radiation>(lines, p.body, emits, sides, 1500000);
        for (const auto& f : light->faces) behind.push_back(slot[f.solid]);
        lit.assign(behind.size(), 0); leaves.assign(behind.size(), 0);
        dvec3 sun = p.sun;
        if (flat) sun.z = 0;                     // what goes along the bodies does not reach them
        if (const double power = glm::length(sun); power > 0) { const double to[] = {sun.x / power, sun.y / power, sun.z / power}; lit = light->sunlight(to, power, takes, clear); }
    }
    for (auto* v : {&diagonal, &wanted, &r, &z, &d, &q}) v->assign(all, 0);
}

void GasSolids::step(double seconds) {
    if (!(seconds > 0) || body.empty()) return;
    const int all = (int)body.size();
    const double live = seconds * faster;
    for (int i = 0; i < all; i++) {
        Body& b = bodies[body[i]];
        const double each = b.capacity / live;
        diagonal[i] = each; wanted[i] = each * kelvin[i] + b.watts + arrived[i] / seconds;
        b.gives -= arrived[i];
        arrived[i] = 0;
    }
    if (light) {
        // The surface is a little colder than the center of its brick, by the heat that goes out through that half
        for (size_t f = 0; f < behind.size(); f++) light->faces[f].kelvin = std::max(kelvin[behind[f]] - (leaves[f] - lit[f]) / bodies[body[behind[f]]].half, 1.0);
        light->exchange();
        for (size_t f = 0; f < behind.size(); f++) {
            const auto& face = light->faces[f];
            const int i = behind[f];
            Body& b = bodies[body[i]];
            // Both in line, so what a thin layer of a bad conductor radiates has a limit
            const double conducts = face.conducts > 0 ? face.conducts * b.half / (face.conducts + b.half) : 0;
            diagonal[i] += conducts; wanted[i] += conducts * face.sees + lit[f];
            leaves[f] = conducts;                // its watts, when the new temperature is known
        }
    }
    const auto apply = [&](const std::vector<double>& x, std::vector<double>& y) {
        for (int i = 0; i < all; i++) y[i] = diagonal[i] * x[i];
        for (int k = 0; k < 3; k++) for (int i = 0; i < all; i++) if (const int j = next[k][i]; j >= 0) { const double flow = joins[k][i] * (x[i] - x[j]); y[i] += flow; y[j] -= flow; }
    };
    // Conjugate gradients. What is fixed does not move
    std::vector<double>& over = z;
    std::vector<double> whole(diagonal);
    for (int k = 0; k < 3; k++) for (int i = 0; i < all; i++) if (const int j = next[k][i]; j >= 0) { whole[i] += joins[k][i]; whole[j] += joins[k][i]; }
    apply(kelvin, q);
    double now = 0, large = 0;
    for (int i = 0; i < all; i++) {
        r[i] = bodies[body[i]].fixed ? 0 : wanted[i] - q[i];
        over[i] = r[i] / whole[i]; d[i] = over[i];
        now += r[i] * over[i]; large = std::max(large, std::fabs(over[i]));
    }
    for (rounds = 0; rounds < 800 && large > 2e-9 && now > 0; rounds++) {
        apply(d, q);
        double under = 0;
        for (int i = 0; i < all; i++) { if (bodies[body[i]].fixed) q[i] = 0; under += d[i] * q[i]; }
        if (!(under > 0)) break;
        const double go = now / under;
        double after = 0;
        large = 0;
        for (int i = 0; i < all; i++) {
            kelvin[i] += go * d[i]; r[i] -= go * q[i];
            const double v = r[i] / whole[i];
            z[i] = v; after += r[i] * v; large = std::max(large, std::fabs(v));
        }
        const double part = after / now;
        for (int i = 0; i < all; i++) d[i] = z[i] + part * d[i];
        now = after;
    }
    for (size_t f = 0; f < behind.size(); f++) {
        const int i = behind[f];
        leaves[f] *= kelvin[i] - light->faces[f].sees;
        bodies[body[i]].radiates += leaves[f] * seconds; bodies[body[i]].sun += lit[f] * seconds;
    }
    since += seconds;
}

void GasSolids::report(std::vector<GasHeat>& out) {
    out.assign(bodies.size(), {});
    std::vector<double> sum(bodies.size(), 0);
    for (auto& h : out) { h.coldest = 1e300; h.hottest = -1e300; }
    for (size_t i = 0; i < body.size(); i++) { GasHeat& h = out[body[i]]; sum[body[i]] += kelvin[i]; h.coldest = std::min(h.coldest, kelvin[i]); h.hottest = std::max(h.hottest, kelvin[i]); }
    for (size_t b = 0; b < bodies.size(); b++) {
        Body& from = bodies[b];
        if (!from.bricks) { out[b] = {}; continue; }
        out[b].warm = sum[b] / from.bricks;
        if (since > 0) { out[b].gives = from.gives / since; out[b].radiates = from.radiates / since; out[b].sun = from.sun / since; }
        from.gives = from.radiates = from.sun = 0;
    }
    since = 0;
}

void GasSolids::keep(std::vector<double>& out) const {
    out.insert(out.end(), kelvin.begin(), kelvin.end()); out.insert(out.end(), arrived.begin(), arrived.end()); out.insert(out.end(), leaves.begin(), leaves.end());
    if (light) out.insert(out.end(), light->shines().begin(), light->shines().end());
    for (const Body& b : bodies) for (const double v : {b.gives, b.radiates, b.sun}) out.push_back(v);
    out.push_back(since);
}
bool GasSolids::resume(const std::vector<double>& from) {
    if (from.size() != 2 * kelvin.size() + leaves.size() * (light ? 2 : 1) + 3 * bodies.size() + 1) return false;
    auto at = from.begin();
    const auto take = [&](std::vector<double>& v) { std::copy_n(at, v.size(), v.begin()); at += v.size(); };
    take(kelvin); take(arrived); take(leaves);
    if (light) take(light->shines());
    for (Body& b : bodies) { b.gives = *at++; b.radiates = *at++; b.sun = *at++; }
    since = *at;
    return true;
}
