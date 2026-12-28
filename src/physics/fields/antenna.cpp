// The method of moments: the integrals between the pieces of the wires, their currents, and their field. See antenna.h
#include "physics/fields/antenna.h"
#include "language/expression.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <sstream>

using glm::dvec3;
using Complex = std::complex<double>;
static const double PI = 3.14159265358979323846, LIGHT = 299792458, MU = 4e-7 * PI, ETA = MU * LIGHT;
static const Complex J(0, 1);

// ------------------------------------------------------------------ Integrals between two pieces

namespace {
struct Rule { int count; double x[10], w[10]; };        // from 0 to 1
Rule gauss(int n) {
    Rule r{n, {}, {}};
    for (int i = 0; i < n; i++) {
        double x = std::cos(PI * (i + 0.75) / (n + 0.5)), d = 1;
        for (int k = 0; k < 50; k++) {
            double a = 1, b = x;
            for (int j = 2; j <= n; j++) { const double c = ((2 * j - 1) * x * b - (j - 1) * a) / j; a = b; b = c; }
            d = n * (x * b - a) / (x * x - 1);
            const double step = b / d;
            x -= step;
            if (std::fabs(step) < 1e-15) break;
        }
        r.x[i] = (1 - x) / 2; r.w[i] = 1 / ((1 - x * x) * d * d);
    }
    return r;
}
// The same, with more points near both ends
Rule ends(int n) {
    Rule r = gauss(n);
    for (int i = 0; i < n; i++) { const double s = r.x[i]; r.x[i] = s * s * (3 - 2 * s); r.w[i] *= 6 * s * (1 - s); }
    return r;
}
const Rule TWO = gauss(2), THREE = gauss(3), FOUR = gauss(4), EIGHT = gauss(8), ENDS = ends(10);

// Integrals of t^i u^j e^(-j k r)/r, with t and u from 0 to 1 along two pieces: 00, 10, 01, 11
struct Coupling { Complex v[4]; };
Coupling couple(const dvec3& a0, const dvec3& a1, const dvec3& b0, const dvec3& b1, double radius, double k) {
    // The exact integral is along the longest one
    if (glm::length(a1 - a0) > 1.5 * glm::length(b1 - b0)) { Coupling c = couple(b0, b1, a0, a1, radius, k); std::swap(c.v[1], c.v[2]); return c; }
    Coupling out{};
    const dvec3 da = a1 - a0, db = b1 - b0;
    const double la = glm::length(da), lb = glm::length(db), apart = glm::length((a0 + a1 - b0 - b1) * 0.5) / (la + lb), thin = radius * radius;
    const auto add = [&](double t, double u, Complex g) { out.v[0] += g; out.v[1] += t * g; out.v[2] += u * g; out.v[3] += t * u * g; };
    if (apart > 1.2) {
        const Rule &p = apart > 4 ? TWO : THREE, &q = p;
        for (int i = 0; i < p.count; i++) for (int j = 0; j < q.count; j++) {
            const dvec3 d = a0 + da * p.x[i] - b0 - db * q.x[j];
            const double r = std::sqrt(glm::dot(d, d) + thin), w = p.w[i] * q.w[j] / r;
            add(p.x[i], q.x[j], Complex(w * std::cos(k * r), -w * std::sin(k * r)));
        }
        return out;
    }
    // 1/r has an exact integral along the second piece, and what is left is smooth
    const Rule& p = apart < 0.75 ? ENDS : EIGHT;
    const dvec3 e = db / lb;
    for (int i = 0; i < p.count; i++) {
        const dvec3 at = a0 + da * p.x[i], d = at - b0;
        const dvec3 away = glm::cross(d, e);          // and not a difference of squares, that would hide a very thin wire
        const double s = glm::dot(d, e), h2 = glm::dot(away, away) + thin, r0 = std::sqrt(s * s + h2), r1 = std::sqrt((lb - s) * (lb - s) + h2);
        // The form without cancellation for each sign
        const double line = std::asinh((lb - s) / std::sqrt(h2)) + std::asinh(s / std::sqrt(h2)), first = r1 - r0 + s * line;
        const double w = p.w[i], t = p.x[i], i0 = w * line / lb, i1 = w * first / (lb * lb);
        out.v[0] += i0; out.v[1] += t * i0; out.v[2] += i1; out.v[3] += t * i1;
        if (k > 0) for (int j = 0; j < FOUR.count; j++) {
            const dvec3 q = at - b0 - db * FOUR.x[j];
            const double r = std::sqrt(glm::dot(q, q) + thin), half = std::sin(k * r / 2);
            add(t, FOUR.x[j], w * FOUR.w[j] / r * Complex(-2 * half * half, -std::sin(k * r)));
        }
    }
    return out;
}

// a x = b, with a in rows. It changes both
void solveSystem(std::vector<Complex>& a, std::vector<Complex>& b) {
    const int n = (int)b.size();
    for (int c = 0; c < n; c++) {
        int best = c;
        for (int r = c + 1; r < n; r++) if (std::norm(a[(size_t)r * n + c]) > std::norm(a[(size_t)best * n + c])) best = r;
        if (std::norm(a[(size_t)best * n + c]) == 0) throw ExpressionError("The wires give a system without solution");
        if (best != c) { std::swap_ranges(a.begin() + (size_t)c * n, a.begin() + (size_t)(c + 1) * n, a.begin() + (size_t)best * n); std::swap(b[c], b[best]); }
        const Complex inverse = 1.0 / a[(size_t)c * n + c];
        for (int r = c + 1; r < n; r++) {
            const Complex f = a[(size_t)r * n + c] * inverse;
            if (f == 0.0) continue;
            const double fr = f.real(), fi = f.imag();
            double* to = (double*)&a[(size_t)r * n];
            const double* from = (const double*)&a[(size_t)c * n];
            for (int k = 2 * (c + 1); k < 2 * n; k += 2) { const double x = from[k], y = from[k + 1]; to[k] -= fr * x - fi * y; to[k + 1] -= fr * y + fi * x; }
            b[r] -= f * b[c];
        }
        Background::spend((n - c) * (long)(n - c) / 8 + 1);
    }
    for (int r = n - 1; r >= 0; r--) { for (int c = r + 1; c < n; c++) b[r] -= a[(size_t)r * n + c] * b[c]; b[r] /= a[(size_t)r * n + r]; }
}
dvec3 mirror(dvec3 p) { p.z = -p.z; return p; }
} // namespace

double neumann(const dvec3& a0, const dvec3& a1, const dvec3& b0, const dvec3& b1, double radius) {
    return glm::dot(a1 - a0, b1 - b0) * couple(a0, a1, b0, b1, radius, 0).v[0].real();
}

Complex wireImpedance(double frequency, double radius, double conductivity) {
    if (conductivity <= 0) return 0;
    const Complex g = std::sqrt(J * (2 * PI * frequency * MU * conductivity)), z = g * radius;
    // I0/I1 of Bessel, as a continued fraction from its end
    Complex f = 0;
    for (int n = 40 + (int)(1.5 * std::abs(z)); n >= 1; n--) f = 1.0 / (2.0 * n / z + f);
    return g / (2 * PI * radius * conductivity * f);
}

double standingWave(Complex z, double line) {
    const double r = std::abs((z - line) / (z + line));
    return r < 1 ? (1 + r) / (1 - r) : INFINITY;
}

// ------------------------------------------------------------------ Nodes and unknowns

Antenna::Antenna(const AntennaSetup& setup, double highest) : setup_(setup) {
    const double wave = LIGHT / highest, a = setup.radius;
    dvec3 low(INFINITY), high(-INFINITY);
    for (const AntennaWire& w : setup.wires) for (const dvec3& p : w.points) { low = glm::min(low, p); high = glm::max(high, p); }
    const double size = glm::length(high - low), touch = std::max(1e-6 * size, 1.01 * a);
    if (setup.ground && low.z < -touch) throw ExpressionError("With a ground, the wires must be over z = 0");
    std::vector<dvec3> nodes;
    std::vector<std::vector<std::pair<int, int>>> at;            // pieces of each node, and which of their ends
    const auto nodeOf = [&](dvec3 p, bool end) {
        if (setup.ground && std::fabs(p.z) <= touch) p.z = 0;
        for (size_t i = 0; end && i < nodes.size(); i++) if (glm::length(nodes[i] - p) <= touch) return (int)i;
        nodes.push_back(p); at.push_back({});
        return (int)nodes.size() - 1;
    };
    struct Wanted { int id; int node, piece; Complex volts; };
    std::vector<Wanted> wanted;
    for (size_t w = 0; w < setup.wires.size(); w++) {
        const AntennaWire& wire = setup.wires[w];
        const auto& p = wire.points;
        std::vector<double> along(p.size(), 0), weight(p.size(), 0);
        for (size_t i = 1; i < p.size(); i++) along[i] = along[i - 1] + glm::length(p[i] - p[i - 1]);
        const double length = along.back();
        if (!(length > 0)) continue;
        if (length < 5 * a) throw ExpressionError("A wire is shorter than its thickness. Use a smaller radius");
        // Short pieces compared with the wave, and with the turns, but not with the radius
        const double usual = std::max(40 / wave, 12 / length), most = 1 / (2.5 * a);
        for (size_t i = 1; i < p.size(); i++) {
            const double step = along[i] - along[i - 1];
            double turn = 0;
            if (step > 0) {
                const dvec3 d = (p[i] - p[i - 1]) / step;
                for (const int side : {-1, 1}) {
                    size_t k = side < 0 ? i - 1 : i + 1;             // the piece before or after
                    if (side < 0 && i == 1) { if (!wire.closed) continue; k = p.size() - 1; }
                    if (side > 0 && i + 1 == p.size()) { if (!wire.closed) continue; k = 1; }
                    const dvec3 o = p[k] - p[k - 1];
                    if (const double l = glm::length(o); l > 0) turn += 0.5 * std::acos(std::clamp(glm::dot(o / l, d), -1.0, 1.0));
                }
            }
            weight[i] = weight[i - 1] + step * std::min(std::max(usual, step > 0 ? turn / step / 0.15 : 0), most);
        }
        // Places that need a node: the ends, the source and where another wire ends
        const auto placeAt = [&](double s) {
            const size_t i = std::clamp<size_t>(std::upper_bound(along.begin(), along.end(), s) - along.begin(), 1, p.size() - 1);
            const double f = along[i] > along[i - 1] ? std::clamp((s - along[i - 1]) / (along[i] - along[i - 1]), 0.0, 1.0) : 0;
            return std::pair<dvec3, double>{p[i - 1] + (p[i] - p[i - 1]) * f, weight[i - 1] + (weight[i] - weight[i - 1]) * f};
        };
        const double feed = (wire.feed < 0 ? wire.closed ? 0 : 0.5 : std::min(wire.feed, 1.0)) * length;
        std::vector<double> stops = {0, length};
        std::vector<char> joins;
        if (wire.fed) stops.push_back(feed);
        for (size_t o = 0; o < setup.wires.size(); o++) if (o != w && !setup.wires[o].closed && !setup.wires[o].points.empty()) for (const dvec3& q : {setup.wires[o].points.front(), setup.wires[o].points.back()})
            for (size_t i = 1; i < p.size(); i++) {
                const dvec3 d = p[i] - p[i - 1];
                const double l = glm::dot(d, d), f = l > 0 ? std::clamp(glm::dot(q - p[i - 1], d) / l, 0.0, 1.0) : 0;
                if (glm::length(p[i - 1] + d * f - q) <= touch) { stops.push_back(along[i - 1] + f * std::sqrt(l)); break; }
            }
        std::sort(stops.begin(), stops.end());
        std::vector<double> places = {0};
        for (const double s : stops) if (s - places.back() > 2 * touch) places.push_back(s);
        if (length - places.back() > 0) { if (places.size() > 1 && length - places.back() <= 2 * touch) places.back() = length; else if (places.back() != length) places.push_back(length); }
        const int firstPiece = (int)pieces_.size();
        int before = nodeOf(p.front(), true);
        const int start = before;
        for (size_t k = 1; k < places.size(); k++) {
            const double from = placeAt(places[k - 1]).second, to = placeAt(places[k]).second;
            const int n = std::max((int)std::ceil(to - from), wire.closed && places.size() < 4 ? 4 : places.size() > 2 ? 1 : 2);
            size_t i = 1;
            for (int j = 1; j <= n; j++) {
                const double goal = from + (to - from) * j / n;
                dvec3 here;
                if (j == n) here = placeAt(places[k]).first;
                else { while (i + 1 < p.size() && weight[i] < goal) i++; const double step = weight[i] - weight[i - 1]; here = p[i - 1] + (p[i] - p[i - 1]) * (step > 0 ? (goal - weight[i - 1]) / step : 0); }
                const bool last = j == n && k + 1 == places.size();
                const int node = last && wire.closed ? start : nodeOf(here, j == n);
                const dvec3 d = nodes[node] - nodes[before];
                const double l = glm::length(d);
                if (!(l > 0)) continue;
                pieces_.push_back({(int)w, before, node, nodes[before], nodes[node], d / l, l});
                at[before].push_back({(int)pieces_.size() - 1, 0});
                at[node].push_back({(int)pieces_.size() - 1, 1});
                before = node;
            }
        }
        if (pieces_.size() > 800) throw ExpressionError("This antenna needs too many pieces. Use a lower frequency or shorter wires");
        if (wire.fed && (int)pieces_.size() > firstPiece) {
            // The node nearest to the source that carries current
            Wanted q{wire.id, -1, -1, wire.volts};
            const dvec3 goal = placeAt(feed).first;
            double best = INFINITY;
            for (int i = firstPiece; i < (int)pieces_.size(); i++) for (const int end : {0, 1}) {
                const int node = end ? pieces_[i].to : pieces_[i].from;
                const bool open = !wire.closed && ((i == firstPiece && !end) || (i + 1 == (int)pieces_.size() && end));
                if (open && !(setup.ground && nodes[node].z == 0)) continue;
                if (const double d = glm::length(nodes[node] - goal); d < best - 1e-12 * size) { best = d; q.node = node; q.piece = i; }
            }
            if (q.node >= 0) wanted.push_back(q);
        }
    }
    if (pieces_.empty()) throw ExpressionError("There are no wires");
    // Where m pieces meet there are m - 1 currents, and one more when they touch the ground
    std::vector<int> firstBasis(nodes.size(), -1);
    for (size_t n = 0; n < nodes.size(); n++) {
        const auto& m = at[n];
        const auto half = [&](size_t i, bool towards) { return Half{m[i].first, m[i].second, (m[i].second == 1) == towards ? 1.0 : -1.0}; };
        if (setup.ground && nodes[n].z == 0) {
            for (size_t i = 0; i < m.size(); i++) { if (!i) firstBasis[n] = (int)basis_.size(); basis_.push_back({{half(i, false), {}}, 1}); }
            continue;
        }
        for (size_t i = 1; i < m.size(); i++) { if (i == 1) firstBasis[n] = (int)basis_.size(); basis_.push_back({{half(0, true), half(i, false)}, 2}); }
    }
    for (const Wanted& q : wanted) {
        // The source is in one of the pieces, next to the node: it pushes all the currents that go through it
        for (int b = firstBasis[q.node]; b >= 0 && b < (int)basis_.size(); b++) {
            const Basis& f = basis_[b];
            const auto end = [&](const Half& h) { return h.end ? pieces_[h.piece].to : pieces_[h.piece].from; };
            if (end(f.halves[0]) != q.node) break;
            for (int i = 0; i < f.count; i++) if (f.halves[i].piece == q.piece) sources_.push_back({q.id, b, nodes[q.node], q.volts, f.halves[i].sign});
        }
    }
    double shortest = INFINITY;
    for (const Piece& s : pieces_) shortest = std::min(shortest, s.length);
    if (a > wave / 100 || shortest < 1.5 * a) warning_ = "The wires are thick for this method, so the result is less exact";
}

// ------------------------------------------------------------------ Currents

Antenna::Solution Antenna::solve(double frequency) const {
    const double k = 2 * PI * frequency / LIGHT;
    const size_t s = pieces_.size(), n = basis_.size();
    if (!n) throw ExpressionError("There are no wires");
    std::vector<Coupling> direct(s * s), image(setup_.ground ? s * s : 0);
    parallelFor((int)s, [&](int p) {
        const Piece& a = pieces_[p];
        for (size_t q = p; q < s; q++) {
            const Piece& b = pieces_[q];
            Coupling c = couple(a.a, a.b, b.a, b.b, setup_.radius, k);
            direct[p * s + q] = c;
            std::swap(c.v[1], c.v[2]);
            direct[q * s + p] = c;
            if (!setup_.ground) continue;
            c = couple(a.a, a.b, mirror(b.a), mirror(b.b), setup_.radius, k);
            image[p * s + q] = c;
            std::swap(c.v[1], c.v[2]);
            image[q * s + p] = c;
        }
        Background::spend((long)(s - p) * 4);
    });
    const Complex inside = wireImpedance(frequency, setup_.radius, setup_.conductivity);
    std::vector<Complex> z(n * n), v(n);
    // With the ends of the triangles: 1 - t or t
    const auto with = [](const Coupling& c, int i, int j) { return i ? j ? c.v[3] : c.v[1] - c.v[3] : j ? c.v[2] - c.v[3] : c.v[0] - c.v[1] - c.v[2] + c.v[3]; };
    parallelFor((int)n, [&](int m) {
        for (size_t o = m; o < n; o++) {
            Complex sum = 0;
            for (int i = 0; i < basis_[m].count; i++) for (int j = 0; j < basis_[o].count; j++) {
                const Half &f = basis_[m].halves[i], &g = basis_[o].halves[j];
                const Piece &a = pieces_[f.piece], &b = pieces_[g.piece];
                const double sign = f.sign * g.sign, slopes = f.end == g.end ? 1 : -1, area = a.length * b.length;
                const Coupling& c = direct[f.piece * s + g.piece];
                sum += J * ETA / (4 * PI) * sign * (k * area * glm::dot(a.along, b.along) * with(c, f.end, g.end) - slopes / k * c.v[0]);
                if (setup_.ground) {
                    const Coupling& e = image[f.piece * s + g.piece];
                    const double turned = a.along.z * b.along.z - a.along.x * b.along.x - a.along.y * b.along.y;
                    sum += J * ETA / (4 * PI) * sign * (k * area * turned * with(e, f.end, g.end) + slopes / k * e.v[0]);
                }
                if (f.piece == g.piece) sum += inside * (sign * a.length * (f.end == g.end ? 1 / 3.0 : 1 / 6.0));
            }
            z[m * n + o] = z[o * n + m] = sum;
        }
    });
    for (const Source& q : sources_) v[q.basis] += q.volts * q.sign;
    solveSystem(z, v);
    Solution out;
    out.frequency = frequency;
    out.current.assign(s, {0, 0});
    for (size_t m = 0; m < n; m++) for (int i = 0; i < basis_[m].count; i++) out.current[basis_[m].halves[i].piece][basis_[m].halves[i].end] += v[m] * basis_[m].halves[i].sign;
    for (const Source& q : sources_) {
        if (!out.feeds.empty() && out.feeds.back().id == q.id) out.feeds.back().amperes += v[q.basis] * q.sign;
        else out.feeds.push_back({q.id, q.place, q.volts, v[q.basis] * q.sign});
    }
    for (const Feed& f : out.feeds) out.power += 0.5 * (f.volts * std::conj(f.amperes)).real();
    for (size_t p = 0; p < s; p++) {
        const auto& [a, b] = out.current[p];
        out.lost += 0.5 * inside.real() * pieces_[p].length / 3 * (std::norm(a) + std::norm(b) + (a * std::conj(b)).real());
    }
    return out;
}

// ------------------------------------------------------------------ Fields

std::array<Complex, 2> Antenna::far(const Solution& s, double theta, double phi) const {
    const double k = 2 * PI * s.frequency / LIGHT;
    const dvec3 r(std::sin(theta) * std::cos(phi), std::sin(theta) * std::sin(phi), std::cos(theta));
    const dvec3 up(std::cos(theta) * std::cos(phi), std::cos(theta) * std::sin(phi), -std::sin(theta)), side(-std::sin(phi), std::cos(phi), 0);
    if (setup_.ground && r.z < -1e-9) return {0, 0};
    Complex a = 0, b = 0;
    for (const bool under : {false, true}) {
        if (under && !setup_.ground) break;
        for (size_t p = 0; p < pieces_.size(); p++) {
            const Piece& w = pieces_[p];
            const dvec3 from = under ? mirror(w.a) : w.a, to = under ? mirror(w.b) : w.b, d = under ? dvec3(-w.along.x, -w.along.y, w.along.z) : w.along;
            Complex sum = 0;
            for (int i = 0; i < THREE.count; i++) sum += THREE.w[i] * (s.current[p][0] + (s.current[p][1] - s.current[p][0]) * THREE.x[i]) * std::polar(1.0, k * glm::dot(r, from + (to - from) * THREE.x[i]));
            sum *= w.length;
            a += sum * glm::dot(up, d); b += sum * glm::dot(side, d);
        }
    }
    const Complex f = -J * ETA * k / (4 * PI);
    return {f * a, f * b};
}

template <class F> static void eachSource(const std::vector<Antenna::Piece>& pieces, const Antenna::Solution& s, bool ground, const dvec3& place, double thin, const F& use) {
    const double k = 2 * PI * s.frequency / LIGHT;
    for (const bool under : {false, true}) {
        if (under && !ground) break;
        for (size_t p = 0; p < pieces.size(); p++) {
            const Antenna::Piece& w = pieces[p];
            const dvec3 from = under ? mirror(w.a) : w.a, to = under ? mirror(w.b) : w.b, d = under ? dvec3(-w.along.x, -w.along.y, w.along.z) : w.along;
            const Complex slope = (s.current[p][1] - s.current[p][0]) * (under ? -1.0 : 1.0);
            const double near = glm::length(place - (from + to) * 0.5) / w.length;
            const Rule& rule = near < 1.5 ? EIGHT : near < 5 ? THREE : TWO;
            for (int i = 0; i < rule.count; i++) {
                const dvec3 v = place - from - (to - from) * rule.x[i];
                const double r = std::sqrt(glm::dot(v, v) + thin);
                const Complex g = std::polar(1 / r, -k * r);
                use(v, d * (w.length * rule.w[i]), (s.current[p][0] + (s.current[p][1] - s.current[p][0]) * rule.x[i]), slope * rule.w[i], g, -(1.0 + J * k * r) * g / (r * r));
            }
        }
    }
}

std::array<Complex, 3> Antenna::electric(const Solution& s, const dvec3& place) const {
    const double k = 2 * PI * s.frequency / LIGHT;
    std::array<Complex, 3> e{};
    // -j w A - grad V, where the charge is the slope of the current
    const Complex fa = -J * k * ETA / (4 * PI), fv = -J * ETA / (4 * PI * k);
    eachSource(pieces_, s, setup_.ground, place, setup_.radius * setup_.radius, [&](const dvec3& v, const dvec3& d, Complex i, Complex slope, Complex g, Complex change) {
        for (int c = 0; c < 3; c++) e[c] += fa * i * g * d[c] + fv * slope * change * v[c];
    });
    return e;
}

std::array<Complex, 3> Antenna::magnetic(const Solution& s, const dvec3& place) const {
    std::array<Complex, 3> h{};
    eachSource(pieces_, s, setup_.ground, place, setup_.radius * setup_.radius, [&](const dvec3& v, const dvec3& d, Complex i, Complex, Complex, Complex change) {
        const dvec3 c = glm::cross(v, d);
        for (int a = 0; a < 3; a++) h[a] += change * i * c[a] / (4 * PI);
    });
    return h;
}

Pattern patternOf(const Antenna& antenna, const Antenna::Solution& s, int rows, int columns) {
    Pattern p;
    p.rows = rows; p.columns = columns;
    p.gain.resize((size_t)rows * columns);
    parallelFor(rows, [&](int i) {
        for (int j = 0; j + 1 < columns; j++) { const auto e = antenna.far(s, PI * i / (rows - 1), 2 * PI * j / (columns - 1)); p.gain[(size_t)i * columns + j] = (std::norm(e[0]) + std::norm(e[1])) / (2 * ETA); }
        p.gain[(size_t)(i + 1) * columns - 1] = p.gain[(size_t)i * columns];
        Background::spend(columns * (long)antenna.pieces().size() / 2);
    });
    // Simpson along the first angle. rows is odd, and also its half, so a ground does not cut a pair
    for (int i = 0; i < rows; i++) {
        double around = 0;
        for (int j = 0; j + 1 < columns; j++) around += p.gain[(size_t)i * columns + j];
        const double w = i == 0 || i == rows - 1 ? 1 : i % 2 ? 4 : 2;
        // At the ground the value is only of the upper side
        const bool edge = p.gain[(size_t)(rows - 1) * columns] == 0 && i == (rows - 1) / 2;
        p.radiated += (edge ? 1 : w) / 3 * PI / (rows - 1) * std::sin(PI * i / (rows - 1)) * around * 2 * PI / (columns - 1);
    }
    for (size_t i = 0; i < p.gain.size(); i++) {
        p.gain[i] *= s.power > 0 ? 4 * PI / s.power : 0;
        if (p.gain[i] > p.highest * (1 + 1e-9)) { p.highest = p.gain[i]; p.theta = PI * (i / columns) / (rows - 1); p.phi = 2 * PI * (i % columns) / (columns - 1); }
    }
    return p;
}

// ------------------------------------------------------------------ Options and picture

std::string AntennaOptions::text() const {
    const AntennaOptions normal;
    std::ostringstream out;
    const auto number = [&](const char* name, int v, int usual) { if (v != usual) out << name << '=' << v << ' '; };
    number("unit", unit, normal.unit); number("copper", copper, normal.copper); number("ground", ground, normal.ground); number("pattern", pattern, normal.pattern);
    number("decibels", decibels, normal.decibels); number("impedance", impedance, normal.impedance); number("field", field, normal.field); number("plane", plane, normal.plane);
    if (range != normal.range) out << "range=" << range << ' ';
    for (auto [name, value] : {std::pair<const char*, std::string>{"frequency", frequency}, {"radius", radius}, {"low", low}, {"high", high}, {"at", at}}) if (!value.empty()) { std::replace(value.begin(), value.end(), ' ', '~'); out << name << '=' << value << ' '; }
    return out.str();
}

void AntennaOptions::set(const std::string& name, const std::string& value) {
    const int whole = std::atoi(value.c_str());
    std::string text = value;
    std::replace(text.begin(), text.end(), '~', ' ');
    if (name == "unit") unit = std::clamp(whole, 0, 2);
    else if (name == "copper") copper = whole != 0;
    else if (name == "ground") ground = whole != 0;
    else if (name == "pattern") pattern = whole != 0;
    else if (name == "decibels") decibels = whole != 0;
    else if (name == "impedance") impedance = whole != 0;
    else if (name == "field") field = std::clamp(whole, 0, 2);
    else if (name == "plane") plane = std::clamp(whole, 0, 2);
    else if (name == "frequency") frequency = text;
    else if (name == "radius") radius = text;
    else if (name == "low") low = text;
    else if (name == "high") high = text;
    else if (name == "at") at = text;
    else if (name == "range") range = std::clamp(std::atof(value.c_str()), 1e-3, 1e6);
}

std::string AntennaRequest::key() const {
    std::ostringstream out;
    out.precision(17);
    const AntennaOptions& o = options;
    const bool places = o.field || std::any_of(wires.begin(), wires.end(), [](const Line& w) { return w.shape->follows(); });
    out << (places ? range : 0) << ' ' << o.unit << o.copper << o.ground << o.field << o.plane << ' ' << o.megahertz << ' ' << o.thickness << ' ' << o.from << ' ' << o.to << ' ' << o.offset;
    for (const Line& w : wires) out << "\n" << w.id << ' ' << w.fed << ' ' << w.volts << ' ' << w.feed << ' ' << w.shape->content;
    for (const Point& p : points) out << "\np" << p.id << ' ' << p.place.x << ' ' << p.place.y << ' ' << p.place.z;
    return out.str();
}

void solveAntenna(const AntennaRequest& request, const std::function<void(AntennaPicture)>& send) {
    const AntennaOptions& o = request.options;
    const double unit = FieldOptions::metres(o.unit), f = o.megahertz * 1e6;
    AntennaPicture picture;
    picture.request = request;
    try {
        AntennaSetup setup;
        setup.radius = o.thickness * unit;
        setup.conductivity = o.copper ? 5.8e7 : 0;
        setup.ground = o.ground;
        for (const auto& line : request.wires) {
            if (endless(*line.shape)) throw ExpressionError("An antenna cannot have wires without end");
            bool first = true;
            for (Wire& w : makeWires(*line.shape, 1, request.range)) {
                if (w.points.size() < 2) continue;
                AntennaWire a;
                a.id = line.id; a.closed = w.closed; a.fed = line.fed && first; a.volts = line.volts; a.feed = line.feed;
                for (const dvec3& p : w.points) a.points.push_back(p * unit);
                setup.wires.push_back(std::move(a));
                first = false;
            }
        }
        if (setup.wires.empty()) return;
        if (std::none_of(setup.wires.begin(), setup.wires.end(), [](const AntennaWire& w) { return w.fed && w.volts != 0.0; })) throw ExpressionError("No wire has a source");
        // The same pieces for all the frequencies, so the curve goes through the result
        const bool same = o.to > 0 && o.to <= 2.5 * o.megahertz;
        const auto build = [&] {
            if (same) try { return Antenna(setup, std::max(f, o.to * 1e6)); } catch (const ExpressionError&) {}      // too many
            return Antenna(setup, f);
        };
        const Antenna antenna = build();
        const Antenna::Solution s = antenna.solve(f);
        picture.pieces = (int)antenna.pieces().size();
        picture.warning = antenna.warning();
        picture.feeds = s.feeds;
        picture.power = s.power;
        picture.efficiency = s.power > 0 ? 1 - s.lost / s.power : 0;
        dvec3 low(INFINITY), high(-INFINITY);
        for (const auto& p : antenna.pieces()) for (const dvec3& q : {p.a, p.b}) {
            picture.nodes.push_back(q / unit);
            low = glm::min(low, q / unit); high = glm::max(high, q / unit); }
        picture.center = (low + high) * 0.5;
        if (o.ground) picture.center.z = 0;
        for (const auto& p : request.points) {
            const auto length = [](const std::array<Complex, 3>& v) { double squares = 0; Complex turn = 0; for (const Complex& c : v) { squares += std::norm(c); turn += c * c; } return std::sqrt((squares + std::abs(turn)) / 2); };
            const bool under = o.ground && p.place.z < 0;
            picture.points[p.id] = {under ? 0 : length(antenna.electric(s, p.place * unit)), under ? 0 : length(antenna.magnetic(s, p.place * unit))};
        }
        for (size_t p = 0; p < s.current.size(); p++) {
            auto& line = picture.currents[setup.wires[antenna.pieces()[p].wire].id];
            if (line.empty()) line.push_back(std::abs(s.current[p][0]));
            line.push_back(std::abs(s.current[p][1]));
        }
        picture.pattern = patternOf(antenna, s, 73, 97);
        if (o.field) {
            const int n = picture.size = 121;
            std::vector<std::array<Complex, 3>> all((size_t)n * n);
            FieldOptions plane;
            plane.plane = o.plane; plane.offset = o.offset;
            parallelFor(n, [&](int j) {
                for (int i = 0; i < n; i++) {
                    const dvec3 p = plane.place(request.range * (2.0 * i / (n - 1) - 1), request.range * (2.0 * j / (n - 1) - 1)) * unit;
                    all[(size_t)j * n + i] = o.ground && p.z < 0 ? std::array<Complex, 3>{NAN, NAN, NAN} : antenna.electric(s, p);
                }
                Background::spend(n * (long)picture.pieces);
            });
            double sums[3] = {};
            std::vector<double> sizes;
            for (const auto& e : all) {
                // The largest length of a vector that turns in an ellipse
                double squares = 0;
                Complex turn = 0;
                for (int c = 0; c < 3; c++) { squares += std::norm(e[c]); turn += e[c] * e[c]; }
                const double l = std::sqrt((squares + std::abs(turn)) / 2);
                picture.strength.push_back((float)l);
                if (!std::isfinite(l)) continue;
                sizes.push_back(l);
                // Without the near part, which would decide alone
                for (int c = 0; c < 3; c++) sums[c] += std::norm(e[c]) / (squares + 1e-300);
            }
            picture.axis = (int)(std::max_element(sums, sums + 3) - sums);
            for (const auto& e : all) picture.wave.push_back(std::complex<float>(e[picture.axis]));
            if (!sizes.empty()) { std::nth_element(sizes.begin(), sizes.begin() + sizes.size() / 2, sizes.end()); picture.typical = sizes[sizes.size() / 2]; }
        }
        send(picture);
        // The impedance against the frequency, first with few places
        const int count = 81;
        if (!(o.from > 0 && o.to > o.from)) return;
        std::unique_ptr<Antenna> made;
        try { made = std::make_unique<Antenna>(setup, std::max(o.to * 1e6, f)); } catch (const ExpressionError&) { picture.noSweep = true; send(picture); return; }
        const Antenna& fine = *made;
        std::vector<Complex> z(count, NAN);
        for (const int step : {8, 1}) {
            std::vector<int> list;
            for (int i = 0; i < count; i += step) if (std::isnan(z[i].real())) list.push_back(i);
            for (const int i : list) { const auto r = fine.solve((o.from + (o.to - o.from) * i / (count - 1)) * 1e6); if (!r.feeds.empty()) z[i] = r.feeds[0].impedance(); }
            picture.sweep.clear();
            for (int i = 0; i < count; i++) if (!std::isnan(z[i].real())) picture.sweep.push_back({o.from + (o.to - o.from) * i / (count - 1), z[i]});
            send(picture);
        }
    } catch (const ExpressionError& e) { picture.error = e.what(); send(picture); }
}

void AntennaSolver::ask(const AntennaRequest& request) {
    std::string key = request.key();
    if (key == wanted_) return;
    if (job_ && !job_->done()) {
        if (!channel_->useful && job_->seconds() < 3) return;
        job_->cancel();
    }
    wanted_ = std::move(key);
    channel_ = std::make_shared<Channel>();
    job_ = Background::start([request, channel = channel_] {
        solveAntenna(request, [&](AntennaPicture p) {
            { std::lock_guard<std::mutex> lock(channel->mutex); channel->next = std::make_shared<AntennaPicture>(std::move(p)); }
            channel->useful = true;
            Background::changed();
        });
    });
}

bool AntennaSolver::receive() {
    if (!channel_) return false;
    std::shared_ptr<AntennaPicture> next;
    { std::lock_guard<std::mutex> lock(channel_->mutex); next.swap(channel_->next); }
    if (!next) return false;
    // The last curve stays until the new one is ready
    if (next->sweep.empty() && !next->noSweep && next->error.empty() && now_) next->sweep = now_->sweep;
    now_ = next;
    return true;
}

void AntennaSolver::clear() {
    if (job_) job_->cancel();
    job_ = nullptr;
    channel_ = nullptr;
    now_ = nullptr;
    wanted_.clear();
}
