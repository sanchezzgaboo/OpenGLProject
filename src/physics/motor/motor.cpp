// The magnetism of a hybrid stepper motor
#include "physics/motor/motor.h"
#include "base/background.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <mutex>

static const double PI = 3.14159265358979323846, MU0 = 4e-7 * PI;

// ------------------------------------------------------------------ The motors

const std::vector<MotorData>& motorList() {
    static const std::vector<MotorData> all = [] {
        std::vector<MotorData> list;
        const auto add = [&](const char* id, const char* name, const char* source, double amperes, double ohms, double henries, double holding, double inertia, double body, double grams, int stacks) {
            MotorData d;
            d.id = id; d.name = name; d.source = source;
            d.amperes = amperes; d.ohms = ohms; d.henries = henries; d.holding = holding; d.inertia = inertia; d.body = body; d.grams = grams; d.stacks = stacks;
            list.push_back(d);
        };
        add("qsh49", "NEMA 17, 49 mm (QSH4218-51-10-049)", "Manual of the QSH4218, Trinamic", 1.0, 5.0, 8.0e-3, 0.49, 68e-7, 0.049, 350, 2);
        add("qsh39", "NEMA 17, 39 mm (QSH4218-41-10-035)", "Manual of the QSH4218, Trinamic", 1.0, 4.5, 7.5e-3, 0.35, 54e-7, 0.039, 280, 2);
        add("qsh34", "NEMA 17, 34.5 mm (QSH4218-35-10-027)", "Manual of the QSH4218, Trinamic", 1.0, 5.3, 6.6e-3, 0.27, 35e-7, 0.0345, 220, 1);
        add("17hs", "NEMA 17, 40 mm (17HS4401S)", "Data of the 17HS4401S, Handson Technology", 1.7, 1.5, 2.8e-3, 0.43, 54e-7, 0.040, 280, 2);
        return list;
    }();
    return all;
}

// The rotor is a cylinder of steel whose inertia is the written one. The slots have 0.58 of the last part of its radius
double MotorData::wheel() const {
    const double r = radius, in = radius - depth, all = PI / 2 * 7800 * (std::pow(in, 4) + toothRotor * (std::pow(r, 4) - std::pow(in, 4)));
    return std::max((inertia / all - stacks * thick) / (2 * stacks), 1e-3);
}
double MotorData::turn() const { return 2 * (2 * stacks * wheel() + stacks * thick + pole) + PI * 0.5 * tall; }
double MotorData::wire() const { return turns > 0 ? std::sqrt(4 / PI * 1.724e-8 * 4 * turns * turn() / ohms) : 0; }
double MotorData::fill() const {
    const double middle = radius + gap + depth + 1e-3 + tall / 2, side = (2 * PI * middle / 8 - pole) / 2 - 0.4e-3;
    return turns * PI / 4 * wire() * wire() / (tall * side);
}
std::string MotorData::key() const {
    char t[500];
    std::snprintf(t, sizeof t, "%.9g %.9g %.9g %.9g %.9g %d %d %d %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g", amperes, ohms, henries, holding, inertia, teeth, perPole, stacks, radius, gap, toothStator, toothRotor, depth, vernier, thick, pole, tall, outer, turns, remanence);
    return t;
}

// ------------------------------------------------------------------ The network

static FemMaterial sheets() { FemMaterial m; m.mu = 7000; m.saturation = 1.95; return m; }
ToothShape MotorNetwork::shape(const MotorData& d) {
    ToothShape s;
    s.pitch = 2 * PI * d.radius / d.teeth; s.gap = d.gap; s.stator = d.toothStator; s.rotor = d.toothRotor; s.depth = d.depth;
    s.iron = sheets();
    return s;
}

MotorNetwork::MotorNetwork(const MotorData& d, std::shared_ptr<const ToothTable> t) : data(d), teeth(std::move(t)) {
    keeps_ = teeth->together(d.perPole, 2 * PI * (d.vernier - 1));
    const FemMaterial iron = sheets();
    curveA_ = 2 * iron.saturation / PI; curveC_ = MU0 * (iron.mu - 1) / curveA_;
    // The field that goes from a pole to the next ones and to the ring, without the rotor: 4.25 for each metre of the poles. It is the
    // one of the finite elements of a complete section, for any gap (tests/test_motor.cpp). And the one around the ends of the coil
    const double stack = d.length() + d.stacks * d.thick;
    leakage_ = 4 * d.turns * d.turns * MU0 * (4.25 * stack + 0.35 * (d.turn() - 2 * stack));
}

// The teeth, the bodies of the poles and the magnet are branches whose coenergy grows with their potential. The potentials of the
// real field are the ones where the sum of all of them is the least one, so the flux that enters in each place also leaves it
MotorNetwork::State MotorNetwork::solve(double electric, double ia, double ib, const State* near) const {
    const MotorData& d = data;
    const double wheel = d.stacks * d.wheel();               // all the wheels of the same side together
    const double area = d.pole * (d.length() + d.stacks * d.thick) * 0.95, tall = d.tall + 1e-3;
    const double magnet = PI * (std::pow(d.radius - d.depth, 2) - 6.25e-6) * d.stacks, reluctance = d.thick / (1.05 * MU0 * magnet), source = d.remanence * d.thick / (1.05 * MU0);
    State s;
    if (near) { s.rotor[0] = near->rotor[0]; s.rotor[1] = near->rotor[1]; s.tip = near->tip; } else { s.rotor[0] = source / 20; s.rotor[1] = -source / 20; }
    double coil[8], angle[8][2];
    for (int k = 0; k < 8; k++) {
        // Poles of the coil A: 0, 2, 4, 6. Two next ones of the same coil are half a tooth apart, so they are wound to opposite sides
        const double sign = k / 2 % 2 ? -1 : 1;
        coil[k] = -sign * d.turns * (k % 2 ? ib : ia);
        for (int w = 0; w < 2; w++) angle[k][w] = electric - k * d.teeth * 2 * PI / 8 + w * PI;
    }
    const auto body = [&](double f, double& flux, double& slope) {       // coenergy of the iron of a pole
        const double h = f / tall, z = curveC_ * h;
        flux = area * (MU0 * h + curveA_ * std::atan(z));
        slope = area / tall * (MU0 + curveA_ * curveC_ / (1 + z * z));
        return area * tall * (MU0 * h * h / 2 + (std::fabs(z) > 1e-3 ? curveA_ * (h * std::atan(z) - std::log1p(z * z) / (2 * curveC_)) : curveA_ * curveC_ * h * h / 2));
    };
    double g[2], m[2][2], gk[8], mk[8], cross[8][2];
    const auto look = [&] {                      // the slopes of the sum, and its second ones
        double total = 0;
        for (int a = 0; a < 2; a++) { g[a] = 0; m[a][0] = m[a][1] = 0; }
        for (int k = 0; k < 8; k++) {
            total += body(s.tip[k] - coil[k], gk[k], mk[k]);
            for (int w = 0; w < 2; w++) {
                const auto v = teeth->at(angle[k][w], s.rotor[w] - s.tip[k], keeps_);
                total += wheel * v.coenergy;
                s.through[k][w] = wheel * v.flux;
                g[w] += wheel * v.flux; gk[k] -= wheel * v.flux;
                m[w][w] += wheel * v.slope; mk[k] += wheel * v.slope;
                cross[k][w] = -wheel * v.slope;
            }
        }
        const double lost = source - (s.rotor[0] - s.rotor[1]);
        g[0] -= lost / reluctance; g[1] += lost / reluctance;
        for (int a = 0; a < 2; a++) for (int b = 0; b < 2; b++) m[a][b] += (a == b ? 1 : -1) / reluctance;
        s.coenergy = total + lost * lost / (2 * reluctance);
    };
    look();
    for (int turn = 0; turn < 60; turn++) {
        // Each pole only touches both wheels, so it is removed first
        for (int k = 0; k < 8; k++) for (int a = 0; a < 2; a++) {
            g[a] -= cross[k][a] * gk[k] / mk[k];
            for (int b = 0; b < 2; b++) m[a][b] -= cross[k][a] * cross[k][b] / mk[k];
        }
        const double det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
        const double move[2] = {-(m[1][1] * g[0] - m[0][1] * g[1]) / det, -(m[0][0] * g[1] - m[1][0] * g[0]) / det};
        double most = std::max(std::fabs(move[0]), std::fabs(move[1])), tips[8], first = g[0] * move[0] + g[1] * move[1];
        for (int k = 0; k < 8; k++) {
            tips[k] = -(gk[k] + cross[k][0] * move[0] + cross[k][1] * move[1]) / mk[k];
            most = std::max(most, std::fabs(tips[k]));
            first -= gk[k] * gk[k] / mk[k];      // with the one of the poles that were removed
        }
        const State from = s;
        const auto go = [&](double part) {       // and how fast the sum changes there
            for (int w = 0; w < 2; w++) s.rotor[w] = from.rotor[w] + part * move[w];
            for (int k = 0; k < 8; k++) s.tip[k] = from.tip[k] + part * tips[k];
            look();
            double slope = g[0] * move[0] + g[1] * move[1];
            for (int k = 0; k < 8; k++) slope += gk[k] * tips[k];
            return slope;
        };
        // When the iron saturates a whole step goes too far. The place where the sum is the least along it is found first
        double part = 1, low = 0, high = 1, atLow = first, atHigh = go(1);
        if (most < 1e-9) break;
        for (int k = 0; k < 20 && atHigh > 0.2 * std::fabs(first); k++) {
            part = std::clamp(low - atLow * (high - low) / (atHigh - atLow), low + 0.05 * (high - low), high - 0.05 * (high - low));
            const double here = go(part);
            if (std::fabs(here) < 0.2 * std::fabs(first)) break;
            if (here > 0) { high = part; atHigh = here; } else { low = part; atLow = here; }
        }
    }
    for (int k = 0; k < 8; k++) {
        double flux = 0;
        for (int w = 0; w < 2; w++) {
            flux += s.through[k][w];
            s.torque += d.teeth * wheel * teeth->at(angle[k][w], s.rotor[w] - s.tip[k], keeps_).force;
        }
        s.flux[k % 2] += (k / 2 % 2 ? -1 : 1) * d.turns * flux;
    }
    s.flux[0] += leakage_ * ia; s.flux[1] += leakage_ * ib;
    s.coenergy += leakage_ * (ia * ia + ib * ib) / 2;
    return s;
}

static const double TEETH_MOST = 420;            // amperes between both sides of the air. After them the iron is already full

// The largest torque with both coils, and the mean inductance without current
static void measures(const MotorNetwork& n, double& holding, double& inductance, double& linked) {
    const double peak = n.data.amperes * std::sqrt(2.0), small = 0.01 * peak;
    inductance = 0; holding = 0;
    double c = 0, s = 0;
    const int count = 24;
    MotorNetwork::State near;
    for (int k = 0; k < count; k++) {
        const double e = 2 * PI * k / count;
        near = n.solve(e, small, 0, k ? &near : nullptr);
        const auto back = n.solve(e, -small, 0, &near);
        inductance += (near.flux[0] - back.flux[0]) / (2 * small) / count;
        const double f = (near.flux[0] + back.flux[0]) / 2;
        c += 2 * f * std::cos(e) / count; s += 2 * f * std::sin(e) / count;
    }
    linked = std::hypot(c, s);
    // With the currents still, the rotor turns until it gives the most
    MotorNetwork::State at;
    for (int k = 0; k <= 48; k++) {
        at = n.solve(2 * PI * k / 48, peak * std::sqrt(0.5), peak * std::sqrt(0.5), k ? &at : nullptr);
        holding = std::max(holding, std::fabs(at.torque));
    }
}

MotorData fitMotor(MotorData d, std::string* error) {
    static std::mutex mutex;
    static std::vector<std::pair<std::string, MotorData>> known;
    const std::string key = d.key();
    {
        std::lock_guard<std::mutex> lock(mutex);
        for (const auto& [name, m] : known) if (name == key) { MotorData out = m; out.id = d.id; out.name = d.name; out.source = d.source; return out; }
    }
    const auto teeth = ToothTable::make(MotorNetwork::shape(d), TEETH_MOST);
    // For each magnet, the turns that give the inductance. Then the magnet that gives the torque
    double holding = 0, inductance = 0, linked = 0;
    const auto turnsFor = [&](double remanence) {
        d.remanence = remanence;
        if (!(d.turns > 0)) d.turns = 70;
        for (int k = 0; k < 6; k++) {
            measures(MotorNetwork(d, teeth), holding, inductance, linked);
            const double next = d.turns * std::sqrt(d.henries / inductance);
            const bool done = std::fabs(next - d.turns) < 1e-4 * d.turns;
            d.turns = next;
            if (done) break;
        }
        return holding - d.holding;
    };
    // A strong magnet saturates the teeth, and then more turns are needed. From there to weaker ones
    double high = 1.45, atHigh = turnsFor(high), low = high, atLow = atHigh;
    while (low > 0.3 && (atLow > 0) == (atHigh > 0)) { high = low; atHigh = atLow; low -= 0.1; atLow = turnsFor(low); }
    if ((atLow > 0) == (atHigh > 0)) { if (error) *error = "No magnet gives this holding torque with this inductance"; return d; }
    for (int k = 0; k < 30 && high - low > 1e-6; k++) {
        const double middle = k % 3 == 2 ? (low + high) / 2 : std::clamp(low - atLow * (high - low) / (atHigh - atLow), low + 0.02 * (high - low), high - 0.02 * (high - low)), here = turnsFor(middle);
        if (std::fabs(here) < 1e-6 * d.holding) break;
        if ((here > 0) == (atLow > 0)) { low = middle; atLow = here; } else { high = middle; atHigh = here; }
    }
    std::lock_guard<std::mutex> lock(mutex);
    known.emplace_back(key, d);
    if (known.size() > 20) known.erase(known.begin());
    return d;
}

// ------------------------------------------------------------------ The smooth function

// Cubic pieces that are joined with two derivatives (B-splines). Their coefficients are the solution of a small system in each direction
static std::vector<double> inverseOf(std::vector<double> a, int n) {
    std::vector<double> out((size_t)n * n);
    for (int i = 0; i < n; i++) out[i * n + i] = 1;
    for (int c = 0; c < n; c++) {
        int best = c;
        for (int r = c; r < n; r++) if (std::fabs(a[r * n + c]) > std::fabs(a[best * n + c])) best = r;
        if (best != c) for (int k = 0; k < n; k++) { std::swap(a[c * n + k], a[best * n + k]); std::swap(out[c * n + k], out[best * n + k]); }
        const double by = 1 / a[c * n + c];
        for (int k = 0; k < n; k++) { a[c * n + k] *= by; out[c * n + k] *= by; }
        for (int r = 0; r < n; r++) if (r != c && a[r * n + c] != 0) {
            const double f = a[r * n + c];
            for (int k = 0; k < n; k++) { a[r * n + k] -= f * a[c * n + k]; out[r * n + k] -= f * out[c * n + k]; }
        }
    }
    return out;
}

std::shared_ptr<const MotorTable> MotorTable::make(const MotorData& d, double most) {
    static std::mutex mutex;
    static std::vector<std::pair<std::string, std::shared_ptr<const MotorTable>>> known;
    const std::string key = d.key() + " " + std::to_string(most);
    {
        std::lock_guard<std::mutex> lock(mutex);
        for (const auto& [name, t] : known) if (name == key) return t;
    }
    const auto begin = std::chrono::steady_clock::now();
    auto t = std::make_shared<MotorTable>();
    t->network = std::make_shared<MotorNetwork>(d, ToothTable::make(MotorNetwork::shape(d), TEETH_MOST));
    const int turns = 96, half = 10, side = 2 * half + 1, all = side + 2;
    t->turns_ = turns; t->side_ = all; t->most = most; t->cell_ = most / half;
    // A quarter of a turn is the same with the currents exchanged, so only one is calculated
    std::vector<double> w((size_t)turns * side * side);
    parallelFor(turns / 4 * side, [&](int job) {
        const int e = job / side, a = job % side;
        MotorNetwork::State near;
        for (int b = 0; b < side; b++) {
            near = t->network->solve(2 * PI * e / turns, (a - half) * t->cell_, (b - half) * t->cell_, b ? &near : nullptr);
            int x = a, y = b;
            for (int q = 0; q < 4; q++) {
                w[((size_t)(e + q * turns / 4) * side + x) * side + y] = near.coenergy;
                const int next = side - 1 - y;
                y = x; x = next;
            }
        }
        Background::spend(500);
    });
    std::vector<double> m((size_t)all * all), ring((size_t)turns * turns);
    for (int k = 0; k < side; k++) { m[(k + 1) * all + k] = m[(k + 1) * all + k + 2] = 1 / 6.0; m[(k + 1) * all + k + 1] = 4 / 6.0; }
    static const double ends[5] = {1, -4, 6, -4, 1};         // the first two pieces are the same one, and the last two too
    for (int k = 0; k < 5; k++) { m[k] = ends[k]; m[(size_t)(all - 1) * all + all - 5 + k] = ends[k]; }
    for (int k = 0; k < turns; k++) { ring[k * turns + (k + turns - 1) % turns] = ring[k * turns + (k + 1) % turns] = 1 / 6.0; ring[k * turns + k] = 4 / 6.0; }
    m = inverseOf(m, all); ring = inverseOf(ring, turns);
    std::vector<double> x((size_t)turns * side * all), y((size_t)turns * all * all);
    t->c_.assign(y.size(), 0);
    for (int e = 0; e < turns; e++) for (int a = 0; a < side; a++) for (int c = 0; c < all; c++) for (int b = 0; b < side; b++) x[((size_t)e * side + a) * all + c] += m[c * all + b + 1] * w[((size_t)e * side + a) * side + b];
    for (int e = 0; e < turns; e++) for (int c = 0; c < all; c++) for (int a = 0; a < side; a++) for (int b = 0; b < all; b++) y[((size_t)e * all + c) * all + b] += m[c * all + a + 1] * x[((size_t)e * side + a) * all + b];
    parallelFor(turns, [&](int c) { for (int e = 0; e < turns; e++) for (int k = 0; k < all * all; k++) t->c_[(size_t)c * all * all + k] += ring[c * turns + e] * y[(size_t)e * all * all + k]; });

    // What a maker measures
    const double peak = d.amperes * std::sqrt(2.0);
    double c = 0, s = 0;
    for (int k = 0; k < 480; k++) {
        const double angle = 2 * PI * k / 480 / d.teeth;
        const Value v = t->at(angle, 0, 0);
        t->detent = std::max(t->detent, std::fabs(v.torque));
        t->inductance += v.laa / 480;
        c += v.fa * std::cos(2 * PI * k / 480) / 240; s += v.fa * std::sin(2 * PI * k / 480) / 240;
        t->holding = std::max(t->holding, std::fabs(t->torque(angle, peak * std::sqrt(0.5), peak * std::sqrt(0.5))));
    }
    t->linked = std::hypot(c, s);
    // Sheets of 0.5 mm, 4.7 W/kg with 1.5 T and 50 Hz: 1.15 W/m3 for each Hz2 T2 are of the currents in them, and the rest of the
    // magnets that turn inside of the iron. The flux of the magnet changes in the teeth, the bodies of the poles and the ring around
    const double stack = d.length() + d.stacks * d.thick, flux = t->linked / (4 * d.turns), deep = 0.95 * stack, ring2 = 2.5e-3;
    const double poles = 8 * d.pole * d.tall * deep, around = 2 * PI * (d.outer - ring2 / 2) * ring2 * deep, tips = 8 * d.perPole * d.toothStator * 2 * PI * d.radius / d.teeth * (d.depth + 1e-3) * deep;
    const double mean = poles * std::pow(flux / (d.pole * deep), 2) + around * std::pow(flux / 2 / (ring2 * deep), 2) + tips * std::pow(flux / (d.perPole * d.toothStator * 2 * PI * d.radius / d.teeth * deep), 2);
    const double hertz = d.teeth / (2 * PI);                 // for each rad/s
    t->hysteresis = 263 * mean * hertz; t->eddy = 1.15 * mean * hertz * hertz;
    t->seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
    std::lock_guard<std::mutex> lock(mutex);
    known.emplace_back(key, t);
    if (known.size() > 6) known.erase(known.begin());
    return t;
}

MotorTable::Value MotorTable::at(double angle, double ia, double ib) const {
    const double teeth = network->data.teeth, size = 2 * PI / turns_;
    double basis[3][3][4];                       // direction, derivative, piece
    int first[3];
    const auto pieces = [&](int dim, double x, int whole, double by) {       // x: in cells, from the first one
        const double f = x - whole, g = 1 - f;
        double* b = basis[dim][0], * c = basis[dim][1], * e = basis[dim][2];
        b[0] = g * g * g / 6; b[1] = (3 * f * f * f - 6 * f * f + 4) / 6; b[2] = (3 * g * g * g - 6 * g * g + 4) / 6; b[3] = f * f * f / 6;
        c[0] = -g * g / 2 * by; c[1] = (3 * f * f - 4 * f) / 2 * by; c[2] = -(3 * g * g - 4 * g) / 2 * by; c[3] = f * f / 2 * by;
        e[0] = g * by * by; e[1] = (3 * f - 2) * by * by; e[2] = (3 * g - 2) * by * by; e[3] = f * by * by;
        first[dim] = whole;
    };
    double turn = angle * teeth / (2 * PI);
    turn = (turn - std::floor(turn)) * turns_;
    pieces(0, turn, std::min((int)turn, turns_ - 1), teeth / size);
    // Outside of the table the inductance does not change any more
    const double a = std::clamp(ia, -most, most), b = std::clamp(ib, -most, most);
    const double xa = (a + most) / cell_, xb = (b + most) / cell_;
    pieces(1, xa, std::clamp((int)xa, 0, side_ - 4), 1 / cell_);
    pieces(2, xb, std::clamp((int)xb, 0, side_ - 4), 1 / cell_);
    double r[10] = {};
    for (int i = 0; i < 4; i++) {
        const double* c = &c_[((size_t)((first[0] + i - 1 + turns_) % turns_) * side_ + first[1]) * side_ + first[2]];
        double q[6] = {};                        // by derivative of a and b: 00 01 02 10 11 20
        for (int j = 0; j < 4; j++, c += side_) {
            const double s0 = c[0] * basis[2][0][0] + c[1] * basis[2][0][1] + c[2] * basis[2][0][2] + c[3] * basis[2][0][3];
            const double s1 = c[0] * basis[2][1][0] + c[1] * basis[2][1][1] + c[2] * basis[2][1][2] + c[3] * basis[2][1][3];
            const double s2 = c[0] * basis[2][2][0] + c[1] * basis[2][2][1] + c[2] * basis[2][2][2] + c[3] * basis[2][2][3];
            q[0] += basis[1][0][j] * s0; q[1] += basis[1][0][j] * s1; q[2] += basis[1][0][j] * s2;
            q[3] += basis[1][1][j] * s0; q[4] += basis[1][1][j] * s1; q[5] += basis[1][2][j] * s0;
        }
        const double t0 = basis[0][0][i], t1 = basis[0][1][i], t2 = basis[0][2][i];
        r[0] += t0 * q[0]; r[1] += t1 * q[0]; r[2] += t0 * q[3]; r[3] += t0 * q[1]; r[4] += t0 * q[5]; r[5] += t0 * q[4]; r[6] += t0 * q[2]; r[7] += t1 * q[3]; r[8] += t1 * q[1]; r[9] += t2 * q[0];
    }
    Value v{r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7], r[8], r[9]};
    if (a != ia || b != ib) {
        const double da = ia - a, db = ib - b;
        v.coenergy += v.fa * da + v.fb * db + (v.laa * da * da + 2 * v.lab * da * db + v.lbb * db * db) / 2;
        v.torque += v.ka * da + v.kb * db;
        v.fa += v.laa * da + v.lab * db; v.fb += v.lab * da + v.lbb * db;
    }
    return v;
}
