// How a stepper motor moves with its drive: the currents, the rotor and its load
#include "physics/motor/motor.h"
#include "base/background.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <sstream>

static const double PI = 3.14159265358979323846;

// ------------------------------------------------------------------ The options

static const std::vector<std::pair<const char*, bool MotorOptions::*>>& flags() {
    static const std::vector<std::pair<const char*, bool MotorOptions::*>> all = {{"position", &MotorOptions::position}, {"error", &MotorOptions::error}, {"current", &MotorOptions::current}, {"voltage", &MotorOptions::voltage},
        {"torque", &MotorOptions::torque}, {"speeds", &MotorOptions::speeds}, {"inside", &MotorOptions::inside}, {"back", &MotorOptions::back}};
    return all;
}
static const std::vector<std::pair<const char*, std::string MotorOptions::*>>& texts() {
    static const std::vector<std::pair<const char*, std::string MotorOptions::*>> all = {{"amperes", &MotorOptions::amperes}, {"volts", &MotorOptions::volts}, {"speed", &MotorOptions::speed}, {"ramp", &MotorOptions::ramp},
        {"travel", &MotorOptions::travel}, {"span", &MotorOptions::span}, {"load", &MotorOptions::load}, {"extra", &MotorOptions::extra}, {"friction", &MotorOptions::friction}, {"off", &MotorOptions::off}, {"last", &MotorOptions::last},
        {"ohms", &MotorOptions::ohms}, {"henries", &MotorOptions::henries}, {"holding", &MotorOptions::holding}, {"inertia", &MotorOptions::inertia}, {"rated", &MotorOptions::rated}, {"radius", &MotorOptions::radius}};
    return all;
}
std::string MotorOptions::text() const {
    const MotorOptions normal;
    std::ostringstream out;
    const auto whole = [&](const char* name, int v, int usual) { if (v != usual) out << name << '=' << v << ' '; };
    if (motor != normal.motor) out << "motor=" << motor << ' ';
    whole("look", look, normal.look); whole("shape", shape, normal.shape); whole("drive", drive, normal.drive); whole("micro", micro, normal.micro); whole("decay", decay, normal.decay);
    for (const auto& [name, flag] : flags()) whole(name, this->*flag, normal.*flag);
    for (const auto& [name, member] : texts()) {
        std::string value = this->*member;
        if (value.find_first_not_of(' ') == std::string::npos) continue;
        std::replace(value.begin(), value.end(), ' ', '~');
        out << name << '=' << value << ' ';
    }
    return out.str();
}
void MotorOptions::set(const std::string& name, const std::string& value) {
    const int whole = std::atoi(value.c_str());
    if (name == "motor") motor = value;
    else if (name == "look") look = std::clamp(whole, 0, 3);
    else if (name == "shape") shape = std::clamp(whole, 0, 2);
    else if (name == "drive") drive = std::clamp(whole, 0, 2);
    else if (name == "micro") micro = std::clamp(whole, 0, 256);
    else if (name == "decay") decay = std::clamp(whole, 0, 2);
    for (const auto& [n, flag] : flags()) if (name == n) this->*flag = whole != 0;
    for (const auto& [n, member] : texts()) if (name == n) { std::string t = value; std::replace(t.begin(), t.end(), '~', ' '); this->*member = t; }
}
std::string MotorRequest::key() const {
    std::ostringstream out;
    out.precision(17);
    const MotorOptions& o = options;
    out << content << ' ' << o.look << ' ' << o.data.key() << ' ' << o.A << ' ' << o.V;
    if (o.look == MotorOptions::Speed) out << ' ' << o.fastest << ' ' << o.rubs;
    if (o.look == MotorOptions::Wave) out << ' ' << o.shape;
    if (o.look == MotorOptions::Moving) out << ' ' << o.shape << ' ' << o.drive << ' ' << o.micro << ' ' << o.decay << ' ' << o.rate << ' ' << o.faster << ' ' << o.steps << ' ' << o.goes << ' ' << o.seconds << ' ' << o.M << ' ' << o.J << ' ' << o.rubs << ' ' << o.pause;
    return out.str();
}

// ------------------------------------------------------------------ The shape of the currents

// In u the rotor should be where its teeth say u. The angle of the currents changes until there is no torque there
std::vector<double> correctShape(const MotorTable& t, double peak, int count) {
    std::vector<double> bends(count);
    const double teeth = t.network->data.teeth;
    parallelFor(count, [&](int k) {
        const double u = 2 * PI * k / count;
        double d = 0;
        for (int turn = 0; turn < 60; turn++) {
            const double c = std::cos(u + d), s = std::sin(u + d);
            const auto v = t.at(u / teeth, peak * c, peak * s);
            const double slope = (-v.ka * s + v.kb * c) * peak;      // dT/dd: the change of flux with the angle is the one of torque with the current
            if (!(slope > 0)) break;
            const double move = std::clamp(-v.torque / slope, -0.2, 0.2);
            d += move;
            if (std::fabs(move) < 1e-12) break;
        }
        bends[k] = std::clamp(d, -1.5, 1.5);
    });
    return bends;
}

namespace {
double value(const Tape& tape, double x) {
    const double* in[1] = {&x};
    double re = 0, im = 0;
    return tape.run(in, 1, &re, tape.complex() ? &im : nullptr) && std::isfinite(re) ? re : 0;
}

// Currents for each u, as parts of the peak
struct Shape {
    const MotorRequest& r;
    std::vector<double> bends;
    double bend(double u) const {
        const int n = (int)bends.size();
        double x = u / (2 * PI);
        x = (x - std::floor(x)) * n;
        const int k = std::min((int)x, n - 1);
        const double f = x - k, a = bends[(k + n - 1) % n], b = bends[k], c = bends[(k + 1) % n], d = bends[(k + 2) % n];
        return b + f * ((c - a) / 2 + f * ((a - 2.5 * b + 2 * c - d / 2) + f * ((d - a) / 2 + 1.5 * (b - c))));
    }
    void at(double u, double& a, double& b) const {
        if (r.options.shape == MotorOptions::Own && (r.A || r.B)) { a = r.A ? value(*r.A, u) : std::cos(u); b = r.B ? value(*r.B, u) : std::sin(u); return; }
        if (!bends.empty()) u += bend(u);
        a = std::cos(u); b = std::sin(u);
    }
};

// Where the rotor stays with these currents, near an electric angle
double rests(const MotorTable& t, double u, double ia, double ib, double load = 0) {
    const double teeth = t.network->data.teeth;
    double low = u - PI * 0.6, high = u + PI * 0.6;
    if (!(t.torque(low / teeth, ia, ib) > load && t.torque(high / teeth, ia, ib) < load)) return NAN;
    double x = u;
    for (int k = 0; k < 80 && high - low > 1e-13; k++) {
        const auto v = t.at(x / teeth, ia, ib);
        if (v.torque > load) low = x; else high = x;
        const double next = x - (v.torque - load) / v.stiff * teeth;
        x = next > low && next < high ? next : (low + high) / 2;
    }
    return x;
}

// The movement that is asked, in full steps
struct Wanted {
    const MotorRequest& r;
    double turn, peakRate, ramp, up, flat, end;
    explicit Wanted(const MotorRequest& request) : r(request) {
        const MotorOptions& o = r.options;
        turn = (o.goes ? o.steps : o.rate) < 0 ? -1 : 1;
        peakRate = std::fabs(o.rate); ramp = o.faster;
        const double far = o.goes ? std::fabs(o.steps) : INFINITY;
        up = ramp > 0 ? peakRate / ramp : 0;
        if (ramp > 0 && peakRate * up > far) { up = std::sqrt(far / ramp); peakRate = ramp * up; }
        flat = peakRate > 0 ? up + (far - peakRate * up) / peakRate : INFINITY;     // when it starts to stop
        end = flat + up;
    }
    double at(double t) const {
        if (r.angle) return (value(*r.angle, t) - value(*r.angle, 0)) / (360.0 / (4 * r.options.data.teeth));
        if (t <= 0) return 0;
        if (t < up) return turn * ramp * t * t / 2;
        const double before = peakRate * up / 2;
        if (t < flat) return turn * (before + peakRate * (t - up));
        const double far = std::fabs(r.options.steps);
        if (t >= end) return turn * far;
        return turn * (far - ramp * (end - t) * (end - t) / 2);
    }
};
}

// ------------------------------------------------------------------ Turning at the same speed

double pullOut(const MotorTable& t, double peak, double volts, double rate, double* lag) {
    const MotorData& d = t.network->data;
    const double w = PI / 2 * rate, period = 2 * PI / w, R = d.ohms, L = std::max(t.inductance, 1e-9);
    const int each = std::clamp((int)std::ceil(period / std::min(20e-6, L / R / 20)), 160, 4000);
    const double h = period / each, gain = L * std::min(2 * PI * 4000, 0.7 / h);
    const int settle = std::clamp((int)std::ceil(6 * L / R / period), 1, 400);
    // Mean torque with the rotor behind the currents
    const auto mean = [&](double behind) {
        double i[2] = {peak * std::cos(0.0), peak * std::sin(0.0)}, last = 1e9, sum = 0;
        const auto rates = [&](double time, const double* y, double* out, double* torque) {
            const double u = w * time;
            const auto v = t.at((u - behind) / d.teeth, y[0], y[1]);
            const double speed = w / d.teeth, ra = peak * std::cos(u), rb = peak * std::sin(u);
            const double da = -peak * std::sin(u) * w, db = peak * std::cos(u) * w;
            const double va = std::clamp(R * ra + v.ka * speed + v.laa * da + v.lab * db + gain * (ra - y[0]), -volts, volts), vb = std::clamp(R * rb + v.kb * speed + v.lab * da + v.lbb * db + gain * (rb - y[1]), -volts, volts);
            const double ea = va - R * y[0] - v.ka * speed, eb = vb - R * y[1] - v.kb * speed, det = v.laa * v.lbb - v.lab * v.lab;
            out[0] = (v.lbb * ea - v.lab * eb) / det; out[1] = (v.laa * eb - v.lab * ea) / det;
            if (torque) *torque = v.torque;
        };
        for (int turn = 0; turn < settle + 1; turn++) {
            sum = 0;
            for (int k = 0; k < each; k++) {
                const double time = (turn * (double)each + k) * h;
                double a[2], b[2], c[2], e[2], y[2], torque;
                rates(time, i, a, &torque);
                sum += torque / each;
                for (int q = 0; q < 2; q++) y[q] = i[q] + h / 2 * a[q];
                rates(time + h / 2, y, b, nullptr);
                for (int q = 0; q < 2; q++) y[q] = i[q] + h / 2 * b[q];
                rates(time + h / 2, y, c, nullptr);
                for (int q = 0; q < 2; q++) y[q] = i[q] + h * c[q];
                rates(time + h, y, e, nullptr);
                for (int q = 0; q < 2; q++) i[q] += h / 6 * (a[q] + 2 * b[q] + 2 * c[q] + e[q]);
            }
            Background::spend(each * 40L);
            if (turn && std::fabs(sum - last) < 1e-5 * d.holding) break;
            last = sum;
        }
        return sum;
    };
    double best = -INFINITY, where = 0;
    for (int k = 0; k <= 12; k++) { const double x = PI * k / 12, y = mean(x); if (y > best) { best = y; where = x; } }
    for (double step = PI / 24; step > 0.01; step /= 2) for (const double x : {where - step, where + step}) if (const double y = mean(x); y > best) { best = y; where = x; }
    if (lag) *lag = where;
    return best;
}

// ------------------------------------------------------------------ The movement

static void moveMotor(MotorPicture& p, const std::function<void(MotorPicture)>& send) {
    const MotorRequest& r = p.request;
    const MotorOptions& o = r.options;
    const MotorTable& t = *p.table;
    const MotorData& d = p.data;
    const double teeth = d.teeth, step = 2 * PI / (4 * teeth), peak = o.A * std::sqrt(2.0), R = d.ohms, J = d.inertia + o.J;
    const double rubs = o.rubs + t.hysteresis, slows = t.eddy, gain = t.inductance * 2 * PI * 3000;
    const Shape shape{r, o.shape == MotorOptions::Corrected ? correctShape(t, peak, 720) : std::vector<double>()};
    const Wanted wanted(r);
    const double small = o.micro > 0 ? 1.0 / o.micro : 0, start = PI / 4;    // it starts with both coils equal
    double ra = 0, rb = 0, now = 0;                          // what the drive wants, and the step where it is
    const auto drive = [&](double x) { shape.at(start + x * PI / 2, ra, rb); now = x; ra *= peak; rb *= peak; };
    drive(0);
    const auto loadAt = [&](double time) { return r.load ? value(*r.load, time) : o.M; };

    struct Coil { bool on = true; double until = 0, fast = 0, sign = 1; } coil[2];
    const double part = o.decay == 0 ? 0 : o.decay == 1 ? 0.35 : 1, blank = 1e-6;
    double y[7] = {ra, rb, 0, 0, 0, 0, 0};                   // currents, angle, speed, and joules: given, of heat and of the load
    if (o.drive == MotorOptions::Voltage) { y[0] = std::clamp(ra / peak * o.V / R, -2 * t.most, 2 * t.most); y[1] = std::clamp(rb / peak * o.V / R, -2 * t.most, 2 * t.most); }
    const double at = rests(t, start, y[0], y[1], loadAt(0));
    const double origin = start / teeth;
    y[2] = std::isnan(at) ? origin : at / teeth;
    double volts[2] = {0, 0}, load = 0;
    const auto rates = [&](const double* s, double* out, MotorTable::Value* seen = nullptr) {
        const auto v = t.at(s[2], s[0], s[1]);
        double va = volts[0], vb = volts[1];
        if (o.drive == MotorOptions::Linear) {
            va = std::clamp(R * ra + v.ka * s[3] + gain * (ra - s[0]), -o.V, o.V);
            vb = std::clamp(R * rb + v.kb * s[3] + gain * (rb - s[1]), -o.V, o.V);
            if (seen) { volts[0] = va; volts[1] = vb; }
        }
        const double ea = va - R * s[0] - v.ka * s[3], eb = vb - R * s[1] - v.kb * s[3], det = v.laa * v.lbb - v.lab * v.lab;
        out[0] = (v.lbb * ea - v.lab * eb) / det; out[1] = (v.laa * eb - v.lab * ea) / det;
        out[2] = s[3];
        out[3] = (v.torque - load - slows * s[3]) / J;
        out[4] = va * s[0] + vb * s[1]; out[5] = R * (s[0] * s[0] + s[1] * s[1]); out[6] = load * s[3];
        if (seen) *seen = v;
    };
    const auto stored = [&](const double* s) { const auto v = t.at(s[2], s[0], s[1]); return v.fa * s[0] + v.fb * s[1] - v.coenergy; };
    const double before = stored(y), total = p.seconds, longest = std::min(5e-6, total / 2000), each = total / 60000;
    double time = 0, next = 0, brakes = 0, squares = 0;
    size_t counted = 0;
    auto sent = std::chrono::steady_clock::now();
    p.times.reserve(60002); p.samples.reserve(60002);
    const auto finish = [&] {
        p.kinetic = J * y[3] * y[3] / 2; p.stored = stored(y) - before;
        p.given = y[4]; p.heat = y[5]; p.moved = y[6]; p.rubbed = brakes;
        const double size = std::max({std::fabs(y[4]), y[5], 1e-12});
        p.wrong = (y[4] - y[5] - y[6] - brakes - p.kinetic - p.stored) / size;
        p.usual = std::sqrt(squares / std::max<size_t>(counted, 1));
        p.ends = p.samples.empty() ? 0 : p.samples.back().position - p.samples.back().wanted;
        p.lost = (int)std::lround(p.ends / 4) * 4;
    };
    for (long turn = 0;; turn++) {
        load = loadAt(time);
        const double x = wanted.at(time);
        double h = longest;
        // The step of the drive, and when the next one is
        if (small == 0) drive(x);
        else {
            const double k = std::round(x / small);
            if (k * small != now) drive(k * small);
            const double later = wanted.at(time + h), rate = (later - x) / h;
            if (rate != 0) { const double edge = (k + (rate > 0 ? 0.5 : -0.5)) * small, wait = (edge - x) / rate; if (wait > 0 && wait < h) h = wait * (1 + 1e-9) + 1e-9; }
        }
        const double want[2] = {ra, rb};
        if (o.drive == MotorOptions::Voltage) { volts[0] = ra / peak * o.V; volts[1] = rb / peak * o.V; }
        else if (o.drive == MotorOptions::Chopper) for (int k = 0; k < 2; k++) {
            Coil& c = coil[k];
            if (!c.on && time >= c.until - 1e-12) { c.on = true; c.until = time + blank; }
            if (c.on) {
                c.sign = want[k] < 0 ? -1 : 1;
                if (time >= c.until - 1e-12 && c.sign * y[k] >= std::fabs(want[k]) - 1e-9) { c.on = false; c.sign = y[k] < 0 ? -1 : 1; c.fast = time + part * o.pause; c.until = time + o.pause; }
            }
            const bool fast = !c.on && time < c.fast - 1e-12 && c.sign * y[k] > 0;
            volts[k] = c.on ? c.sign * o.V : fast ? -c.sign * o.V : 0;
            if (!c.on || time < c.until) h = std::min(h, (fast ? c.fast : c.until) - time);
        }
        h = std::max(std::min(h, total - time), 1e-9);
        double a[7], b[7], c[7], e[7], s[7], z[7];
        MotorTable::Value seen;
        rates(y, a, &seen);
        if (time >= next || time >= total) {
            const double position = (y[2] - origin) / step;
            p.times.push_back(time);
            p.samples.push_back({(float)y[0], (float)y[1], (float)ra, (float)rb, (float)volts[0], (float)volts[1], (float)position, (float)x, (float)y[3], (float)seen.torque});
            p.worst = std::max(p.worst, std::fabs(position - x)); squares += (position - x) * (position - x); counted++;
            next += each * std::max(1.0, std::ceil((time - next) / each));
            if ((counted & 1023) == 0 && std::chrono::duration<double>(std::chrono::steady_clock::now() - sent).count() > 0.4) { finish(); send(p); sent = std::chrono::steady_clock::now(); Background::progress(time / total); }
        }
        if (time >= total) break;
        for (int tries = 0;; tries++) {
            for (int q = 0; q < 7; q++) s[q] = y[q] + h / 2 * a[q];
            rates(s, b);
            for (int q = 0; q < 7; q++) s[q] = y[q] + h / 2 * b[q];
            rates(s, c);
            for (int q = 0; q < 7; q++) s[q] = y[q] + h * c[q];
            rates(s, e);
            for (int q = 0; q < 7; q++) z[q] = y[q] + h / 6 * (a[q] + 2 * b[q] + 2 * c[q] + e[q]);
            if (o.drive != MotorOptions::Chopper || tries > 1) break;
            // The chopper opens exactly when the current arrives, and the diodes do not let it change its direction
            double f = 1;
            for (int k = 0; k < 2; k++) {
                const Coil& q = coil[k];
                const double to = q.on ? std::fabs(want[k]) : 0, from = q.sign * y[k], arrives = q.sign * z[k];
                if (q.on ? time + h > q.until && from < to - 1e-9 && arrives > to : volts[k] != 0 && from > 0 && arrives < 0) f = std::min(f, std::max((to - from) / (arrives - from), q.on ? (q.until - time) / h : 0.0));
            }
            if (f >= 1 || f * h < 1e-9) break;
            h *= f * (1 + 1e-7);
        }
        std::copy(z, z + 7, y);
        // The friction takes all the speed that it can, but it does not push backwards
        const double takes = rubs * h / J, after = std::fabs(y[3]) <= takes ? 0 : y[3] - std::copysign(takes, y[3]);
        brakes += J * (y[3] * y[3] - after * after) / 2 + slows * after * after * h;
        y[3] = after;
        time += h;
        if (total - time < 1e-10) time = total;
        if (!std::isfinite(y[0] + y[3])) { p.error = "The movement could not be calculated"; return; }
        if ((turn & 255) == 0) Background::spend(256 * 60);
    }
    finish();
    p.finished = true;
}

// ------------------------------------------------------------------ All the looks

void solveMotor(const MotorRequest& request, const std::function<void(MotorPicture)>& send) {
    MotorPicture p;
    p.request = request;
    const MotorOptions& o = request.options;
    p.seconds = o.seconds;
    p.doing = "Finite elements of the teeth...";
    send(p);
    p.data = o.data;
    if (!(p.data.turns > 0) || !(p.data.remanence > 0)) p.data = fitMotor(o.data, &p.error);
    if (!p.error.empty()) { p.doing.clear(); send(p); return; }
    const double peak = std::max(o.A, 1e-3) * std::sqrt(2.0);
    double most = 2.2 * std::max(peak, p.data.amperes * std::sqrt(2.0));
    if (o.drive == MotorOptions::Voltage) most = std::max(most, std::min(1.1 * o.V / p.data.ohms, 6 * p.data.amperes));
    // Only some sizes, so the same table is for many positions of a slider
    const double usual = 2.2 * std::sqrt(2.0) * p.data.amperes;
    most = usual * std::pow(1.4, std::ceil(std::log(most / usual) / std::log(1.4) - 1e-9));
    p.doing = "All the angles and currents...";
    send(p);
    const auto table = p.table = MotorTable::make(p.data, most);
    const MotorTable& t = *table;
    const double teeth = p.data.teeth, degrees = 360 / (2 * PI * teeth);      // of the shaft, for each radian of u
    {
        const double x = rests(t, PI / 4, peak * std::sqrt(0.5), peak * std::sqrt(0.5));
        const double stiff = std::isnan(x) ? 0 : -t.at(x / teeth, peak * std::sqrt(0.5), peak * std::sqrt(0.5)).stiff;
        p.natural = stiff > 0 ? std::sqrt(stiff / (p.data.inertia + o.J)) / (2 * PI) : 0;
    }
    p.doing = "The movement...";
    if (o.look == MotorOptions::Moving) {
        moveMotor(p, send);
    } else if (o.look == MotorOptions::Angle) {
        const auto curve = [&](const std::string& name, int color, double a, double b) {
            MotorPicture::Curve c{name, color, false, {}, {}};
            for (int k = 0; k <= 720; k++) { const double u = -PI + 2 * PI * k / 720; c.x.push_back(u * degrees); c.y.push_back(t.torque(u / teeth, a * peak, b * peak)); }
            p.curves.push_back(c);
        };
        char one[60], both[60];
        std::snprintf(one, sizeof one, "One coil, %.3g A", peak); std::snprintf(both, sizeof both, "Both coils, %.3g A", peak * std::sqrt(0.5));
        curve(one, 0, 1, 0); curve(both, 1, std::sqrt(0.5), std::sqrt(0.5)); curve("Without current", 2, 0, 0);
    } else if (o.look == MotorOptions::Speed) {
        const int count = 33;
        MotorPicture::Curve c{"Calculated", 0, false, std::vector<double>(count), std::vector<double>(count)}, pure{"Without friction", 2, false, {}, {}};
        for (int k = 0; k < count; k++) c.x[k] = o.fastest * (0.01 + 0.99 * std::pow(k / (count - 1.0), 1.5));
        pure.x = c.x; pure.y.resize(count);
        parallelFor(count, [&](int k) {
            pure.y[k] = std::max(0.0, pullOut(t, peak, o.V, c.x[k]));
            c.y[k] = std::max(0.0, pure.y[k] - t.hysteresis - o.rubs - t.eddy * c.x[k] * 2 * PI / (4 * teeth));
        });
        p.curves = {c, pure};
        if (o.data.id == "qsh49" && std::fabs(o.A - 1) < 0.02 && std::fabs(o.V - 24) < 0.5)
            p.curves.push_back({"Measured by the maker", 1, true, {200, 1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000, 9000, 10000}, {0.397, 0.375, 0.317, 0.235, 0.153, 0.131, 0.110, 0.093, 0.078, 0.078, 0.064}});
    } else {
        const int count = 720;
        const auto bends = correctShape(t, peak, count);
        const auto still = [&](const char* name, int color, const Shape& s) {
            MotorPicture::Curve c{name, color, false, {}, {}};
            double worst = 0;
            for (int k = 0; k <= count; k++) {
                const double u = 2 * PI * k / count;
                double a, b;
                s.at(u, a, b);
                const double x = rests(t, u, a * peak, b * peak);
                c.x.push_back(u * 180 / PI); c.y.push_back((x - u) * degrees);
                if (!std::isnan(x)) worst = std::max(worst, std::fabs(x - u) * degrees);
            }
            p.curves.push_back(c);
            return worst;
        };
        MotorRequest sine = request;
        sine.options.shape = MotorOptions::Sine;
        p.before = still("Sine", 0, Shape{sine, {}});
        p.after = still("Corrected", 1, Shape{sine, bends});
        if (request.A || request.B) { sine.options.shape = MotorOptions::Own; still("A(u) and B(u)", 2, Shape{sine, {}}); }
        for (int h = 4; h <= 16; h += 4) for (const bool cosine : {false, true}) {
            double sum = 0;
            for (int k = 0; k < count; k++) { const double x = h * 2 * PI * k / count; sum += bends[k] * (cosine ? std::cos(x) : std::sin(x)); }
            p.bends.push_back(sum * 2 / count * 180 / PI);
        }
        for (const int which : {0, 1, 2}) {      // the currents, after the errors
            if (which == 2 && !(request.A || request.B)) break;
            sine.options.shape = which == 2 ? MotorOptions::Own : MotorOptions::Sine;
            const Shape s{sine, which == 1 ? bends : std::vector<double>()};
            MotorPicture::Curve a{which == 0 ? "Sine" : which == 1 ? "Corrected" : "A(u)", which, false, {}, {}}, b = a;
            for (int k = 0; k <= count; k++) { double x, y; s.at(2 * PI * k / count, x, y); a.x.push_back(360.0 * k / count); a.y.push_back(x * peak); b.y.push_back(y * peak); }
            b.x = a.x;
            p.curves.push_back(a); p.curves.push_back(b);
        }
    }
    p.doing.clear();
    send(p);
}
