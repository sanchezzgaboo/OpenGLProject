// A transmission line at one frequency, against the frequency, and in time. See line.h
#include "physics/fields/line.h"

#include <algorithm>
#include <cmath>
#include <sstream>

using Complex = std::complex<double>;
static const double PI = 3.14159265358979323846, LIGHT = 0.299792458;       // m/ns

std::string LineOptions::text() const {
    const LineOptions normal;
    std::ostringstream out;
    const auto whole = [&](const char* name, int v, int usual) { if (v != usual) out << name << '=' << v << ' '; };
    whole("evolves", evolves, normal.evolves); whole("load", load, normal.load); whole("parallel", parallel, normal.parallel); whole("stub", stub, normal.stub);
    whole("open", open, normal.open); whole("current", current, normal.current); whole("smith", smith, normal.smith); whole("sweep", sweep, normal.sweep);
    for (auto [name, value] : {std::pair<const char*, std::string>{"frequency", frequency}, {"length", length}, {"factor", factor}, {"loss", loss}, {"volts", volts}, {"source", source}, {"ohms", ohms}, {"henries", henries},
                               {"farads", farads}, {"place", place}, {"piece", piece}, {"own", own}, {"span", span}, {"low", low}, {"high", high}})
        if (value.find_first_not_of(' ') != std::string::npos) { std::replace(value.begin(), value.end(), ' ', '~'); out << name << '=' << value << ' '; }
    return out.str();
}
void LineOptions::set(const std::string& name, const std::string& value) {
    const int whole = std::atoi(value.c_str());
    for (const auto& [n, flag] : {std::pair<const char*, bool*>{"evolves", &evolves}, {"parallel", &parallel}, {"stub", &stub}, {"open", &open}, {"current", &current}, {"smith", &smith}, {"sweep", &sweep}}) if (name == n) *flag = whole != 0;
    if (name == "load") load = std::clamp(whole, 0, 2);
    for (const auto& [n, text] : {std::pair<const char*, std::string*>{"frequency", &frequency}, {"length", &length}, {"factor", &factor}, {"loss", &loss}, {"volts", &volts}, {"source", &source}, {"ohms", &ohms}, {"henries", &henries},
                                  {"farads", &farads}, {"place", &place}, {"piece", &piece}, {"own", &own}, {"span", &span}, {"low", &low}, {"high", &high}})
        if (name == n) { *text = value; std::replace(text->begin(), text->end(), '~', ' '); }
}
std::string LineRequest::key() const {
    std::ostringstream out;
    out.precision(17);
    const LineOptions& o = options;
    out << content << ' ' << o.evolves << o.load << o.parallel << o.stub << o.open;
    for (const double v : {o.megahertz, o.metres, o.speed, o.decibels, o.amplitude, o.inside, o.R, o.L, o.C, o.from, o.size, o.stubOhms, o.nanoseconds, o.first, o.last}) out << ' ' << v;
    return out.str();
}

Complex reflection(Complex z, double reference) { return std::isfinite(std::abs(z)) ? (z - reference) / (z + reference) : Complex(1); }

namespace {
const double HUGE_OHMS = 1e12;

struct Chain {
    const LineOptions& o;
    const std::vector<double>& ohms;
    double step;
    int stubAt = -1;                             // place where the stub starts, or -1

    Complex load(double megahertz) const {
        if (o.load) return o.load == 1 ? HUGE_OHMS : 0;
        const Complex s(0, 2e6 * PI * megahertz), l = s * o.L * 1e-9, c = o.C > 0 ? 1.0 / (s * o.C * 1e-12) : 0;
        if (!o.parallel) return o.R + l + c;
        Complex y = 1.0 / std::max(o.R, 1e-12);
        if (o.L > 0) y += 1.0 / l;
        if (o.C > 0) y += 1.0 / c;
        return std::abs(y) > 1 / HUGE_OHMS ? 1.0 / y : HUGE_OHMS;
    }
    Complex exponent(double megahertz, double length) const { return Complex(o.decibels / 8.685889638, 2 * PI * megahertz * 1e-3 / (LIGHT * o.speed)) * length; }
    Complex stub(double megahertz) const {       // its admittance
        const Complex t = std::tanh(exponent(megahertz, o.size));
        if (o.open) return t / o.stubOhms;
        return std::abs(t) > 1e-12 ? 1.0 / (o.stubOhms * t) : 1e12;
    }
    static Complex along(Complex z, double own, Complex turn) {      // seen through a piece of line. turn = e^(-2 gamma l)
        const Complex g = reflection(z, own) * turn;
        return std::abs(1.0 - g) > 1e-13 ? own * (1.0 + g) / (1.0 - g) : HUGE_OHMS;
    }
    // Impedance at the source. seen: at all the places
    Complex input(double megahertz, std::vector<Complex>* seen = nullptr) const {
        const Complex turn = std::exp(-2.0 * exponent(megahertz, step));
        const Complex y = stubAt >= 0 ? stub(megahertz) : 0;
        Complex z = load(megahertz);
        const int n = (int)ohms.size();
        if (seen) seen->assign(n + 1, z);
        for (int k = n; k >= 0; k--) {
            if (k == stubAt) { const Complex all = 1.0 / (std::abs(z) > 1e-12 ? z : Complex(1e-12)) + y; z = std::abs(all) > 1 / HUGE_OHMS ? 1.0 / all : HUGE_OHMS; }
            if (seen) (*seen)[k] = z;
            if (k) z = along(z, ohms[k - 1], turn);
        }
        return z;
    }
};
}

// The waves go exactly one cell in each step, so they do not change their shape (method of Bergeron). Where the impedance changes, a part returns
static void steps(const Chain& chain, const LineRequest& r, LinePicture& p) {
    const LineOptions& o = r.options;
    const int n = p.cells;
    const double dt = p.step / (LIGHT * o.speed), keeps = std::pow(10, -o.decibels * p.step / 20), keepsStub = std::pow(10, -o.decibels * o.size / 20);
    const double span = o.nanoseconds > 0 ? o.nanoseconds : 8 * o.across();
    const long count = (long)std::ceil(span / dt);
    if (count > 200000) { p.error = "This time is too long: the waves would cross the line " + std::to_string(count / n) + " times"; return; }
    const int every = std::max(1L, count / 400);
    std::vector<double> f(n, 0), b(n, 0), v(n + 1, 0), left(n + 1), right(n + 1);     // waves that enter in each cell. left and right: currents at both sides of a place
    const int m = chain.stubAt >= 0 ? std::max(1, (int)std::lround(o.size / p.step)) : 0;
    std::vector<double> go(m, 0), back(m, 0);    // of the stub: they move as in a ring
    double il = 0, vl = 0, ic = 0, vc = 0;       // of the coil and of the capacitor
    const double h = dt * 1e-9, L = o.L * 1e-9, C = o.C * 1e-12;
    const auto source = [&](double t) {
        if (!r.voltage) return o.amplitude;
        const double* in[] = {&t};
        double re = 0, im = 0;
        return r.voltage->run(in, 1, &re, r.voltage->complex() ? &im : nullptr) && std::isfinite(re) ? re * o.amplitude : 0;
    };
    size_t at = 0;                               // the first position of the rings
    std::vector<double> nf(n), nb(n);
    for (long k = 0; k <= count; k++) {
        if (k % 256 == 0) { Background::spend(256L * n / 4); Background::progress(k / (double)count); }
        const double t = k * dt;
        // The waves that arrive to each place
        {
            const double in = k ? keeps * b[0] : 0, z = p.ohms[0], s = source(t);
            v[0] = o.inside > 0 ? (s / o.inside + 2 * in / z) / (1 / o.inside + 1 / z) : s;
            nf[0] = v[0] - in;
            left[0] = right[0] = (nf[0] - in) / z;
        }
        const auto stub = [&](double conductance, double current) {        // both without the stub
            const double in = keepsStub * back[at], y = 1 / o.stubOhms;
            const double volts = (current + 2 * in * y) / (conductance + y);
            // Its end: at the short circuit the wave returns with the other sign
            const size_t next = at;
            const double arrives = keepsStub * go[next];
            go[next] = volts - in;
            back[next] = o.open ? arrives : -arrives;
            return volts;
        };
        for (int i = 1; i < n; i++) {
            const double a = keeps * f[i - 1], c = keeps * b[i], ya = 1 / p.ohms[i - 1], yc = 1 / p.ohms[i];
            v[i] = i == chain.stubAt ? stub(ya + yc, 2 * (a * ya + c * yc)) : 2 * (a * ya + c * yc) / (ya + yc);
            nb[i - 1] = v[i] - a; nf[i] = v[i] - c;
            left[i] = (a - nb[i - 1]) * ya; right[i] = (nf[i] - c) * yc;
        }
        {
            const double a = keeps * f[n - 1], z = p.ohms[n - 1];
            // The load as a resistance and a source of this step, with the rule of the trapezoids
            double conductance = 0, current = 0;
            double r0 = 0, e0 = 0;
            if (o.load == 2) conductance = HUGE_OHMS;
            else if (o.load == 0 && !o.parallel) {
                r0 = o.R; e0 = 0;
                if (L > 0) { r0 += 2 * L / h; e0 -= 2 * L / h * il + vl; }
                if (C > 0) { r0 += h / (2 * C); e0 += vc + h / (2 * C) * il; }
                r0 = std::max(r0, 1e-12);
                conductance = 1 / r0; current = e0 / r0;
            } else if (o.load == 0) {
                conductance = 1 / std::max(o.R, 1e-12);
                if (L > 0) { conductance += h / (2 * L); current -= il + h / (2 * L) * v[n]; }
                if (C > 0) { conductance += 2 * C / h; current += 2 * C / h * vc + ic; }
            }
            const double before = k ? v[n] : 0, all = current + 2 * a / z;
            v[n] = n == chain.stubAt ? stub(conductance + 1 / z, all) : all / (conductance + 1 / z);
            nb[n - 1] = v[n] - a;
            left[n] = right[n] = (a - nb[n - 1]) / z;
            if (o.load == 0 && !o.parallel) {
                const double i = (v[n] - e0) / r0;
                if (C > 0) vc += h / (2 * C) * (i + il);
                if (L > 0) vl = 2 * L / h * (i - il) - vl;
                il = i;
            } else if (o.load == 0) {
                if (L > 0) il += h / (2 * L) * (v[n] + before);
                if (C > 0) { ic = 2 * C / h * (v[n] - vc) - ic; vc = v[n]; }
            }
        }
        if (m) at = (at + 1) % m;
        f.swap(nf); b.swap(nb);
        p.times.push_back(t); p.start.push_back(v[0]); p.end.push_back(v[n]);
        if (k % every == 0) { std::vector<float> volts(n + 1), amperes(n + 1); for (int i = 0; i <= n; i++) { volts[i] = (float)v[i]; amperes[i] = (float)right[i]; } p.frames.push_back(std::move(volts)); p.currents.push_back(std::move(amperes)); p.frameTimes.push_back(t); }
    }
}

void solveLine(const LineRequest& request, const std::function<void(LinePicture)>& send) {
    LinePicture p;
    p.request = request;
    const LineOptions& o = request.options;
    const auto fail = [&](const std::string& text) { p.error = text; send(p); };
    const double waves = o.metres / o.wave();
    if (!o.evolves && waves > 200) return fail("There are too many waves in this line. Use a lower frequency or a shorter line");
    p.cells = o.evolves ? 800 : std::max(1200, (int)std::ceil(waves * 60));
    p.step = o.metres / p.cells;
    p.reference = o.inside > 0 ? o.inside : 50;
    p.ohms.assign(p.cells, p.reference);
    if (request.impedance) for (int k = 0; k < p.cells; k++) {
        const double x = (k + 0.5) * p.step, *in[] = {&x};
        double re = NAN, im = 0;
        if (!request.impedance->run(in, 1, &re, request.impedance->complex() ? &im : nullptr) || !(re > 0) || !std::isfinite(re)) return fail("Z(x) has to be larger than 0 in all the line");
        p.ohms[k] = re;
    }
    Chain chain{o, p.ohms, p.step};
    if (o.stub) {
        if (o.from > o.metres) return fail("The stub is out of the line: its place is measured from the load");
        chain.stubAt = std::clamp((int)std::lround((o.metres - o.from) / p.step), 1, p.cells);
    }
    if (o.evolves) { steps(chain, request, p); send(p); return; }
    p.load = chain.load(o.megahertz);
    p.input = chain.input(o.megahertz, &p.seen);
    // From the source to the load
    const Complex one = std::exp(-chain.exponent(o.megahertz, p.step)), y = chain.stubAt >= 0 ? chain.stub(o.megahertz) : 0;
    p.volts.resize(p.cells + 1); p.amperes.resize(p.cells + 1);
    Complex v = o.amplitude * p.input / (p.input + o.inside), i = o.amplitude / (p.input + o.inside);
    p.given = 0.5 * (v * std::conj(i)).real();
    for (int k = 0; k <= p.cells; k++) {
        if (k) {
            const double z = p.ohms[k - 1];
            const Complex f = 0.5 * (v + z * i) * one, b = 0.5 * (v - z * i) / one;
            v = f + b; i = (f - b) / z;
        }
        // After the stub, a small error of its large current would grow
        if (k == chain.stubAt) i -= y * v;
        p.volts[k] = v; p.amperes[k] = i;
    }
    p.arrives = o.load ? 0 : 0.5 * std::norm(p.amperes[p.cells]) * p.load.real();
    const double g = std::abs(reflection(p.load, p.ohms.back()));
    p.swr = g < 1 - 1e-9 ? (1 + g) / (1 - g) : INFINITY;
    if (o.last > o.first) for (int k = 0; k <= 400; k++) { Background::spend(p.cells); const double f = o.first + (o.last - o.first) * k / 400; p.sweep.push_back({f, chain.input(std::max(f, 1e-9))}); }
    send(p);
}
