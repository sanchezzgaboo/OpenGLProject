// Energies and states in a line, in a square and in an atom. See quantum.h
#include "physics/quantum/quantum.h"

#ifdef _MSC_VER
#pragma warning(push, 0)
#endif
#include <Eigen/Dense>
#include <Eigen/SparseCholesky>
#ifdef _MSC_VER
#pragma warning(pop)
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <sstream>

using Complex = std::complex<double>;
static const double PI = 3.14159265358979323846;

std::string QuantumOptions::text() const {
    const QuantumOptions normal;
    std::ostringstream out;
    const auto whole = [&](const char* name, int v, int usual) { if (v != usual) out << name << '=' << v << ' '; };
    whole("space", space, normal.space); whole("nano", nano, normal.nano); whole("show", show, normal.show); whole("count", count, normal.count);
    whole("state", state, normal.state); whole("mix", mix, normal.mix); whole("m", m, normal.m); whole("mixm", mixM, normal.mixM); whole("packet", packet, normal.packet);
    if (opacity != normal.opacity) out << "opacity=" << opacity << ' ';
    for (auto [name, value] : {std::pair<const char*, std::string>{"mass", mass}, {"low", low}, {"high", high}, {"place", place}, {"width", width}, {"speed", speed}, {"rate", rate}, {"charge", charge},
                               {"placey", placeY}, {"speedy", speedY}, {"time", time}, {"screen", detector}})
        if (value.find_first_not_of(' ') != std::string::npos) { std::replace(value.begin(), value.end(), ' ', '~'); out << name << '=' << value << ' '; }
    return out.str();
}

void QuantumOptions::set(const std::string& name, const std::string& value) {
    const int whole = std::atoi(value.c_str());
    std::string text = value;
    std::replace(text.begin(), text.end(), '~', ' ');
    if (name == "space") space = std::clamp(whole, 0, 2);
    else if (name == "nano") nano = whole != 0;
    else if (name == "show") show = std::clamp(whole, 0, 1);
    else if (name == "count") count = std::clamp(whole, 0, 40);
    else if (name == "state") state = std::clamp(whole, -1, 100);
    else if (name == "mix") mix = std::clamp(whole, -1, 100);
    else if (name == "m") m = std::clamp(whole, -20, 20);
    else if (name == "mixm") mixM = std::clamp(whole, -20, 20);
    else if (name == "packet") packet = whole != 0;
    else if (name == "opacity") opacity = std::clamp(std::atof(value.c_str()), 0.05, 1.0);
    else if (name == "mass") mass = text;
    else if (name == "low") low = text;
    else if (name == "high") high = text;
    else if (name == "place") place = text;
    else if (name == "width") width = text;
    else if (name == "speed") speed = text;
    else if (name == "rate") rate = text;
    else if (name == "charge") charge = text;
    else if (name == "placey") placeY = text;
    else if (name == "speedy") speedY = text;
    else if (name == "time") time = text;
    else if (name == "screen") detector = text;
}

std::string QuantumRequest::key() const {
    std::ostringstream out;
    out.precision(17);
    const QuantumOptions& o = options;
    out << o.space << ' ' << o.nano << ' ' << o.count << ' ' << o.packet << ' ' << o.heavy << ' ' << o.from << ' ' << o.to << ' ' << o.protons << ' ' << o.reach << ' ';
    if (o.packet) out << o.x0 << ' ' << o.sigma << ' ' << o.wave << ' ';
    if (o.packet && o.space == QuantumOptions::Plane) out << o.y0 << ' ' << o.waveY << ' ' << o.span << ' ' << o.screen << ' ';
    out << content;
    return out.str();
}

// ---- A line: a matrix with three diagonals, d and the numbers e between each point and the next one
namespace {
struct Chain {
    std::vector<double> d, e;
    double large = 0;                            // size of its numbers

    int below(double v) const {                  // how many energies are lower (sequence of Sturm)
        int count = 0;
        double q = 1;
        for (size_t i = 0; i < d.size(); i++) {
            q = d[i] - v - (i ? e[i - 1] * e[i - 1] / q : 0);
            if (q == 0) q = -1e-300;
            count += q < 0;
        }
        return count;
    }
    // The energy number k, by halves
    double level(int k, double low, double high) const {
        for (int i = 0; i < 200; i++) {
            const double middle = 0.5 * (low + high);
            if (middle <= low || middle >= high || high - low < 1e-15 * std::max(std::fabs(low), std::fabs(high))) break;
            (below(middle) > k ? high : low) = middle;
        }
        return 0.5 * (low + high);
    }
    std::vector<double> levels(int first, int count) const {
        double low = 1e300, high = -1e300;
        for (size_t i = 0; i < d.size(); i++) { const double side = (i ? std::fabs(e[i - 1]) : 0) + (i < e.size() ? std::fabs(e[i]) : 0); low = std::min(low, d[i] - side); high = std::max(high, d[i] + side); }
        low -= 1e-9 * large; high += 1e-9 * large;
        std::vector<double> all(count);
        parallelFor(count, [&](int i) { all[i] = level(first + i, low, high); });
        return all;
    }
    // The function of an energy that is already known. It has nothing of the other ones, which have almost the same energy
    std::vector<double> function(double energy, int k, const std::vector<const std::vector<double>*>& others) const {
        const int n = (int)d.size();
        std::vector<double> x(n), a(n), b(n), c(n), l(n);
        std::vector<char> swapped(n);
        for (int i = 0; i < n; i++) x[i] = 1 + 0.3 * std::sin(1.7 * i * (k + 1) + k);      // it must have something of all of them
        // L U of the matrix less the energy, changing rows
        double diagonal = d[0] - energy, beside = e[0];
        for (int i = 0; i + 1 < n; i++) {
            const double nextD = d[i + 1] - energy, nextE = i + 2 < n ? e[i + 1] : 0, under = e[i];
            swapped[i] = std::fabs(under) > std::fabs(diagonal);
            if (swapped[i]) { l[i] = diagonal / under; a[i] = under; b[i] = nextD; c[i] = nextE; diagonal = beside - l[i] * nextD; beside = -l[i] * nextE; }
            else { l[i] = under / diagonal; a[i] = diagonal; b[i] = beside; c[i] = 0; diagonal = nextD - l[i] * beside; beside = nextE; }
        }
        a[n - 1] = diagonal; b[n - 1] = c[n - 1] = 0;
        for (double& v : a) if (std::fabs(v) < 1e-16 * large) v = 1e-16 * large;
        for (int pass = 0; pass < 3; pass++) {
            for (int i = 0; i + 1 < n; i++) { if (swapped[i]) std::swap(x[i], x[i + 1]); x[i + 1] -= l[i] * x[i]; }
            for (int i = n - 1; i >= 0; i--) x[i] = (x[i] - (i + 1 < n ? b[i] * x[i + 1] : 0) - (i + 2 < n ? c[i] * x[i + 2] : 0)) / a[i];
            for (const auto* o : others) {
                double dot = 0;
                for (int i = 0; i < n; i++) dot += x[i] * (*o)[i];
                for (int i = 0; i < n; i++) x[i] -= dot * (*o)[i];
            }
            double sum = 0, high = 0;
            for (const double v : x) high = std::max(high, std::fabs(v));
            for (double& v : x) { v /= high; sum += v * v; }
            for (double& v : x) v /= std::sqrt(sum);
        }
        return x;
    }
};

// Linear elements. The potential is integrated in each one, also when it jumps inside. Where it has no value there is a wall
Chain chain(const QuantumRequest& r, double from, double to, int parts, const std::function<double(double)>& more = {}) {
    const double h = (to - from) / parts, k = r.options.kinetic() / (h * h), wall = 1e5 * k;
    const auto values = [&](const double* x, double* out, int n) {
        double im[256];
        const double* in[] = {x};
        if (!r.potential) std::fill(out, out + n, 0.0);
        else if (!r.potential->run(in, n, out, r.potential->complex() ? im : nullptr)) for (int i = 0; i < n; i++) { const double* one[] = {x + i}; if (!r.potential->run(one, 1, out + i, r.potential->complex() ? im + i : nullptr)) out[i] = NAN; }
        for (int i = 0; i < n; i++) { const double v = out[i] + (more ? more(x[i]) : 0); out[i] = std::isfinite(v) ? std::clamp(v, -wall, wall) : wall; }
    };
    static const double G[4][2] = {{0.0694318442029737, 0.1739274225687269}, {0.3300094782075719, 0.3260725774312731}, {0.6699905217924281, 0.3260725774312731}, {0.9305681557970263, 0.1739274225687269}};
    std::vector<std::array<double, 3>> v(parts, {0, 0, 0});          // V by the squares and by the product of the two functions of the element
    const auto add = [&](int i, double t, double w, double value) { v[i][0] += w * value * (1 - t) * (1 - t); v[i][1] += w * value * t * (1 - t); v[i][2] += w * value * t * t; };
    std::vector<std::array<double, 4>> seen(parts);
    for (int g = 0; g < 4; g++) for (int i = 0; i < parts; i += 256) {
        double x[256], y[256];
        const int n = std::min(256, parts - i);
        for (int q = 0; q < n; q++) x[q] = from + h * (i + q + G[g][0]);
        values(x, y, n);
        for (int q = 0; q < n; q++) { seen[i + q][g] = y[q]; add(i + q, G[g][0], G[g][1], y[q]); }
    }
    if (r.potential && r.potential->jumps()) for (int i = 0; i < parts; i++) {
        // A jump between two of the places is much larger than the differences around it
        const double before = i ? std::fabs(seen[i][0] - seen[i - 1][3]) : 0;
        const auto [low, high] = std::minmax_element(seen[i].begin(), seen[i].end());
        const double around = std::max({std::fabs(i ? seen[i - 1][3] - seen[i - 1][0] : 0), std::fabs(i + 1 < parts ? seen[i + 1][3] - seen[i + 1][0] : 0), 1e-9 * k});
        double a = 0, b = 1, ya, yb;
        const double ends[2] = {from + h * (i + 1e-9), from + h * (i + 1 - 1e-9)};
        double y[2];
        if (*high - *low <= 4 * around && before <= 4 * around && !(i + 1 < parts && std::fabs(seen[i + 1][0] - seen[i][3]) > 4 * around)) continue;
        values(ends, y, 2);
        ya = y[0]; yb = y[1];
        if (std::fabs(ya - yb) <= 4 * around) continue;
        for (int n = 0; n < 40; n++) { const double t = 0.5 * (a + b), x = from + h * (i + t); double c; values(&x, &c, 1); if (std::fabs(c - ya) < std::fabs(c - yb)) { a = t; ya = c; } else { b = t; yb = c; } }
        v[i] = {0, 0, 0};
        for (const auto& [t, w] : G) for (const auto& [start, size] : {std::pair(0.0, a), {b, 1 - b}}) if (size > 1e-9) { const double at = start + size * t, x = from + h * (i + at); double c; values(&x, &c, 1); add(i, at, w * size, c); }
    }
    Chain c;
    c.large = 2 * k;
    for (int i = 1; i < parts; i++) { c.d.push_back(2 * k + v[i - 1][2] + v[i][0]); if (i + 1 < parts) c.e.push_back(-k + v[i][1]); c.large = std::max(c.large, std::fabs(c.d.back())); }
    return c;
}

void normalize(std::vector<double>& u, double step) {       // positive where it starts, and with the ends
    u.insert(u.begin(), 0); u.push_back(0);
    double high = 0;
    for (const double v : u) high = std::max(high, std::fabs(v));
    double sign = 1;
    for (const double v : u) if (std::fabs(v) > 0.05 * high) { sign = v < 0 ? -1 : 1; break; }
    for (double& v : u) v *= sign / std::sqrt(step);
}
void measure(QuantumPicture::State& s, double from, double step) {
    double a = 0, b = 0;
    for (size_t i = 0; i < s.values.size(); i++) { const double p = s.values[i] * s.values[i] * step, x = from + step * i; a += p * x; b += p * x * x; }
    s.mean = a; s.spread = std::sqrt(std::max(b - a * a, 0.0));
}

// The states of a chain. The error goes with the square of the step, so with two of them it is almost removed
std::vector<QuantumPicture::State> statesOf(const Chain& fine, const Chain* coarse, int first, int count, double from, double step) {
    std::vector<QuantumPicture::State> all(count);
    const std::vector<double> e = fine.levels(first, count), other = coarse ? coarse->levels(first, count) : e;
    // The ones with almost the same energy go one after the other
    std::vector<int> starts;
    for (int i = 0; i < count; i++) { if (!i || e[i] - e[i - 1] > 1e-9 * fine.large) starts.push_back(i); all[i].energy = e[i] + (e[i] - other[i]) / 3; }
    starts.push_back(count);
    parallelFor((int)starts.size() - 1, [&](int s) {
        std::vector<const std::vector<double>*> others;
        for (int i = starts[s]; i < starts[s + 1]; i++) { all[i].values = fine.function(e[i], first + i, others); others.push_back(&all[i].values); }
    });
    for (auto& s : all) { normalize(s.values, step); measure(s, from, step); }
    return all;
}

void solveLine(QuantumPicture& p) {
    const QuantumOptions& o = p.request.options;
    // A packet needs many points in each wave, and some states for each wave between the ends
    const double waves = o.packet ? (std::fabs(o.wave) + 2.5 / o.sigma) * (o.to - o.from) : 0;
    if (waves > 2300) { p.error = "This packet needs too many states. Use a lower speed, a larger width, or ends that are closer"; return; }
    const int parts = std::max(3000, (int)(waves / 0.24) * 2), count = o.count ? o.count : 8;
    p.from = o.from; p.step = (o.to - o.from) / parts; p.size = parts + 1;
    const Chain fine = chain(p.request, o.from, o.to, parts);
    if (!o.packet) {
        const Chain coarse = chain(p.request, o.from, o.to, parts / 2);
        p.states = statesOf(fine, &coarse, 0, count, p.from, p.step);
        return;
    }
    // A packet: as many states as it needs
    std::vector<Complex> start(p.size, 0);
    double sum = 0;
    for (int i = 1; i < parts; i++) { const double x = p.from + p.step * i, a = (x - o.x0) / (2 * o.sigma); start[i] = std::polar(std::exp(-a * a), o.wave * x); sum += std::norm(start[i]) * p.step; }
    if (!(sum > 0)) { p.error = "The packet has to start between the ends"; return; }
    for (Complex& v : start) v /= std::sqrt(sum);
    p.captured = 0;
    for (int first = 0; first < 1024 && p.captured < 0.99999; first += 64) {
        Background::spend(64.0 * parts * 60);
        auto some = statesOf(fine, nullptr, first, 64, p.from, p.step);
        for (auto& s : some) {
            Complex c(0);
            for (int i = 0; i < p.size; i++) c += s.values[i] * start[i] * p.step;
            p.captured += std::norm(c);
            p.parts.push_back(c);
            p.states.push_back(std::move(s));
        }
    }
    if (p.captured < 0.99) p.error = "The packet does not fit between the ends. Move them away from it";
}

void solvePlane(QuantumPicture& p) {
    const QuantumOptions& o = p.request.options;
    const int count = o.count ? o.count : 12;
    const auto solve = [&](int parts, std::vector<QuantumPicture::State>& states, bool keep) {
        const int n = parts - 1;
        const double h = (o.to - o.from) / parts, k = o.kinetic() / (h * h), wall = 1e5 * k;
        std::vector<double> v((size_t)n * n, 0);
        const auto& f = p.request.potential;
        if (f) parallelFor(n, [&](int j) {
            for (const double b : {-0.2886751345948129, 0.2886751345948129}) for (const double a : {-0.2886751345948129, 0.2886751345948129}) for (int i = 0; i < n; i += 256) {
                double x[256], y[256], re[256], im[256];
                const int m = std::min(256, n - i);
                for (int q = 0; q < m; q++) { x[q] = o.from + h * (i + q + 1 + a); y[q] = o.from + h * (j + 1 + b); }
                const double* in[] = {x, y};
                if (!f->run(in, m, re, f->complex() ? im : nullptr)) for (int q = 0; q < m; q++) { const double* one[] = {x + q, y + q}; if (!f->run(one, 1, re + q, f->complex() ? im + q : nullptr)) re[q] = NAN; }
                for (int q = 0; q < m; q++) v[(size_t)j * n + i + q] += 0.25 * (std::isfinite(re[q]) ? std::clamp(re[q], -wall, wall) : wall);
            }
        });
        const double lowest = *std::min_element(v.begin(), v.end());
        std::vector<Eigen::Triplet<double>> places;
        for (int j = 0; j < n; j++) for (int i = 0; i < n; i++) {
            const int a = j * n + i;
            places.emplace_back(a, a, 4 * k + v[a] - lowest);
            if (i) places.emplace_back(a, a - 1, -k);
            if (j) places.emplace_back(a, a - n, -k);
        }
        Eigen::SparseMatrix<double> matrix(n * n, n * n);
        matrix.setFromTriplets(places.begin(), places.end());
        Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>, Eigen::Lower> inverse(matrix);
        if (inverse.info() != Eigen::Success) { p.error = "This potential could not be solved"; return; }
        Background::spend(1e7);
        // Lanczos with blocks, because some states have the same energy. The inverse makes the lowest ones the largest
        const int block = 4, most = std::min(n * n, 4 * count + 60) / block * block;
        Eigen::MatrixXd q(n * n, most), w(n * n, most);
        Eigen::MatrixXd next(n * n, block);
        for (int c = 0; c < block; c++) for (int i = 0; i < n * n; i++) next(i, c) = std::sin(12.9898 * (i % n + 1) * (c + 1) + 78.233 * (i / n + 1) + c) + 0.5;
        for (int at = 0; at < most; at += block) {
            Background::spend(1e6);
            for (int twice = 0; twice < 2; twice++) if (at) next -= q.leftCols(at) * (q.leftCols(at).transpose() * next);
            const Eigen::HouseholderQR<Eigen::MatrixXd> qr(next);
            Eigen::MatrixXd thin = Eigen::MatrixXd::Identity(n * n, block);
            thin.applyOnTheLeft(qr.householderQ());
            if (at) thin -= q.leftCols(at) * (q.leftCols(at).transpose() * thin);
            q.middleCols(at, block) = thin;
            for (int c = 0; c < block; c++) w.col(at + c) = inverse.solve(q.col(at + c));
            next = w.middleCols(at, block);
        }
        Eigen::MatrixXd small = q.transpose() * w;
        small = (0.5 * (small + small.transpose())).eval();
        const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eigen(small);
        states.resize(count);
        for (int s = 0; s < count; s++) {
            auto& state = states[s];
            state.energy = 1 / eigen.eigenvalues()[most - 1 - s] + lowest;
            if (!keep) continue;
            const Eigen::VectorXd u = q * eigen.eigenvectors().col(most - 1 - s);
            state.values.assign((size_t)(parts + 1) * (parts + 1), 0);
            int top = 0;
            for (int i = 0; i < n * n; i++) if (std::fabs(u[i]) > std::fabs(u[top]) * 1.0001) top = i;
            const double scale = (u[top] < 0 ? -1 : 1) / (h * u.norm());
            for (int j = 0; j < n; j++) for (int i = 0; i < n; i++) state.values[(size_t)(j + 1) * (parts + 1) + i + 1] = u[j * n + i] * scale;
        }
        if (keep) {
            p.size = parts + 1; p.from = o.from; p.step = h;
            p.potential.assign((size_t)(parts + 1) * (parts + 1), NAN);
            for (int j = 0; j < n; j++) for (int i = 0; i < n; i++) p.potential[(size_t)(j + 1) * (parts + 1) + i + 1] = v[(size_t)j * n + i];
        }
    };
    std::vector<QuantumPicture::State> coarse;
    solve(60, coarse, false);
    if (!p.error.empty()) return;
    solve(120, p.states, true);
    if (p.error.empty()) for (int i = 0; i < count; i++) p.states[i].energy += (p.states[i].energy - coarse[i].energy) / 3;
}

void solveAtom(QuantumPicture& p) {
    const QuantumOptions& o = p.request.options;
    const int most = std::clamp(o.count ? o.count : 4, 1, 7);                // shells
    const double k = o.kinetic(), z = o.attraction() * o.protons, bohr = 2 * k / o.attraction() / std::max(o.protons, 1e-9);
    const double end = o.reach > 0 ? o.reach : bohr * (2.0 * most * most + 13 * most);
    const int parts = 6000;
    p.from = 0; p.step = end / parts; p.size = parts + 1;
    for (int l = 0; l < most; l++) {
        const auto more = [&](double r) { return k * l * (l + 1) / (r * r) - (p.request.potential ? 0 : z / r); };
        const Chain fine = chain(p.request, 0, end, parts, more), coarse = chain(p.request, 0, end, parts / 2, more);
        auto some = statesOf(fine, &coarse, 0, most - l, 0, p.step);
        for (int i = 0; i < (int)some.size(); i++) { some[i].l = l; some[i].n = l + 1 + i; p.states.push_back(std::move(some[i])); }
        Background::spend(1e6);
    }
    // The ones of the same shell are together when their energies are equal
    std::stable_sort(p.states.begin(), p.states.end(), [&](const auto& a, const auto& b) { return std::fabs(a.energy - b.energy) > 1e-5 * std::fabs(a.energy) ? a.energy < b.energy : a.n != b.n ? a.n < b.n : a.l < b.l; });
}
} // namespace

void solveQuantum(const QuantumRequest& request, const std::function<void(QuantumPicture)>& send) {
    QuantumPicture p;
    p.request = request;
    const QuantumOptions& o = request.options;
    if (!(o.to > o.from) && o.space != QuantumOptions::Atom) p.error = "The end has to be larger than the start";
    else if (o.space == QuantumOptions::Line) solveLine(p);
    else if (o.space == QuantumOptions::Plane && o.packet) solvePacket(p, send);
    else if (o.space == QuantumOptions::Plane) solvePlane(p);
    else solveAtom(p);
    send(std::move(p));
}

std::vector<Complex> QuantumPicture::packet(double time) const {
    std::vector<Complex> all(size, 0);
    const double hbar = request.options.action();
    const int blocks = 16;
    parallelFor(blocks, [&](int b) {
        const int first = size * b / blocks, end = size * (b + 1) / blocks;
        for (size_t s = 0; s < parts.size(); s++) {
            if (std::norm(parts[s]) < 1e-14) continue;
            const Complex c = parts[s] * std::polar(1.0, -states[s].energy * time / hbar);
            const double x = c.real(), y = c.imag();
            const double* u = states[s].values.data();
            double* out = reinterpret_cast<double*>(all.data());
            for (int i = first; i < end; i++) { out[2 * i] += x * u[i]; out[2 * i + 1] += y * u[i]; }
        }
    });
    return all;
}

double QuantumPicture::energy() const {
    double sum = 0, all = 0;
    for (size_t s = 0; s < parts.size(); s++) { sum += std::norm(parts[s]) * states[s].energy; all += std::norm(parts[s]); }
    return all > 0 ? sum / all : 0;
}

double harmonic(int l, int m, const glm::dvec3& way) {
    const int a = std::abs(m);
    if (a > l) return 0;
    // Associated Legendre, divided by sin^m, so there is no angle at the axis
    double before = 0, now = 1;
    for (int i = 1; i <= a; i++) now *= 2 * i - 1;
    for (int i = a + 1; i <= l; i++) { const double next = ((2 * i - 1) * way.z * now - (i + a - 1) * before) / (i - a); before = now; now = next; }
    double scale = (2 * l + 1) / (4 * PI);
    for (int i = l - a + 1; i <= l + a; i++) scale /= i;
    Complex turn = 1;
    for (int i = 0; i < a; i++) turn *= Complex(way.x, way.y);
    return std::sqrt(m ? 2 * scale : scale) * now * (m < 0 ? turn.imag() : turn.real());
}

std::string orbitalName(int n, int l, int m) {
    static const char* const p[] = {" y", " z", " x"}, * const d[] = {" xy", " yz", " z\xC2\xB2", " xz", " x\xC2\xB2-y\xC2\xB2"};
    std::string name = std::to_string(n) + (l < 7 ? std::string(1, "spdfghi"[l]) : "l=" + std::to_string(l));
    if (l == 1) name += p[m + 1]; else if (l == 2) name += d[m + 2]; else if (l > 2) name += " m=" + std::to_string(m);
    return name;
}

double orbital(const QuantumPicture& p, int state, int m, const glm::dvec3& place) {
    const auto& s = p.states[state];
    const double r = std::max(glm::length(place), 1e-6 * p.step), at = r / p.step;
    const int i = (int)at;
    if (i + 1 >= p.size) return 0;
    const double u = i < 1 ? s.values[1] / p.step : (s.values[i] + (at - i) * (s.values[i + 1] - s.values[i])) / r;      // u / r near the center is a constant
    return u * harmonic(s.l, m, place / r);
}
