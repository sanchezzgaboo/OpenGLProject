// A packet that moves in a square, step by step: j hbar u_t = -K laplacian(u) + V u
//
// Each step is a product of three things that keep the probability exactly: the phase of V, and the formula of Pade of order 2, 2 along x and
// along y, which is a product of two simple ones.
// The second derivative is the compact one of fourth order, so only three points are together in each line. Where V is much larger than
// the energy there is a wall: u = 0.
#include "physics/quantum/quantum.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#if defined(__SSE2__) || defined(_M_X64)
#include <xmmintrin.h>
#endif

using Complex = std::complex<double>;
static const double PI = 3.14159265358979323846;

namespace {
// Far from the packet the numbers are so small that the processor needs 10 times more for each one. They become 0
struct NoTinyNumbers {
#if defined(__SSE2__) || defined(_M_X64)
    unsigned before = _mm_getcsr();
    NoTinyNumbers() { _mm_setcsr(before | 0x8040); }
    ~NoTinyNumbers() { _mm_setcsr(before); }
#endif
};
// (M + j t A)^-1 (M - j t A) along one direction. Both parts are a number and the same matrix, so only one system has to be solved
struct Sweep {
    Complex keep, add, beside;
    std::vector<double> cr, ci, ir, ii;          // of the elimination, at each point. 0 at the walls
    int n = 0;

    Sweep(int size, Complex ratio, const std::vector<char>& wall, bool rows) : n(size) {      // ratio: t K / h^2
        const Complex j(0, 1), diagonal = 10 / 12.0 + 2.0 * j * ratio;
        beside = 1 / 12.0 - j * ratio;
        keep = (1 / 12.0 + j * ratio) / beside;
        add = 10 / 12.0 - 2.0 * j * ratio - keep * diagonal;
        for (auto* v : {&cr, &ci, &ir, &ii}) v->assign((size_t)n * n, 0);
        for (int line = 0; line < n; line++) {
            Complex c = 0;
            for (int k = 0; k < n; k++) {
                const size_t at = rows ? (size_t)line * n + k : (size_t)k * n + line;
                if (wall[at]) { c = 0; continue; }
                const Complex inverse = 1.0 / (diagonal - beside * c);
                c = beside * inverse;
                cr[at] = c.real(); ci[at] = c.imag(); ir[at] = inverse.real(); ii[at] = inverse.imag();
            }
        }
    }
};
}

void solvePacket(QuantumPicture& p, const std::function<void(QuantumPicture)>& send) {
    const QuantumOptions& o = p.request.options;
    const double size = o.to - o.from, k = o.kinetic(), hbar = o.action();
    const double fast = std::hypot(o.wave, o.waveY), most = std::max(std::fabs(o.wave), std::fabs(o.waveY)) + 1.5 / o.sigma;
    // About 12 points for each wave
    const int parts = std::clamp((int)std::ceil(size * most / 0.5), 160, 420), n = parts - 1;
    const double h = size / parts;
    if (h * most > 1.05) { p.error = "This packet is too thin or too fast for this space. Use a smaller space, a larger width or a smaller k"; return; }
    if (o.x0 <= o.from || o.x0 >= o.to || o.y0 <= o.from || o.y0 >= o.to) { p.error = "The packet starts out of this space"; return; }

    // The potential: value of each square, with side x side places in it. Larger than top: a wall, when it is the most of the square
    const auto potential = [&](int inside, double top) {
        std::vector<double> v((size_t)n * n, 0);
        if (const auto& f = p.request.potential) parallelFor(n, [&](int j) {
            std::vector<int> free(n, 0);
            double* row = &v[(size_t)j * n];
            for (int b = 0; b < inside; b++) for (int a = 0; a < inside; a++) for (int i = 0; i < n; i += 256) {
                double x[256], y[256], re[256], im[256];
                const int m = std::min(256, n - i);
                for (int q = 0; q < m; q++) { x[q] = o.from + h * (i + q + 0.5 + (a + 0.5) / inside); y[q] = o.from + h * (j + 0.5 + (b + 0.5) / inside); }
                const double* in[] = {x, y};
                if (!f->run(in, m, re, f->complex() ? im : nullptr)) for (int q = 0; q < m; q++) { const double* one[] = {x + q, y + q}; if (!f->run(one, 1, re + q, f->complex() ? im + q : nullptr)) re[q] = NAN; }
                for (int q = 0; q < m; q++) if (re[q] < top) { row[i + q] += re[q]; free[i + q]++; }
            }
            for (int i = 0; i < n; i++) row[i] = 2 * free[i] >= inside * inside ? row[i] / free[i] : INFINITY;
        });
        return v;
    };
    std::vector<double> v = potential(1, INFINITY);
    std::vector<double> re((size_t)n * n), im(re.size());
    double sum = 0, mean = 0, lowest = INFINITY;                    // without the walls that the packet touches a little
    const double motion = k * (fast * fast + 0.5 / (o.sigma * o.sigma));
    for (int j = 0; j < n; j++) for (int i = 0; i < n; i++) {
        const size_t at = (size_t)j * n + i;
        const double x = o.from + h * (i + 1) - o.x0, y = o.from + h * (j + 1) - o.y0, w = std::exp(-(x * x + y * y) / (4 * o.sigma * o.sigma)), turn = o.wave * x + o.waveY * y;
        re[at] = w * std::cos(turn); im[at] = w * std::sin(turn);
        if (std::isfinite(v[at])) lowest = std::min(lowest, v[at]);
    }
    if (!std::isfinite(lowest)) { p.error = "The potential has no value in this space"; return; }
    // A very deep hole, such as the center of -1/r, would need too small steps
    const auto weight = [&](size_t at) { return re[at] * re[at] + im[at] * im[at]; };
    for (size_t at = 0; at < v.size(); at++) if (v[at] < lowest + 100 * motion) { sum += weight(at); mean += weight(at) * v[at]; }
    mean /= std::max(sum, 1e-300);
    lowest = std::max(lowest, mean - 60 * motion);
    const double energy = motion + mean, room = energy - std::min(lowest, mean), top = lowest + 20 * room;
    v = potential(8, top);
    std::vector<char> wall(v.size());
    double highest = 0, left = 0;
    for (size_t at = 0; at < v.size(); at++) {
        wall[at] = !(v[at] < top);
        v[at] = wall[at] ? top : std::max(v[at], lowest) - lowest;
        if (wall[at]) re[at] = im[at] = 0; else { highest = std::max(highest, v[at]); left += weight(at); }
    }
    p.captured = left * h * h / (2 * PI * o.sigma * o.sigma);
    if (p.captured < 0.98) { p.error = "The packet starts over a wall, or it does not fit. Move it, or give it a smaller width"; return; }
    for (double& x : re) x /= std::sqrt(left) * h;
    for (double& x : im) x /= std::sqrt(left) * h;

    const double speed = std::max(2 * k * fast / hbar, k / (o.sigma * hbar));
    const double total = o.span > 0 ? o.span : 0.8 * size / speed;
    const double longest = hbar * std::min(0.25 / room, highest > 0 ? 0.6 / highest : INFINITY);
    const int frames = 200;
    const double wanted = std::ceil(total / longest / frames) * frames;
    if (wanted * n * n > 4e9) { p.error = "This time is too long for the energy of the packet"; return; }
    const int steps = (int)wanted, every = steps / frames;
    const double dt = total / steps;
    std::vector<Sweep> along, across;
    for (const double sign : {1.0, -1.0}) { const Complex part = k * dt / (hbar * h * h) * Complex(0.25, sign * std::sqrt(3.0) / 12); along.emplace_back(n, part, wall, true); across.emplace_back(n, part, wall, false); }
    std::vector<double> c(v.size()), s(v.size());                   // the phase of a whole step
    for (size_t at = 0; at < v.size(); at++) { c[at] = std::cos(v[at] * dt / hbar); s[at] = -std::sin(v[at] * dt / hbar); }

    const int skip = (parts + 209) / 210, side = parts / skip + 1;
    p.size = parts + 1; p.from = o.from; p.step = h; p.side = side; p.apart = h * skip; p.total = total; p.mean = energy;
    p.cover.assign((size_t)side * side, 0);
    const double seen = std::max(highest, 1e-300);
    for (int j = 0; j < side; j++) for (int i = 0; i < side; i++) if (const int x = i * skip - 1, y = j * skip - 1; x >= 0 && y >= 0 && x < n && y < n) { const size_t at = (size_t)y * n + x; p.cover[(size_t)j * side + i] = wall[at] ? 1 : (float)(0.7 * std::sqrt(v[at] / seen) * std::min(1.0, std::sqrt(highest / room))); }
    const int column = std::clamp((int)std::lround((o.screen - o.from) / h) - 1, 0, n - 1);
    std::vector<double> marks(n, 0);
    const auto frame = [&](int step) {
        auto f = std::make_shared<QuantumPicture::Frame>();
        f->time = step * dt;
        f->values.assign((size_t)side * side, 0);
        double all = 0, x = 0, y = 0, right = 0, high = 0;
        for (int j = 0; j < n; j++) for (int i = 0; i < n; i++) {
            const size_t at = (size_t)j * n + i;
            const double w = weight(at), a = o.from + h * (i + 1);
            all += w; x += w * a; y += w * (o.from + h * (j + 1)); high = std::max(high, w);
            right += std::fabs(a) < 1e-9 * size ? w / 2 : a > 0 ? w : 0;
        }
        f->sum = all * h * h; f->x = x / all; f->y = y / all; f->right = right / all; f->high = std::sqrt(high);
        const Complex bottom = std::polar(1.0, -lowest * f->time / hbar);
        for (int j = 0; j < side; j++) for (int i = 0; i < side; i++) if (const int a = i * skip - 1, b = j * skip - 1; a >= 0 && b >= 0 && a < n && b < n) {
            const size_t at = (size_t)b * n + a;
            // The half of the phase of V that is left, and the one of the lowest value
            const Complex u(re[at], im[at]);
            f->values[(size_t)j * side + i] = std::complex<float>(v[at] > 0 && step ? u * bottom * std::polar(1.0, -0.5 * v[at] * dt / hbar) : u * bottom);
        }
        f->marks.assign(marks.begin(), marks.end());
        p.film.push_back(std::move(f));
    };
    frame(0);
    // The first half of the phase
    for (size_t at = 0; at < v.size(); at++) { const Complex u = Complex(re[at], im[at]) * std::polar(1.0, -0.5 * v[at] * dt / hbar); re[at] = u.real(); im[at] = u.imag(); }
    const int blocks = 8;
    std::vector<double> dr(v.size()), di(v.size());
    auto last = std::chrono::steady_clock::now();
    for (int step = 1; step <= steps; step++) {
        if (step % 8 == 0) { Background::spend(8.0 * n * n / 8); Background::progress((double)step / steps); }
        for (const Sweep& w : along) parallelFor(blocks, [&](int b) {
            const NoTinyNumbers fast;
            const double kr = w.keep.real(), ki = w.keep.imag(), ar = w.add.real(), ai = w.add.imag(), br = w.beside.real(), bi = w.beside.imag();
            for (int j = n * b / blocks; j < n * (b + 1) / blocks; j++) {
                const size_t row = (size_t)j * n;
                double *ur = &re[row], *ui = &im[row], *qr = &dr[row], *qi = &di[row];
                const double *cr = &w.cr[row], *ci = &w.ci[row], *ir = &w.ir[row], *ii = &w.ii[row];
                double r = 0, m = 0;
                for (int i = 0; i < n; i++) {
                    const double x = ur[i] - (br * r - bi * m), y = ui[i] - (br * m + bi * r);
                    r = x * ir[i] - y * ii[i]; m = x * ii[i] + y * ir[i];
                    qr[i] = r; qi[i] = m;
                }
                r = m = 0;
                for (int i = n - 1; i >= 0; i--) {
                    const double x = qr[i] - (cr[i] * r - ci[i] * m), y = qi[i] - (cr[i] * m + ci[i] * r);
                    r = x; m = y;
                    const double a = kr * ur[i] - ki * ui[i] + ar * r - ai * m, e = kr * ui[i] + ki * ur[i] + ar * m + ai * r;
                    ur[i] = a; ui[i] = e;
                }
            }
        });
        const bool now = step % every == 0;
        for (const Sweep& w : across) parallelFor(blocks, [&](int b) {
            const NoTinyNumbers fast;
            const double kr = w.keep.real(), ki = w.keep.imag(), ar = w.add.real(), ai = w.add.imag(), br = w.beside.real(), bi = w.beside.imag();
            const int first = n * b / blocks, end = n * (b + 1) / blocks;
            for (int j = 0; j < n; j++) {
                const size_t row = (size_t)j * n, before = j ? row - n : row;
                const double none = j ? 1 : 0;
                for (int i = first; i < end; i++) {
                    const double r = none * dr[before + i], m = none * di[before + i], x = re[row + i] - (br * r - bi * m), y = im[row + i] - (br * m + bi * r);
                    dr[row + i] = x * w.ir[row + i] - y * w.ii[row + i]; di[row + i] = x * w.ii[row + i] + y * w.ir[row + i];
                }
            }
            for (int j = n - 1; j >= 0; j--) {
                const size_t row = (size_t)j * n, after = j < n - 1 ? row + n : row;
                if (j < n - 1) for (int i = first; i < end; i++) {
                    const double r = dr[after + i], m = di[after + i], a = w.cr[row + i], e = w.ci[row + i];
                    dr[row + i] -= a * r - e * m; di[row + i] -= a * m + e * r;
                }
                for (int i = first; i < end; i++) {
                    const double a = kr * re[row + i] - ki * im[row + i] + ar * dr[row + i] - ai * di[row + i], e = kr * im[row + i] + ki * re[row + i] + ar * di[row + i] + ai * dr[row + i];
                    re[row + i] = a; im[row + i] = e;
                }
            }
        });
        for (int j = 0; j < n; j++) marks[j] += weight((size_t)j * n + column) * dt;
        if (now) {
            frame(step);
            if (const auto t = std::chrono::steady_clock::now(); step < steps && t - last > std::chrono::milliseconds(300)) { last = t; send(p); }      // the frames are shared
        }
        parallelFor(blocks, [&](int b) {
            for (size_t at = v.size() * b / blocks; at < v.size() * (b + 1) / blocks; at++) { const double r = re[at], m = im[at]; re[at] = r * c[at] - m * s[at]; im[at] = r * s[at] + m * c[at]; }
        });
    }
}
