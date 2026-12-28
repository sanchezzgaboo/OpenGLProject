// Divides the screen, or the space, and leaves out the pieces where an equation cannot be true. See regions.h
#include "drawing/regions.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>

// Values of F in every region. corner(i, k) is the lower corner of the region i in the axis k
template <class F>
static std::vector<Interval> evaluate(const Tape& tape, size_t count, double sideX, double sideY, F corner) {
    std::vector<Interval> results(count);
    static const int GROUP = 64;
    auto group = [&](int g) {
        Interval box[3][GROUP];
        const Interval* const inputs[3] = {box[0], box[1], box[2]};
        const size_t first = (size_t)g * GROUP;
        const int n = (int)std::min((size_t)GROUP, count - first);
        for (int k = 0; k < 3; k++)
            for (int i = 0; i < n; i++) { const double c = corner(first + i, k); box[k][i] = {c, c + (k == 0 ? sideX : sideY)}; }
        tape.run(inputs, n, &results[first]);
    };
    const int groups = (int)((count + GROUP - 1) / GROUP);
    // Waking up the other threads takes longer than a small work
    if (count * tape.size() < 20000) for (int g = 0; g < groups; g++) group(g);
    else parallelFor(groups, group);
    return results;
}

std::vector<Tile> findTiles(const Tape& tape, double x0, double y0, double pixelX, double pixelY, int width, int height, double margin, int inequality) {
    const int LARGE = 128, SMALL = 16;
    std::vector<Tile> tiles, now, next;
    for (int y = 0; y < height; y += LARGE)
        for (int x = 0; x < width; x += LARGE) now.push_back({(float)x, (float)y, (float)LARGE, 0});
    for (int size = LARGE; !now.empty(); size /= 2) {
        const std::vector<Interval> f = evaluate(tape, now.size(), (size + 2 * margin) * pixelX, (size + 2 * margin) * pixelY, [&](size_t i, int k) {
            return k == 0 ? x0 + (now[i].x - margin) * pixelX : k == 1 ? y0 + (now[i].y - margin) * pixelY : 0.0;
        });
        std::vector<signed char> sign(now.size());
        for (size_t i = 0; i < now.size(); i++) sign[i] = f[i].low > 0 ? 1 : f[i].high < 0 ? -1 : 0;
        // A long function gains less from small tiles than what they cost
        const size_t unknown = std::count(sign.begin(), sign.end(), 0);
        const bool last = size == SMALL || unknown * 4 * tape.size() > 40000 || (size <= 64 && unknown * 10 > now.size() * 7);
        next.clear();
        for (size_t i = 0; i < now.size(); i++) {
            Tile t = now[i];
            if (sign[i]) { if (sign[i] == inequality) { t.filled = 1; tiles.push_back(t); } continue; }
            if (last) { tiles.push_back(t); continue; }
            const float half = size * 0.5f;
            for (int k = 0; k < 4; k++) {
                const Tile part{t.x + (k & 1) * half, t.y + (k >> 1) * half, half, 0};
                if (part.x < width && part.y < height) next.push_back(part);
            }
        }
        std::swap(now, next);
        if (last) break;
    }
    return tiles;
}

std::vector<unsigned char> findCells(const Tape& tape, double range) {
    std::vector<unsigned char> cells((size_t)CELLS * CELLS * CELLS, 0);
    struct Cube { short x, y, z; };
    std::vector<Cube> now, next;
    int size = CELLS / 4;
    for (int z = 0; z < CELLS; z += size) for (int y = 0; y < CELLS; y += size) for (int x = 0; x < CELLS; x += size)
        now.push_back({(short)x, (short)y, (short)z});
    const double unit = 2 * range / CELLS, extra = 0.01 * unit;
    for (int level = CELLS == 64 ? 4 : 3; level >= 0 && !now.empty(); level--, size /= 2) {
        const std::vector<Interval> f = evaluate(tape, now.size(), size * unit + 2 * extra, size * unit + 2 * extra, [&](size_t i, int k) {
            return -range + (k == 0 ? now[i].x : k == 1 ? now[i].y : now[i].z) * unit - extra;
        });
        std::vector<char> empty(now.size());
        for (size_t i = 0; i < now.size(); i++) {
            const Cube& c = now[i];
            empty[i] = f[i].low > 0 || f[i].high < 0;
            if (empty[i])
                for (int z = c.z; z < c.z + size; z++) for (int y = c.y; y < c.y + size; y++)
                    std::memset(&cells[((size_t)z * CELLS + y) * CELLS + c.x], level + 1, size);
        }
        next.clear();
        const short half = (short)(size / 2);
        if (half) for (size_t i = 0; i < now.size(); i++) if (!empty[i])
            for (int k = 0; k < 8; k++)
                next.push_back({(short)(now[i].x + (k & 1) * half), (short)(now[i].y + (k >> 1 & 1) * half), (short)(now[i].z + (k >> 2) * half)});
        std::swap(now, next);
    }
    return cells;
}

using Calculation = std::function<void(const std::vector<double>&, std::vector<double>&)>;
// most: when more pairs than these can have a jump, the curve is only noise and they are not searched
static std::vector<float> sampleCurve(const Calculation& calculate, bool jumps, size_t most, double center, double step, int count, double origin, double pixel) {
    std::vector<double> t(count + 1), v;
    for (int i = 0; i <= count; i++) t[i] = center + (i - 0.5 * count) * step;
    calculate(t, v);

    std::vector<float> out(2 * (size_t)count);
    struct Pair { int at; double a, b, fa, fb, first; };
    std::vector<Pair> pairs;                                       // they can have a jump between them
    for (int i = 0; i < count; i++) {
        out[2 * i] = (float)(v[i] - origin);
        const double change = std::fabs(v[i + 1] - v[i]);
        if (!std::isfinite(change)) out[2 * i + 1] = 1;
        else if (jumps && change >= 4 * pixel) pairs.push_back({i, t[i], t[i + 1], v[i], v[i + 1], change});
    }
    if (pairs.size() > most) pairs.clear();
    for (int k = 0; k < 10 && !pairs.empty(); k++) {
        t.resize(pairs.size());
        for (size_t i = 0; i < pairs.size(); i++) t[i] = 0.5 * (pairs[i].a + pairs[i].b);
        calculate(t, v);
        size_t kept = 0;
        for (size_t i = 0; i < pairs.size(); i++) {
            Pair p = pairs[i];
            if (!std::isfinite(v[i])) { out[2 * p.at + 1] = 1; continue; }
            if (std::fabs(v[i] - p.fa) > std::fabs(p.fb - v[i])) { p.b = t[i]; p.fb = v[i]; }
            else { p.a = t[i]; p.fa = v[i]; }
            const double left = std::fabs(p.fb - p.fa);
            if (left < 0.2 * p.first) continue;                    // it is continuous
            if (k == 9 && left > 0.4 * p.first) out[2 * p.at + 1] = 1;
            pairs[kept++] = p;
        }
        pairs.resize(kept);
    }
    return out;
}

std::vector<float> sampleCurve(const Tape& tape, double center, double step, int count, double origin, double pixel) {
    const int BLOCK = Tape::BLOCK;
    return sampleCurve([&](const std::vector<double>& t, std::vector<double>& v) {
        v.resize(t.size());
        auto block = [&](int g) {
            const size_t first = (size_t)g * BLOCK;
            const int n = (int)std::min((size_t)BLOCK, t.size() - first);
            const double* input = &t[first];
            if (tape.run(&input, n, &v[first], nullptr)) return;
            for (int i = 0; i < n; i++) {                          // some of them are outside the domain
                input = &t[first + i];
                if (!tape.run(&input, 1, &v[first + i], nullptr)) v[first + i] = std::numeric_limits<double>::quiet_NaN();
            }
        };
        const int blocks = (int)((t.size() + BLOCK - 1) / BLOCK);
        if (t.size() * tape.size() < 20000) for (int g = 0; g < blocks; g++) block(g);
        else parallelFor(blocks, block);
    }, tape.jumps(), count, center, step, count, origin, pixel);
}

std::vector<float> sampleCurve(const LongFunction& f, double center, double step, int count, double origin, double pixel, double from, double part) {
    bool first = true;                                             // the search of the jumps is much shorter
    return sampleCurve([&](const std::vector<double>& t, std::vector<double>& v) {
        v.resize(t.size());
        const double* input = t.data();
        f.run(&input, t.size(), v.data(), first ? from : from + part, first ? part : 0);
        first = false;
    }, true, count / 10, center, step, count, origin, pixel);
}
