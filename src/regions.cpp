#include "regions.h"

#include <algorithm>
#include <cstring>

// Values of F in every region. corner(i, k) is the lower corner of the region i in the axis k
template <class F>
static std::vector<Interval> evaluate(const Tape& tape, size_t count, double side, F corner) {
    std::vector<Interval> results(count);
    static const int GROUP = 64;
    auto group = [&](int g) {
        Interval box[3][GROUP];
        const Interval* const inputs[3] = {box[0], box[1], box[2]};
        const size_t first = (size_t)g * GROUP;
        const int n = (int)std::min((size_t)GROUP, count - first);
        for (int k = 0; k < 3; k++)
            for (int i = 0; i < n; i++) { const double c = corner(first + i, k); box[k][i] = {c, c + side}; }
        tape.run(inputs, n, &results[first]);
    };
    const int groups = (int)((count + GROUP - 1) / GROUP);
    // Waking up the other threads takes longer than a small work
    if (count * tape.size() < 20000) for (int g = 0; g < groups; g++) group(g);
    else parallelFor(groups, group);
    return results;
}

std::vector<Tile> findTiles(const Tape& tape, double x0, double y0, double pixel, int width, int height, double margin, int inequality) {
    const int LARGE = 128, SMALL = 16;
    std::vector<Tile> tiles, now, next;
    for (int y = 0; y < height; y += LARGE)
        for (int x = 0; x < width; x += LARGE) now.push_back({(float)x, (float)y, (float)LARGE, 0});
    for (int size = LARGE; !now.empty(); size /= 2) {
        const std::vector<Interval> f = evaluate(tape, now.size(), (size + 2 * margin) * pixel, [&](size_t i, int k) {
            return k == 0 ? x0 + (now[i].x - margin) * pixel : k == 1 ? y0 + (now[i].y - margin) * pixel : 0.0;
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
        const std::vector<Interval> f = evaluate(tape, now.size(), size * unit + 2 * extra, [&](size_t i, int k) {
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
