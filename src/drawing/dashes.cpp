// Follows the lines of a graph to know their length, so the dashes are equal. See dashes.h
#include "drawing/dashes.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>

std::vector<Line> followCurve(const std::vector<float>& samples, double start, double spacing, double origin, double scale, bool vertical, glm::vec2 size) {
    std::vector<Line> lines(1);
    const double limit = 60, tall = vertical ? size.x : size.y;      // a little more than what is visible
    auto put = [&](double along, double across) {
        const glm::vec2 p = vertical ? glm::vec2(across, along) : glm::vec2(along, across);
        Line& l = lines.back();
        if (l.empty() || glm::length(l.back() - p) >= 1) l.push_back(p);
    };
    auto cut = [&] { if (!lines.back().empty()) lines.emplace_back(); };
    const int count = (int)samples.size() / 2;
    for (int i = 0; i + 1 < count; i++) {
        double a = start + i * spacing, b = a + spacing;
        double p = samples[2 * i] * scale + origin, q = samples[2 * i + 2] * scale + origin;
        if (samples[2 * i + 1] > 0.5f || !std::isfinite(p) || !std::isfinite(q) || std::max(p, q) < -limit || std::min(p, q) > tall + limit) { cut(); continue; }
        // Only the part near the screen
        const double low = -limit, high = tall + limit, first = p, last = q, from = a;
        auto place = [&](double v) { return from + spacing * (v - first) / (last - first); };
        if (p < low || p > high) { cut(); p = std::clamp(p, low, high); a = place(p); }
        const bool leaves = q < low || q > high;
        if (leaves) { q = std::clamp(q, low, high); b = place(q); }
        put(a, p); put(b, q);
        if (leaves) cut();
    }
    lines.erase(std::remove_if(lines.begin(), lines.end(), [](const Line& l) { return l.size() < 2; }), lines.end());
    return lines;
}

std::vector<Line> followEquation(const std::vector<float>& f, int w, int h, float cell) {
    // Every side of the grid that the line crosses has a point: 2 * (y * w + x), and one more for the vertical ones
    std::vector<int> index(2 * (size_t)w * h, -1);
    std::vector<glm::vec2> points;
    std::vector<glm::ivec2> links;
    const auto at = [&](int x, int y) { return f[(size_t)y * w + x]; };
    const auto side = [&](int x, int y, int dx, int dy) {
        int& i = index[2 * ((size_t)y * w + x) + dy];
        if (i != -1) return i;
        const float a = at(x, y), b = at(x + dx, y + dy);
        // At a pole the sign also changes, but the values grow when they are near it
        const auto beyond = [&](int k) { const int u = x + dx * k, v = y + dy * k; return u >= 0 && v >= 0 && u < w && v < h ? std::fabs(at(u, v)) : INFINITY; };
        if (beyond(-1) < std::fabs(a) && beyond(2) < std::fabs(b)) return i = -2;
        points.push_back(cell * (glm::vec2(x, y) + glm::vec2(dx, dy) * (a / (a - b))));
        links.push_back({-1, -1});
        return i = (int)points.size() - 1;
    };
    const auto join = [&](int a, int b) {
        if (a < 0 || b < 0) return;
        links[a][links[a].x < 0 ? 0 : 1] = b;
        links[b][links[b].x < 0 ? 0 : 1] = a;
    };
    // Almost all the grid has the same sign around it, so eight squares are discarded at once
    std::vector<unsigned char> sign((size_t)w * h + 8);
    for (size_t i = 0; i < (size_t)w * h; i++) sign[i] = f[i] - f[i] != 0 ? 2 : f[i] < 0;      // 2: infinite or undefined
    const auto eight = [&](size_t i) { std::uint64_t v; std::memcpy(&v, &sign[i], 8); return v; };
    for (int y = 0; y + 1 < h; y++) for (int x = 0; x + 1 < w; x++) {
        if (x + 8 < w) {
            const size_t i = (size_t)y * w + x;
            const std::uint64_t all = 0x0101010101010101ull * sign[i];
            if (eight(i) == all && eight(i + 1) == all && eight(i + w) == all && eight(i + w + 1) == all) { x += 7; continue; }
        }
        const unsigned char* s = &sign[(size_t)y * w + x];
        const int inside = s[0] | s[1] << 1 | s[w + 1] << 2 | s[w] << 3;
        if (inside == 0 || inside == 15 || ((s[0] | s[1] | s[w] | s[w + 1]) & 2)) continue;
        const auto bottom = [&] { return side(x, y, 1, 0); }; const auto right = [&] { return side(x + 1, y, 0, 1); };
        const auto top = [&] { return side(x, y + 1, 1, 0); }; const auto left = [&] { return side(x, y, 0, 1); };
        switch (inside) {
        case 1: case 14: join(left(), bottom()); break;
        case 2: case 13: join(bottom(), right()); break;
        case 4: case 11: join(right(), top()); break;
        case 8: case 7: join(top(), left()); break;
        case 3: case 12: join(left(), right()); break;
        case 6: case 9: join(bottom(), top()); break;
        default:                                         // two lines, and the middle says which ones
            if ((at(x, y) + at(x + 1, y) + at(x + 1, y + 1) + at(x, y + 1) < 0) == (inside == 5)) { join(bottom(), right()); join(top(), left()); }
            else { join(left(), bottom()); join(right(), top()); }
        }
    }
    std::vector<Line> lines;
    std::vector<bool> done(points.size());
    for (const bool open : {true, false}) for (int i = 0; i < (int)points.size(); i++) {
        if (done[i] || (open && links[i].x >= 0 && links[i].y >= 0)) continue;
        Line line;
        int before = -1, now = i;
        while (now >= 0 && !done[now]) {
            done[now] = true;
            line.push_back(points[now]);
            const int next = links[now].x != before ? links[now].x : links[now].y;
            before = now; now = next;
        }
        if (!open && now == i) line.push_back(points[i]);
        if (line.size() > 1) lines.push_back(std::move(line));
    }
    return lines;
}

std::vector<DashPiece> dashes(const std::vector<Line>& lines, float wanted, std::vector<DashAnchor>& anchors, glm::dvec2 corner, glm::dvec2 pixel, glm::vec2 size) {
    std::vector<DashPiece> pieces;
    std::vector<DashAnchor> now;
    // The anchors that are near each square of the screen, because a graph can have thousands of pieces
    const float square = 32;
    const int columns = (int)(size.x / square) + 5, rows = (int)(size.y / square) + 5;
    std::vector<std::vector<int>> near((size_t)columns * rows);
    const auto cell = [&](glm::vec2 p) { return glm::ivec2(glm::floor(p / square)) + 2; };
    const auto inside = [&](glm::ivec2 c) { return c.x >= 0 && c.y >= 0 && c.x < columns && c.y < rows; };
    std::vector<glm::vec2> places;
    for (const DashAnchor& a : anchors) {
        places.push_back(glm::vec2(glm::clamp((a.point - corner) / pixel, -1e6, 1e6)));
        const glm::ivec2 low = cell(places.back() - 5.0f), high = cell(places.back() + 5.0f);
        for (int y = low.y; y <= high.y; y++) for (int x = low.x; x <= high.x; x++) if (inside({x, y})) near[(size_t)y * columns + x].push_back((int)places.size() - 1);
    }
    std::vector<float> before;                           // length until each point, that never grows more than one period
    for (const Line& line : lines) {
        before.assign(line.size(), 0);
        double total = 0;
        for (size_t i = 1; i < line.size(); i++) total += glm::length(line[i] - line[i - 1]);
        const bool closed = line.size() > 3 && line.front() == line.back();
        const float period = closed ? (float)(total / std::max(std::round(total / wanted), 1.0)) : wanted;
        const auto turn = [&](float s) { s -= period * std::floor(s / period); return s < 0 || s >= period ? 0 : s; };
        for (size_t i = 1; i < line.size(); i++) before[i] = turn(before[i - 1] + glm::length(line[i] - line[i - 1]));
        // The nearest known place gives the phase. Without one, the dashes start in the middle of the screen
        float phase = 0, best = 4;                       // of the distance, in pixels
        size_t middle = 0;
        float distance = 1e30f;
        for (size_t i = 0; i < line.size(); i++) if (const float d = glm::dot(line[i] - size * 0.5f, line[i] - size * 0.5f); d < distance) { distance = d; middle = i; }
        phase = -before[middle];
        if (!anchors.empty()) for (size_t i = 1; i < line.size(); i++) {
            const glm::vec2 u = line[i] - line[i - 1];
            const auto check = [&](glm::ivec2 c) {
                if (inside(c)) for (const int k : near[(size_t)c.y * columns + c.x]) {
                    const glm::vec2 p = places[k];
                    const float t = std::clamp(glm::dot(p - line[i - 1], u) / std::max(glm::dot(u, u), 1e-12f), 0.0f, 1.0f), d = glm::length(line[i - 1] + t * u - p);
                    if (d < best) { best = d; phase = anchors[k].phase * period - before[i - 1] - t * glm::length(u); }
                }
            };
            // The pieces are short, but the steep parts of a curve can cross many squares
            const glm::ivec2 a = cell(line[i - 1]), b = cell(line[i]), low = glm::max(glm::min(a, b), glm::ivec2(0)), high = glm::min(glm::max(a, b), glm::ivec2(columns, rows) - 1);
            for (int y = low.y; y <= high.y; y++) for (int x = low.x; x <= high.x; x++) check({x, y});
        }
        if (now.size() < 4000) now.push_back({corner + glm::dvec2(line[middle]) * pixel, turn(before[middle] + phase) / period});
        for (size_t i = 1; i < line.size(); i++) pieces.push_back({line[i - 1], line[i], turn(before[i - 1] + phase), period});
    }
    anchors = now;
    return pieces;
}
