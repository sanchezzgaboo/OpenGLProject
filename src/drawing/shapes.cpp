// The points of the curves and the surfaces with parameters: more of them where they turn. See shapes.h
#include "drawing/shapes.h"

#include <algorithm>
#include <cmath>

static const double NONE = std::numeric_limits<double>::quiet_NaN();
static bool exists(const glm::dvec3& p) { return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z); }

bool Shape::follows() const {
    return std::any_of(parameters.begin(), parameters.end(), [](const Parameter& p) { return p.lowEdge != Parameter::Number || p.highEdge != Parameter::Number; });
}

std::vector<glm::dvec3> Shape::run(const double* const* values, size_t count, double from, double part) const {
    std::vector<glm::dvec3> points(count, glm::dvec3(0));
    std::vector<double> column(count);
    for (size_t k = 0; k < functions.size(); k++) {
        functions[k]->run(values, count, column.data(), from + part * k / functions.size(), part / functions.size());
        for (size_t i = 0; i < count; i++) points[i][(int)k] = column[i];
    }
    if (system != System::Cartesian) {
        const double unit = degrees ? 3.14159265358979323846 / 180 : 1;
        for (glm::dvec3& p : points) {
            if (system == System::Cylindrical) { p = {p.x * std::cos(p.y * unit), p.x * std::sin(p.y * unit), p.z}; continue; }
            const double around = (system == System::Spherical ? p.y : p.z) * unit, down = (system == System::Spherical ? p.z : p.y) * unit;
            p = {p.x * std::sin(down) * std::cos(around), p.x * std::sin(down) * std::sin(around), p.x * std::cos(down)};
        }
    }
    for (glm::dvec3& p : points) if (!exists(p)) p = glm::dvec3(NONE);
    return points;
}

// ---------------------------------------------------------------- Curves

std::vector<Path> followShape(const Shape& shape, const Sight& sight, bool sketch) {
    const auto run = [&](const std::vector<double>& t) { const double* values[] = {t.data()}; return shape.run(values, t.size()); };
    return followPoints(run, shape.parameters[0].from(sight.reach), shape.parameters[0].to(sight.reach), sight, sketch);
}

std::vector<Path> followPoints(const Pointer& calculate, double low, double high, const Sight& sight, bool sketch) {
    struct Sample { double t; glm::dvec3 p; bool open; };           // open: the piece after it can need more points
    const int first = sketch ? 200 : 1024, levels = sketch ? 0 : 24;
    const size_t most = 150000;
    std::vector<double> t(first + 1);
    for (int i = 0; i <= first; i++) t[i] = i == first ? high : low + (high - low) * i / first;
    std::vector<glm::dvec3> p = calculate(t);
    std::vector<Sample> samples;
    for (int i = 0; i <= first; i++) samples.push_back({t[i], p[i], true});

    const auto length = [&](const glm::dvec3& a, const glm::dvec3& b) { return glm::length((b - a) / sight.pixel); };
    const auto visible = [&](const glm::dvec3& a, const glm::dvec3& b) {
        for (int k = 0; k < 3; k++) if (std::max(a[k], b[k]) < sight.low[k] || std::min(a[k], b[k]) > sight.high[k]) return false;
        return true;
    };
    // The piece has to be cut in two parts
    const auto rough = [&](const Sample& a, const Sample& b) {
        const bool one = exists(a.p), other = exists(b.p);
        if (!one && !other) return false;
        if (one != other) { const glm::dvec3& q = one ? a.p : b.p; return visible(q, q); }     // the end of the curve is between them
        if (!visible(a.p, b.p)) return false;
        const double l = length(a.p, b.p);
        return l > 16 || (a.open && l > 1);
    };
    for (int level = 0; level < levels && samples.size() < most; level++) {
        t.clear();
        std::vector<size_t> places;
        for (size_t i = 0; i + 1 < samples.size() && samples.size() + t.size() < most; i++)
            if (rough(samples[i], samples[i + 1])) { places.push_back(i); t.push_back(0.5 * (samples[i].t + samples[i + 1].t)); }
        if (t.empty()) break;
        p = calculate(t);
        std::vector<Sample> next;
        next.reserve(samples.size() + t.size());
        for (size_t i = 0, k = 0; i < samples.size(); i++) {
            next.push_back(samples[i]);
            if (k >= places.size() || places[k] != i) continue;
            const glm::dvec3 a = samples[i].p / sight.pixel, b = samples[i + 1].p / sight.pixel, m = p[k] / sight.pixel, d = b - a;
            // How far the middle is from the straight line. It is four times less in the next level
            const double s = glm::dot(d, d) > 0 ? std::clamp(glm::dot(m - a, d) / glm::dot(d, d), 0.0, 1.0) : 0;
            const bool open = !(glm::length(m - a - s * d) < 0.15);
            next.back().open = open;
            next.push_back({t[k], p[k], open});
            k++;
        }
        samples.swap(next);
    }
    // After all the levels a jump is still long
    const double smallest = std::fabs(high - low) / first * std::pow(0.5, levels - 1);
    std::vector<Path> paths(1);
    for (size_t i = 0; i < samples.size(); i++) {
        const bool here = exists(samples[i].p);
        const bool jump = i > 0 && here && !paths.back().empty() && levels && std::fabs(samples[i].t - samples[i - 1].t) < smallest && length(samples[i - 1].p, samples[i].p) > 2;
        if ((!here || jump) && !paths.back().empty()) paths.emplace_back();
        if (here) paths.back().push_back(samples[i].p);
    }
    paths.erase(std::remove_if(paths.begin(), paths.end(), [](const Path& p) { return p.size() < 2; }), paths.end());
    return paths;
}

std::vector<Path> clipPaths(const std::vector<Path>& paths, glm::dvec3 low, glm::dvec3 high) {
    std::vector<Path> all;
    for (const Path& path : paths) {
        bool open = false;                       // the last piece ended inside
        for (size_t i = 1; i < path.size(); i++) {
            const glm::dvec3 &a = path[i - 1], &b = path[i], d = b - a;
            double from = 0, to = 1;
            for (int k = 0; k < 3; k++) {
                if (d[k] == 0) { if (a[k] < low[k] || a[k] > high[k]) from = 2; continue; }
                const double s = (low[k] - a[k]) / d[k], e = (high[k] - a[k]) / d[k];
                from = std::max(from, std::min(s, e));
                to = std::min(to, std::max(s, e));
            }
            if (from > to) { open = false; continue; }
            if (!open || from > 0) all.push_back({a + from * d});
            all.back().push_back(to < 1 ? a + to * d : b);
            open = to == 1;
        }
    }
    return all;
}

// ---------------------------------------------------------------- Surfaces

PatchMesh meshOf(const Shape& shape, const Sight& sight, int size, double from, double part) {
    const size_t count = (size_t)size * size;
    const Shape::Parameter *u = &shape.parameters[0], *v = &shape.parameters[1];
    const double low[] = {u->from(sight.reach), v->from(sight.reach)}, high[] = {u->to(sight.reach), v->to(sight.reach)};
    std::vector<double> values[2] = {std::vector<double>(count), std::vector<double>(count)};
    for (size_t i = 0; i < count; i++) {
        const int at[] = {(int)(i % size), (int)(i / size)};
        for (int k = 0; k < 2; k++) values[k][i] = at[k] == size - 1 ? high[k] : low[k] + (high[k] - low[k]) * at[k] / (size - 1);
    }
    const double* inputs[] = {values[0].data(), values[1].data()};
    std::vector<glm::dvec3> p = shape.run(inputs, count, from, part);

    // The places without a value that are beside the surface move to its edge
    std::vector<size_t> edge, inside;
    for (size_t i = 0; i < count; i++) {
        if (exists(p[i])) continue;
        const int x = (int)(i % size), y = (int)(i / size);
        static const int sides[][2] = {{1, 0}, {-1, 0}, {0, 1}, {0, -1}, {1, 1}, {-1, -1}, {1, -1}, {-1, 1}};
        for (const auto& s : sides) {
            const int a = x + s[0], b = y + s[1];
            if (a < 0 || b < 0 || a >= size || b >= size || !exists(p[(size_t)b * size + a])) continue;
            edge.push_back(i); inside.push_back((size_t)b * size + a);
            break;
        }
    }
    if (!edge.empty()) {
        const size_t n = edge.size();
        std::vector<double> good[2], bad[2], middle[2];
        std::vector<glm::dvec3> best(n);
        for (int k = 0; k < 2; k++) for (size_t i = 0; i < n; i++) { good[k].push_back(values[k][inside[i]]); bad[k].push_back(values[k][edge[i]]); }
        for (size_t i = 0; i < n; i++) best[i] = p[inside[i]];
        for (int step = 0; step < 16; step++) {
            for (int k = 0; k < 2; k++) { middle[k].resize(n); for (size_t i = 0; i < n; i++) middle[k][i] = 0.5 * (good[k][i] + bad[k][i]); }
            const double* places[] = {middle[0].data(), middle[1].data()};
            const std::vector<glm::dvec3> q = shape.run(places, n, from + part, 0);
            for (size_t i = 0; i < n; i++) {
                const bool here = exists(q[i]);
                for (int k = 0; k < 2; k++) (here ? good : bad)[k][i] = middle[k][i];
                if (here) best[i] = q[i];
            }
        }
        for (size_t i = 0; i < n; i++) { p[edge[i]] = best[i]; for (int k = 0; k < 2; k++) values[k][edge[i]] = good[k][i]; }
    }

    PatchMesh mesh;
    mesh.vertices.resize(count);
    // Lines at round values of the parameters
    double line[2];
    for (int k = 0; k < 2; k++) {
        line[k] = shape.parameters[k].line;
        if (line[k] > 0) continue;
        const double wanted = std::max(std::fabs(high[k] - low[k]), 1e-300) / 12, power = std::pow(10.0, std::floor(std::log10(wanted)));
        line[k] = (wanted <= power ? 1 : wanted <= 2 * power ? 2 : wanted <= 5 * power ? 5 : 10) * power;
    }
    const double farthest = 1e4 * std::max(sight.reach, glm::length(sight.high));
    for (size_t i = 0; i < count; i++) {
        if (!exists(p[i]) || glm::length(p[i]) > farthest) p[i] = glm::dvec3(NONE);
        mesh.vertices[i] = {glm::vec3(p[i]), glm::vec3(0), glm::vec2(values[0][i] / line[0], values[1][i] / line[1])};
    }
    // A cell much longer than the visible part joins the two sides of a jump
    const double longest = 0.5 * glm::length(sight.high - sight.low);
    std::vector<glm::dvec3> normals(count, glm::dvec3(0));
    const auto triangle = [&](size_t a, size_t b, size_t c) {
        if (!exists(p[a]) || !exists(p[b]) || !exists(p[c])) return;
        const glm::dvec3 ab = p[b] - p[a], ac = p[c] - p[a];
        if (glm::length(ab) > longest || glm::length(ac) > longest || glm::length(p[c] - p[b]) > longest) return;
        const glm::dvec3 n = glm::cross(ab, ac);
        for (const size_t i : {a, b, c}) { normals[i] += n; mesh.indices.push_back((unsigned int)i); }
    };
    for (int y = 0; y + 1 < size; y++) for (int x = 0; x + 1 < size; x++) {
        const size_t a = (size_t)y * size + x, b = a + 1, c = a + size, d = c + 1;
        // Each square is cut by its shortest diagonal
        if (exists(p[a]) && exists(p[d]) && !(glm::length(p[a] - p[d]) > glm::length(p[b] - p[c]))) { triangle(a, b, d); triangle(a, d, c); }
        else { triangle(a, b, c); triangle(b, d, c); }
    }
    // Where the surface closes, both sides have the same light. The points where a whole side meets too
    const double same = 1e-9 * glm::length(sight.high - sight.low);
    const auto join = [&](size_t a, size_t b) { if (exists(p[a]) && exists(p[b]) && glm::length(p[a] - p[b]) < same) { const glm::dvec3 n = normals[a] + (glm::dot(normals[a], normals[b]) < 0 ? -1.0 : 1.0) * normals[b]; normals[a] = normals[b] = n; } };
    for (int i = 0; i < size; i++) { join((size_t)i * size, (size_t)i * size + size - 1); join(i, (size_t)(size - 1) * size + i); }
    const auto meet = [&](size_t start, size_t step) {
        for (int i = 1; i < size; i++) if (!exists(p[start]) || !(glm::length(p[start + i * step] - p[start]) < same)) return;
        glm::dvec3 all(0);
        for (int i = 0; i < size; i++) { const glm::dvec3& n = normals[start + i * step]; all += (glm::dot(all, n) < 0 ? -1.0 : 1.0) * n; }
        for (int i = 0; i < size; i++) normals[start + i * step] = all;
    };
    meet(0, 1); meet((size_t)(size - 1) * size, 1); meet(0, size); meet(size - 1, size);
    for (size_t i = 0; i < count; i++) { const double l = glm::length(normals[i]); if (l > 0) mesh.vertices[i].normal = glm::vec3(normals[i] / l); }
    return mesh;
}

std::vector<Arrow> arrowsOf(const Shape& field, const Sight& sight, glm::dvec3 spacing) {
    const int size = (int)field.parts.size();
    std::vector<glm::dvec3> places;
    glm::ivec3 first(0), last(0);
    for (int k = 0; k < size; k++) { first[k] = (int)std::ceil(sight.low[k] / spacing[k] - 1e-9); last[k] = (int)std::floor(sight.high[k] / spacing[k] + 1e-9); }
    for (int c = first.z; c <= last.z; c++) for (int b = first.y; b <= last.y; b++) for (int a = first.x; a <= last.x; a++) places.push_back(glm::dvec3(a, b, c) * spacing);
    std::vector<double> inputs[3], results[3];
    const double* pointers[3];
    for (int k = 0; k < size; k++) {
        for (const glm::dvec3& p : places) inputs[k].push_back(p[k]);
        pointers[k] = inputs[k].data();
        results[k].resize(places.size());
    }
    for (int k = 0; k < size; k++) field.functions[k]->run(pointers, places.size(), results[k].data(), (double)k / size, 1.0 / size);
    std::vector<double> lengths, sorted;
    for (size_t i = 0; i < places.size(); i++) {
        double l = 0;
        for (int k = 0; k < size; k++) l = std::hypot(l, results[k][i]);
        lengths.push_back(l);
        if (std::isfinite(l) && l > 0) sorted.push_back(l);
    }
    std::vector<Arrow> out;
    if (sorted.empty()) return out;
    // A field can be thousands of times stronger near a charge, so the length grows slowly with the strength
    std::nth_element(sorted.begin(), sorted.begin() + sorted.size() / 2, sorted.end());
    const double middle = sorted[sorted.size() / 2];
    for (size_t i = 0; i < places.size(); i++) {
        if (!std::isfinite(lengths[i]) || !(lengths[i] > 0)) continue;
        const double s = lengths[i] / (lengths[i] + middle);
        glm::dvec3 direction(0);
        for (int k = 0; k < size; k++) direction[k] = results[k][i] / spacing[k];      // on the screen, also when the axes are different
        const double l = glm::length(direction);
        if (!(l > 0)) continue;
        direction = direction / l * spacing * (0.25 + 0.7 * s) * 0.5;
        out.push_back({places[i] - direction, places[i] + direction, (float)s});
    }
    return out;
}
