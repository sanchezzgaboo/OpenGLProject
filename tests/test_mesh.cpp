// The triangles of any shape: areas, angles, and borders that touch.
// cmake --build build --target tests_mesh
#include "physics/fem/mesh.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>

using glm::dvec2;
static const double PI = 3.14159265358979323846;
static int passed = 0, total = 0;
static void check(const std::string& name, bool good) { total++; if (good) passed++; else std::printf("FAILED: %s\n", name.c_str()); }
static void check(const std::string& name, double value, double expected, double tolerance) {
    total++;
    if (std::fabs(value - expected) <= tolerance) passed++;
    else std::printf("FAILED: %s\n   %.12g, expected %.12g, error %.2g\n", name.c_str(), value, expected, std::fabs(value - expected));
}
template <class F> MeshRegion region(std::initializer_list<F> sides) {
    MeshRegion r;
    for (const F& f : sides) r.sides.push_back([f](const double* x, const double* y, int n, double* out) { for (int i = 0; i < n; i++) out[i] = f(x[i], y[i]); });
    return r;
}
using Side = std::function<double(double, double)>;
static MeshRegion box(double a, double b, double c, double d) {
    return region<Side>({[=](double x, double) { return std::max(a - x, x - b); }, [=](double, double y) { return std::max(c - y, y - d); }});
}
static MeshRegion disk(double x0, double y0, double r) { return region<Side>({[=](double x, double y) { return (x - x0) * (x - x0) + (y - y0) * (y - y0) - r * r; }}); }

// Area with the curved sides
static double area(const Mesh& m, int region) {
    double sum = 0;
    for (const auto& t : m.triangles) if (t.region == region) {
        const auto& p = m.points;
        double a = 0;
        for (int i = 0; i < 3; i++) {
            const dvec2 u = p[t.v[(i + 1) % 3]], v = p[t.v[(i + 2) % 3]], q = p[t.v[3 + i]];
            // Integral of x dy - y dx along a parabola through the three points
            const auto c = [](dvec2 f, dvec2 g) { return f.x * g.y - f.y * g.x; };
            a += (2 * c(u, q) + 2 * c(q, v) - 0.5 * c(u, v)) * 2 / 3;
        }
        sum += a / 2;
    }
    return sum;
}
static double smallestAngle(const Mesh& m, double* mean = nullptr) {
    double least = 180, all = 0;
    for (const auto& t : m.triangles) {
        double one = 180;
        for (int i = 0; i < 3; i++) {
            const dvec2 a = m.points[t.v[(i + 1) % 3]] - m.points[t.v[i]], b = m.points[t.v[(i + 2) % 3]] - m.points[t.v[i]];
            one = std::min(one, std::atan2(a.x * b.y - a.y * b.x, glm::dot(a, b)) * 180 / PI);
        }
        least = std::min(least, one); all += one;
    }
    if (mean) *mean = all / m.triangles.size();
    return least;
}
static bool joined(const Mesh& m) {              // each side has one or two triangles, and the ones with one are the rim or the axis
    std::map<std::pair<int, int>, int> count;
    for (const auto& t : m.triangles) for (int i = 0; i < 3; i++) { const int a = t.v[(i + 1) % 3], b = t.v[(i + 2) % 3]; count[{std::min(a, b), std::max(a, b)}]++; }
    size_t single = 0;
    for (const auto& [k, n] : count) { if (n > 2) return false; single += n == 1; }
    return single == m.rim.size() + (m.axis.empty() ? 0 : (m.axis.size() - 1) / 2);
}

static void run(const std::string& name, const std::vector<MeshRegion>& regions, const std::vector<double>& areas, double tolerance = 1e-6, bool half = false, double angle = 20) {
    MeshRequest r;
    r.regions = regions; r.half = half;
    const auto start = std::chrono::steady_clock::now();
    Mesher mesher(r);
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    const Mesh& m = mesher.mesh();
    double mean = 0;
    const double least = m.triangles.empty() ? 0 : smallestAngle(m, &mean);
    std::printf("%-34s %6zu triangles %5.0f ms, angles from %.1f, mean %.1f\n", name.c_str(), m.triangles.size(), seconds * 1000, least, mean);
    check(name + ": " + mesher.error(), mesher.error().empty());
    check(name + " joined", joined(m));
    check(name + " angles", least > angle);
    for (size_t i = 0; i < areas.size(); i++) check(name + " area " + std::to_string(i), area(m, (int)i), areas[i], tolerance * areas[i]);
    double all = 0;
    for (int i = -1; i < (int)regions.size(); i++) all += area(m, i);
    check(name + " space", all, (half ? 0.5 : 1) * PI * m.radius * m.radius, 1e-5 * PI * m.radius * m.radius);
    std::vector<char> some(m.triangles.size());
    for (size_t i = 0; i < some.size(); i++) some[i] = i % 3 == 0;
    const size_t before = some.size();
    mesher.refine(some);
    check(name + " refined", mesher.mesh().triangles.size() > 1.2 * before && joined(mesher.mesh()));
    for (size_t i = 0; i < areas.size(); i++) check(name + " refined area " + std::to_string(i), area(mesher.mesh(), (int)i), areas[i], tolerance * areas[i]);
}

int main() {
    run("disk", {disk(0, 0, 1)}, {PI}, 1e-5);
    run("small and far disk", {disk(3.3, -7.1, 0.01), disk(0, 0, 1)}, {PI * 1e-4, PI}, 1e-5);
    run("box", {box(-1, 1, -2, 2)}, {8});
    run("boxes that touch", {box(-1, 1, -1, 1), box(1, 2, -0.5, 0.5), box(1, 1.5, 0.5, 1)}, {4, 1, 0.25});
    run("one over another", {disk(0, 0, 2), box(-1, 1, -1, 1)}, {4 * PI - 4, 4}, 1e-5);
    run("core with a gap of 1/500", {box(-3, 3, -3, 3), box(-2, 2, -2, 2), box(2, 3, -0.006, 0.006)}, {36 - 16 - 0.012, 16, 0.012}, 1e-5);
    run("ring", {disk(0, 0, 1), disk(0, 0, 0.98)}, {PI * (1 - 0.9604), PI * 0.9604}, 1e-4);
    run("triangle", {region<Side>({[](double, double y) { return -y; }, [](double x, double y) { return y - 2 * x; }, [](double x, double y) { return y + x - 3; }})}, {3});
    run("wedge of 10 degrees", {region<Side>({[](double, double y) { return -y; }, [](double x, double y) { return y - std::tan(PI / 18) * x; }, [](double x, double) { return x - 1; }})}, {std::tan(PI / 18) / 2}, 2e-4, false, 5);
    run("two disks that touch", {disk(-1, 0, 1), disk(1, 0, 1)}, {PI, PI}, 1e-3, false, 0.01);
    run("around the axis", {disk(0, 0, 1), box(0, 0.5, 2, 3), box(1.5, 2, -1, 1)}, {PI / 2, 0.5, 1}, 1e-5, true);
    run("turned box", {region<Side>({[](double x, double y) { return std::fabs(x * 0.8 + y * 0.6) - 1; }, [](double x, double y) { return std::fabs(-x * 0.6 + y * 0.8) - 0.3; }})}, {1.2});
    run("one formula with corners", {region<Side>({[](double x, double y) { return std::max(std::fabs(x), std::fabs(y)) - 1; }})}, {4});
    run("heart", {region<Side>({[](double x, double y) { const double a = x * x + y * y - 1; return a * a * a - x * x * y * y * y; }})}, {3.66197}, 3e-3, false, 0.01);
    std::vector<MeshRegion> many;
    std::vector<double> areas;
    for (int i = 0; i < 8; i++) for (int j = 0; j < 5; j++) { many.push_back(disk(i * 0.21, j * 0.21, 0.1)); areas.push_back(PI * 0.01); }
    run("40 wires", many, areas, 1e-5);
    std::printf("%d of %d checks passed\n", passed, total);
    return passed == total ? 0 : 1;
}
