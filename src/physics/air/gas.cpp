// The steps of the gas: what goes through each face, its walls, its temperature and its smoke. See gas.h and docs/GAS.md
#include "physics/air/gas.h"
#include "base/background.h"
#include "physics/air/gas_heat.h"
#include "physics/air/gas_kernel.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstring>

using glm::dvec3;
using glm::vec2;
using glm::vec3;

extern const GasKernels gasBasic;
#ifdef HAVE_AVX2_KERNELS
extern const GasKernels gasAvx2;
#endif
bool processorHasAvx2();                         // in tape.cpp

const GasKernels& gasKernels() {
#ifdef HAVE_AVX2_KERNELS
    static const bool fast = processorHasAvx2();
    if (fast) return gasAvx2;
#endif
    return gasBasic;
}

static const double GAMMA = 1.4, AIR = 287.05;
static const float STILL = 1 / 1.4f;

double GasProblem::realSound() const { return std::sqrt(GAMMA * AIR * kelvin); }
double GasProblem::density() const { return pressure / (AIR * kelvin); }
double GasProblem::airConduction() const { return density() * viscosity * GAMMA / (GAMMA - 1) * AIR / 0.71; }

// Units inside: the side of a brick, the speed of sound that is used, and the density of the air outside. So its pressure is 1/gamma. What is
// kept is the difference with it, because single precision has only seven digits
struct GasSolver::Work {
    GasProblem p;
    GasStatus s;
    const GasKernels& kernels = gasKernels();
    int c[3], size[3], pad[3];                   // size: with three bricks more at each side
    ptrdiff_t stride[3];
    size_t all = 0;
    bool flat = false;
    double sound = 0, second = 0, viscosity = 0; // second: the unit of time
    std::vector<float> u[GAS_VALUES], before[GAS_VALUES], w[GAS_VALUES], air;
    // The bricks of the solids next to the air have the values that make the surface stop it
    // skin: with "heats", the brick of the surface in the list of the solids
    struct Mirror { int brick, from; short body; int across, skin; };
    struct Curved { int brick; int from[8]; float part[8], turn; short body; vec3 normal; int skin; };     // turn: of the velocity
    std::vector<Mirror> mirrors;
    std::vector<Curved> curves;
    std::vector<int> still;
    // Faces near corners and thin walls, whose six bricks are chosen one by one
    struct Special { int left; int from[6]; short wall[6]; int skin[6]; };
    struct Touch { int left; short body; float sign; int skin, special; bool border, tight; };       // special: its place in that list, or -1. border: there is no air, the space ends there. tight: the surface is this face
    std::vector<Special> special[3];
    std::vector<Touch> touches[3];
    std::vector<int> specialRow[3], touchRow[3]; // where the ones of each row start
    std::vector<float> outside[3][2];            // velocity through each open side, without its fast changes
    std::vector<vec3> enters[3][2];              // smoke
    std::vector<dvec3> pushed;                   // of each body, by the time
    double pushedFor = 0, firstMass = 0;
    float moves = 0.5f;                          // of the energy of the speed, that does not count with a slower sound. See GasRow
    float stays = 1;                             // part of the heat that is seen as pressure and not as air that expands, see GasRow::slow
    // The temperature of the solids. It is calculated once for each 8 steps of the air
    std::unique_ptr<GasSolids> solids;
    std::vector<float> skins;                    // of each solid brick, as pressure by density
    std::vector<float> felt[3];                  // heat that went through each touch in this step
    // A surface that is not along the bricks lets a little air go through some of its faces and come back through the other ones. What does not come back
    // would be air and heat from nothing, so it is given back
    std::vector<vec2> through[3];                // air and energy through each touch in this step
    std::vector<int> faced;                      // touches of each body
    double joules = 0, waiting = 0;              // of one unit of that heat. waiting: seconds since the last time
    // With a slower sound, the pressure of the wind compresses the air too much, and that part has no weight. But it is not the pressure of a closed room that
    // becomes warm, that is the same in all of it
    std::vector<std::vector<int>> rooms;
    std::vector<float> inner;                    // that pressure, of each brick. Empty when there are no closed rooms

    ptrdiff_t at(int i, int j, int k) const { return i + pad[0] + stride[1] * (j + pad[1]) + stride[2] * (k + pad[2]); }
    int row(int j, int k) const { return j + (c[1] + 1) * k; }
    double warmth(short b) const { return p.bodies[b].kelvin / p.kelvin / GAMMA; }        // pressure by density
    // The one of the surface that is next to a brick of the air, or NAN when no heat goes through it. The temperature changes along a line in the last half
    // of the solid and in the air: there it falls much more, because it conducts less
    float surface(short b, int skin, ptrdiff_t from) const {
        if (!solids) return (float)warmth(b);
        const float s = skins[skin];
        return s + solids->share[skin] * ((w[4][from] + STILL) / w[0][from] - s);
    }
    // The density of a brick of a solid, so that between it and the air there is this temperature. turn: its distance to the surface by the one of the air
    static float behind(float press, float t, float wanted, float turn) { return press / std::clamp(wanted + turn * (wanted - t), 0.2f * wanted, 4 * wanted); }

    explicit Work(const GasProblem& given) : p(given) {
        flat = p.c[2] == 1;
        for (int d = 0; d < 3; d++) { c[d] = p.c[d]; pad[d] = d == 2 && flat ? 0 : 3; size[d] = c[d] + 2 * pad[d]; }
        stride[0] = 1; stride[1] = (size[0] + 15) / 8 * 8; stride[2] = stride[1] * size[1];
        all = (size_t)stride[2] * size[2] + 16;
        sound = p.sound > 0 ? p.sound : p.realSound();
        if (p.sound > 0) { moves = 0; stays = (float)(1 / GAMMA); sound *= std::sqrt(GAMMA); }      // the square of the one that is seen is pressure by density
        second = p.step / sound;
        viscosity = p.viscosity / (sound * p.step);
        for (int k = 0; k < GAS_VALUES; k++) if (!(flat && k == 3)) { u[k].assign(all, 0); before[k].assign(all, 0); w[k].assign(all, 0); }
        air.assign(all, 0);
        std::fill(u[0].begin(), u[0].end(), 1.0f);
        std::fill(w[0].begin(), w[0].end(), 1.0f);
        s.force.resize(p.bodies.size()); pushed.assign(p.bodies.size(), dvec3(0));
        if (p.heats && !p.bodies.empty() && std::any_of(p.body.begin(), p.body.end(), [](short b) { return b >= 0; })) {
            solids = std::make_unique<GasSolids>(p);
            joules = GAMMA * p.pressure * p.step * p.step * (flat ? 1 : p.step);
            skins.resize(solids->kelvin.size());
            showSkins();
        }
        start();
        walls();
        findRooms();
        for (int d = 0; d < (flat ? 2 : 3); d++) for (const int up : {0, 1}) if (p.side[d][up] == GasProblem::Open) {
            const int a = d == 0 ? 1 : 0, b = d == 2 ? 1 : 2;
            outside[d][up].assign((size_t)c[a] * c[b], (float)(p.wind[d] / sound));
            enters[d][up].assign((size_t)c[a] * c[b], vec3(0));
            if (p.smoke) for (int n = 0; n < c[b]; n++) for (int m = 0; m < c[a]; m++) {
                dvec3 x; x[d] = up ? c[d] : 0; x[a] = m + 0.5; x[b] = n + 0.5;
                enters[d][up][m + (size_t)c[a] * n] = p.smoke(x * p.step);
            }
        }
        firstMass = mass();
        faced.assign(p.bodies.size(), 0);
        for (const auto& list : touches) for (const Touch& t : list) if (!t.border && !t.tight) faced[t.body]++;
    }
    void giveBack() {
        // With shocks the air that enters at the front would come out where there is almost none
        const double much = std::clamp((0.7 - s.mach) / 0.3, 0.0, 1.0);
        std::vector<glm::dvec2> lost(p.bodies.size(), glm::dvec2(0));
        for (int d = 0; d < 3; d++) for (size_t e = 0; e < through[d].size(); e++) {
            const Touch& t = touches[d][e];
            if (!t.border && !t.tight) lost[t.body] += (double)t.sign * glm::dvec2(through[d][e].x, through[d][e].y - (solids ? t.sign * stays * felt[d][e] : 0));
            through[d][e] = vec2(0);
        }
        for (size_t b = 0; b < lost.size(); b++) if (faced[b]) lost[b] *= much / faced[b];
        for (int d = 0; d < 3; d++) for (const Touch& t : touches[d]) if (!t.border && !t.tight && lost[t.body] != glm::dvec2(0)) {
            const ptrdiff_t q = t.sign > 0 ? t.left : t.left + stride[d];
            const float more = std::max(1 + (float)lost[t.body].x / u[0][q], 0.5f);
            for (int k = 0; k < GAS_VALUES; k++) if (k != 4 && !u[k].empty()) u[k][q] *= more;
            u[4][q] += (float)lost[t.body].y;
        }
    }
    void showSkins() { for (size_t i = 0; i < skins.size(); i++) skins[i] = (float)(solids->kelvin[i] / p.kelvin / GAMMA); }
    // The air that no open side can reach
    void findRooms() {
        if (!(p.sound > 0) || p.body.empty()) return;
        const long long along[] = {1, c[0], (long long)c[0] * c[1]};
        std::vector<char> seen(p.bricks(), 0);
        for (size_t first = 0; first < seen.size(); first++) if (!seen[first] && p.body[first] < 0) {
            std::vector<int> all = {(int)first};
            seen[first] = 1;
            bool open = false;
            for (size_t n = 0; n < all.size(); n++) {
                const int x[] = {all[n] % c[0], all[n] / c[0] % c[1], (int)(all[n] / along[2])};
                for (int d = 0; d < (flat ? 2 : 3); d++) for (const int up : {0, 1}) {
                    long long o = all[n] + (up ? along[d] : -along[d]);
                    if (up ? x[d] + 1 >= c[d] : x[d] == 0) {
                        open = open || p.side[d][up] == GasProblem::Open;
                        if (p.side[d][up] != GasProblem::Loop) continue;
                        o += (up ? -c[d] : c[d]) * along[d];
                    }
                    if (!seen[o] && p.body[o] < 0) { seen[o] = 1; all.push_back((int)o); }
                }
            }
            if (open) continue;
            for (int& n : all) n = (int)at(n % c[0], n / c[0] % c[1], (int)(n / along[2]));
            rooms.push_back(std::move(all));
        }
        if (!rooms.empty()) inner.assign(this->all, 0);
    }
    void lookRooms() {
        for (const auto& r : rooms) {
            double sum = 0;
            for (const int q : r) sum += w[4][q];
            for (const int q : r) inner[q] = (float)(sum / r.size());
        }
    }
    double mass() const {
        double sum = 0;
        for (int k = 0; k < c[2]; k++) for (int j = 0; j < c[1]; j++) { double part = 0; const ptrdiff_t q = at(0, j, k); for (int i = 0; i < c[0]; i++) part += u[0][q + i] * air[q + i]; sum += part; }
        return sum;
    }
    void set(ptrdiff_t q, double d, dvec3 v, double pressure) {      // pressure: more than the one outside
        u[0][q] = (float)d; u[1][q] = (float)(d * v.x); u[2][q] = (float)(d * v.y); if (!flat) u[3][q] = (float)(d * v.z);
        u[4][q] = (float)(pressure / (GAMMA - 1) + moves * d * (v.x * v.x + v.y * v.y + (flat ? 0 : v.z * v.z)));
    }
    void start() {
        const dvec3 wind = p.wind / sound;
        parallelFor(c[2] * c[1], [&](int r) {
            const int j = r % c[1], k = r / c[1];
            for (int i = 0; i < c[0]; i++) {
                const size_t n = i + (size_t)c[0] * (j + (size_t)c[1] * k);
                const ptrdiff_t q = at(i, j, k);
                air[q] = p.body.empty() || p.body[n] < 0 ? 1.0f : 0.0f;
                if (air[q] == 0) continue;
                dvec3 v = wind;
                if (p.noise > 0) {
                    // Random, but always the same
                    const auto random = [&](unsigned a) { unsigned h = (unsigned)n * 2654435761u + a * 40503u; h ^= h >> 15; h *= 2246822519u; h ^= h >> 13; h *= 3266489917u; h ^= h >> 16; return h / 4294967295.0 - 0.5; };
                    v += 2 * p.noise * glm::length(wind) * dvec3(random(1), random(2), flat ? 0 : random(3));
                }
                if (p.sway > 0) if (const double much = glm::length(wind); much > 0) {
                    // Only along the wind it changes, so nothing is compressed
                    const dvec3 along = wind / much, room3 = dvec3(c[0], c[1], flat ? 0 : c[2]);
                    const double part1 = glm::dot(dvec3(i, j, k) + 0.5, along) / glm::dot(room3, glm::abs(along));
                    v += p.sway * much * std::sin(4 * 3.14159265358979 * part1) * glm::normalize(std::fabs(along.y) > 0.9 ? dvec3(1, 0, 0) - along * along.x : dvec3(0, 1, 0) - along * along.y);
                }
                if (p.begins) {
                    double d = p.density(), b = p.pressure; dvec3 x = v * sound;
                    p.begins((dvec3(i, j, k) + 0.5) * p.step, d, x, b);
                    d /= p.density(); b = (b / p.pressure - 1) / GAMMA;
                    set(q, d, x / sound, b);
                } else set(q, 1, v, 0);
                // The lines of smoke already cross all the space
                if (p.smoke) { const vec3 s = p.smoke((dvec3(i, j, k) + 0.5) * p.step); for (int m = 0; m < 3; m++) u[5 + m][q] = u[0][q] * s[m]; }
            }
        });
        for (const auto& o : p.sources) source(o, true);
        findAround();
    }
    void source(const GasProblem::Source& o, bool first) {
        if (o.once && !first) return;
        const bool real = std::isfinite(o.stops);
        dvec3 push(0);
        if (real && !first) {
            // As the data of its maker: more pressure than in the air that is still in front of it. And what it gives to the speed of the air is also its work
            dvec3 way(0);
            for (int k = 0; k < 3; k++) if (std::isfinite(o.speed[k])) way[k] = o.speed[k];
            const double full = glm::length(way);
            if (full > 0) {
                way /= full;
                double sum = 0, least = 1e300, most = -1e300;
                for (const int n : o.bricks) { const dvec3 x(n % c[0], n / c[0] % c[1], n / c[0] / c[1]); const ptrdiff_t q = at((int)x.x, (int)x.y, (int)x.z); least = std::min(least, glm::dot(x, way)); most = std::max(most, glm::dot(x, way)); sum += air[q] * (u[1][q] * way.x + u[2][q] * way.y + (flat ? 0 : u[3][q] * way.z)) / u[0][q]; }
                const double speed = sum / o.bricks.size() * sound, gives = o.stops * (1 - speed / full) + 0.5 * p.density() * speed * std::fabs(speed);
                push = way * (gives / (p.density() * sound * sound) / (most - least + 1) * s.last / second);
            }
        }
        for (const int n : o.bricks) {
            const ptrdiff_t q = at(n % c[0], n / c[0] % c[1], n / c[0] / c[1]);
            if (air[q] == 0) continue;
            const float d = u[0][q];
            dvec3 v(u[1][q] / d, u[2][q] / d, flat ? 0 : u[3][q] / d);
            double b = (GAMMA - 1) * (u[4][q] - moves * d * glm::dot(v, v)), heavy = d;
            if (real) v += push / (double)d;
            else for (int k = 0; k < (flat ? 2 : 3); k++) if (std::isfinite(o.speed[k])) v[k] = o.speed[k] / sound;
            if (std::isfinite(o.pressure)) { b = (o.pressure / p.pressure - 1) / GAMMA; heavy = o.pressure / p.pressure; }
            if (std::isfinite(o.kelvin)) heavy = (b * GAMMA + 1) / (o.kelvin / p.kelvin);
            if (!first && o.watts != 0) b += stays * (GAMMA - 1) * o.watts * s.last / ((GAMMA * p.pressure * p.step * p.step * (flat ? 1 : p.step)) * o.bricks.size());
            for (int k = 0; k < 3; k++) u[5 + k][q] = (float)(std::isfinite(o.smoke[k]) ? o.smoke[k] * heavy : u[5 + k][q] / d * heavy);
            set(q, heavy, v, b);
        }
    }

    // What a source changes at once leaves waves of two bricks around it, that slow air does not stop. There, and only there, they are smoothed:
    // a wave of two bricks loses 8 % in each step, and one of eight bricks 0.2 %
    std::vector<int> around;
    void findAround() {
        const int dims = flat ? 2 : 3, wide = 12;
        std::vector<char> in(p.bricks(), 0);
        for (const auto& o : p.sources) if (!o.once) for (const int n : o.bricks) in[n] = 1;
        for (int d = 0; d < dims; d++) {         // wider along each direction
            const long long s = d == 0 ? 1 : d == 1 ? c[0] : (long long)c[0] * c[1];
            for (int up : {-1, 1}) {
                std::vector<int> left(p.bricks(), 0);
                const auto visit = [&](long long n) {
                    const int x = (int)(n / s % c[d]), y = x - up;
                    if (in[n] == 1) left[n] = wide + 1;
                    else if (y >= 0 && y < c[d] && left[n - up * s] > 1) left[n] = left[n - up * s] - 1;
                };
                if (up > 0) for (long long n = 0; n < (long long)p.bricks(); n++) visit(n); else for (long long n = (long long)p.bricks() - 1; n >= 0; n--) visit(n);
                for (size_t n = 0; n < in.size(); n++) if (left[n] > 0 && !in[n]) in[n] = 2;
            }
            for (char& v : in) if (v) v = 1;
        }
        around.clear();
        for (size_t n = 0; n < in.size(); n++) if (in[n]) {
            const int i = (int)(n % c[0]), j = (int)(n / c[0] % c[1]), k = (int)(n / c[0] / c[1]);
            const ptrdiff_t q = at(i, j, k);
            const int x[] = {i, j, k};
            bool fine = true;
            for (int d = 0; d < dims && fine; d++) for (int m = -2; m <= 2 && fine; m++) fine = x[d] + m >= 0 && x[d] + m < c[d] && air[q + m * stride[d]] != 0;
            if (fine) around.push_back((int)q);
        }
    }
    void smooth() {
        if (around.empty()) return;
        const int dims = flat ? 2 : 3;
        std::vector<float> less(around.size());
        for (int v = 1; v <= 4; v++) if (!u[v].empty()) {
            const float* f = u[v].data();
            for (size_t n = 0; n < around.size(); n++) {
                const ptrdiff_t q = around[n];
                float sum = 0;
                for (int d = 0; d < dims; d++) { const ptrdiff_t s = stride[d]; sum += f[q - 2 * s] + f[q + 2 * s] - 4 * (f[q - s] + f[q + s]) + 6 * f[q]; }
                less[n] = 0.005f * sum;
            }
            for (size_t n = 0; n < around.size(); n++) {
                const ptrdiff_t q = around[n];
                if (v == 4 && moves == 0) {
                    // With a slower sound another pressure in the same air would be another temperature. So there is also more or less air
                    const float more = 1 - less[n] / (u[4][q] + (float)(1 / (GAMMA * (GAMMA - 1))));
                    for (int k = 0; k < GAS_VALUES; k++) if (k != 4 && !u[k].empty()) u[k][q] *= more;
                }
                u[v][q] -= less[n];
            }
        }
    }

    // Which bricks give their values to the ones of the solids, and which faces need special care
    void walls() {
        if (p.body.empty() || std::all_of(p.body.begin(), p.body.end(), [](short b) { return b < 0; })) { for (int d = 0; d < 3; d++) { specialRow[d].assign((size_t)(c[1] + 1) * (c[2] + 1) + 1, 0); touchRow[d] = specialRow[d]; } return; }
        const int dims = flat ? 2 : 3;
        const auto inside = [&](int i, int j, int k) { return i >= 0 && j >= 0 && k >= 0 && i < c[0] && j < c[1] && k < c[2]; };
        // A side that is a loop has the bricks of the other one behind it
        const auto brickOf = [&](const int* x) -> long long {
            int y[3];
            for (int d = 0; d < 3; d++) { y[d] = x[d]; if (p.side[d][0] == GasProblem::Loop && d < dims) y[d] = (y[d] % c[d] + c[d]) % c[d]; }
            return inside(y[0], y[1], y[2]) ? y[0] + (long long)c[0] * (y[1] + (long long)c[1] * y[2]) : -1;
        };
        const auto bodyOf = [&](const int* x) -> short { const long long n = brickOf(x); return n < 0 ? -1 : p.body[n]; };
        // Solid bricks near the air. side: 0 is not a mirror, or the direction of the air: 1 + 2 axis + up. deep: bricks
        const auto skinOf = [&](const int* x) { const long long n = solids ? brickOf(x) : -1; return n < 0 ? -1 : solids->slot[n]; };
        struct Near { signed char way = 0, deep = 0; vec3 normal{0}; };
        std::vector<Near> near(p.bricks());
        for (const auto& l : p.slopes) { near[l.brick].way = 7; near[l.brick].normal = l.normal; }
        std::vector<char> sloped(p.bricks(), 0);
        for (const auto& l : p.slopes) sloped[l.brick] = 1;
        const auto spot = [&](size_t n, int* x) { x[0] = (int)(n % c[0]); x[1] = (int)(n / c[0] % c[1]); x[2] = (int)(n / c[0] / c[1]); };
        for (const auto& l : p.slopes) {
            int x[3]; spot(l.brick, x);
            // The place at the other side of the surface, but not so near that its own neighbors are solid
            const float away = std::max(l.deep, 1.3f);
            const vec3 place = vec3(x[0], x[1], x[2]) + (l.deep + away) * l.normal;
            Curved v{(int)at(x[0], x[1], x[2]), {}, {}, -std::min(l.deep / away, 1.0f), p.body[l.brick], l.normal, -1};
            if (solids) {
                // The brick of the solid that is under that place of the surface
                v.skin = solids->slot[l.brick];
                for (float under = 0.3f; under < l.deep; under += 0.3f) {
                    const vec3 s = vec3(x[0], x[1], x[2]) + (l.deep - under) * l.normal;
                    const int y[] = {(int)std::lround(s.x), (int)std::lround(s.y), (int)std::lround(s.z)};
                    if (const int i = skinOf(y); i >= 0) { v.skin = i; break; }
                }
            }
            float sum = 0;
            int found = 0, first[3];
            for (int d = 0; d < 3; d++) first[d] = (int)std::floor(place[d]);
            for (int m = 0; m < (flat ? 4 : 8); m++) {
                int y[] = {first[0] + (m & 1), first[1] + (m >> 1 & 1), flat ? 0 : first[2] + (m >> 2)};
                float part = 1;
                for (int d = 0; d < dims; d++) part *= std::max(0.0f, 1 - std::fabs(place[d] - y[d]));
                bool far = false;
                for (int d = 0; d < dims; d++) far = far || y[d] < -3 || y[d] >= c[d] + 3;
                if (far || part < 1e-4f || bodyOf(y) >= 0) continue;
                v.from[found] = (int)at(y[0], y[1], y[2]); v.part[found++] = part; sum += part;
            }
            if (sum < 0.05f) { near[l.brick].way = 0; sloped[l.brick] = 0; continue; }
            for (int m = 0; m < 8; m++) { if (m >= found) { v.from[m] = v.from[0]; v.part[m] = 0; } v.part[m] /= sum; }
            curves.push_back(v);
        }
        for (size_t n = 0; n < p.bricks(); n++) if (p.body[n] >= 0 && !sloped[n]) {
            int x[3]; spot(n, x);
            int best = 4, way = 0;
            for (int d = 0; d < dims; d++) for (const int up : {0, 1}) for (int m = 1; m < best; m++) {
                int y[] = {x[0], x[1], x[2]};
                y[d] += up ? m : -m;
                if (!inside(y[0], y[1], y[2])) break;
                if (bodyOf(y) < 0) { best = m; way = 1 + 2 * d + up; break; }
            }
            if (!way) { still.push_back((int)at(x[0], x[1], x[2])); continue; }
            const int d = (way - 1) / 2, up = (way - 1) % 2;
            int y[] = {x[0], x[1], x[2]}, last[] = {0, 0, 0};
            y[d] += up ? best : -best;
            for (int m = 0; m < best; m++) { if (bodyOf(y) >= 0 || y[d] < -3 || y[d] >= c[d] + 3) break; std::copy(y, y + 3, last); y[d] += up ? 1 : -1; }
            near[n].way = (signed char)way; near[n].deep = (signed char)best;
            int top[] = {x[0], x[1], x[2]};
            top[d] += (up ? 1 : -1) * (best - 1);
            mirrors.push_back({(int)at(x[0], x[1], x[2]), (int)at(last[0], last[1], last[2]), p.body[n], d, skinOf(top)});
        }
        for (int d = 0; d < dims; d++) {
            specialRow[d].assign((size_t)(c[1] + 1) * (c[2] + 1) + 1, 0); touchRow[d] = specialRow[d];
            const int most[] = {c[0] + (d == 0), c[1] + (d == 1), c[2] + (d == 2)};
            for (int k = 0; k <= c[2]; k++) for (int j = 0; j <= c[1]; j++) {
                specialRow[d][row(j, k)] = (int)special[d].size(); touchRow[d][row(j, k)] = (int)touches[d].size();
                if (j >= most[1] || k >= most[2]) continue;
                for (int i = 0; i < most[0]; i++) {
                    int x[6][3];
                    short own[6];
                    bool solid = false;
                    for (int m = 0; m < 6; m++) { x[m][0] = i; x[m][1] = j; x[m][2] = k; x[m][d] += m - 3; own[m] = bodyOf(x[m]); solid = solid || own[m] >= 0; }
                    if (!solid || (own[2] >= 0 && own[3] >= 0)) continue;
                    const int left = (int)at(x[2][0], x[2][1], x[2][2]);
                    for (const int m : {2, 3}) if (own[m] >= 0) touches[d].push_back({left, own[m], m == 2 ? -1.0f : 1.0f, skinOf(x[m]), -1, brickOf(x[5 - m]) < 0, near[brickOf(x[m])].way != 7});
                    Special f;
                    f.left = left;
                    bool needs = false;
                    for (int m = 0; m < 6; m++) { f.from[m] = (int)at(x[m][0], x[m][1], x[m][2]); f.wall[m] = -1; f.skin[m] = -1; }
                    // From the air to each side, until there is a wall
                    for (const int way : {-1, 1}) {
                        const int first = way < 0 ? own[2] < 0 ? 2 : 3 : own[3] < 0 ? 3 : 2;
                        int wall = -1;
                        for (int m = first + way; m >= 0 && m < 6; m += way) {
                            if (wall < 0 && own[m] >= 0) wall = m;
                            if (wall < 0) continue;
                            int from = wall - way;                 // at the same distance of the face, or the last one before another wall
                            for (int g = (m - wall) * way; g > 0 && from - way >= 0 && from - way < 6 && own[from - way] < 0; g--) from -= way;
                            f.from[m] = (int)at(x[from][0], x[from][1], x[from][2]); f.wall[m] = own[wall]; f.skin[m] = skinOf(x[wall]);
                            const Near none, &v = own[m] < 0 ? none : near[brickOf(x[m])];
                            const bool fine = own[m] >= 0 && (v.way == 7 ? v.normal[d] * way < 0.3f : v.way && (v.way - 1) / 2 == d && ((v.way - 1) % 2 ? 1 : -1) == -way && v.deep == (m - wall) * way + 1);
                            needs = needs || !fine;
                        }
                    }
                    if (needs) { if (own[2] >= 0 || own[3] >= 0) { touches[d].back().special = (int)special[d].size(); touches[d].back().tight = true; } special[d].push_back(f); }
                }
            }
            specialRow[d].back() = (int)special[d].size(); touchRow[d].back() = (int)touches[d].size();
            through[d].assign(touches[d].size(), vec2(0));
            if (solids) felt[d].assign(touches[d].size(), 0);
        }
    }

    // The bricks out of the grid, and the ones of the solids
    void borders() {
        const int dims = flat ? 2 : 3;
        for (int d = 0; d < dims; d++) for (const int up : {0, 1}) {
            const int a = d == 0 ? 1 : 0, b = d == 2 ? 1 : 2;
            // The ones that are already done along the other directions are also copied, for the corners
            const int before0 = a < d ? pad[a] : 0, before1 = b < d ? pad[b] : 0;
            const ptrdiff_t in = up ? -stride[d] : stride[d];
            const auto kind = p.side[d][up];
            const float way = up ? 1.0f : -1.0f;
            const float wind[] = {(float)(p.wind.x / sound), (float)(p.wind.y / sound), (float)(p.wind.z / sound)};
            parallelFor(c[b] + 2 * before1, [&](int line) { for (int n = line - before1, m = -before0; m < c[a] + before0; m++) {
                int x[3]; x[d] = up ? c[d] - 1 : 0; x[a] = m; x[b] = n;
                const ptrdiff_t q = at(x[0], x[1], x[2]);
                if (kind == GasProblem::Loop) { for (int g = 1; g <= 3; g++) for (auto& v : w) if (!v.empty()) v[q - g * in] = v[q + (c[d] - g) * in]; continue; }
                if (kind != GasProblem::Open) {
                    for (int g = 1; g <= 3; g++) for (int k = 0; k < GAS_VALUES; k++) if (!w[k].empty()) w[k][q - g * in] = (k == 1 + d || (kind == GasProblem::Wall && k >= 1 && k <= 3) ? -1 : 1) * w[k][q + (g - 1) * in];
                    continue;
                }
                // Outside, the air has its own pressure. The speed is the one that leaves, without its fast changes: so the sound goes away and does
                // not come back, and what moves slowly can pass
                const size_t f = std::clamp(m, 0, c[a] - 1) + (size_t)c[a] * std::clamp(n, 0, c[b] - 1);
                const float through = outside[d][up][f];
                const bool leaves = way * through > 0;
                for (int g = 1; g <= 3; g++) {
                    const ptrdiff_t o = q - g * in;
                    w[4][o] = 0;
                    for (int k = 0; k < dims; k++) w[1 + k][o] = k == d ? through : leaves ? w[1 + k][q] : wind[k];
                    if (leaves) { w[0][o] = std::max(w[0][q] / (w[4][q] * (float)GAMMA + 1), 0.02f); for (int k = 5; k < GAS_VALUES; k++) w[k][o] = w[k][q]; }
                    else { w[0][o] = 1; for (int k = 0; k < 3; k++) w[5 + k][o] = enters[d][up][f][k]; }
                }
            } });
        }
        const auto warm = [&](int q, short body, int skin, int from, float turn) {
            const float wanted = surface(body, skin, from);
            if (std::isfinite(wanted)) w[0][q] = behind(w[4][q] + STILL, (w[4][q] + STILL) / w[0][q], wanted, turn);
        };
        for (const int q : still) { w[0][q] = 1; w[1][q] = w[2][q] = w[4][q] = 0; if (!flat) w[3][q] = 0; }
        for (const Mirror& m : mirrors) {
            for (int k = 0; k < GAS_VALUES; k++) if (!w[k].empty()) w[k][m.brick] = (k == 1 + m.across || (k >= 1 && k <= 3 && !p.bodies[m.body].slips) ? -1 : 1) * w[k][m.from];
            warm(m.brick, m.body, m.skin, m.from, 1);
        }
        for (const Curved& m : curves) {
            float v[GAS_VALUES] = {};
            for (int k = 0; k < GAS_VALUES; k++) if (!w[k].empty()) for (int e = 0; e < (flat ? 4 : 8); e++) v[k] += m.part[e] * w[k][m.from[e]];
            const float out = v[1] * m.normal.x + v[2] * m.normal.y + v[3] * m.normal.z;
            // The speed falls to zero at the surface as a line. But that is not true when the air hits it faster than about a third of the sound:
            // then a shock would stay in the last brick and the air would go through the wall. So there it is all reflected
            const float hits = std::clamp(-4 * out / std::sqrt((float)GAMMA * std::max(v[4] + STILL, 1e-6f) / std::max(v[0], 1e-6f)) - 1, 0.0f, 1.0f);
            const float turn = m.turn - hits * (1 + m.turn);
            for (int k = 1; k <= 3; k++) v[k] = p.bodies[m.body].slips ? v[k] - (1 - turn) * out * m.normal[k - 1] : turn * v[k];
            for (int k = 0; k < GAS_VALUES; k++) if (!w[k].empty()) w[k][m.brick] = v[k];
            warm(m.brick, m.body, m.skin, m.from[0], -m.turn);
        }
    }
    // The open sides follow the air that goes through them, but more slowly than the sound
    void sides(double dt) {
        const float part = (float)std::min(1.0, dt / (0.5 * std::max(c[0], c[1])));
        for (int d = 0; d < (flat ? 2 : 3); d++) for (const int up : {0, 1}) if (p.side[d][up] == GasProblem::Open) {
            const int a = d == 0 ? 1 : 0, b = d == 2 ? 1 : 2;
            for (int n = 0; n < c[b]; n++) for (int m = 0; m < c[a]; m++) {
                int x[3]; x[d] = up ? c[d] - 1 : 0; x[a] = m; x[b] = n;
                float& v = outside[d][up][m + (size_t)c[a] * n];
                // Where the wind enters it is always the same one
                if ((up ? -1 : 1) * p.wind[d] > 0) continue;
                v += part * (std::clamp(w[1 + d][at(x[0], x[1], x[2])], -3.0f, 3.0f) - v);
            }
        }
    }

    GasLimits limits() {
        const int rows = size[1] * size[2];
        std::vector<GasLimits> each((rows + 15) / 16, GasLimits{0, 0, 1e9f, 1e9f, 0});
        parallelFor((int)each.size(), [&](int b) {
            for (int r = b * 16; r < std::min(rows, (b + 1) * 16); r++) {
                float *a[GAS_VALUES], *o[GAS_VALUES];
                for (int k = 0; k < GAS_VALUES; k++) { a[k] = u[k].empty() ? nullptr : &u[k][r * stride[1]]; o[k] = w[k].empty() ? nullptr : &w[k][r * stride[1]]; }
                kernels.values(a, o, &air[r * stride[1]], size[0], flat, moves == 0, each[b]);
            }
        });
        GasLimits out{0, 0, 1e9f, 1e9f, 0};
        for (const GasLimits& l : each) { out.speed = std::max(out.speed, l.speed); out.mach = std::max(out.mach, l.mach); out.thin = std::min(out.thin, l.thin); out.weak = std::min(out.weak, l.weak); out.bad += l.bad; }
        return out;
    }

    // The flux through a row of faces. The first one is before the brick 0 of the row
    // part: of this flux in the whole step, or 0 when another thread counts the heat of these faces
    void faces(int d, int j, int k, float* const* f, std::vector<dvec3>* push, float part) {
        int x[] = {0, j, k};
        x[d]--;
        const ptrdiff_t q = at(x[0], x[1], x[2]);
        GasRow r;
        for (int n = 0; n < GAS_VALUES; n++) { r.w[n] = w[n].empty() ? nullptr : &w[n][q]; r.f[n] = f[n]; }
        r.normal = d; r.flat = flat; r.slow = moves == 0; r.viscosity = (float)viscosity; r.count = c[0] + (d == 0);
        const int side = (d + 1) % (flat ? 2 : 3), other = flat ? side : (d + 2) % 3;
        r.along = stride[d]; r.side = stride[side]; r.other = stride[other];
        kernels.fluxes(r);
        const int line = row(j, k);
        // The special ones, eight at a time: six bricks along the face, and the ones beside the two of the middle
        for (int first = specialRow[d][line]; first < specialRow[d][line + 1]; first += 8) {
            const int many = std::min(8, specialRow[d][line + 1] - first);
            alignas(32) float box[GAS_VALUES][8 * 6 * 9];
            alignas(32) float out[GAS_VALUES][8];
            const int S = 8, T = 48, O = 144, middle = S * 2 + T + O;
            std::memset(box, 0, sizeof box);
            for (int e = 0; e < 8; e++) {
                const Special& v = special[d][first + std::min(e, many - 1)];
                for (int m = 0; m < 6; m++) {
                    const bool slips = v.wall[m] >= 0 && p.bodies[v.wall[m]].slips;
                    const float turn = v.wall[m] >= 0 ? -1.0f : 1.0f;
                    const auto copy = [&](ptrdiff_t to, ptrdiff_t from) { for (int n = 0; n < GAS_VALUES; n++) if (!w[n].empty()) box[n][to + e] = (n == 1 + d || (n >= 1 && n <= 3 && !slips) ? turn : 1) * w[n][from]; };
                    const ptrdiff_t to = middle + S * (m - 2);
                    copy(to, v.from[m]);
                    if (v.wall[m] >= 0) if (const float wanted = surface(v.wall[m], v.skin[m], v.from[m]); std::isfinite(wanted)) box[0][to + e] = behind(box[4][to + e] + STILL, (box[4][to + e] + STILL) / box[0][to + e], wanted, 1);
                    if (m == 2 || m == 3) { copy(to - T, v.from[m] - stride[side]); copy(to + T, v.from[m] + stride[side]); if (!flat) { copy(to - O, v.from[m] - stride[other]); copy(to + O, v.from[m] + stride[other]); } }
                }
            }
            GasRow g = r;
            for (int n = 0; n < GAS_VALUES; n++) { g.w[n] = &box[n][middle]; g.f[n] = out[n]; }
            g.count = 8; g.along = S; g.side = T; g.other = O;
            kernels.fluxes(g);
            for (int e = 0; e < many; e++) for (int n = 0; n < GAS_VALUES; n++) if (f[n]) f[n][special[d][first + e].left - q] = out[n][e];
        }
        if (push) for (int e = touchRow[d][line]; e < touchRow[d][line + 1]; e++) {
            const Touch& v = touches[d][e];
            const ptrdiff_t at = v.left - q;
            (*push)[v.body] += (double)v.sign * dvec3(f[1][at], f[2][at], flat ? 0 : f[3][at]);
        }
        // The heat that the air lost there, with the same formula as in the kernel: what one of them gives is what the other one takes. If the surface is
        // this face, only that heat goes through it. Between two sides with different densities the method would also let some air go
        for (int e = touchRow[d][line]; e < touchRow[d][line + 1]; e++) {
            const Touch& v = touches[d][e];
            if (v.border) continue;
            const ptrdiff_t at = v.left - q;
            float heat = 0;
            if (viscosity > 0) {
                const ptrdiff_t here = v.sign > 0 ? v.left : v.left + stride[d], there = v.sign > 0 ? v.left + stride[d] : v.left;
                const auto warmOf = [&](ptrdiff_t o) { return (w[4][o] + STILL) / w[0][o]; };
                const float t = warmOf(here);
                float s;
                if (v.special >= 0) {
                    const Special& a = special[d][v.special];
                    const int m = v.sign > 0 ? 3 : 2;
                    const float wanted = surface(a.wall[m], a.skin[m], a.from[m]);
                    s = std::isfinite(wanted) ? 1 / behind(1, warmOf(a.from[m]), wanted, 1) : t;
                } else s = warmOf(there);
                const float mean = std::max(0.05f, 0.5f * (float)GAMMA * (t + s));
                heat = (float)(viscosity * GAMMA / ((GAMMA - 1) * 0.71)) * std::sqrt(mean * std::sqrt(mean)) * (t - s);
            }
            if (v.tight) { f[0][at] = 0; f[4][at] = v.sign * stays * heat; for (int n = 5; n < GAS_VALUES; n++) if (f[n]) f[n][at] = 0; }
            else if (part > 0) through[d][e] += part * vec2(f[0][at], f[4][at]);
            if (part > 0 && solids) felt[d][e] += part * heat;
        }
    }

    // One part of a step: u = keep * before + (1 - keep) * (u + dt * change)
    // counts: this change by the one of the whole step
    void part(float dt, float keep, bool first, float counts) {
        const int wide = (c[0] + 1 + 15) / 8 * 8;
        const float gravity[] = {(float)(p.gravity.x * second / sound), (float)(p.gravity.y * second / sound), (float)(p.gravity.z * second / sound)};
        const bool heavy = p.gravity != dvec3(0);
        const int blocks = flat ? (c[1] + 15) / 16 : std::min((c[2] + 3) / 4, 32);
        std::vector<std::vector<dvec3>> pushes(first ? blocks : 0);           // added in order, so the result is always the same
        parallelFor(blocks, [&](int b) {
            const int from = (int)((long long)(flat ? c[1] : c[2]) * b / blocks), to = (int)((long long)(flat ? c[1] : c[2]) * (b + 1) / blocks);
            std::vector<dvec3> push(first ? p.bodies.size() : 0, dvec3(0));
            // A row of fluxes across x and y, and a layer of the ones across z
            const int layers = flat ? 0 : c[1];
            std::vector<float> room((size_t)wide * GAS_VALUES * (4 + 2 * layers));
            float* next = room.data();
            const auto take = [&](std::array<float*, GAS_VALUES>& f) { for (float*& v : f) { v = next; next += wide; } };
            std::array<float*, GAS_VALUES> across, under, over, change;
            std::vector<std::array<float*, GAS_VALUES>> below(layers), above(layers);
            take(across); take(under); take(over); take(change);
            for (auto& f : below) take(f);
            for (auto& f : above) take(f);
            const auto some = [&](bool mine) { return first && mine ? &push : nullptr; };          // each force is added once, and so is the heat
            const auto much = [&](bool mine) { return mine ? counts : 0.0f; };
            const auto rowOf = [&](int j, int k) {
                faces(0, j, k, across.data(), some(true), much(true));
                const ptrdiff_t q = at(0, j, k);
                for (int n = 0; n < GAS_VALUES; n++) {
                    if (u[n].empty()) continue;
                    float* o = change[n]; const float *x = across[n], *y0 = under[n], *y1 = over[n];
                    if (flat) for (int i = 0; i < c[0]; i++) o[i] = x[i] - x[i + 1] + y0[i] - y1[i];
                    else { const float *z0 = below[j][n], *z1 = above[j][n]; for (int i = 0; i < c[0]; i++) o[i] = x[i] - x[i + 1] + y0[i] - y1[i] + z0[i] - z1[i]; }
                }
                if (heavy) for (int n = 0; n < (flat ? 2 : 3); n++) if (gravity[n] != 0) {
                    const float *d = &w[0][q], *v = &w[1 + n][q]; float *o = change[1 + n], *e = change[4]; const float g = gravity[n];
                    // With a slower sound the pressure of the wind changes the density more than it should, and that part has no weight
                    const float* b = &w[4][q];
                    if (moves > 0) for (int i = 0; i < c[0]; i++) { const float pull = (d[i] - 1) * g; o[i] += pull; e[i] += pull * v[i]; }
                    else if (inner.empty()) for (int i = 0; i < c[0]; i++) o[i] += (d[i] - 1 - (float)GAMMA * b[i]) * g;
                    else for (int i = 0; i < c[0]; i++) o[i] += (d[i] - 1 - (float)GAMMA * (b[i] - inner[q + i])) * g;
                }
                for (int n = 0; n < GAS_VALUES; n++) if (!u[n].empty()) kernels.advance(&u[n][q], &before[n][q], change[n], &air[q], keep, dt, c[0]);
            };
            if (flat) {
                faces(1, from, 0, under.data(), some(true), much(true));
                for (int j = from; j < to; j++) { faces(1, j + 1, 0, over.data(), some(j + 1 < to || to == c[1]), much(j + 1 < to || to == c[1])); rowOf(j, 0); std::swap(under, over); }
            } else {
                for (int j = 0; j < c[1]; j++) faces(2, j, from, below[j].data(), some(true), much(true));
                for (int k = from; k < to; k++) {
                    for (int j = 0; j < c[1]; j++) faces(2, j, k + 1, above[j].data(), some(k + 1 < to || to == c[2]), much(k + 1 < to || to == c[2]));
                    faces(1, 0, k, under.data(), some(true), much(true));
                    for (int j = 0; j < c[1]; j++) { faces(1, j + 1, k, over.data(), some(true), much(true)); rowOf(j, k); std::swap(under, over); }
                    std::swap(below, above);
                }
            }
            if (first) pushes[b] = std::move(push);
        });
        for (const auto& push : pushes) for (size_t n = 0; n < push.size(); n++) pushed[n] += push[n] * (double)dt * 2.0;
    }

    // The formulas of an open side are not perfect, and what is wrong is a wave of two bricks. Next to it these waves are smoothed. With "calm"
    // the whirls also fade there: a strong one can make the air enter by the side where the wind goes out
    void quiet(double dt) {
        for (int d = 0; d < (flat ? 2 : 3); d++) for (const int up : {0, 1}) if (p.side[d][up] == GasProblem::Open) {
            const int a = d == 0 ? 1 : 0, b = d == 2 ? 1 : 2, wide = std::clamp(c[d] / 10, 4, 10);
            const double wind = (up ? 1 : -1) * p.wind[d] / sound;
            parallelFor(c[b], [&](int n) {
                std::vector<float> smooth;
                for (int v = 0; v < GAS_VALUES; v++) if (!u[v].empty()) {
                    smooth.assign((size_t)wide * c[a], 0);
                    const auto value = [&](int l, int m, int k) {
                        int x[3]; x[d] = up ? c[d] - 1 - l : l; x[a] = m; x[b] = k;
                        return at(x[0], x[1], x[2]);
                    };
                    for (int l = 0; l < wide; l++) {
                        const float part = (float)(0.06 * dt * (wide - l) * (wide - l) / (wide * wide));
                        for (int m = 0; m < c[a]; m++) {
                            const ptrdiff_t q = value(l, m, n);
                            if (air[q] == 0) continue;
                            float sum = 0;
                            const auto add = [&](int l2, int m2) { if (l2 >= 0 && m2 >= 0 && m2 < c[a]) if (const ptrdiff_t o = value(l2, m2, n); air[o] != 0) sum += u[v][o] - u[v][q]; };
                            add(l - 1, m); add(l + 1, m); add(l, m - 1); add(l, m + 1);
                            smooth[m + (size_t)c[a] * l] = part * sum;
                        }
                    }
                    for (int l = 0; l < wide; l++) for (int m = 0; m < c[a]; m++) u[v][value(l, m, n)] += smooth[m + (size_t)c[a] * l];
                }
                if (!p.calm || !(wind > 0.3 * glm::length(p.wind) / sound)) return;
                const int fade = std::clamp(c[d] / 12, 6, 48);
                for (int l = 0; l < fade; l++) {
                    const float part = (float)(1 - std::exp(-6 * wind / fade * dt * (fade - l) * (fade - l) / (fade * fade)));
                    for (int m = 0; m < c[a]; m++) {
                        int x[3]; x[d] = up ? c[d] - 1 - l : l; x[a] = m; x[b] = n;
                        const ptrdiff_t q = at(x[0], x[1], x[2]);
                        if (air[q] == 0) continue;
                        float squares = 0, after = 0;
                        const float thick = u[0][q];
                        float w1[3] = {};
                        for (int k = 0; k < (flat ? 2 : 3); k++) { w1[k] = u[1 + k][q] / thick; squares += w1[k] * w1[k]; w1[k] += part * ((float)(p.wind[k] / sound) - w1[k]); after += w1[k] * w1[k]; }
                        const float press = (u[4][q] - moves * thick * squares) * 0.4f, thicker = std::max(thick - part * press, 0.2f * thick);
                        for (int k = 5; k < GAS_VALUES; k++) if (!u[k].empty()) u[k][q] *= thicker / thick;
                        u[0][q] = thicker;
                        for (int k = 0; k < (flat ? 2 : 3); k++) u[1 + k][q] = thicker * w1[k];
                        u[4][q] = (1 - part) * press / 0.4f + moves * thicker * after;
                    }
                }
            });
        }
    }

    void step(double most, double careful) {
        GasLimits l = limits();
        const auto look = [&](const GasLimits& v) { s.repaired += v.bad; if (!std::isfinite(v.speed) || !(v.speed > 0) || v.speed > 1e6f) s.broken = true; };
        look(l);
        if (s.broken) return;
        const double dims = flat ? 2 : 3, sticky = 2 * dims * viscosity * (GAMMA / 0.71) * std::pow(std::max(1.0, 1 / (double)l.thin), 1.75);
        double dt = careful / (l.speed / 1.9 + sticky / 1.2);
        const double left = most / second;
        if (dt >= left) dt = left; else if (dt > 0.5 * left) dt = 0.5 * left;        // the last ones have the same length
        s.mach = l.mach; s.thinnest = l.thin; s.weakest = l.weak * GAMMA;
        parallelFor(GAS_VALUES, [&](int k) { if (!u[k].empty()) std::memcpy(before[k].data(), u[k].data(), all * sizeof(float)); });
        const float half = (float)(0.5 * dt);
        lookRooms();
        borders(); sides(dt); part(half, 0, true, half / 3);
        look(limits()); borders(); part(half, 0, false, half / 3);
        look(limits()); borders(); part(half, 2 / 3.0f, false, half / 3);
        look(limits()); borders(); part(half, 0, false, half);
        giveBack();
        quiet(dt);
        smooth();
        s.last = dt * second; s.time += s.last; s.steps++;
        for (const auto& o : p.sources) source(o, false);
        pushedFor += dt;
        if (solids) {
            for (int d = 0; d < 3; d++) for (size_t e = 0; e < felt[d].size(); e++) if (!touches[d][e].border) { solids->arrived[touches[d][e].skin] += felt[d][e] * joules; felt[d][e] = 0; }
            waiting += s.last;
            if (s.steps % 8 == 0) { solids->step(waiting); waiting = 0; showSkins(); }
        }
    }
};

GasSolver::GasSolver(const GasProblem& p) : w(std::make_unique<Work>(p)) {}
GasSolver::~GasSolver() = default;
void GasSolver::step(double most) { w->step(most, careful); }
const GasStatus& GasSolver::status() const {
    if (w->s.steps % 16 == 0) w->s.mass = w->mass() / w->firstMass;
    return w->s;
}
void GasSolver::meanForces(std::vector<dvec3>& out) {
    const GasProblem& p = w->p;
    // Of the flux of momentum in units of density, sound and area
    const double unit = p.density() * w->sound * w->sound * p.step * (w->flat ? 1 : p.step);
    out.clear();
    for (dvec3& f : w->pushed) { out.push_back(w->pushedFor > 0 ? f / w->pushedFor * unit : dvec3(0)); f = dvec3(0); }
    w->pushedFor = 0;
    w->s.force = out;
}

void GasSolver::meanHeat(std::vector<GasHeat>& out) { if (w->solids) w->solids->report(out); else out.clear(); }

double GasSolver::memory(const GasProblem& p) {
    const double pad = p.c[2] == 1 ? 0 : 6;
    return (p.c[0] + 14.0) * (p.c[1] + 6.0) * (p.c[2] + pad) * (p.c[2] == 1 ? 22 : 25) * 4 / 1048576 + p.bricks() * (p.heats ? 60.0 : 24.0) / 1048576;
}

std::vector<float> GasSolver::channel(GasChannel which) const {
    Work& m = *w;
    const auto& u = m.u;
    std::vector<float> out(m.p.bricks());
    const bool swirl = which == Swirl, edge = which == Edge;
    const float sound = (float)m.sound, press = (float)(m.p.density() * m.sound * m.sound), rate = (float)(m.sound / m.p.step), length = (float)(1 / m.p.step);
    parallelFor(m.c[2] * m.c[1], [&](int r) {
        const int j = r % m.c[1], k = r / m.c[1];
        float* o = &out[(size_t)m.c[0] * r];
        for (int i = 0; i < m.c[0]; i++) {
            const ptrdiff_t q = m.at(i, j, k);
            if (m.air[q] == 0) { o[i] = which == Warm ? (float)m.p.kelvin : 0; if (const size_t n = i + (size_t)m.c[0] * r; which != Warm) {} else if (m.solids) o[i] = (float)m.solids->kelvin[m.solids->slot[n]]; else if (const short b = m.p.body[n]; std::isfinite(m.p.bodies[b].kelvin)) o[i] = (float)m.p.bodies[b].kelvin; continue; }
            const float d = u[0][q];
            if (which <= Smoke3) { o[i] = u[5 + which][q] / d; continue; }
            if (which >= SpeedX && which <= SpeedZ) { const int n = 1 + which - SpeedX; o[i] = u[n].empty() ? 0 : u[n][q] / d * sound; continue; }
            if (which == Warm || which == Press) {
                float fast = u[1][q] * u[1][q] + u[2][q] * u[2][q] + (m.flat ? 0 : u[3][q] * u[3][q]);
                const float b = 0.4f * (u[4][q] - m.moves * fast / d);
                o[i] = which == Press ? b * press : (b * 1.4f + 1) / d * (float)m.p.kelvin;
                continue;
            }
            // Next to a wall or to a side, the differences are only to the air
            const int x[] = {i, j, k};
            const auto slope = [&](int value, int d2) {
                const ptrdiff_t e = m.stride[d2];
                const bool less = x[d2] > 0 && m.air[q - e] != 0, more = x[d2] < m.c[d2] - 1 && m.air[q + e] != 0;
                const auto v = [&](ptrdiff_t n) { return value == 0 ? u[0][n] : u[value][n] / u[0][n]; };
                const float a = less ? v(q - e) : value && x[d2] > 0 ? 0 : v(q), b = more ? v(q + e) : value && x[d2] < m.c[d2] - 1 ? 0 : v(q);
                return (b - a) / (less == more ? 2.0f : 1.5f);
            };
            if (edge) { float sum = 0; for (int n = 0; n < (m.flat ? 2 : 3); n++) { const ptrdiff_t e = m.stride[n]; if (x[n] == 0 || x[n] == m.c[n] - 1 || m.air[q - e] == 0 || m.air[q + e] == 0) continue; const float g = slope(0, n); sum += g * g; } o[i] = std::sqrt(sum) / d * length; }
            else if (swirl) {
                const float z = slope(2, 0) - slope(1, 1);
                if (m.flat) o[i] = z * rate;
                else { const float a = slope(3, 1) - slope(2, 2), b = slope(1, 2) - slope(3, 0); o[i] = std::sqrt(a * a + b * b + z * z) * rate; }
            }
        }
    });
    return out;
}

void GasSolver::keep(std::vector<float>& out) const {
    const Work& m = *w;
    out.clear();
    const auto number = [&](double v) { float a[2]; std::memcpy(a, &v, 8); out.push_back(a[0]); out.push_back(a[1]); };
    number(m.s.time); number((double)m.s.steps); number(m.firstMass); number((double)m.s.repaired); number(careful); number(m.pushedFor);
    for (const dvec3& f : m.pushed) for (int k = 0; k < 3; k++) number(f[k]);
    if (m.solids) { std::vector<double> warm; m.solids->keep(warm); number(m.waiting); number((double)warm.size()); for (const double v : warm) number(v); }
    for (const auto& d : m.outside) for (const auto& v : d) out.insert(out.end(), v.begin(), v.end());
    for (const auto& v : m.u) out.insert(out.end(), v.begin(), v.end());
}
bool GasSolver::resume(const std::vector<float>& from) {
    Work& m = *w;
    size_t many = 12 + 6 * m.pushed.size(), at = 0;
    std::vector<double> warm;
    if (m.solids) { m.solids->keep(warm); many += 4 + 2 * warm.size(); }
    for (const auto& d : m.outside) for (const auto& v : d) many += v.size();
    for (const auto& v : m.u) many += v.size();
    if (from.size() != many) return false;
    const auto number = [&] { double v; std::memcpy(&v, &from[at], 8); at += 2; return v; };
    m.s.time = number(); m.s.steps = (long)number(); m.firstMass = number(); m.s.repaired = (long)number(); careful = number(); m.pushedFor = number();
    m.s.broken = false;
    for (dvec3& f : m.pushed) for (int k = 0; k < 3; k++) f[k] = number();
    if (m.solids) {
        m.waiting = number();
        if ((size_t)number() != warm.size()) return false;
        for (double& v : warm) v = number();
        if (!m.solids->resume(warm)) return false;
        m.showSkins();
        for (auto& f : m.felt) std::fill(f.begin(), f.end(), 0.0f);
    }
    for (auto& d : m.outside) for (auto& v : d) { std::copy_n(from.begin() + at, v.size(), v.begin()); at += v.size(); }
    for (auto& v : m.u) { std::copy_n(from.begin() + at, v.size(), v.begin()); at += v.size(); }
    return true;
}

void findSlopes(GasProblem& p, const std::vector<char>& curved, const std::function<double(int, dvec3)>& distance) {
    p.slopes.clear();
    const int c[] = {p.c[0], p.c[1], p.c[2]}, dims = c[2] == 1 ? 2 : 3;
    std::vector<std::vector<GasProblem::Slope>> rows((size_t)c[1] * c[2]);
    parallelFor((int)rows.size(), [&](int r) {
        const int j = r % c[1], k = r / c[1];
        for (int i = 0; i < c[0]; i++) {
            const size_t n = i + (size_t)c[0] * r;
            const short b = p.body[n];
            if (b < 0 || !curved[b]) continue;
            bool near = false;
            for (int d = 0; d < dims && !near; d++) for (int m = -3; m <= 3 && !near; m++) {
                int x[] = {i, j, k}; x[d] += m;
                near = x[d] >= 0 && x[d] < c[d] && p.body[x[0] + (size_t)c[0] * (x[1] + (size_t)c[1] * x[2])] < 0;
            }
            if (!near) continue;
            // To the nearest place of the surface, step by step (Newton)
            const dvec3 from = (dvec3(i, j, k) + 0.5) * p.step;
            dvec3 at = from, normal(0);
            if (dims == 2) at.z = 0;
            const double h = 0.05 * p.step;
            for (int turn = 0; turn < 12; turn++) {
                const double v = distance(b, at);
                dvec3 slope(0);
                for (int d = 0; d < dims; d++) { dvec3 e(0); e[d] = h; slope[d] = (distance(b, at + e) - distance(b, at - e)) / (2 * h); }
                const double steep = glm::length(slope);
                if (!(steep > 0) || !std::isfinite(steep)) { normal = dvec3(0); break; }
                normal = slope / steep;
                // Also along the surface, to be in front of the brick
                const dvec3 start = dims == 2 ? dvec3(from.x, from.y, 0) : from, side = (at - start) - normal * glm::dot(at - start, normal);
                const dvec3 move = -normal * std::clamp(v / steep, -p.step, p.step) - 0.7 * side;
                at += move;
                if (glm::length(move) < 1e-3 * p.step) break;
            }
            if (normal == dvec3(0)) continue;
            const double deep = glm::length(at - (dims == 2 ? dvec3(from.x, from.y, 0) : from)) / p.step;
            if (!(deep < 6)) continue;
            // A flat surface that follows the bricks does not need it
            if (std::max({std::fabs(normal.x), std::fabs(normal.y), std::fabs(normal.z)}) > 0.99999) continue;
            rows[r].push_back({(int)n, vec3(normal), (float)deep});
        }
    });
    for (const auto& r : rows) p.slopes.insert(p.slopes.end(), r.begin(), r.end());
}
