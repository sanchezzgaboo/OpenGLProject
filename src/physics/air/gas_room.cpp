// The pieces of the graph become the walls, the winds and the hot places of a gas, in bricks. See gas_room.h
#include "physics/air/gas_room.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <sstream>

using glm::dvec3;
using glm::vec3;
static const double PI = 3.14159265358979323846, GRAVITY = 9.80665;

namespace {
struct Piece {
    const MaterialPiece* piece;
    const BuildPart* part;                       // in 3D, or null for a region
    bool solid = true, bounded = true;
    bool endless = false;                        // in 3D: a region without z, as x^2 + y^2 < 1. It is the same along all of it
    dvec3 low{0}, high{0};
    double amount(const char* name, double usual) const { const auto it = piece->amounts.find(name); return it != piece->amounts.end() && std::isfinite(it->second) ? it->second : usual; }
    // Negative inside, about the distance
    double side(const Tape& t, dvec3 p) const { const double* in[] = {&p.x, &p.y, &p.z}; double re = NAN; return t.run(in, 1, &re, nullptr) && std::isfinite(re) ? re : 1e30; }
    bool inside(dvec3 p) const {
        if (part) return part->inside(p);
        for (const auto& s : piece->sides) if (!(side(*s, p) < 0)) return false;
        return !piece->sides.empty();
    }
    bool curved() const { return !part || part->kind == BuildPart::Cylinder || (part->kind == BuildPart::Coil && part->around == BuildPart::Round); }
    double distance(dvec3 p, double small) const {
        if (part) {
            double u, v, w;
            part->local(p, u, v, w);
            const double r = std::hypot(u, v), outer = part->kind == BuildPart::Coil ? part->hole + part->thick : part->radius;
            const double around = part->hole > 0 ? std::max(r - outer, part->hole - r) : r - outer;
            return std::max(around, std::fabs(w) - part->length / 2);
        }
        double most = -1e30;
        for (const auto& s : piece->sides) {
            const double f = side(*s, p);
            dvec3 g(0);
            for (int k = 0; k < 3; k++) { dvec3 e(0); e[k] = small; g[k] = (side(*s, p + e) - side(*s, p - e)) / (2 * small); }
            const double steep = glm::length(g);
            if (steep > 0 && std::isfinite(steep)) most = std::max(most, f / steep);
        }
        return most;
    }
};

// Where a region is, from intervals: the parts of a large square where it cannot be are removed, and the other ones are divided
bool boundsOf(const MaterialPiece& piece, bool flat, dvec3& low, dvec3& high) {
    const double most = 4096;
    struct Cell { dvec3 at; };
    std::vector<Cell> now = {{dvec3(-most)}}, next;
    double size = 2 * most;
    const auto possible = [&](dvec3 a, double s) {
        const Interval in[] = {{a.x, a.x + s}, {a.y, a.y + s}, {flat ? 0 : a.z, flat ? 0 : a.z + s}};
        for (const auto& t : piece.sides) if (t->run(in).low > 0) return false;
        return true;
    };
    for (int turn = 0; turn < 40 && !now.empty() && now.size() < 3000; turn++) {
        next.clear();
        size /= 2;
        for (const Cell& c : now) for (int m = 0; m < (flat ? 4 : 8); m++) { const dvec3 a = c.at + size * dvec3(m & 1, m >> 1 & 1, m >> 2); if (possible(a, size)) next.push_back({a}); }
        now.swap(next);
    }
    if (now.empty()) return false;
    const auto limits = [&] { low = dvec3(1e300); high = dvec3(-1e300); for (const Cell& c : now) { low = glm::min(low, c.at); high = glm::max(high, c.at + size); } };
    limits();
    // Then only the ones next to its limits
    for (int turn = 0; turn < 8 && size > 1e-4 * glm::length(high - low); turn++) {
        next.clear();
        for (const Cell& c : now) {
            bool border = false;
            for (int k = 0; k < (flat ? 2 : 3); k++) border = border || c.at[k] < low[k] + 1.5 * size || c.at[k] + size > high[k] - 1.5 * size;
            if (border) for (int m = 0; m < (flat ? 4 : 8); m++) { const dvec3 a = c.at + size / 2 * dvec3(m & 1, m >> 1 & 1, m >> 2); if (possible(a, size / 2)) next.push_back({a}); }
        }
        if (next.empty() || next.size() > 60000) break;
        now.swap(next);
        size /= 2;
        limits();
    }
    // 0 and not 0.0002, when it is as near as the cells can say
    for (int k = 0; k < 3; k++) if (const double extent = high[k] - low[k]; extent > 0) {
        const double digit = std::pow(10, std::floor(std::log10(extent)) - 2);
        for (double* v : {&low[k], &high[k]}) if (const double neat = std::round(*v / digit) * digit; std::fabs(neat - *v) < 1.01 * size) *v = neat + 0.0;
    }
    if (flat) low.z = high.z = 0;
    for (int k = 0; k < (flat ? 2 : 3); k++) if (low[k] <= -most * 0.999 || high[k] >= most * 0.999) return false;
    return true;
}
// A shape that was written for the plane, seen in the space
bool sameAlongZ(const Piece& q) {
    const dvec3 size = q.high - q.low;
    for (int j = 0; j < 24; j++) for (int i = 0; i < 24; i++) {
        const dvec3 p(q.low.x + size.x * (i + 0.37) / 24, q.low.y + size.y * (j + 0.41) / 24, 0);
        const bool here = q.inside(p);
        for (const double z : {-1.0, 0.3, 7.0}) if (q.inside({p.x, p.y, z * std::max(size.x, size.y)}) != here) return false;
    }
    return true;
}
vec3 hue(double part) {                          // colors that add up to white, as light
    const auto wave = [&](double at) { const double d = std::fabs(part - at); return (float)std::clamp(1.5 - 3 * std::min(d, 1 - d) * 1.0, 0.0, 1.0); };
    return {wave(0.02), wave(0.36), wave(0.67)};
}
// The temperature of the solids is calculated when something heats or cools them for a long time, and there is one that is free to change
bool warms(const MaterialRequest& r) {
    bool free = false, some = r.options.light != dvec3(0);
    for (const MaterialPiece& p : r.pieces) {
        const auto has = [&](const char* name) { const auto it = p.amounts.find(name); return it != p.amounts.end() && std::isfinite(it->second); };
        const auto much = [&](const char* name) { return has(name) ? p.amounts.at(name) : 0.0; };
        const bool solid = p.material != "air" && !has("speed");
        free = free || (solid && !has("hot"));
        some = some || much("watts") != 0 || (solid && has("begins")) || (has("hot") && much("hot") != r.options.celsius && !has("burst"));
    }
    return free && some;
}
// Its volume and its surface, from many points, for one metre in the plane. In metres
void sizesOf(const Piece& q, bool flat, double unit, dvec3 a, dvec3 b, double& volume, double& surface) {
    if (q.bounded) { a = glm::max(a, q.low); b = glm::min(b, q.high); }
    const int n = flat ? 150 : 44, nz = flat ? 1 : n;
    const dvec3 one = (b - a) / dvec3(n, n, nz) * unit;
    volume = surface = 0;
    if (!(one.x > 0 && one.y > 0 && (flat || one.z > 0))) return;
    std::vector<char> in((size_t)n * n * nz);
    parallelFor(nz * n, [&](int r) { for (int i = 0; i < n; i++) { dvec3 x = a + (dvec3(i, r % n, r / n) + 0.5) * one / unit; if (flat) x.z = 0; in[i + (size_t)n * r] = q.inside(x); } });
    const double deep = flat ? 1 : one.z, cell = one.x * one.y * deep, area[] = {one.y * deep, one.x * deep, one.x * one.y};
    const int along[] = {1, n, n * n};
    for (int k = 0, m = 0; k < nz; k++) for (int j = 0; j < n; j++) for (int i = 0; i < n; i++, m++) if (in[m]) {
        volume += cell;
        const int x[] = {i, j, k};
        for (int d = 0; d < (flat ? 2 : 3); d++) for (const int up : {0, 1}) if (up ? x[d] + 1 >= n : x[d] == 0) surface += area[d]; else if (!in[m + (up ? along[d] : -along[d])]) surface += area[d];
    }
}
double twoDigits(double v) { const double p = std::pow(10, std::floor(std::log10(v)) - 1); return std::round(v / p) * p; }
}

bool gasHeats(const MaterialRequest& r) { return warms(r); }
std::string gasKey(const MaterialRequest& r) {
    std::ostringstream out;
    out.precision(12);
    const MaterialOptions& o = r.options;
    const bool heats = warms(r);
    // The space of these ones was another one before, so a film of then cannot be continued
    const bool fans = o.strength == 0 && std::any_of(r.pieces.begin(), r.pieces.end(), [](const MaterialPiece& p) { const auto it = p.amounts.find("speed"); return it != p.amounts.end() && std::isfinite(it->second) && it->second != 0; });
    out << (o.space || fans ? "gas 3 " : "gas 2 ") << o.space << ' ' << o.unit << ' ' << (o.draft ? -1 : o.detail) << ' ' << o.celsius << ' ' << o.strength << ' ' << o.angle << ' ' << o.sides << ' ' << o.smoke << ' ' << o.rows << ' ' << o.fast << ' ' << o.thicker << ' ' << o.gasSpan << ' ' << o.pictures;
    for (const double v : o.around) out << ' ' << v;
    if (heats) out << " heats " << o.faster << ' ' << o.light.x << ' ' << o.light.y << ' ' << o.light.z << ' ' << (o.space ? 0 : o.length);
    for (const MaterialPiece& p : r.pieces) {
        out << '\n' << (p.material == "air") << ' ' << p.content;
        for (const char* name : {"speed", "angle", "hot", "smoke", "burst", "pressure"}) if (const auto it = p.amounts.find(name); it != p.amounts.end()) out << ' ' << name << '=' << it->second;
        if (p.material == "air" || p.amounts.count("speed")) out << ' ' << p.color.r << ' ' << p.color.g << ' ' << p.color.b;
        if (p.kind == BuildPart::Room) out << " room";
        if (heats) { out << ' ' << p.material; for (const char* name : {"watts", "begins", "emissivity", "absorbs", "conduction", "capacity", "wire", "fill"}) if (const auto it = p.amounts.find(name); it != p.amounts.end()) out << ' ' << name << '=' << it->second; }
        else if (const auto it = p.amounts.find("begins"); it != p.amounts.end()) out << " begins=" << it->second;
    }
    for (const BuildPart& p : r.parts) out << "\nin 3D " << p.kind << ' ' << p.shape << ' ' << p.around << ' ' << p.axis << ' ' << p.at.x << ' ' << p.at.y << ' ' << p.at.z << ' ' << p.width << ' ' << p.height << ' ' << p.depth << ' ' << p.leg << ' ' << p.gap << ' ' << p.contact << ' ' << p.radius << ' ' << p.hole << ' ' << p.length << ' ' << p.thick << ' ' << p.turns;
    unsigned long long h = 14695981039346656037ull;
    for (const unsigned char c : out.str()) h = (h ^ c) * 1099511628211ull;
    char t[20];
    std::snprintf(t, sizeof t, "%016llx", h);
    return t;
}

GasRoom roomOf(const MaterialRequest& request, bool bricks) {
    GasRoom room;
    GasProblem& p = room.problem;
    const MaterialOptions& o = request.options;
    const bool flat = !o.space;
    const int dims = flat ? 2 : 3;
    const double unit = o.unit == 0 ? 1 : o.unit == 1 ? 0.01 : 0.001;
    p.kelvin = std::max(o.celsius + 273.15, 50.0);
    // Sutherland
    p.viscosity = 1.716e-5 * std::pow(p.kelvin / 273.15, 1.5) * (273.15 + 110.4) / (p.kelvin + 110.4) / p.density() * o.thicker;

    std::vector<Piece> pieces;
    for (size_t i = 0; i < request.pieces.size(); i++) {
        Piece q;
        q.piece = &request.pieces[i];
        q.part = !flat && i < request.parts.size() && request.parts[i].id != 0 ? &request.parts[i] : nullptr;
        const bool fan = std::isfinite(q.amount("speed", NAN)) && (!q.part || q.part->kind == BuildPart::Block || q.part->kind == BuildPart::Cylinder);
        q.solid = q.piece->material != "air" && !fan;
        if (q.part) q.part->bounds(q.low, q.high); else {
            q.bounded = boundsOf(*q.piece, flat, q.low, q.high);
            if (!flat && !q.bounded && boundsOf(*q.piece, true, q.low, q.high)) q.bounded = q.endless = sameAlongZ(q);
        }
        pieces.push_back(q);
    }
    // What moves the air
    dvec3 low(1e300), high(-1e300);
    bool house = false, grounded = false, endless = false, deepSome = false;
    const dvec3 wind = o.strength * dvec3(std::cos(o.angle), std::sin(o.angle), 0);
    p.wind = wind;
    for (int k = 0; k < 2; k++) if (std::fabs(p.wind[k]) < 1e-9 * std::fabs(o.strength)) p.wind[k] = 0;
    dvec3 blown(0);                              // by the fans, all together
    double fastest = std::fabs(o.strength), warmest = 0, burst = 1, watts = 0;
    p.heats = warms(request);
    const FemProblem made = problemOf(request, FemProblem::Heat);
    const double deep = flat && o.length > 0 ? o.length * unit : 1;           // what a piece of the plane says is for all its depth
    const auto kelvinOf = [&](double celsius) { return std::max(celsius + 273.15, 50.0); };
    for (const Piece& q : pieces) {
        if (q.bounded) {
            for (int k = 0; k < (q.endless ? 2 : 3); k++) { low[k] = std::min(low[k], q.low[k]); high[k] = std::max(high[k], q.high[k]); }
            endless = endless || q.endless; deepSome = deepSome || !q.endless;
        }
        if (!q.solid && q.part) if (const double v = q.amount("speed", 0); v != 0) { const BuildPart& b = *q.part; blown[b.kind == BuildPart::Cylinder ? b.axis : b.width <= b.height && b.width <= b.depth ? 0 : b.height <= b.depth ? 1 : 2] += v; }
        if (!q.solid && flat && q.piece->kind >= 0) if (const double v = q.amount("speed", 0); v != 0) { const double t = q.amount("angle", 0) * PI / 180; blown += v * dvec3(std::cos(t), std::sin(t), 0); }
        if (!q.solid) { fastest = std::max(fastest, std::fabs(q.amount("speed", 0))); burst = std::max(burst, q.amount("burst", 1)); }
        for (const char* name : {"hot", "begins"}) if (const double hot = q.amount(name, NAN); std::isfinite(hot) && !(q.solid && !p.heats && name[0] == 'b')) warmest = std::max(warmest, std::fabs(hot + 273.15 - p.kelvin) / std::min(p.kelvin, kelvinOf(hot)));
        watts += std::fabs(q.amount("watts", 0)) / deep;
        house = house || q.piece->kind == BuildPart::Room;
    }
    // A house is on the ground, if nothing is under it
    if (house) for (const Piece& q : pieces) if (q.piece->kind == BuildPart::Room && q.piece->material != "air" && q.bounded && q.low.y < low.y + 1e-6 * (high.y - low.y)) grounded = true;
    if (!(high.x >= low.x)) { low = dvec3(-1, -1, 0); high = dvec3(1, 1, 0); if (!flat) { low.z = -1; high.z = 1; } }
    // Something without an end along z has the same space in 2D and in 3D, and only a slice of it, so its bricks are not much larger
    if (endless && !deepSome) { const double half = 0.4 * std::max(0.6 * (high.x - low.x), high.y - low.y); low.z = -half; high.z = half; }
    const bool slice = endless && !deepSome;
    const bool blows = o.strength != 0, ground = o.sides == MaterialOptions::Ground || (grounded && o.sides == MaterialOptions::OpenSides), closed = o.sides == MaterialOptions::Closed;

    // The space: more of it where the wind goes, or over what is hot
    const dvec3 size = high - low, middle = (low + high) / 2.0;
    const double body = std::max({size.x * 0.6, size.y, flat || slice ? 0.0 : size.z * 0.7, 1e-9});
    dvec3 a, b;
    if (closed) { a = low - 0.05 * body; b = high + 0.05 * body; }
    else if (house) {
        // What matters is inside, and the walls need their bricks
        const double around = (blows ? 0.3 : 0.08) * std::max({size.x, size.y, flat ? 0.0 : size.z});
        a = low - around; b = high + around;
    }
    else if (blows) {
        const dvec3 to = p.wind / glm::length(p.wind);
        const double tall = 4.2 * body, wide = std::max(16 / 9.0 * tall, 3 * size.x);
        dvec3 half(wide / 2, tall / 2, tall / 2);
        if (std::fabs(to.y) > std::fabs(to.x)) std::swap(half.x, half.y);
        const dvec3 center = middle + to * 0.26 * wide;
        a = center - half; b = center + half;
    } else if (glm::length(blown) > 0) {
        // A fan sends all its air through the parts, so what matters is next to them
        const double most = std::max({size.x, size.y, flat || slice ? 0.0 : size.z});
        a = low - 0.24 * most; b = high + 0.24 * most;
        for (int k = 0; k < 2; k++) if (std::fabs(blown[k]) > 0.7 * glm::length(blown)) (blown[k] > 0 ? b[k] : a[k]) += (blown[k] > 0 ? 0.55 : -0.55) * most;
        if (watts > 0 || warmest > 0) b.y += 0.15 * most;
    } else {
        const double most = std::max({size.x, size.y, flat || slice ? 0.0 : size.z}), wide = std::max(4.2 * most, 1e-9);
        const dvec3 half(wide / 2, (flat || slice ? 0.75 : 1.0) * wide / 2, wide / 2 * 0.8);
        const dvec3 center = middle + dvec3(0, warmest > 0 ? 0.55 * half.y : 0, 0);
        a = center - half; b = center + half;
    }
    if (ground) { const double up = b.y - a.y; a.y = low.y; if (!house) b.y = a.y + (blows ? 0.75 : 1) * up; }
    if (flat) { a.z = 0; b.z = 1; }
    if (slice) { a.z = low.z; b.z = high.z; }
    room.usualLow = a; room.usualHigh = b;
    for (int k = 0; k < dims; k++) { if (std::isfinite(o.around[2 * k])) a[k] = o.around[2 * k]; if (std::isfinite(o.around[2 * k + 1])) b[k] = o.around[2 * k + 1]; }
    for (int k = 0; k < dims; k++) if (!(b[k] > a[k])) { room.error = "The space has to go from a smaller number to a larger one"; return room; }
    for (Piece& q : pieces) if (q.endless) { q.low.z = a.z; q.high.z = b.z; }          // until both sides of the space

    const dvec3 whole = (b - a) * unit;
    static const double along[] = {320, 640, 1120, 160}, all[] = {260000, 900000, 2600000, 65000};
    const int detail = o.draft ? 3 : o.detail;
    double step = flat ? std::max(whole.x, whole.y) / along[detail] : std::cbrt(whole.x * whole.y * whole.z / all[detail]);
    p.c[0] = std::max(16, (int)std::lround(whole.x / step / 8) * 8);         // the processor does eight at a time
    step = whole.x / p.c[0];
    p.c[1] = std::max(8, (int)std::lround(whole.y / step)); p.c[2] = flat ? 1 : std::max(8, (int)std::lround(whole.z / step));
    p.step = step;
    if (p.bricks() > 12000000) { room.error = "This space is too long. Make its sides more similar"; return room; }
    // The sizes are whole numbers of bricks, from the same center. The ground does not move
    const dvec3 origin = [&] { dvec3 at = (a + b) / 2.0 * unit - 0.5 * step * dvec3(p.c[0], p.c[1], p.c[2]); if (ground) at.y = a.y * unit; if (flat) at.z = -0.5 * step; return at; }();
    room.low = origin / unit;
    room.high = (origin + step * dvec3(p.c[0], p.c[1], p.c[2])) / unit;

    for (int k = 0; k < 3; k++) for (int up = 0; up < 2; up++) {
        auto& s = p.side[k][up];
        s = GasProblem::Open;
        if (closed) s = GasProblem::Wall;
        else if (o.sides == MaterialOptions::Tunnel && k != (std::fabs(p.wind.y) > std::fabs(p.wind.x) ? 1 : 0)) s = GasProblem::Slip;
        else if (ground && k == 1 && !up) s = GasProblem::Wall;
        else if (slice && k == 2) s = GasProblem::Slip;          // it goes on at the other side of them
    }
    if (closed) p.wind = dvec3(0);

    // Its speeds. Hot air goes up about as fast as if it fell, by the part of its weight that it lost
    // And the air over something that gives heat goes up with the cube root of it
    if (o.light != dvec3(0) && p.heats) watts += 0.5 * glm::length(o.light) * std::max(size.x, size.y) * unit * (flat ? 1 : std::max(size.x, size.z) * unit);
    const double tall = whole.y, lifts = warmest > 0 ? std::sqrt(GRAVITY * std::min(warmest, 3.0) * std::max(0.35 * (house ? (high.y - low.y) * unit : tall), 1e-9)) : 0;
    const double carries = GRAVITY * watts / (p.density() * 1005 * p.kelvin), rises = flat ? 1.9 * std::cbrt(carries) : 2 * std::cbrt(carries / std::max(0.35 * tall, 1e-9));
    const double real = p.realSound(), reference = std::max({fastest, 0.55 * lifts, rises, 1e-6});
    const bool shock = burst > 1.03;
    if (!shock && !o.fast && 6 * reference < 0.6 * real) p.sound = 6 * reference;
    room.slowed = p.sound > 0;
    const double sound = p.sound > 0 ? p.sound : real;
    if (!shock && fastest == 0 && warmest == 0 && watts == 0) room.error = "Nothing moves the air. Write a wind, give heat to a piece, or give a piece of air a speed, a temperature or a pressure";
    if (warmest > 0 || watts > 0) p.gravity = {0, -GRAVITY, 0};
    if (fastest > 12 * real) { room.error = "The air is not a gas like this one at such a speed. Up to Mach 12"; return room; }

    room.usualSpan = twoDigits(shock && fastest < 0.3 * real ? 2.2 * std::max(whole.x, whole.y) / real : blows ? 3.2 * std::max(whole.x, whole.y) / fastest : 3.6 * tall / reference);
    GasFilmInfo& info = room.info;
    info.span = o.gasSpan > 0 ? o.gasSpan : room.usualSpan;
    info.frames = o.pictures > 0 ? (int)std::clamp(o.pictures, 1.0, 5000.0) : flat ? 360 : 240;
    for (int k = 0; k < 3; k++) info.c[k] = p.c[k];
    info.step = step; info.low = origin; info.unit = unit; info.kelvin = p.kelvin; info.density = p.density(); info.speed = shock && fastest == 0 ? real : reference; info.sound = sound; info.realSound = real; info.viscosity = p.viscosity;
    info.size = blows && size.y > 0 ? std::min(size.y, size.x > 0 ? 1e300 : size.y) * unit : std::max(size.x, size.y) * unit;
    room.reynolds = info.speed * info.size / p.viscosity;
    {
        // In hot air the sound is faster
        const double fast = std::max(1.35 * reference, shock ? 1.2 * real : 0.0) / sound, dt = 1.9 / (fast * (flat ? 1.3 : 1.4) + dims * (shock ? 1.25 : warmest > 0.2 ? 1.08 * std::sqrt(1 + warmest) : 1.0));
        room.steps = info.span * sound / step / dt;
    }
    for (const Piece& q : pieces) if (q.solid && q.piece->thin > 0 && q.piece->thin * unit < 1.5 * step && (room.thin < 0 || q.piece->thin * unit < room.thickness)) { room.thin = q.piece->id; room.thickness = q.piece->thin * unit; }
    if (p.heats) {
        // The solids need many minutes, and the film has seconds. They become warm so much faster that they are near the end when the film ends
        double holds = 0, gives = 0;
        for (size_t m = 0; m < pieces.size(); m++) if (const Piece& q = pieces[m]; q.solid && !made.parts[m].fixed) {
            double volume = 0, surface = 0;
            sizesOf(q, flat, unit, a, b, volume, surface);
            if (!(volume > 0 && surface > 0)) continue;
            // Between fins the air is slower and already warm, so they do not give as much as if they were alone
            if (q.bounded) { const dvec3 size3 = (q.high - q.low) * unit; surface = std::min(surface, 1.5 * (flat ? 2 * (size3.x + size3.y) : 2 * (size3.x * size3.y + size3.y * size3.z + size3.z * size3.x))); }
            const double thick = volume / surface, length = std::max(std::max({q.high.x - q.low.x, q.high.y - q.low.y, 0.0}) * unit, 1e-6), emits = q.amount("emissivity", findMaterial(q.piece->material).emits);
            const double takes = std::max(6.0, 0.6 * p.airConduction() / length * std::sqrt(fastest * length / p.viscosity)) + 5.7 * emits * std::pow(p.kelvin / 293.15, 3);
            holds += volume * made.parts[m].material.capacity; gives += surface / (1 / takes + thick / (2 * made.parts[m].material.heat));
        }
        const double needs = gives > 0 ? 4 * holds / gives / (0.7 * info.span) : 1;
        room.usualFaster = needs > 1.5 ? twoDigits(needs) : 1;
        p.faster = o.faster > 0 ? o.faster : room.usualFaster;
        p.sun = closed ? dvec3(0) : o.light;
        info.heats = true; info.faster = p.faster; info.depth = flat ? (o.length > 0 ? deep : 0) : 0;
    }
    p.calm = blows;
    p.noise = blows ? flat ? 0.02 : 0.04 : 0;
    p.sway = blows && reference < 0.5 * p.realSound() ? 0.15 : 0;
    for (const Piece& q : pieces) if (q.solid) info.bodies.push_back(q.piece->id);
    if (!bricks) return room;

    // What each brick is. The last pieces of the list are over the other ones
    p.body.assign(p.bricks(), -1);
    std::vector<const Piece*> solids;
    std::vector<char> curved;
    std::vector<int> owner(p.bricks(), -1);
    parallelFor(p.c[2] * p.c[1], [&](int r) {
        const int j = r % p.c[1], k = r / p.c[1];
        for (int i = 0; i < p.c[0]; i++) {
            dvec3 at = (origin + step * (dvec3(i, j, k) + 0.5)) / unit;
            if (flat) at.z = 0;
            for (size_t m = pieces.size(); m-- > 0;) {
                const Piece& q = pieces[m];
                if (q.bounded) { bool out = false; for (int d = 0; d < dims; d++) out = out || at[d] < q.low[d] || at[d] > q.high[d]; if (out) continue; }
                if (q.inside(at)) { owner[i + (size_t)p.c[0] * r] = (int)m; break; }
            }
        }
    });
    if (std::any_of(pieces.begin(), pieces.end(), [](const Piece& q) { return q.solid; })) {
        room.cover.assign(p.bricks(), 0);
        const auto solid = [&](int m) { return m >= 0 && pieces[m].solid; };
        parallelFor(p.c[2] * p.c[1], [&](int r) {
            const int j = r % p.c[1], k = r / p.c[1], parts = flat ? 5 : 3;
            for (int i = 0; i < p.c[0]; i++) {
                const size_t n = i + (size_t)p.c[0] * r;
                const bool here = solid(owner[n]);
                bool border = false;
                for (int d = 0; d < dims && !border; d++) for (const int way : {-1, 1}) { int x[] = {i, j, k}; x[d] += way; if (x[d] >= 0 && x[d] < p.c[d] && solid(owner[x[0] + (size_t)p.c[0] * (x[1] + (size_t)p.c[1] * x[2])]) != here) border = true; }
                if (!border) { room.cover[n] = here ? 255 : 0; continue; }
                int in = 0, all = 0;
                for (int e = 0; e < (flat ? parts * parts : parts * parts * parts); e++) {
                    const dvec3 f((e % parts + 0.5) / parts, (e / parts % parts + 0.5) / parts, flat ? 0.5 : (e / parts / parts + 0.5) / parts);
                    dvec3 at = (origin + step * (dvec3(i, j, k) + f)) / unit;
                    if (flat) at.z = 0;
                    all++;
                    for (size_t m = pieces.size(); m-- > 0;) if (pieces[m].inside(at)) { in += pieces[m].solid; break; }
                }
                room.cover[n] = (unsigned char)(255 * in / all);
            }
        });
    }
    if (flat) for (const Piece& q : pieces) {
        // The border, from the distances at the corners of a grid (marching squares)
        GasRoom::Outline line{q.piece->id, q.solid, {}};
        const dvec3 l = glm::max(room.low, q.bounded ? q.low : room.low), h = glm::min(room.high, q.bounded ? q.high : room.high);
        const int nx = (int)std::clamp((h.x - l.x) * unit / step, 24.0, 400.0) + 4, ny = (int)std::clamp((h.y - l.y) * unit / step, 24.0, 400.0) + 4;
        const glm::dvec2 one((h.x - l.x) / (nx - 4), (h.y - l.y) / (ny - 4));
        if (!(one.x > 0 && one.y > 0)) continue;
        std::vector<double> v((size_t)(nx + 1) * (ny + 1));
        const auto spot = [&](int i, int j) { return glm::dvec2(l.x + (i - 2) * one.x, l.y + (j - 2) * one.y); };
        parallelFor(ny + 1, [&](int j) { for (int i = 0; i <= nx; i++) { const glm::dvec2 x = spot(i, j); v[i + (size_t)(nx + 1) * j] = q.distance({x.x, x.y, 0}, 1e-3 * step / unit); } });
        for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
            const int cx[] = {i, i + 1, i + 1, i}, cy[] = {j, j, j + 1, j + 1};
            int found = 0;
            for (int e = 0; e < 4; e++) {
                const int f = (e + 1) % 4;
                const double a1 = v[cx[e] + (size_t)(nx + 1) * cy[e]], b1 = v[cx[f] + (size_t)(nx + 1) * cy[f]];
                if ((a1 < 0) == (b1 < 0)) continue;
                line.points.push_back(glm::mix(spot(cx[e], cy[e]), spot(cx[f], cy[f]), std::clamp(a1 / (a1 - b1), 0.0, 1.0))); found++;
            }
            if (found % 2) line.points.pop_back();
        }
        room.lines.push_back(std::move(line));
    }
    std::vector<int> number(pieces.size(), -1);
    for (size_t m = 0; m < pieces.size(); m++) if (pieces[m].solid) {
        number[m] = (int)solids.size();
        GasProblem::Body w;
        if (const double hot = pieces[m].amount("hot", NAN); std::isfinite(hot)) w.kelvin = kelvinOf(hot);
        if (p.heats) {
            const NamedMaterial& of = findMaterial(pieces[m].piece->material);
            const FemPart& q = made.parts[m];
            w.conduction = q.material.heat; w.capacity = q.material.capacity; w.watts = q.watts / deep;
            if (std::isfinite(q.start)) w.begins = kelvinOf(q.start);
            w.emits = std::clamp(pieces[m].amount("emissivity", of.emits), 0.0, 1.0); w.takes = std::clamp(pieces[m].amount("absorbs", of.takes), 0.0, 1.0); w.clear = of.clear;
        }
        p.bodies.push_back(w); solids.push_back(&pieces[m]); curved.push_back(pieces[m].curved());
    }
    for (size_t n = 0; n < owner.size(); n++) if (owner[n] >= 0 && number[owner[n]] >= 0) { p.body[n] = (short)number[owner[n]]; room.walls++; }
    findSlopes(p, curved, [&](int s, dvec3 x) { dvec3 at = (origin + x) / unit; if (flat) at.z = 0; return solids[s]->distance(at, 1e-3 * step / unit) * unit; });

    for (size_t m = 0; m < pieces.size(); m++) if (!pieces[m].solid) {
        const Piece& q = pieces[m];
        GasProblem::Source s;
        const double speed = q.amount("speed", NAN), hot = q.amount("hot", NAN), smoke = q.amount("smoke", NAN), press = q.amount("burst", NAN), stops = q.amount("pressure", 0), begins = q.amount("begins", NAN);
        s.watts = q.amount("watts", 0) / deep;
        if (stops > 0 && std::isfinite(speed)) s.stops = stops;
        if (std::isfinite(speed)) {
            dvec3 way(0);
            if (flat || !q.part) { const double t = q.amount("angle", 0) * PI / 180; way = {std::cos(t), std::sin(t), 0}; }
            else { const BuildPart* b = q.part; way[b->kind == BuildPart::Cylinder ? b->axis : b->width <= b->height && b->width <= b->depth ? 0 : b->height <= b->depth ? 1 : 2] = 1; }
            s.speed = speed * way;
        }
        if (std::isfinite(hot)) s.kelvin = kelvinOf(hot);
        if (std::isfinite(press)) { s.pressure = std::clamp(press, 0.01, 1000.0) * p.pressure; s.once = true; if (std::isfinite(speed)) s.once = false; }
        if (std::isfinite(begins) && !std::isfinite(speed) && !std::isfinite(hot) && !std::isfinite(press) && s.watts == 0) { s.kelvin = kelvinOf(begins); s.once = true; if (std::isfinite(smoke)) s.smoke = (float)std::clamp(smoke, 0.0, 10.0) * q.piece->color; }
        else if (std::isfinite(speed) || std::isfinite(hot) || std::isfinite(press) || std::isfinite(smoke) || s.watts != 0) s.smoke = (float)std::clamp(std::isfinite(smoke) ? smoke : 1.0, 0.0, 10.0) * q.piece->color;
        else continue;
        for (size_t n = 0; n < owner.size(); n++) if (owner[n] == (int)m) s.bricks.push_back((int)n);
        if (!s.bricks.empty()) p.sources.push_back(std::move(s));
    }
    // The air of a house starts as warm as its walls. In the plane it is already a piece
    if (!flat) for (size_t m = 0; m < pieces.size(); m++) if (const Piece& q = pieces[m]; q.part && q.part->kind == BuildPart::Room && std::isfinite(q.amount("begins", NAN))) {
        GasProblem::Source s;
        s.kelvin = kelvinOf(q.amount("begins", NAN)); s.once = true;
        for (size_t n = 0; n < owner.size(); n++) if (p.body[n] < 0) if (const dvec3 at = (origin + step * (dvec3(n % p.c[0], n / p.c[0] % p.c[1], n / p.c[0] / p.c[1]) + 0.5)) / unit; q.part->indoors(at)) s.bricks.push_back((int)n);
        if (!s.bricks.empty()) p.sources.insert(p.sources.begin(), std::move(s));
    }

    // Lines of smoke in the wind
    if (blows && !closed && o.smoke != MaterialOptions::NoSmoke) {
        const dvec3 length = step * dvec3(p.c[0], p.c[1], p.c[2]), blow = p.wind;
        const double lines = o.rows > 0 ? o.rows : flat ? 16 : 9;
        const int kind = o.smoke;
        // In 3D they are only in front of the parts, or they would hide them
        const dvec3 from = (low * unit - origin), to = (high * unit - origin);
        const bool plane = flat;
        const double thick = flat ? 0 : std::max(0.5 * (to.z - from.z), 0.12 * length.z), center = (from.z + to.z) / 2;
        p.smoke = [=](dvec3 x) -> vec3 {
            for (int d = 0; d < 2; d++) if ((x[d] <= 0 && blow[d] < 0) || (x[d] >= length[d] && blow[d] > 0)) return vec3(0);
            // Across the wind
            const double w = std::hypot(blow.x, blow.y);
            const auto over = [&](dvec3 q) { return (-(q.x) * blow.y + q.y * blow.x) / w; };
            double least = 1e300, most = -1e300;
            for (const double cx : {0.0, length.x}) for (const double cy : {0.0, length.y}) { const double v = over({cx, cy, 0}); least = std::min(least, v); most = std::max(most, v); }
            const double at = (over(x) - least) / (most - least) * lines, k = std::floor(at), in = std::fabs(at - k - 0.5) * 2;
            double strong = 1 - std::clamp((in - 0.42) / 0.16, 0.0, 1.0);
            if (!plane && !slice) strong *= 1 - std::clamp((std::fabs(x.z - center) - 0.5 * thick) / (0.25 * thick), 0.0, 1.0);
            if (strong <= 0) return vec3(0);
            const double part = (k + 0.5) / lines;
            const vec3 c = kind == MaterialOptions::White ? vec3(0.9f) : kind == MaterialOptions::Two ? (part < 0.5 ? vec3(0.1f, 0.45f, 1.0f) : vec3(1.0f, 0.42f, 0.08f)) : hue(0.78 * part);
            return (float)strong * c;
        };
    }
    return room;
}
