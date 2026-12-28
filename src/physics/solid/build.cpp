// Cores, coils, blocks and cylinders: their shapes, their sections, and what is written in their line. See build.h
#include "physics/solid/build.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

using glm::dvec2;
using glm::dvec3;
static const double PI = 3.14159265358979323846;

// ------------------------------------------------------------------ Shape

double BuildPart::potWall() const { const double r = width / 2, c = leg / 2; return r - std::sqrt(std::max(r * r - c * c, 0.0)); }
double BuildPart::potPlate() const { return leg / 4; }

void BuildPart::local(const dvec3& p, double& u, double& v, double& w) const {
    const dvec3 q = p - at;
    u = q[(axis + 1) % 3]; v = q[(axis + 2) % 3]; w = q[axis];
}

static double fromRectangle(double x, double y, double a, double b) { return std::hypot(std::max(std::fabs(x) - a, 0.0), std::max(std::fabs(y) - b, 0.0)); }

// 1 in the hole of a coil, 0 out of its wire and a line between them. inWire: neither of both
static double hollow(const BuildPart& c, const dvec3& p, double& radius, bool& inWire, double slack = 0) {
    const dvec3 q = p - c.at;
    double u, v, w, away;
    c.local(p, u, v, w);
    radius = std::hypot(u, v);
    inWire = false;
    if (c.around == BuildPart::Ring) away = std::hypot(std::max({c.hole - radius, radius - c.radius, 0.0}), std::max(std::fabs(w) - c.length / 2, 0.0));
    else {
        if (std::fabs(w) > c.length / 2) return 0;
        away = c.around == BuildPart::Round ? std::max(radius - c.hole, 0.0) : fromRectangle(q[c.first()], q[c.second()], c.width / 2, c.depth / 2);
    }
    if (away >= c.thick) return 0;
    inWire = away > 0;
    return std::min((c.thick - away) / (c.thick - slack), 1.0);
}

bool BuildPart::hits(const BuildPart& other) const {
    if (kind != Coil || around == Ring || !(thick > 0)) return false;
    for (const int way : {first(), second()}) for (const double side : {-1.0, 1.0}) for (const double end : {-0.499, 0.0, 0.499}) for (const double part : {0.02, 0.5, 0.98}) {
        glm::dvec3 at_ = at;
        at_[way] += side * ((around == Round ? hole : (way == first() ? width : depth) / 2) + part * thick);
        at_[axis] += end * length;
        if (other.inside(at_)) return true;
    }
    return false;
}

bool BuildPart::inside(const dvec3& p) const {
    const dvec3 q = p - at;
    if (kind == Block) return std::fabs(q.x) <= width / 2 && std::fabs(q.y) <= height / 2 && std::fabs(q.z) <= depth / 2;
    if (kind == Cylinder) {
        double u, v, w;
        local(p, u, v, w);
        const double r = std::hypot(u, v);
        if (std::fabs(w) > length / 2 || r > radius || r < hole) return false;
        return !(gap > 0 && u > 0 && std::fabs(v) < gap / 2);
    }
    if (kind == Coil) { double r; bool wire; hollow(*this, p, r, wire); return wire; }
    if (kind == Sink || kind == Room) {
        if (std::fabs(q.x) > width / 2 || std::fabs(q.y) > height / 2 || std::fabs(q.z) > depth / 2) return false;
        if (kind == Room) return !indoors(p);
        if (q.y <= -height / 2 + leg) return true;
        const double x = axis == 0 ? q.z : q.x;
        for (const double f : fins()) if (std::fabs(x - f) <= thick / 2) return true;
        return false;
    }
    if (shape == Pot) {
        const double r = std::hypot(q.x, q.z), wall = potWall(), plate = potPlate();
        if (r > width / 2 || std::fabs(q.y) > height / 2) return false;
        if (r <= leg / 2) return !(gap > 0 && std::fabs(q.y) < gap / 2);
        return std::fabs(q.y) >= height / 2 - plate || r >= width / 2 - wall;
    }
    if (std::fabs(q.x) > width / 2 || std::fabs(q.y) > height / 2 || std::fabs(q.z) > depth / 2) return false;
    if (shape == E) {
        if (std::fabs(q.x) <= leg / 2) return !(gap > 0 && std::fabs(q.y) < gap / 2);
        return std::fabs(q.y) >= height / 2 - leg / 2 || std::fabs(q.x) >= width / 2 - leg / 2;
    }
    if (shape == U) return q.y <= -height / 2 + leg || std::fabs(q.x) >= width / 2 - leg;
    if (q.x > 0 && gap > 0 && std::fabs(q.y) < gap / 2) return false;
    return std::fabs(q.y) >= height / 2 - leg || std::fabs(q.x) >= width / 2 - leg;
}

bool BuildPart::indoors(const dvec3& p) const {
    const dvec3 q = p - at;
    return kind == Room && std::fabs(q.x) < width / 2 - thick && std::fabs(q.y) < height / 2 - thick && std::fabs(q.z) < depth / 2 - thick;
}
std::vector<double> BuildPart::fins() const {
    std::vector<double> out;
    const int n = std::clamp((int)std::lround(turns), 1, 200);
    const double wide = (axis == 0 ? depth : width) - thick;
    for (int i = 0; i < n; i++) out.push_back(n == 1 ? 0 : wide * ((double)i / (n - 1) - 0.5));
    return out;
}
dvec3 BuildPart::center() const {
    if (kind != Sink) return at;
    const double plate = leg * (axis == 0 ? depth : width), all = (height - leg) * thick * fins().size();
    return at + dvec3(0, (plate * (leg - height) / 2 + all * leg / 2) / (plate + all), 0);
}

bool BuildPart::aligned() const { return kind == Block || kind == Sink || kind == Room || (kind == Core && shape != Pot); }

void BuildPart::bounds(dvec3& low, dvec3& high) const {
    dvec3 half(width / 2, height / 2, depth / 2);
    if (kind == Core && shape == Pot) half.z = width / 2;
    if (kind == Cylinder) { half = dvec3(radius); half[axis] = length / 2; }
    if (kind == Coil) {
        if (around == Ring) { half = dvec3(radius + thick); half[axis] = length / 2 + thick; }
        else {
            half[first()] = (around == Round ? hole : width / 2) + thick;
            half[second()] = (around == Round ? hole : depth / 2) + thick;
            half[axis] = length / 2;
        }
    }
    low = at - half; high = at + half;
}

void BuildPart::planes(std::vector<double> (&out)[3]) const {
    dvec3 low, high;
    bounds(low, high);
    for (int k = 0; k < 3; k++) { out[k].push_back(low[k]); out[k].push_back(high[k]); }
    const auto both = [&](int k, double d) { out[k].push_back(at[k] - d); out[k].push_back(at[k] + d); };
    const auto slot = [&](int k) { if (gap > 0) { both(k, gap / 2); both(k, gap / 6); } };
    if (kind == Room) { both(0, width / 2 - thick); both(1, height / 2 - thick); both(2, depth / 2 - thick); }
    if (kind == Sink) { out[1].push_back(at.y - height / 2 + leg); const int k = axis == 0 ? 2 : 0; for (const double f : fins()) { out[k].push_back(at[k] + f - thick / 2); out[k].push_back(at[k] + f + thick / 2); } }
    if (kind == Core) {
        if (shape == Pot) { both(0, leg / 2); both(2, leg / 2); both(0, width / 2 - potWall()); both(2, width / 2 - potWall()); both(1, height / 2 - potPlate()); }
        else if (shape == E) { both(0, leg / 2); both(0, width / 2 - leg / 2); both(1, height / 2 - leg / 2); }
        else { both(0, width / 2 - leg); if (shape == U) out[1].push_back(at.y - height / 2 + leg); else both(1, height / 2 - leg); }
        if (shape != U) slot(1);
    }
    if (kind == Cylinder) { if (hole > 0) for (int k = 0; k < 3; k++) if (k != axis) both(k, hole); slot((axis + 2) % 3); }
    if (kind == Coil) {
        if (around == Ring) { both(axis, length / 2); for (int k = 0; k < 3; k++) if (k != axis) { both(k, radius); both(k, hole); if (hole > thick) both(k, hole - thick); } }
        else { both(first(), around == Round ? hole : width / 2); both(second(), around == Round ? hole : depth / 2); }
    }
}

void BuildPart::edges(std::vector<double> (&out)[3]) const {
    if (!(gap > 0) || kind == Block || kind == Coil || kind == Sink || kind == Room || (kind == Core && shape == U)) return;
    const auto both = [&](int k, double d) { out[k].push_back(at[k] - d); out[k].push_back(at[k] + d); };
    if (kind == Core) {
        both(1, gap / 2);
        if (shape == Window) { out[0].push_back(at.x + width / 2); out[0].push_back(at.x + width / 2 - leg); both(2, depth / 2); }
        else { both(0, leg / 2); both(2, shape == Pot ? leg / 2 : depth / 2); }
        return;
    }
    both((axis + 2) % 3, gap / 2); both(axis, length / 2);
    out[(axis + 1) % 3].push_back(at[(axis + 1) % 3] + radius); out[(axis + 1) % 3].push_back(at[(axis + 1) % 3] + hole);
}

dvec3 BuildPart::potential(const dvec3& p, double slack) const {
    double r;
    bool wire;
    dvec3 out(0);
    if (kind != Coil) return out;
    const double part = hollow(*this, p, r, wire, slack);
    if (part <= 0) return out;
    if (around != Ring) { out[axis] = part / length; return out; }
    double u, v, w;
    local(p, u, v, w);
    if (r <= 0) return out;
    out[(axis + 1) % 3] = -v / r * part / (2 * PI * r);
    out[(axis + 2) % 3] = u / r * part / (2 * PI * r);
    return out;
}

dvec3 BuildPart::density(const dvec3& p) const {
    double r;
    bool wire;
    if (kind != Coil) return dvec3(0);
    hollow(*this, p, r, wire);
    if (!wire) return dvec3(0);
    const double h = 1e-5 * thick;
    dvec3 d[3];
    for (int k = 0; k < 3; k++) { dvec3 e(0); e[k] = h; d[k] = (potential(p + e) - potential(p - e)) / (2 * h); }
    return {d[1].z - d[2].y, d[2].x - d[0].z, d[0].y - d[1].x};
}

double BuildPart::turnLength() const {
    if (kind != Coil) return 0;
    if (around == Round) return 2 * PI * (hole + thick / 2);
    return around == Ring ? 2 * (radius - hole + length) + PI * thick : 2 * (width + depth) + PI * thick;
}
double BuildPart::wireArea() const { return kind != Coil ? 0 : around == Ring ? PI * (hole * hole - std::pow(std::max(hole - thick, 0.0), 2)) : length * thick; }

double BuildPart::fill(double unit) const { return wire.copper > 0 ? turns * wire.area() / (wireArea() * unit * unit) : 0; }

// ------------------------------------------------------------------ Section

std::vector<std::string> Section::sides() const {
    const auto write = [](const char* format, double a, double b = 0, double c = 0) { char t[160]; std::snprintf(t, sizeof t, format, a, b, c); return std::string(t); };
    if (!ring) return {write("x-(%.15g)", center.x + half.x), write("(%.15g)-x", center.x - half.x), write("y-(%.15g)", center.y + half.y), write("(%.15g)-y", center.y - half.y)};
    std::vector<std::string> all = {write("(x-(%.15g))^2+(y-(%.15g))^2-(%.15g)", center.x, center.y, outer * outer)};
    if (inner > 0) all.push_back(write("(%.15g)-(x-(%.15g))^2-(y-(%.15g))^2", inner * inner, center.x, center.y));
    if (slot > 0) { all.push_back(write("(%.15g)-x", center.x)); all.push_back(write("y-(%.15g)", center.y + slot / 2)); all.push_back(write("(%.15g)-y", center.y - slot / 2)); }
    return all;
}

std::vector<Section> sectionOf(const BuildPart& b, bool round) {
    std::vector<Section> out;
    const dvec2 c(b.at);
    const auto box = [&](int role, double x0, double x1, double y0, double y1) {
        if (!(x1 > x0) || !(y1 > y0)) return;
        Section s;
        s.role = role; s.center = c + dvec2(x0 + x1, y0 + y1) / 2.0; s.half = dvec2(x1 - x0, y1 - y0) / 2.0;
        out.push_back(s);
    };
    const auto disc = [&](int role, double inner, double outer, double slot = 0) {
        if (!(outer > inner)) return;
        Section s;
        s.role = role; s.ring = true; s.center = c; s.inner = inner; s.outer = outer; s.slot = slot;
        out.push_back(s);
    };
    // Two sides of a body with a hole. The first one is the one whose current comes, or the right one when the drawing turns
    const auto sides = [&](bool vertical, double inner, double outer, double half, bool coil) {
        const int body = BuildPart::Core == b.kind ? Section::Body : coil ? Section::Forward : Section::Body, back = coil ? Section::Back : Section::Body;
        if (round) { box(body, inner, outer, -half, half); return; }
        if (vertical) { box(body, -outer, -inner, -half, half); box(back, inner, outer, -half, half); }
        else { box(body, -half, half, inner, outer); box(back, -half, half, -outer, -inner); }
    };
    dvec3 low, high;
    b.bounds(low, high);
    if (!(low.z <= 0 && high.z >= 0)) return out;
    const double W = b.width / 2, H = b.height / 2, L = b.leg, z = std::fabs(b.at.z);
    switch (b.kind) {
    case BuildPart::Block: box(Section::Body, -W, W, -H, H); break;
    case BuildPart::Room:
        box(Section::Body, -W, W, -H, H);
        if (z < b.depth / 2 - b.thick) box(Section::Air, -W + b.thick, W - b.thick, -H + b.thick, H - b.thick);
        break;
    case BuildPart::Sink: {
        box(Section::Body, -W, W, -H, -H + L);
        const std::vector<double> all = b.fins();
        if (b.axis != 0) for (const double f : all) box(Section::Body, f - b.thick / 2, f + b.thick / 2, -H + L, H);
        else for (const double f : all) if (std::fabs(b.at.z + f) <= b.thick / 2) { box(Section::Body, -W, W, -H + L, H); break; }
        break;
    }
    case BuildPart::Core: {
        box(Section::Body, -W, W, -H, H);
        const bool pot = b.shape == BuildPart::Pot;
        if (b.shape == BuildPart::E || pot) {
            const double wall = pot ? b.potWall() : L / 2, plate = pot ? b.potPlate() : L / 2;
            box(Section::Air, -W + wall, -L / 2, -H + plate, H - plate);
            box(Section::Air, L / 2, W - wall, -H + plate, H - plate);
            if (b.gap > 0) box(Section::Air, -L / 2, L / 2, -b.gap / 2, b.gap / 2);
        } else if (b.shape == BuildPart::U) box(Section::Air, -W + L, W - L, -H + L, H);
        else {
            box(Section::Air, -W + L, W - L, -H + L, H - L);
            if (b.gap > 0) box(Section::Air, W - L, W, -b.gap / 2, b.gap / 2);
        }
        break;
    }
    case BuildPart::Cylinder:
        if (b.axis == 2) { disc(Section::Body, b.hole, b.radius); if (b.gap > 0) disc(Section::Air, b.hole, b.radius, b.gap); }
        else {
            // The plane can be out of its center
            const double r = std::sqrt(std::max(b.radius * b.radius - z * z, 0.0)), h = b.hole > z ? std::sqrt(b.hole * b.hole - z * z) : 0;
            if (h > 0 || round) sides(b.axis == 1, h, r, b.length / 2, false);
            else if (b.axis == 1) box(Section::Body, -r, r, -b.length / 2, b.length / 2);
            else box(Section::Body, -b.length / 2, b.length / 2, -r, r);
        }
        break;
    case BuildPart::Coil:
        if (b.around == BuildPart::Ring) {
            if (b.axis != 2) break;                             // its turns cross the plane in another way
            disc(Section::Forward, std::max(b.hole - b.thick, 0.0), b.hole);
            disc(Section::Back, b.radius, b.radius + b.thick);
        } else if (b.axis != 2) {
            double inner = b.around == BuildPart::Round ? std::sqrt(std::max(b.hole * b.hole - z * z, 0.0)) : (b.axis == 1 ? b.width : b.width) / 2;
            double outer = b.around == BuildPart::Round ? std::sqrt(std::max(std::pow(b.hole + b.thick, 2) - z * z, 0.0)) : inner + b.thick;
            // Towards +x, its upper side comes. Towards +y, its left side does
            if (round && b.axis == 1) sides(true, inner, outer, b.length / 2, true);
            else sides(b.axis == 1, inner, outer, b.length / 2, true);
        }
        break;
    }
    return out;
}

// ------------------------------------------------------------------ Sizes

std::vector<Dimension> dimensionsOf(const BuildPart& b) {
    std::vector<Dimension> d;
    const bool ring = b.kind == BuildPart::Coil && b.around == BuildPart::Ring;
    if (b.kind == BuildPart::Core) {
        d = {{"w", "Width", "6", "From side to side, along x"}, {"h", "Height", "6", "From the bottom to the top, along y"},
             {"leg", "Leg", "1.2", b.shape == BuildPart::E || b.shape == BuildPart::Pot ? "Width of the central leg. The outer ones have half of its iron" : "Width of its legs"}};
        if (b.shape != BuildPart::Pot) d.push_back({"depth", "Depth", "2", "Along z: how thick the pile of sheets is"});
        if (b.shape != BuildPart::U) d.push_back({"gap", "Gap", "0", b.shape == BuildPart::Window ? "Of air, in the middle of its right leg" : "Of air, in the middle of the central leg"});
        if (b.shape != BuildPart::U) d.push_back({"contact", "Contact", "0", "What is left between its two halves when they are together, in all the legs. Clean ferrite has about 0.01 mm, and it is why a core without a gap has less inductance than its material says. In 3D"});
    } else if (b.kind == BuildPart::Block) d = {{"w", "Width", "2", "Along x"}, {"h", "Height", "1", "Along y"}, {"depth", "Depth", "2", "Along z"}};
    else if (b.kind == BuildPart::Cylinder) d = {{"radius", "Radius", "1", "Of its outside"}, {"hole", "Hole", "0", "Radius of the hole along its axis. With one it is a ring"},
             {"length", "Length", "3", "Along its axis"}, {"gap", "Gap", "0", "A cut in the ring, to one side"}};
    else if (b.kind == BuildPart::Sink) d = {{"w", "Width", "8", "Along x"}, {"h", "Height", "4", "Along y, from under its plate to the tips of its fins"}, {"depth", "Depth", "8", "Along z"},
             {"leg", "Plate", "0.6", "Thickness of the plate that has the fins"}, {"fins", "Fins", "12", "How many of them"}, {"thick", "thick", "0.1", "Thickness of each fin"}};
    else if (b.kind == BuildPart::Room) d = {{"w", "Width", "5", "Along x, with its walls"}, {"h", "Height", "2.7", "Along y, with its floor and its ceiling"}, {"depth", "Depth", "4", "Along z"}, {"thick", "Walls", "0.15", "Thickness of the walls, the floor and the ceiling. A block of air opens a door or a window"}};
    else if (ring) d = {{"hole", "Inner radius", "2", "Of the ring that it is wound on"}, {"radius", "Outer radius", "3", "Of the ring that it is wound on"},
             {"length", "Height", "1", "Of the ring, along its axis"}, {"thick", "Wire", "0.3", "Thickness of all its wire over the ring"}};
    else {
        if (b.around == BuildPart::Round) d = {{"hole", "Inner radius", "1", "Of its hole"}};
        else d = {{"w", "Hole", "1.4", b.axis == 0 ? "Size of its hole along y" : "Size of its hole along x"}, {"depth", "by", "2.2", b.axis == 2 ? "Size of its hole along y" : "Size of its hole along z"}};
        d.push_back({"thick", "Wire", "0.5", "Thickness of all its wire, from the hole to outside"});
        d.push_back({"length", "Length", "3", "Along its axis"});
    }
    d.push_back({"x", "x", "0", "Place of its center"}); d.push_back({"y", "y", "0", "Place of its center"}); d.push_back({"z", "z", "0", "Place of its center. The drawing in 2D is the cut at z = 0"});
    return d;
}

double& dimension(BuildPart& b, const std::string& name) {
    static double nothing;
    if (name == "w") return b.width;
    if (name == "h") return b.height;
    if (name == "depth") return b.depth;
    if (name == "leg") return b.leg;
    if (name == "gap") return b.gap;
    if (name == "contact") return b.contact;
    if (name == "radius") return b.radius;
    if (name == "hole") return b.hole;
    if (name == "length") return b.length;
    if (name == "thick") return b.thick;
    if (name == "fins") return b.turns;
    if (name == "x") return b.at.x;
    if (name == "y") return b.at.y;
    if (name == "z") return b.at.z;
    return nothing;
}

// ------------------------------------------------------------------ Faces

glm::vec3 materialColor(const std::string& m) {
    if (m == "copper") return {0.80f, 0.47f, 0.26f};
    if (m == "aluminium") return {0.76f, 0.78f, 0.81f};
    if (m == "iron" || m == "steel") return {0.50f, 0.54f, 0.60f};
    if (m == "sheets") return {0.56f, 0.61f, 0.69f};
    if (m == "ferrite") return {0.33f, 0.34f, 0.38f};
    if (m == "stainless") return {0.70f, 0.72f, 0.74f};
    if (m == "neodymium" || m == "ceramic" || m == "alnico") return {0.62f, 0.62f, 0.66f};
    if (m == "superconductor") return {0.25f, 0.32f, 0.44f};
    if (m == "water") return {0.35f, 0.60f, 0.85f};
    if (m == "glass") return {0.65f, 0.82f, 0.86f};
    if (m == "fr4") return {0.27f, 0.52f, 0.33f};
    if (m == "wood") return {0.66f, 0.50f, 0.32f};
    if (m == "tungsten") return {0.42f, 0.42f, 0.46f};
    if (m == "silicon") return {0.30f, 0.33f, 0.40f};
    if (m == "brick") return {0.70f, 0.42f, 0.33f};
    if (m == "concrete") return {0.66f, 0.66f, 0.64f};
    if (m == "wool") return {0.82f, 0.74f, 0.50f};
    return {0.72f, 0.70f, 0.66f};
}

namespace {
struct Builder {
    Model& model;
    int owner;
    double size;
    glm::vec3 paint;
    dvec3 middle, north;                         // of a magnet
    glm::vec3 colorAt(const dvec3& p) const {
        const double side = glm::dot(north, north) > 0 ? glm::dot(p - middle, north) : 0;
        return side == 0 ? paint : side > 0 ? glm::vec3(0.82f, 0.27f, 0.25f) : glm::vec3(0.27f, 0.43f, 0.78f);
    }
    void quad(const dvec3 (&p)[4], const dvec3 (&n)[4]) {
        const unsigned int first = (unsigned int)model.vertices.size();
        const glm::vec3 c = colorAt((p[0] + p[1] + p[2] + p[3]) / 4.0);
        for (int k = 0; k < 4; k++) { model.vertices.push_back({glm::vec3(p[k]), glm::vec3(n[k]), c}); model.owner.push_back(owner); }
        for (const unsigned int k : {0u, 1u, 2u, 0u, 2u, 3u}) model.indices.push_back(first + k);
    }
    // A rectangle, in squares. The number of them is even, so the two halves of a magnet have their own color
    void flat(const dvec3& corner, const dvec3& a, const dvec3& b, const dvec3& n) {
        const int i = 2 * std::clamp((int)std::ceil(glm::length(a) / size / 2), 1, 60), j = 2 * std::clamp((int)std::ceil(glm::length(b) / size / 2), 1, 60);
        for (int y = 0; y < j; y++) for (int x = 0; x < i; x++) {
            const auto at = [&](int s, int t) { return corner + a * ((double)s / i) + b * ((double)t / j); };
            quad({at(x, y), at(x + 1, y), at(x + 1, y + 1), at(x, y + 1)}, {n, n, n, n});
        }
    }
    void edge(const dvec3& a, const dvec3& b) { model.edges.push_back(glm::vec3(a)); model.edges.push_back(glm::vec3(b)); }
};
}

// The cells of a drawing in two coordinates that are full, as solid(middle), become a body. put(a, b, t): a place, where t goes through
// its depth, from 0 to 1. normal(da, db, a, b, t): the one of a wall
static std::vector<double> sorted(std::vector<double> v) {
    std::sort(v.begin(), v.end());
    std::vector<double> out;
    for (const double x : v) if (out.empty() || x - out.back() > 1e-9 * (v.back() - v.front())) out.push_back(x);
    return out;
}

template <class Solid> static void straightBody(Builder& b, const std::vector<double>& xs, const std::vector<double>& ys, double low, double high, const Solid& solid, const dvec3& at) {
    const int nx = (int)xs.size() - 1, ny = (int)ys.size() - 1;
    const auto full = [&](int i, int j) { return i >= 0 && j >= 0 && i < nx && j < ny && solid((xs[i] + xs[i + 1]) / 2, (ys[j] + ys[j + 1]) / 2); };
    const auto place = [&](double x, double y, double z) { return at + dvec3(x, y, z); };
    for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
        if (!full(i, j)) continue;
        const double x = xs[i], y = ys[j], dx = xs[i + 1] - x, dy = ys[j + 1] - y, dz = high - low;
        b.flat(place(x, y, low), {dx, 0, 0}, {0, dy, 0}, {0, 0, -1});
        b.flat(place(x, y, high), {dx, 0, 0}, {0, dy, 0}, {0, 0, 1});
        if (!full(i - 1, j)) { b.flat(place(x, y, low), {0, dy, 0}, {0, 0, dz}, {-1, 0, 0}); for (const double z : {low, high}) b.edge(place(x, y, z), place(x, y + dy, z)); }
        if (!full(i + 1, j)) { b.flat(place(x + dx, y, low), {0, dy, 0}, {0, 0, dz}, {1, 0, 0}); for (const double z : {low, high}) b.edge(place(x + dx, y, z), place(x + dx, y + dy, z)); }
        if (!full(i, j - 1)) { b.flat(place(x, y, low), {dx, 0, 0}, {0, 0, dz}, {0, -1, 0}); for (const double z : {low, high}) b.edge(place(x, y, z), place(x + dx, y, z)); }
        if (!full(i, j + 1)) { b.flat(place(x, y + dy, low), {dx, 0, 0}, {0, 0, dz}, {0, 1, 0}); for (const double z : {low, high}) b.edge(place(x, y + dy, z), place(x + dx, y + dy, z)); }
    }
    for (int j = 0; j <= ny; j++) for (int i = 0; i <= nx; i++) {              // a corner is not in the middle of a flat wall
        const bool q[] = {full(i - 1, j - 1), full(i, j - 1), full(i, j), full(i - 1, j)};
        const int count = q[0] + q[1] + q[2] + q[3];
        if (count % 2 || (count == 2 && q[0] == q[2])) b.edge(place(xs[i], ys[j], low), place(xs[i], ys[j], high));
    }
}

// The same, turned around an axis from the angle "from" to the angle "to"
template <class Solid> static void turnedBody(Builder& b, const std::vector<double>& rs, const std::vector<double>& ws, const Solid& solid, const dvec3& at, int axis, double from, double to) {
    const int nr = (int)rs.size() - 1, nw = (int)ws.size() - 1, steps = std::max(8, (int)std::ceil((to - from) / (2 * PI) * 72));
    const bool whole = to - from > 2 * PI - 1e-9;
    const auto full = [&](int i, int j) { return i >= 0 && j >= 0 && i < nr && j < nw && solid((rs[i] + rs[i + 1]) / 2, (ws[j] + ws[j + 1]) / 2); };
    const auto out = [&](double a) { dvec3 d(0); d[(axis + 1) % 3] = std::cos(a); d[(axis + 2) % 3] = std::sin(a); return d; };
    dvec3 up(0);
    up[axis] = 1;
    const auto place = [&](double r, double w, double a) { return at + out(a) * r + up * w; };
    for (int j = 0; j < nw; j++) for (int i = 0; i < nr; i++) {
        if (!full(i, j)) continue;
        const int parts = std::clamp((int)std::ceil((ws[j + 1] - ws[j]) / b.size), 1, 60), rings = std::clamp((int)std::ceil((rs[i + 1] - rs[i]) / b.size), 1, 40);
        for (int s = 0; s < steps; s++) {
            const double a = from + (to - from) * s / steps, c = from + (to - from) * (s + 1) / steps;
            for (const int side : {0, 1}) {
                const double r = rs[i + side], sign = side ? 1 : -1;
                if (r > 0 && !full(i + (side ? 1 : -1), j)) {
                    for (int k = 0; k < parts; k++) {
                        const double w0 = ws[j] + (ws[j + 1] - ws[j]) * k / parts, w1 = ws[j] + (ws[j + 1] - ws[j]) * (k + 1) / parts;
                        b.quad({place(r, w0, a), place(r, w0, c), place(r, w1, c), place(r, w1, a)}, {out(a) * sign, out(c) * sign, out(c) * sign, out(a) * sign});
                    }
                    for (const int end : {0, 1}) if (!full(i, j + (end ? 1 : -1))) b.edge(place(r, ws[j + end], a), place(r, ws[j + end], c));
                }
                const double w = ws[j + side];
                if (!full(i, j + (side ? 1 : -1))) for (int k = 0; k < rings; k++) {
                    const double r0 = rs[i] + (rs[i + 1] - rs[i]) * k / rings, r1 = rs[i] + (rs[i + 1] - rs[i]) * (k + 1) / rings;
                    b.quad({place(r0, w, a), place(r1, w, a), place(r1, w, c), place(r0, w, c)}, {up * sign, up * sign, up * sign, up * sign});
                }
            }
        }
        if (!whole) for (const double a : {from, to}) {
            const dvec3 n = (a == from ? -1.0 : 1.0) * glm::cross(up, out(a));
            b.flat(place(rs[i], ws[j], a), out(a) * (rs[i + 1] - rs[i]), up * (ws[j + 1] - ws[j]), n);
            const dvec3 p[] = {place(rs[i], ws[j], a), place(rs[i + 1], ws[j], a), place(rs[i + 1], ws[j + 1], a), place(rs[i], ws[j + 1], a)};
            for (int k = 0; k < 4; k++) b.edge(p[k], p[(k + 1) % 4]);
        }
    }
}

// Wires that go around a closed path. base(k), out(k): places of the path and where outside is. along: direction where the turns advance
template <class Base, class Out, class Along> static void wound(Builder& b, int count, int turns, double thick, const Base& base, const Out& out, const Along& along, bool closed) {
    const int round = 6;
    for (int t = 0; t < turns; t++) for (int q = 0; q < round; q++) for (int k = 0; k < count; k++) {
        const double low = -PI / 2 + PI * q / round, high = -PI / 2 + PI * (q + 1) / round;
        dvec3 p[4], n[4];
        const std::pair<int, double> corners[] = {{k, low}, {k + 1, low}, {k + 1, high}, {k, high}};
        for (int c = 0; c < 4; c++) {
            const int at = corners[c].first % count;
            const double angle = corners[c].second, advance = (t + 0.5 + 0.5 * std::sin(angle)) / turns;
            double half;                               // of a turn, as a length
            const dvec3 way = along(at, advance, half);
            const double r = std::min(half, thick * 0.6);
            const dvec3 o = out(at, advance);
            p[c] = base(at, advance) + o * (thick - r + r * std::cos(angle));
            n[c] = glm::normalize(o * std::cos(angle) + way * std::sin(angle));
        }
        b.quad(p, n);
    }
    (void)closed;
}

void addPart(Model& model, const BuildPart& part, int owner, double size, const dvec3& north) {
    Builder b{model, owner, size, materialColor(part.material), part.at, north};
    const BuildPart local = [&] { BuildPart p = part; p.at = dvec3(0); return p; }();
    const dvec3 at = part.at;
    if (part.kind == BuildPart::Block) return straightBody(b, {-part.width / 2, part.width / 2}, {-part.height / 2, part.height / 2}, -part.depth / 2, part.depth / 2, [](double, double) { return true; }, at);
    std::vector<double> planes[3];
    local.planes(planes);
    if (part.kind == BuildPart::Room) {
        straightBody(b, sorted(planes[0]), sorted(planes[1]), -part.depth / 2, part.depth / 2, [&](double x, double y) { return local.inside({x, y, 0}); }, at);
        for (const double side : {-1.0, 1.0}) straightBody(b, {-part.width / 2 + part.thick, part.width / 2 - part.thick}, {-part.height / 2 + part.thick, part.height / 2 - part.thick}, -part.thick / 2, part.thick / 2, [](double, double) { return true; }, at + dvec3(0, 0, side * (part.depth - part.thick) / 2));
        return;
    }
    if (part.kind == BuildPart::Sink) {
        const double h = part.height / 2, w = part.width / 2, z = part.depth / 2;
        straightBody(b, {-w, w}, {-h, -h + part.leg}, -z, z, [](double, double) { return true; }, at);
        for (const double f : part.fins()) {
            if (part.axis == 0) straightBody(b, {-w, w}, {-h + part.leg, h}, f - part.thick / 2, f + part.thick / 2, [](double, double) { return true; }, at);
            else straightBody(b, {f - part.thick / 2, f + part.thick / 2}, {-h + part.leg, h}, -z, z, [](double, double) { return true; }, at);
        }
        return;
    }
    if (part.kind == BuildPart::Core && part.shape != BuildPart::Pot)
        return straightBody(b, sorted(planes[0]), sorted(planes[1]), -part.depth / 2, part.depth / 2, [&](double x, double y) { return local.inside({x, y, 0}); }, at);
    if (part.kind == BuildPart::Core) {
        std::vector<double> rs = {0};
        for (const double x : planes[0]) if (x > 0) rs.push_back(x);
        return turnedBody(b, sorted(rs), sorted(planes[1]), [&](double r, double y) { return local.inside({r, y, 0}); }, at, 1, 0, 2 * PI);
    }
    if (part.kind == BuildPart::Cylinder) {
        const bool open = part.gap > 0 && part.hole > 0;
        const double half = open ? std::asin(std::min(part.gap / (part.hole + part.radius), 1.0)) : 0;
        return turnedBody(b, sorted({part.hole, part.radius}), {-part.length / 2, part.length / 2}, [](double, double) { return true; }, at, part.axis, half, 2 * PI - half);
    }
    // A coil. There are not as many turns as the real ones when they would not be seen
    dvec3 up(0);
    up[part.axis] = 1;
    if (part.around == BuildPart::Ring) {
        // Around the section of the ring
        std::vector<dvec2> path, away;
        const double r0 = part.hole, r1 = part.radius, h = part.length / 2;
        const dvec2 corners[] = {{r1, h}, {r0, h}, {r0, -h}, {r1, -h}};
        for (int c = 0; c < 4; c++) for (int k = 0; k <= 4; k++) { const double a = PI / 2 * (c + k / 4.0); path.push_back(corners[c]); away.push_back({std::cos(a), std::sin(a)}); }
        const int turns = std::clamp((int)std::lround(part.turns), 1, 60);
        const auto out = [&](double a) { dvec3 d(0); d[(part.axis + 1) % 3] = std::cos(a); d[(part.axis + 2) % 3] = std::sin(a); return d; };
        return wound(b, (int)path.size(), turns, part.thick, [&](int k, double s) { return at + out(2 * PI * s) * path[k].x + up * path[k].y; },
            [&](int k, double s) { return out(2 * PI * s) * away[k].x + up * away[k].y; },
            [&](int k, double s, double& half) { half = PI * path[k].x / turns; return glm::cross(up, out(2 * PI * s)); }, true);
    }
    std::vector<dvec3> path, away;
    const auto direction = [&](double c, double s) { dvec3 d(0); d[part.first()] = c; d[part.second()] = s; return d; };
    if (part.around == BuildPart::Round) for (int k = 0; k < 72; k++) { const double a = 2 * PI * k / 72; away.push_back(direction(std::cos(a), std::sin(a))); path.push_back(at + away.back() * part.hole); }
    else {
        const double x = part.width / 2, y = part.depth / 2;
        const dvec2 corners[] = {{x, y}, {-x, y}, {-x, -y}, {x, -y}};
        for (int c = 0; c < 4; c++) {
            for (int k = 0; k <= 8; k++) { const double a = PI / 2 * (c + k / 8.0); away.push_back(direction(std::cos(a), std::sin(a))); path.push_back(at + direction(corners[c].x, corners[c].y)); }
            const dvec2 next = corners[(c + 1) % 4];                                  // squares on the straight sides too
            const double a = PI / 2 * (c + 1), l = glm::length(next - corners[c]);
            const int parts = std::clamp((int)std::ceil(l / size), 1, 30);
            for (int k = 1; k < parts; k++) { const dvec2 p = glm::mix(corners[c], next, (double)k / parts); away.push_back(direction(std::cos(a), std::sin(a))); path.push_back(at + direction(p.x, p.y)); }
        }
    }
    const int n = (int)path.size(), turns = std::clamp((int)std::lround(part.turns), 1, 28);
    const auto shift = [&](double s) { return up * ((s - 0.5) * part.length); };
    wound(b, n, turns, part.thick, [&](int k, double s) { return path[k] + shift(s); }, [&](int k, double) { return away[k]; }, [&](int, double, double& half) { half = part.length / turns / 2; return up; }, true);
    for (int k = 0; k < n; k++) {
        const int m = (k + 1) % n;
        const int parts = std::clamp((int)std::ceil(part.length / size), 1, 40);
        for (int j = 0; j < parts; j++) {
            const double s = (double)j / parts, e = (double)(j + 1) / parts;
            if (path[k] != path[m] || part.around == BuildPart::Round) b.quad({path[k] + shift(s), path[m] + shift(s), path[m] + shift(e), path[k] + shift(e)}, {-away[k], -away[m], -away[m], -away[k]});
        }
        const double full = part.thick - std::min(part.length / turns / 2, part.thick * 0.6);
        for (const double s : {0.0, 1.0}) {
            const dvec3 out = up * (s > 0 ? 1.0 : -1.0);
            b.quad({path[k] + shift(s), path[m] + shift(s), path[m] + away[m] * full + shift(s), path[k] + away[k] * full + shift(s)}, {out, out, out, out});
        }
    }
}
