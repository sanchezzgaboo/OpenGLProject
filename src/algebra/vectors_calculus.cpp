// Derivatives with several variables: gradient, divergence, curl, laplacian, jacobian and hessian, in any of the usual coordinates
#include "algebra/vectors_parts.h"
#include "numeric/fit.h"
#include "numeric/matrices.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <mutex>
#include <numeric>
#include <optional>

using namespace several;

std::vector<std::string> Vectors::coordinatesOf(const Tensor& t, const std::vector<std::string>& fields) const {
    if (!fields.empty()) return fields;
    if (!t.basis.empty()) return t.basis;
    std::set<std::string> v;
    for (const NodePtr& c : t.cells) collectVariables(c, v, &functions_);
    const auto open = [&](const char* s) { return v.count(s) && !definitions_.count(s); };
    if (!v.count("x") && !v.count("y")) for (const char* r : {"r", "rho"}) if (open(r)) {
        if (open("theta") && open("phi")) return {r, "theta", "phi"};
        const char* angle = open("phi") ? "phi" : "theta";
        if (v.count("z") || t.cells.size() == 3) return {r, angle, "z"};
        return {r, angle};
    }
    if (is3D_ || v.count("z") || t.cells.size() == 3) return XYZ;
    return {"x", "y"};
}

// The length of a small step in each coordinate: 1, r and 1 in a cylinder
Vectors::Frame Vectors::frame(const std::vector<std::string>& n) const {
    Frame f;
    f.names = n;
    f.sizes.assign(n.size(), num(1));
    const Curved kind = curvedKind(n);
    f.curved = kind != Curved::No;
    if (kind == Curved::Circle || kind == Curved::Cylinder) f.sizes[1] = var(n[0]);
    if (kind == Curved::Sphere) {
        const std::string polar = polarAngle(n);
        for (const int i : {1, 2}) f.sizes[i] = n[i] == polar ? var(n[0]) : mul(var(n[0]), sine(polar));
        if (n[1] != polar) f.hand = -1;
    }
    return f;
}

Tensor Vectors::differential(const Node& n, const Names& names, std::vector<std::string>& coordinates) {
    if (n.args.size() != 1) throw ExpressionError(n.name + " needs one function");
    std::vector<std::string> fields;
    const auto saved = fields_;
    fields_ = &fields;
    struct Restore { std::vector<std::string>*& place; std::vector<std::string>* value; ~Restore() { place = value; } } restore{fields_, saved};
    // x, y and z are here the coordinates, although they are also values outside
    Tensor t = go(n.args[0], names);
    Names3 back;
    coordinates = coordinatesOf(t, fields);
    if (saved && saved->empty()) *saved = coordinates;
    const Frame f = frame(coordinates);
    if (Listening::on()) { Question q; q.what = n.name; q.names = coordinates; q.grids = {gridOf(t)}; q.text = f.curved ? "curved" : ""; Listening::tell(q); }
    const size_t size = coordinates.size();
    const auto d = [&](const NodePtr& c, size_t i) { return slope(c, coordinates[i]); };
    const auto clean = [&](Tensor out) { out = each(out, [&](const NodePtr& c) { return simple(c); }); out.solved = true; if (f.curved && !out.scalar()) { out.basis = coordinates; if (note.empty()) note = "The components follow the directions of the coordinates"; } return out; };
    NodePtr volume = num(1);
    for (const NodePtr& s : f.sizes) volume = mul(volume, s);
    const std::string help = " has " + std::to_string(size) + " coordinates";
    if (n.name == "jacobian" || (n.name == "grad" && !t.scalar())) {
        if (f.curved) throw ExpressionError("The jacobian is only calculated with x, y and z");
        const Nodes& v = vectorOf(t, n.name);
        Tensor out;
        out.rows = (int)v.size(); out.cols = (int)size;
        for (const NodePtr& c : v) for (size_t i = 0; i < size; i++) out.cells.push_back(d(c, i));
        return clean(out);
    }
    if (n.name == "grad") {
        if (size < 2) throw ExpressionError("The gradient needs a function with two or three variables");
        Nodes out;
        for (size_t i = 0; i < size; i++) out.push_back(div(d(t.cells[0], i), f.sizes[i]));
        return clean(column(out));
    }
    if (n.name == "hessian") {
        if (!t.scalar() || f.curved) throw ExpressionError("The hessian needs a function of x, y and z whose value is a number");
        Tensor out;
        out.rows = out.cols = (int)size;
        for (size_t i = 0; i < size; i++) for (size_t k = 0; k < size; k++) out.cells.push_back(d(d(t.cells[0], i), k));
        return clean(out);
    }
    const auto laplace = [&](const NodePtr& c) {
        NodePtr s = num(0);
        for (size_t i = 0; i < size; i++) s = add(s, d(mul(div(volume, mul(f.sizes[i], f.sizes[i])), d(c, i)), i));
        return div(s, volume);
    };
    if (n.name == "laplacian") {
        if (!t.scalar() && f.curved) throw ExpressionError("The laplacian of a vector is only calculated with x, y and z");
        return clean(each(t, laplace));
    }
    if (t.scalar()) throw ExpressionError(n.name == "div" ? "The divergence needs a vector field, such as (x y, y^2)" : "The curl needs a vector field, such as (-y, x)");
    const Nodes& v = vectorOf(t, n.name);
    if (v.size() != size) throw ExpressionError("The field has " + std::to_string(v.size()) + " components, and the space" + help);
    if (n.name == "div") {
        NodePtr s = num(0);
        for (size_t i = 0; i < size; i++) s = add(s, d(mul(div(volume, f.sizes[i]), v[i]), i));
        return clean(scalar(div(s, volume)));
    }
    const auto turn = [&](size_t i, size_t k) { return sub(d(mul(f.sizes[k], v[k]), i), d(mul(f.sizes[i], v[i]), k)); };
    if (size == 2) return clean(scalar(div(turn(0, 1), volume)));
    Nodes out;
    for (size_t i = 0; i < 3; i++) out.push_back(mul(num(f.hand), div(mul(f.sizes[i], turn((i + 1) % 3, (i + 2) % 3)), volume)));
    return clean(column(out));
}

// The same field, with its components and its places in x, y and z
Tensor Vectors::cartesian(const Tensor& t, const std::vector<std::string>& n) const {
    const Curved kind = curvedKind(n);
    if (kind == Curved::No) {
        Nodes places;
        for (size_t i = 0; i < n.size() && i < 3; i++) places.push_back(var(XYZ[i]));
        if (n.size() > 3) throw ExpressionError("A field has two or three coordinates");
        return each(t, [&](const NodePtr& c) { return renamedIn(c, n, places); });
    }
    const NodePtr x = var("x"), y = var("y"), z = var("z"), flat = fun("sqrt", add(power(x, 2), power(y, 2))), angle = callBuiltin("atan", {y, x});
    const bool sphere = kind == Curved::Sphere;
    const NodePtr radius = sphere ? fun("sqrt", add(add(power(x, 2), power(y, 2)), power(z, 2))) : flat;
    const std::string polar = sphere ? polarAngle(n) : "";
    Nodes places;
    std::vector<Nodes> units;
    for (size_t i = 0; i < n.size(); i++) {
        if (i == 0) { places.push_back(radius); units.push_back(sphere ? Nodes{div(x, radius), div(y, radius), div(z, radius)} : Nodes{div(x, flat), div(y, flat), num(0)}); }
        else if (n[i] == "z") { places.push_back(z); units.push_back({num(0), num(0), num(1)}); }
        else if (sphere && n[i] == polar) { places.push_back(fun("acos", div(z, radius))); units.push_back({div(mul(x, z), mul(radius, flat)), div(mul(y, z), mul(radius, flat)), neg(div(flat, radius))}); }
        else { places.push_back(angle); units.push_back({neg(div(y, flat)), div(x, flat), num(0)}); }
    }
    Tensor out = each(t, [&](const NodePtr& c) { return renamedIn(c, n, places); });
    out.basis.clear();
    if (t.scalar() || t.cells.size() != n.size()) return out;
    Nodes cells;
    for (size_t k = 0; k < (n.size() == 2 ? 2 : 3); k++) {
        NodePtr s = num(0);
        for (size_t i = 0; i < n.size(); i++) s = add(s, mul(out.cells[i], units[i][k]));
        cells.push_back(simple(s));
    }
    out.cells = cells;
    out.rows = (int)cells.size();
    return out;
}
