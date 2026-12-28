// The regions of the list as pieces of a material
#include "document/graph.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <set>

// value is false where the result is not a number: {0 < y < 2} becomes 0 - y and y - 2, which are negative inside
static bool conditionSides(const NodePtr& n, std::vector<NodePtr>& sides) {
    if (n->type != Node::Type::Compare) return false;
    const NodePtr &a = n->args[0], &b = n->args[1];
    const auto minus = [](const NodePtr& x, const NodePtr& y) { return makeNode(Node::Type::Binary, "", {x, y}, '-'); };
    switch (n->op) {
    case '&': return conditionSides(a, sides) && conditionSides(b, sides);
    case '<': case 'L': sides.push_back(minus(a, b)); return true;
    case '>': case 'G': sides.push_back(minus(b, a)); return true;
    }
    return false;
}

std::vector<NodePtr> regionSides(const Expression& e) {
    const auto variable = [](const char* name) { return makeNode(Node::Type::Variable, name, {}); };
    std::vector<NodePtr> sides;
    // The restrictions become sides, so the mesh knows exactly where their borders are
    NodePtr f = rewrite(e.function, [&](const NodePtr& n) -> NodePtr {
        if (n->type != Node::Type::Choose) return nullptr;
        // {a, b} is where a or b is true: one side, the least of the largest sides of each one
        std::vector<const Node*> cases;
        const Node* c = n.get();
        for (; c->type == Node::Type::Choose; c = c->args[2].get()) cases.push_back(c);
        if (c->type != Node::Type::Number || !std::isnan(c->value)) return nullptr;
        NodePtr least;
        for (const Node* one : cases) {
            std::vector<NodePtr> some;
            if (!conditionSides(one->args[0], some)) return n;
            if (cases.size() == 1) { sides.insert(sides.end(), some.begin(), some.end()); return one->args[1]; }
            NodePtr most = some[0];
            for (size_t i = 1; i < some.size(); i++) most = callBuiltin("max", {most, some[i]});
            least = least ? callBuiltin("min", {least, most}) : most;
        }
        sides.push_back(least);
        NodePtr value = cases.back()->args[1];
        bool same = true;
        for (const Node* one : cases) same = same && one->args[1]->type == Node::Type::Number && value->type == Node::Type::Number && one->args[1]->value == value->value;
        if (!same) for (size_t i = cases.size() - 1; i-- > 0;) value = makeNode(Node::Type::Choose, "", {cases[i]->args[0], cases[i]->args[1], value});
        return value;
    });
    int sign = -e.inequality;                                        // 1: inside where f is negative
    if (e.kind == Kind::CurveY || e.kind == Kind::CurveX) f = makeNode(Node::Type::Binary, "", {variable(e.kind == Kind::CurveY ? "y" : "x"), f}, '-');
    static const int max = callBuiltin("max", {f, f})->builtin;
    const std::function<void(const NodePtr&)> split = [&](const NodePtr& n) {
        if (sign > 0 && n->type == Node::Type::Call && n->builtin == max && n->args.size() == 2) { split(n->args[0]); split(n->args[1]); }
        else if (n->type == Node::Type::Binary && n->op == '*' && n->args[1]->type == Node::Type::Number && n->args[1]->value == 1) split(n->args[0]);
        else sides.push_back(sign > 0 ? n : makeNode(Node::Type::Negate, "", {n}));
    };
    split(f);
    return sides;
}

// ------------------------------------------------------------------ Parts and cuts

int Graph::addPart(const std::string& part, const std::string& name, const std::map<std::string, std::string>& sizes) {
    const int at = add(name);
    Expression& e = expressions[at];
    e.start = sizes;
    e.start["part"] = part;
    return at;
}

void Graph::addCut(const glm::dvec3& from, const glm::dvec3& to) {
    Expression& e = expressions[add("")];
    e.start["cut"] = "1";
    static const char* const names[] = {"ax", "ay", "az", "bx", "by", "bz"};
    for (int k = 0; k < 6; k++) { char t[40]; std::snprintf(t, sizeof t, "%.6g", k < 3 ? from[k] : to[k - 3]); e.start[names[k]] = t; }
}

void Graph::analyzeCuts(const std::function<double(const std::string&)>& number) {
    std::set<std::string> names;
    for (const auto& [name, f] : functions) names.insert(name);
    for (Expression& e : expressions) {
        e.cut = nullptr;
        if (!e.isCut()) continue;
        e.kind = Kind::Cut;
        const auto line = std::make_shared<Expression::Line>();
        for (int k = 0; k < 6; k++) {
            static const char* const texts[] = {"ax", "ay", "az", "bx", "by", "bz"};
            const auto it = e.start.find(texts[k]);
            const double v = it == e.start.end() || it->second.find_first_not_of(' ') == std::string::npos ? 0 : number(it->second);
            (k < 3 ? line->from : line->to)[k % 3] = v;
        }
        for (int k = 0; k < 3; k++) if (!std::isfinite(line->from[k] + line->to[k])) e.note = "Its ends must be numbers, or names of sliders";
        if (e.note.empty() && line->from == line->to) e.note = "Its two ends are the same place";
        if (!e.note.empty()) continue;
        if (e.text.find_first_not_of(" \t") != std::string::npos) try {
            const Statement s = parseStatement(e.text, names, options);
            const NodePtr f = s.rhs ? s.rhs : s.lhs;
            if (!f || !s.point.empty()) throw ExpressionError("Write a formula of x, y, z or s, the distance from its start");
            Values values = constants;
            values.emplace("mu_0", 4e-7 * 3.14159265358979323846);
            std::set<std::string> used;
            collectVariables(f, used, &functions);
            for (const char* own : {"x", "y", "z", "s"}) used.erase(own);
            for (const std::string& u : used) if (!values.count(u)) throw ExpressionError(u + " has no value. Write a line such as " + u + " = 1");
            for (const char* own : {"x", "y", "z", "s"}) values.erase(own);
            line->formula = Tape::build(f, values, functions, {"x", "y", "z", "s"});
            if (!line->formula) throw ExpressionError("This formula is too complex to be compared");
            line->content = contentOf(f, values, functions);
        } catch (const ExpressionError& error) { e.note = error.what(); }
        e.cut = line;
    }
}

// Around the leg of a core that has the largest free length, and that does not have another coil
std::string Graph::fitCoil(Expression& coil) {
    const auto write = [](double v) { char t[40]; std::snprintf(t, sizeof t, "%.4g", v); return std::string(t); };
    struct Leg { double x, y, width, depth, length, room, z; bool round; };
    std::vector<Leg> legs;
    for (const Expression& e : expressions) if (e.part && e.visible && e.id != coil.id) {
        const BuildPart& p = *e.part;
        if (p.kind == BuildPart::Core) {
            const double plate = p.shape == BuildPart::Pot ? p.potPlate() : p.shape == BuildPart::E ? p.leg / 2 : p.leg, inner = p.height - 2 * plate;
            const double wall = p.shape == BuildPart::Pot ? p.potWall() : p.shape == BuildPart::E ? p.leg / 2 : p.leg;
            if (p.shape == BuildPart::E || p.shape == BuildPart::Pot) legs.push_back({p.at.x, p.at.y, p.leg, p.depth, inner, (p.width - p.leg) / 2 - wall, p.at.z, p.shape == BuildPart::Pot});
            else for (const double side : {-1.0, 1.0}) legs.push_back({p.at.x + side * (p.width - p.leg) / 2, p.shape == BuildPart::U ? p.at.y + p.leg / 2 : p.at.y, p.leg, p.depth, p.shape == BuildPart::U ? p.height - p.leg : inner, (p.width - 2 * p.leg) / 2, p.at.z, false});
        } else if (p.kind == BuildPart::Cylinder && p.axis == 1) legs.push_back({p.at.x, p.at.y, 2 * p.radius, 2 * p.radius, p.length, p.radius, p.at.z, true});
        else if (p.kind == BuildPart::Cylinder && p.axis == 2 && p.hole > 0) {
            coil.start["around"] = "ring"; coil.start["axis"] = "z"; coil.start["hole"] = write(p.hole); coil.start["radius"] = write(p.radius); coil.start["length"] = write(p.length);
            coil.start["thick"] = write(std::min(0.2 * p.hole, 0.4 * (p.radius - p.hole)));
            coil.start["x"] = write(p.at.x); coil.start["y"] = write(p.at.y); coil.start["z"] = write(p.at.z);
            return "";
        } else if (p.kind == BuildPart::Block) legs.push_back({p.at.x, p.at.y, p.width, p.depth, p.height, p.width / 2, p.at.z, false});
    }
    if (legs.empty()) return "There is no core to put it on. Add one first";
    const Leg* best = nullptr;
    double outer = 0;                                                            // of the coils that this leg already has
    for (const Leg& l : legs) {
        double here = 0;
        for (const Expression& e : expressions) if (e.part && e.id != coil.id && e.part->kind == BuildPart::Coil && std::fabs(e.part->at.x - l.x) < l.width / 2 && std::fabs(e.part->at.y - l.y) < l.length / 2)
            here = std::max(here, (e.part->around == BuildPart::Round ? e.part->hole : e.part->width / 2) + e.part->thick - l.width / 2);
        if (!best || here < outer - 1e-9) { best = &l; outer = here; }
    }
    const Leg& l = *best;
    const double gap = 0.06 * l.width, room = l.room - outer - 2 * gap;
    if (room < 0.1 * gap) return "There is no space left around the legs of the core";
    const auto has = [&](const char* name) { const auto it = coil.start.find(name); return it != coil.start.end() && it->second.find_first_not_of(' ') != std::string::npos; };
    if (has("wire")) { if (outer > 0) coil.start["over"] = write(0.02 * l.width); else coil.start.erase("over"); }
    coil.start["axis"] = "y";
    coil.start["around"] = l.round ? "round" : "square";
    const double inside = l.width + 2 * (outer + gap);
    if (l.round) coil.start["hole"] = write(inside / 2);
    else { coil.start["w"] = write(inside); coil.start["depth"] = write(l.depth + 2 * (outer + gap)); }
    coil.start["thick"] = write(std::min(room * 0.45, 0.8 * l.width));
    coil.start["length"] = write(l.length * 0.9);
    coil.start["x"] = write(l.x); coil.start["y"] = write(l.y); coil.start["z"] = write(l.z);
    return "";
}

void Graph::analyzeParts(const std::function<double(const std::string&)>& number) {
    const auto written = [](const std::string& s) { return s.find_first_not_of(' ') != std::string::npos; };
    double depth = 0, blocks = 0;
    mat.cut = written(mat.cutAt) ? number(mat.cutAt) : 0;
    if (!std::isfinite(mat.cut)) mat.cut = 0;
    for (Expression& e : expressions) {
        e.part = nullptr; e.sections.clear();
        if (!e.isPart()) continue;
        e.kind = Kind::Part;
        const auto word = [&](const char* name) { const auto it = e.start.find(name); return it == e.start.end() ? std::string() : it->second; };
        BuildPart p;
        p.id = e.id;
        const std::string kind = word("part"), shape = word("shape"), around = word("around"), axis = word("axis");
        p.kind = kind == "core" ? BuildPart::Core : kind == "cylinder" ? BuildPart::Cylinder : kind == "coil" ? BuildPart::Coil : kind == "sink" ? BuildPart::Sink : kind == "room" ? BuildPart::Room : BuildPart::Block;
        p.shape = shape == "e" ? BuildPart::E : shape == "u" ? BuildPart::U : shape == "pot" ? BuildPart::Pot : BuildPart::Window;
        p.around = around == "round" ? BuildPart::Round : around == "ring" ? BuildPart::Ring : BuildPart::Square;
        p.axis = axis == "x" ? 0 : axis == "z" ? 2 : 1;
        p.gap = p.contact = 0;
        const std::string of = word("of");
        p.material = written(of) ? of : p.kind == BuildPart::Coil ? "copper" : p.kind == BuildPart::Core ? "sheets" : p.kind == BuildPart::Sink ? "aluminium" : p.kind == BuildPart::Room ? "brick" : "steel";
        for (const Dimension& d : dimensionsOf(p)) {
            const std::string text = word(d.name);
            const double v = written(text) ? number(text) : std::atof(d.usual);
            const bool place = !d.name[1];
            if (!std::isfinite(v) || (!place && v < 0)) { if (e.note.empty()) e.note = std::string(d.label) + (std::isfinite(v) ? " cannot be negative" : " must be a number, or a formula with sliders"); }
            else dimension(p, d.name) = v;
        }
        if (written(word("turns"))) { const double t = number(word("turns")); if (t > 0) p.turns = t; } else if (p.kind != BuildPart::Sink) p.turns = 100;
        // What cannot be built
        std::string wrong;
        if (p.kind == BuildPart::Coil && written(word("wire"))) {
            const double unit = mat.unit == 0 ? 1 : mat.unit == 1 ? 0.01 : 0.001;
            p.wire.copper = wireDiameter(word("wire"), [](const std::string& t, void* f) { return (*(const std::function<double(const std::string&)>*)f)(t); }, (void*)&number);
            if (const double n = written(word("strands")) ? number(word("strands")) : 1; n >= 1 && n < 1e6) p.wire.strands = (int)std::lround(n);
            if (isFoil(word("wire"))) { p.wire.wide = p.length * unit; p.wire.strands = 1; }
            if (!(p.wire.copper > 0)) wrong = "Its wire must be a gauge, as AWG 24, a diameter in mm, or foil 0.2";
            else if (p.wire.wide > 0 && p.around == BuildPart::Ring) wrong = "A foil cannot go through the hole of a ring";
            else {
                if (p.around != BuildPart::Ring && written(word("over"))) if (const double v = number(word("over")); v >= 0) p.over = v;
                if (p.over >= 0) {
                    const BuildPart* below = nullptr;
                    for (const Expression& q : expressions) {
                        if (q.id == e.id) break;
                        if (q.part && q.visible && q.part->kind == BuildPart::Coil && q.part->axis == p.axis && q.part->around == p.around && glm::length(q.part->at - p.at) < 1e-6 * (1 + glm::length(p.at))) below = q.part.get();
                    }
                    if (!below) wrong = "There is no coil under it, at the same place. Write its hole, or remove the insulation";
                    else { p.width = below->width + 2 * (below->thick + p.over); p.depth = below->depth + 2 * (below->thick + p.over); p.hole = below->hole + below->thick + p.over; }
                }
                p.layers = p.around == BuildPart::Ring ? layersInRing(p.wire, p.turns, p.hole * unit) : layersOf(p.wire, p.turns, p.length * unit);
                p.thick = p.layers.thick / unit;
                if (p.layers.count == 0) wrong = "These turns do not fit in the hole of the ring. Use fewer turns or a thinner wire";
                else if (p.around != BuildPart::Ring && !(p.wire.wide > 0) && p.wire.outer() > p.length * unit) wrong = "This wire is thicker than the length of the coil";
            }
        }
        if (p.kind == BuildPart::Core) {
            const bool two = p.shape == BuildPart::E || p.shape == BuildPart::Pot;
            if (!(p.width > 0 && p.height > 0 && p.depth > 0 && p.leg > 0)) wrong = "Its sizes must be larger than 0";
            else if (p.width <= 2 * p.leg || (two ? p.height <= p.leg : p.height <= (p.shape == BuildPart::U ? 1 : 2) * p.leg)) wrong = "There is no space for the wire: make it larger, or its legs thinner";
            else if (p.gap >= p.height - (two ? p.leg : 2 * p.leg)) wrong = "The gap is as long as its leg";
        } else if (p.kind == BuildPart::Block) { if (!(p.width > 0 && p.height > 0 && p.depth > 0)) wrong = "Its sizes must be larger than 0"; }
        else if (p.kind == BuildPart::Cylinder) { if (!(p.radius > p.hole && p.length > 0)) wrong = p.length > 0 ? "The hole is larger than the cylinder" : "Its length must be larger than 0"; }
        else if (p.kind == BuildPart::Room) { if (!(p.thick > 0 && std::min({p.width, p.height, p.depth}) > 2 * p.thick)) wrong = "There is no space between its walls"; }
        else if (p.kind == BuildPart::Sink) {
            if (!(p.width > 0 && p.height > p.leg && p.depth > 0 && p.leg > 0 && p.thick > 0 && p.turns >= 1)) wrong = "Its sizes must be larger than 0, and its height larger than its plate";
            else if (std::lround(p.turns) * p.thick >= (p.axis == 0 ? p.depth : p.width)) wrong = "There is no space between its fins";
        }
        else if (!(p.thick > 0 && p.length > 0)) wrong = "Its sizes must be larger than 0";
        else if (p.around == BuildPart::Ring ? !(p.radius > p.hole && p.hole > 0) : p.around == BuildPart::Round ? !(p.hole > 0) : !(p.width > 0 && p.depth > 0)) wrong = "Its hole must be larger than 0";
        else if (p.around == BuildPart::Ring && p.thick > p.hole) wrong = "The wire does not fit in the hole of the ring";
        if (!wrong.empty()) { e.note = wrong; continue; }
        e.part = std::make_shared<BuildPart>(p);
        const bool round = mat.round && mat.study != FemProblem::Wave;
        if (!mat.space || !round) {
            BuildPart seen = p;
            if (!mat.space && !round) seen.at.z -= mat.cut;
            e.sections = sectionOf(seen, round && !mat.space);
        }
        if (!mat.space && e.note.empty()) {
            if (e.sections.empty()) e.note = p.kind == BuildPart::Coil && p.around == BuildPart::Ring ? "Its turns are not cut by this plane. Use the axis z, or 3D" : p.kind == BuildPart::Coil && p.axis == 2 ? "Its turns are in this plane, so they are only seen in 3D" : "The cut does not go through it, so in 2D it is not there. Write another z in Cut at, or see it in 3D";
            else if (p.kind == BuildPart::Sink && p.axis == 0 && !round && e.sections.size() == 1) e.note = "The cut goes between two fins, so in 2D it is only a plate. The air passes between them in 3D";
            else if (round && p.kind == BuildPart::Coil && p.axis != 1) e.note = "In a round drawing its axis must be y";
        }
        if (e.visible && p.kind == BuildPart::Core && p.shape != BuildPart::Pot) depth = std::max(depth, p.depth);
        if (e.visible && p.kind == BuildPart::Block) blocks = std::max(blocks, p.depth);
        if (e.visible && p.kind == BuildPart::Coil && p.around == BuildPart::Square && !depth) blocks = std::max(blocks, p.depth);
    }
    // Against the iron of a core that it goes around
    for (Expression& e : expressions) if (e.part && e.part->kind == BuildPart::Coil && e.part->wire.copper > 0 && e.part->around != BuildPart::Ring) {
        const BuildPart& p = *e.part;
        for (const Expression& q : expressions) if (q.part && q.visible && q.part->kind == BuildPart::Core && e.note.empty()) {
            if (p.hits(*q.part)) { char t[160]; std::snprintf(t, sizeof t, "It does not fit in the core: it has %d layers of wire, that are %.3g thick. Use a thinner wire, fewer turns or a larger core", p.layers.count, p.thick); e.note = t; }
        }
    }
    partDepth_ = depth > 0 ? depth : blocks;
}

MaterialRequest Graph::pieces() const {
    MaterialRequest r;
    r.options = mat;
    if (mat.space) {
        const bool gas = r.options.study == FemProblem::Gas;
        if (r.options.study != FemProblem::Wave && r.options.study != FemProblem::Heat && r.options.study != FemProblem::Air && !gas) r.options.study = FemProblem::Magnetic;
        r.options.round = false;
        for (const Expression& e : expressions) if (e.part && e.piece && e.visible) { r.pieces.push_back(*e.piece); r.parts.push_back(*e.part); }
        // Only the gas can also have regions, such as x^2 + y^2 + z^2 < 1
        if (gas) for (const Expression& e : expressions) if (!e.part && e.piece && e.visible) { r.pieces.push_back(*e.piece); r.parts.emplace_back(); }
        return r;
    }
    // The windows of a core are air, so all the other parts go over it
    for (const bool core : {true, false}) for (const Expression& e : expressions) if (e.part && e.piece && e.visible && !e.sections.empty() && (e.part->kind == BuildPart::Core) == core) {
        r.pieces.push_back(*e.piece);
        for (const auto& q : e.more) r.pieces.push_back(*q);
    }
    for (const Expression& e : expressions) if (e.piece && !e.part && e.visible) r.pieces.push_back(*e.piece);
    return r;
}

void Graph::analyzePieces(const std::function<double(const std::string&)>& number) {
    const auto written = [](const std::string& s) { return s.find_first_not_of(' ') != std::string::npos; };
    const auto option = [&](const std::string& text, double usual, double low, double high) { if (!written(text)) return usual; const double v = number(text); return std::isfinite(v) ? std::clamp(v, low, high) : usual; };
    if (!mat.space && mat.study == FemProblem::Air) mat.study = FemProblem::Gas;             // in the plane there is only the film
    mat.length = option(mat.depth, partDepth_, 0, 1e9);
    mat.look.offset = option(mat.look.at, 0, -1e9, 1e9);
    mat.hertz = option(mat.frequency, 0, 0, 1e12);
    const bool wave = mat.study == FemProblem::Wave;
    if (wave && !(mat.hertz > 0)) mat.hertz = 1e9;
    // Without currents, something has to arrive
    const bool sources = std::any_of(expressions.begin(), expressions.end(), [&](const Expression& e) { return e.visible && ((e.inequality && !e.part && !mat.space) || (e.part && mat.space)) && (written(e.current) || (e.part && e.part->kind == BuildPart::Coil)); });
    mat.strength = option(mat.arrives, mat.bends() ? 10 : sources || mat.airy() ? 0 : 1, -1e9, 1e9);
    mat.angle = option(mat.direction, 0, -1e6, 1e6) * 3.14159265358979323846 / 180;
    {
        const double high = option(mat.high, 45, 0, 90) * 3.14159265358979323846 / 180, from = option(mat.from, 0, -1e6, 1e6) * 3.14159265358979323846 / 180;
        mat.light = mat.airy() ? option(mat.sun, 0, 0, 1e6) * glm::dvec3(std::cos(high) * std::cos(from), std::sin(high), std::cos(high) * std::sin(from)) : glm::dvec3(0);
        for (int k = 0; k < 3; k++) if (std::fabs(mat.light[k]) < 1e-9 * glm::length(mat.light)) mat.light[k] = 0;
    }
    mat.outside = {option(mat.outsideX, 0, -1e9, 1e9), option(mat.outsideY, 0, -1e9, 1e9)};
    mat.celsius = option(mat.air, 20, -273, 5000);
    mat.exchange = option(mat.cooling, 10, 1e-6, 1e7);
    mat.top = option(mat.scale, 0, 0, 1e12);
    mat.falls = option(mat.weight, 9.81, -1e6, 1e6); mat.damped = option(mat.damping, 2, 0, 100) / 100; mat.more = option(mat.times, 0, 0, 1e12); mat.floor = option(mat.floorAt, NAN, -1e9, 1e9);
    if (mat.vibrates && mat.bends()) mat.evolves = false;
    if (mat.pushes == MaterialOptions::Wind && mat.round && mat.bends()) mat.pushes = MaterialOptions::Nothing;       // only in the plane
    if (mat.bends() && mat.space) mat.study = FemProblem::Magnetic;       // only in the plane
    for (int k = 0; k < 6; k++) mat.around[k] = option(mat.edges[k], NAN, -1e9, 1e9);
    mat.rows = option(mat.lineCount, 0, 1, 200); mat.thicker = option(mat.sticky, 1, 1e-6, 1e9);
    mat.gasSpan = option(mat.span, 0, 0, 1e9); mat.pictures = option(mat.steps, 0, 0, 5000); mat.lasts = option(mat.pace, 10, 0.1, 3600);
    mat.faster = option(mat.hurry, 0, 0, 1e9);
    const bool magnetic = mat.uses(FemProblem::Magnetic);
    mat.lapse = option(mat.span, magnetic ? mat.hertz > 0 ? 5 / mat.hertz : 0.1 : 3600, 1e-12, 1e12);
    if (mat.bends()) mat.lapse = option(mat.span, 0, 1e-12, 1e12);          // 0: some turns of its first way to vibrate
    mat.on = option(mat.pulse, 100, 1, 100) / 100;
    mat.parts = option(mat.steps, 0, 0, 20000);
    static const std::vector<std::string> names = {"turns", "angle", "remanence", "mu", "saturation", "conductivity", "epsilon", "conduction", "volts", "free", "charge", "watts", "hot", "phase", "winding", "feed", "ohms", "farads", "holdx", "holdy", "pullx", "pully", "press", "young", "poisson", "expands", "strength", "begins", "capacity", "speed", "density", "pressure", "emissivity", "absorbs", "smoke", "burst"};
    for (Expression& e : expressions) {
        e.piece = nullptr; e.more.clear();
        if (!e.part && (!e.inequality || !e.function)) continue;
        auto piece = std::make_shared<MaterialPiece>();
        piece->id = e.id;
        piece->color = colorOf(e, baseTheme(0));             // its smoke is the same one with any theme
        const auto of = e.start.find("of");
        piece->material = findMaterial(e.part ? e.part->material : of == e.start.end() ? "" : of->second).id;
        if (written(e.current)) piece->amounts["current"] = number(e.current);
        for (const std::string& name : names) if (const auto it = e.start.find(name); it != e.start.end() && written(it->second)) piece->amounts[name] = number(it->second);
        if (e.part) {
            const BuildPart& p = *e.part;
            piece->kind = p.kind;
            piece->thin = p.kind == BuildPart::Sink ? std::min(p.thick, p.leg) : p.kind == BuildPart::Room || p.kind == BuildPart::Coil ? p.thick : p.kind == BuildPart::Core ? p.leg : p.kind == BuildPart::Cylinder ? std::min(p.length, p.hole > 0 ? p.radius - p.hole : 2 * p.radius) : std::min({p.width, p.height, p.depth});
            // A fan blows along its axis, also in the plane
            if (!mat.space && mat.study == FemProblem::Gas && piece->amounts.count("speed") && !piece->amounts.count("angle"))
                piece->amounts["angle"] = p.kind == BuildPart::Cylinder ? p.axis == 1 ? 90 : 0 : p.height < p.width ? 90 : 0;
        }
        const bool coil = e.part && e.part->kind == BuildPart::Coil;
        if (coil) {
            piece->amounts["turns"] = e.part->turns;
            if (e.part->wire.copper > 0) {
                piece->amounts["wire"] = e.part->wire.copper; piece->amounts["strands"] = e.part->wire.strands; if (e.part->wire.wide > 0) piece->amounts["foil"] = e.part->wire.wide;
                piece->amounts["fill"] = e.part->fill(mat.unit == 0 ? 1 : mat.unit == 1 ? 0.01 : 0.001);
            }
            if (!piece->amounts.count("winding") && !piece->amounts.count("current")) piece->amounts["current"] = 1;
        }
        // A formula with t
        if ((magnetic || mat.bends()) && mat.moves()) for (const char* name : {"current", "feed", "ohms", "pullx", "pully", "press"}) {
            const auto it = piece->amounts.find(name);
            if (it == piece->amounts.end()) continue;
            try {
                const NodePtr f = parseStatement(std::string(name) == "current" ? e.current : e.start[name], {}, options).lhs;
                bool moves = false;
                rewrite(f, [&](const NodePtr& n) -> NodePtr { moves = moves || (n->type == Node::Type::Variable && n->name == "t" && !constants.count("t")); return nullptr; });
                if (!moves) continue;
                const auto tape = Tape::build(f, constants, functions, {"t"});
                if (!tape) continue;
                double most = 0;
                for (int i = 0; i <= 200; i++) { const double t = (mat.lapse > 0 ? mat.lapse : 1) * i / 200, *in[] = {&t}; double re = 0, im = 0; if (tape->run(in, 1, &re, tape->complex() ? &im : nullptr) && std::isfinite(re)) most = std::max(most, std::fabs(re)); }
                piece->formulas[name] = tape;
                it->second = most;
                piece->content += std::string(name) + "(t)=" + contentOf(f, constants, functions) + ";";
            } catch (const std::exception&) {}
        }
        if (e.part) {
            const auto cut = [&](MaterialPiece& q, const Section& s) {
                for (const std::string& side : s.sides()) { q.sides.push_back(Tape::build(parseStatement(side, {}, options).lhs, {}, {}, {"x", "y"})); q.content += side + ";"; }
            };
            for (size_t k = 0; k < e.sections.size(); k++) {
                const Section& s = e.sections[k];
                if (k == 0) { cut(*piece, s); continue; }
                const auto next = std::make_shared<MaterialPiece>();
                next->id = e.id; next->kind = piece->kind; next->thin = piece->thin; next->color = piece->color;
                if (s.role == Section::Air) { next->material = "air"; if (const auto it = piece->amounts.find("begins"); it != piece->amounts.end() && e.part->kind == BuildPart::Room) next->amounts["begins"] = it->second; }
                else {
                    next->material = piece->material; next->amounts = piece->amounts;
                    if (s.role == Section::Back) {             // the same current, that returns
                        if (const auto it = next->amounts.find("winding"); it != next->amounts.end()) { it->second = -std::fabs(it->second); for (const char* name : {"feed", "ohms", "farads"}) next->amounts.erase(name); }
                        else {
                            next->amounts["current"] = -next->amounts["current"];
                            if (const auto f = piece->formulas.find("current"); f != piece->formulas.end()) {
                                const NodePtr back = makeNode(Node::Type::Negate, "", {parseStatement(e.current, {}, options).lhs});
                                next->formulas["current"] = Tape::build(back, constants, functions, {"t"});
                                next->content += "back";
                            }
                        }
                    }
                    if (s.role == Section::Body) for (const char* name : {"current", "watts"}) if (const auto it = next->amounts.find(name); it != next->amounts.end()) it->second = 0;
                }
                next->content += piece->content.substr(0, piece->sides.empty() ? 0 : std::string::npos);
                cut(*next, s);
                e.more.push_back(next);
            }
            e.piece = piece;
            continue;
        }
        for (const NodePtr& side : regionSides(e)) {
            const auto tape = Tape::build(side, constants, functions, is3D ? std::vector<std::string>{"x", "y", "z"} : std::vector<std::string>{"x", "y"});
            if (!tape) { e.note = "This region is too complex for a piece"; piece = nullptr; break; }
            piece->sides.push_back(tape);
            piece->content += contentOf(side, constants, functions) + ";";
        }
        e.piece = piece;
    }
}
