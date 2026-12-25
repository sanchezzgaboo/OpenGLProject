// The lines of the list as equations that evolve in time. See simulation.h
#include "graph.h"
#include "series.h"

#include <algorithm>
#include <cmath>
#include <regex>

static const std::set<std::string> COORDINATES = {"x", "y", "z"};

// u_t, a'' and \nabla^2 u with the names that the calculator can read. For a' it only changes the names in "unknowns"
static std::string plain(std::string text, const std::set<std::string>& unknowns, int dimensions) {
    static const std::regex space("\\\\ "), end("\\s+\\}"), inside("_\\{(\\w+)('+)\\}"), square("\\\\?nabla\\s*\\^\\s*(?:\\{\\s*2\\s*\\}|2)\\s*(\\\\?[A-Za-z]+)(?:_\\{?(\\w+)\\}?)?");
    text = std::regex_replace(text, space, " ");
    text = std::regex_replace(text, end, "}");
    text = std::regex_replace(text, inside, "_{$1}$2");
    // What was typed after the exponent without leaving it, and the other way to write it
    static const std::regex typed("nabla\\s*\\^\\s*\\{\\s*2\\s*([A-Za-z\\\\][^{}]*(?:\\{\\w+\\}[^{}]*)*)\\}"), named("\\\\?(?:operatorname\\s*\\{)?laplacian\\}?\\s*(?:\\\\left)?\\(\\s*(\\\\?[A-Za-z]+(?:_\\{?\\w+\\}?)?)\\s*(?:\\\\right)?\\)");
    text = std::regex_replace(text, typed, "nabla^2 $1");
    if (!unknowns.empty()) text = std::regex_replace(text, named, "\\nabla^2 $1");
    for (std::smatch m; std::regex_search(text, m, square);) {
        std::string sum;
        for (int i = 0; i < dimensions; i++) sum += (i ? "+" : "") + m[1].str() + "_{" + m[2].str() + std::string(2, "xyz"[i]) + "}";
        text = m.prefix().str() + " (" + sum + ")" + m.suffix().str();
    }
    static const std::regex marks = [] {
        std::string letters;
        for (const std::string& g : GREEK_LETTERS) letters += g + "|";
        return std::regex("(\\\\[A-Za-z]+|" + letters + "[A-Za-z])(?:_\\{(\\w+)\\}|_(\\w))?\\s*('+)");
    }();
    std::string out;
    std::smatch m;
    while (std::regex_search(text, m, marks)) {
        std::string name = m[1].str(), sub = m[2].str() + m[3].str();
        if (name[0] == '\\') name.erase(0, 1);
        const std::string whole = sub.empty() ? name : name + "_" + sub;
        out += m.prefix().str();
        out += unknowns.empty() || unknowns.count(whole) ? m[1].str() + "_{" + sub + std::string(m[4].length(), 't') + "}" : m[0].str();
        text = m.suffix().str();
    }
    return out + text;
}

// "u_{tt} = ..." gives u, 2 and the right side. Also du/dt = ...
static bool equation(const std::string& text, std::string& name, int& order, std::string& right) {
    const size_t equal = text.find('=');
    if (equal == std::string::npos) return false;
    std::string left = text.substr(0, equal);
    static const std::regex usual("\\s*\\\\?([A-Za-z]+)_(?:\\{(\\w+)\\}|(\\w+))\\s*"),
        fraction("\\s*(?:\\\\frac\\s*\\{)?\\s*d(?:\\^\\{?(\\d)\\}?)?\\s*\\\\?([A-Za-z]+)(?:_\\{?(\\w+)\\}?)?\\s*(?:\\}\\s*\\{|/)\\s*d\\s*t(?:\\^\\{?\\d\\}?)?\\s*\\}?\\s*");
    std::smatch m;
    if (std::regex_match(left, m, usual)) {
        std::string sub = m[2].str() + m[3].str();
        order = 0;
        while (!sub.empty() && sub.back() == 't') { sub.pop_back(); order++; }
        if (!order) return false;
        name = sub.empty() ? m[1].str() : m[1].str() + "_" + sub;
    } else if (std::regex_match(left, m, fraction)) {
        order = m[1].matched ? std::stoi(m[1].str()) : 1;
        name = m[3].matched ? m[2].str() + "_" + m[3].str() : m[2].str();
    } else return false;
    right = text.substr(equal + 1);
    return right.find_first_not_of(" ") != std::string::npos;
}

// The names of a derivative in space: 0 when it is not one, and if not the dimensions that it needs
static int inSpace(const std::string& name, const std::set<std::string>& unknowns) {
    for (const std::string& u : unknowns) {
        if (name.rfind(u, 0) != 0) continue;
        std::string rest = name.substr(u.size());
        if (u.find('_') == std::string::npos) { if (rest.size() < 2 || rest[0] != '_') continue; rest.erase(0, 1); }
        rest.erase(0, std::min(rest.find_first_not_of('t'), rest.size()));
        if (rest.empty() || rest.find_first_not_of("xyz") != std::string::npos) continue;
        return *std::max_element(rest.begin(), rest.end()) - 'x' + 1;
    }
    return 0;
}

void Graph::analyzeEquations() {
    request = nullptr;
    using R = SimulationRequest;
    const size_t count = expressions.size();
    std::vector<std::string> texts(count), rights(count);
    struct Found { std::string name; int order = 0; };
    std::vector<Found> found(count);
    std::set<std::string> unknowns, functionNames;
    std::map<std::string, size_t> equations;
    for (size_t i = 0; i < count; i++) {
        texts[i] = plain(expressions[i].text, {}, 1);
        if (equation(texts[i], found[i].name, found[i].order, rights[i])) unknowns.insert(found[i].name);
        std::vector<std::string> params;
        if (std::string name; functionHeader(expressions[i].text, name, params, options)) functionNames.insert(name);
    }
    int dimensions = std::clamp(sim.dimensions, 1, 3);
    for (size_t i = 0; i < count; i++) {
        texts[i] = plain(expressions[i].text, unknowns.empty() ? std::set<std::string>{" "} : unknowns, dimensions);
        if (found[i].order) equation(texts[i], found[i].name, found[i].order, rights[i]);
    }
    // The lines that use the unknowns or the time are measures
    std::set<std::string> known = {"t"};
    for (const std::string& u : unknowns) { known.insert(u); for (int k = 1; k < 5; k++) known.insert(u + (u.find('_') == std::string::npos ? "_" : "") + std::string(k, 't')); }
    // With derivatives in space also the lines that use the place, such as a material n = {x > 0: 2, 1}
    bool spatial = false;
    for (size_t i = 0; i < count; i++) if (found[i].order) try {
        std::set<std::string> used;
        collectVariables(parseStatement(rights[i], functionNames, options).lhs, used);
        for (const std::string& n : used) spatial = spatial || inSpace(n, unknowns) > 0;
    } catch (const ExpressionError&) {}
    std::map<std::string, NodePtr> named;                            // measures with a name
    std::vector<Statement> statements(count);
    std::vector<std::string> errors(count);
    std::vector<char> measure(count, 0);
    if (!unknowns.empty()) for (bool more = true; more;) {
        more = false;
        for (size_t i = 0; i < count; i++) {
            if (found[i].order || measure[i] || expressions[i].text.find_first_not_of(' ') == std::string::npos) continue;
            try {
                const Statement s = parseStatement(texts[i], functionNames, options);
                if (!s.params.empty() || (!s.relation.empty() && s.defines.empty())) continue;
                std::set<std::string> used;
                if (s.point.empty()) collectVariables(s.lhs, used); else for (const NodePtr& p : s.point) collectVariables(p, used);
                const bool parametric = !s.point.empty() || s.defines.empty();
                if (!std::any_of(used.begin(), used.end(), [&](const std::string& n) { return (known.count(n) && !(parametric && n == "t")) || inSpace(n, unknowns) || (spatial && !parametric && !COORDINATES.count(s.defines) && COORDINATES.count(n)); })) continue;
                measure[i] = 1;
                statements[i] = s;
                if (!s.defines.empty() && s.point.empty()) { named[s.defines] = s.lhs; known.insert(s.defines); }
                more = true;
            } catch (const ExpressionError&) {}
        }
    }

    std::vector<std::string> written(count);
    for (size_t i = 0; i < count; i++) if (found[i].order || measure[i]) written[i].swap(expressions[i].text);
    for (Expression& e : expressions) e.order = 0;
    analyzeLines();
    for (size_t i = 0; i < count; i++) if (found[i].order || measure[i]) expressions[i].text.swap(written[i]);
    if (unknowns.empty()) { is3D = false; return; }

    // The formulas, where the measures are replaced by what they are
    auto r = std::make_shared<R>();
    r->constants = constants;
    r->functions = functions;
    bool good = true;
    const auto open = [&](NodePtr n) {
        for (int k = 0; k < 8 && !named.empty(); k++) {
            std::set<std::string> used;
            collectVariables(n, used);
            if (std::none_of(used.begin(), used.end(), [&](const std::string& u) { return named.count(u) > 0; })) return n;
            n = renamed(n, named);
        }
        if (!named.empty()) throw ExpressionError("This line depends on itself");
        return n;
    };
    int space = 0;
    std::vector<NodePtr> right(count);
    const auto fail = [&](Expression& e, const std::string& text) { e.kind = Kind::Error; e.error = text; good = false; };
    for (size_t i = 0; i < count; i++) if (found[i].order || measure[i]) {
        Expression& e = expressions[i];
        e.order = found[i].order;
        e.name = found[i].order ? found[i].name : statements[i].defines;
        try {
            if (found[i].order) {
                if (!equations.emplace(found[i].name, i).second) throw ExpressionError(found[i].name + " already has an equation in another line");
                if (found[i].order > 4) throw ExpressionError("Only derivatives until the fourth one can be used");
                if (COORDINATES.count(found[i].name) && found[i].name == "t") throw ExpressionError("t is the time");
                const Statement s = parseStatement(rights[i], functionNames, options);
                if (!s.relation.empty() || !s.point.empty()) throw ExpressionError("An equation has only one = sign, and numbers at its right side");
                right[i] = open(s.lhs);
            } else if (statements[i].point.empty()) statements[i].point = {open(statements[i].lhs)};
            else for (NodePtr& p : statements[i].point) p = open(p);
            // The analytical answer to many pulses, such as the one of a switched converter
            if (options.formulas) for (NodePtr& p : statements[i].point) p = withoutSeries(p, constants, functions);
            std::set<std::string> used;
            if (right[i]) collectVariables(right[i], used, &functions); else for (const NodePtr& p : statements[i].point) collectVariables(p, used, &functions);
            for (const std::string& n : used) space = std::max(space, inSpace(n, unknowns));
        } catch (const ExpressionError& error) { fail(e, error.what()); }
    }
    r->dimensions = space ? std::max(space, dimensions) : 0;
    if (space) for (const auto& [name, i] : equations) if (COORDINATES.count(name)) fail(expressions[i], name + " is a place here, so it cannot have an equation");
    const auto number = [&](const std::string& text, double otherwise) {
        if (text.find_first_not_of(' ') == std::string::npos) return otherwise;
        try { const Value v = compute(parseStatement(text, functionNames, options).lhs, constants, functions); return v.im == 0 && std::isfinite(v.re) ? v.re : otherwise; }
        catch (const ExpressionError&) { return otherwise; }
    };
    sim.from = number(sim.low, r->dimensions > 1 ? -1 : 0);
    sim.to = number(sim.high, std::max(1.0, sim.from + 1));
    if (!(sim.to > sim.from)) sim.to = sim.from + 1;
    sim.seconds = number(sim.time, 10);
    if (!(sim.seconds > 0)) sim.seconds = 10;
    sim.offset = number(sim.at, 0);
    r->low = sim.from; r->high = sim.to; r->seconds = sim.seconds; r->points = sim.points;

    // In time: the unknowns, their derivatives of less order, and the coordinates
    std::set<std::string> valid = {"t"};
    for (int a = 0; a < r->dimensions; a++) valid.insert(std::string(1, "xyz"[a]));
    for (const auto& [name, i] : equations) for (int k = 0; k < found[i].order; k++) valid.insert(name + (k ? (name.find('_') == std::string::npos ? "_" : "") + std::string(k, 't') : ""));
    const auto check = [&](Expression& e, const NodePtr& n, bool start) {
        std::set<std::string> used;
        collectVariables(n, used, &functions);
        for (const std::string& u : used) {
            if (constants.count(u) || (start ? (u != "t" && COORDINATES.count(u) && valid.count(u) && !unknowns.count(u)) : valid.count(u) || (r->dimensions && inSpace(u, unknowns)))) continue;
            if (start && (valid.count(u) || COORDINATES.count(u))) throw ExpressionError("The values at the start and at the ends cannot use " + u);
            if (known.count(u)) throw ExpressionError("The equation of " + u.substr(0, u.find('_')) + " does not have a derivative of a higher order");
            if (std::none_of(expressions.begin(), expressions.end(), [&](const Expression& o) { return o.name == u; })) e.missing.push_back(u);
            else throw ExpressionError("The definition of " + u + " has an error");
        }
        if (!e.missing.empty()) throw ExpressionError("There is a letter without a value");
    };
    const auto formula = [&](Expression& e, const std::string& text) -> NodePtr {
        if (text.find_first_not_of(' ') == std::string::npos) return nullptr;
        const Statement s = parseStatement(text, functionNames, options);
        if (!s.relation.empty() || !s.point.empty()) throw ExpressionError("Write only a formula in the boxes");
        return s.lhs;
    };
    for (size_t i = 0; i < count; i++) if ((found[i].order || measure[i]) && expressions[i].error.empty()) {
        Expression& e = expressions[i];
        try {
            if (measure[i]) {
                for (const NodePtr& p : statements[i].point) check(e, p, false);
                if (r->dimensions && statements[i].point.size() > 1) throw ExpressionError("A point can only use equations without derivatives in space");
                e.kind = Kind::Measure;
                r->measures.push_back({e.name, e.id, statements[i].point});
                continue;
            }
            check(e, right[i], false);
            R::Equation q;
            q.name = found[i].name; q.id = e.id; q.order = e.order = found[i].order; q.right = right[i];
            for (int k = 0; k < q.order; k++) {
                NodePtr n = formula(e, e.start["start" + std::to_string(k)]);
                if (n) check(e, n, true);
                else if (!k) {
                    // Something that moves: 1, or a hill in the middle
                    std::string hill = "1";
                    char text[100];
                    if (r->dimensions) { hill = "e^(-("; std::snprintf(text, sizeof text, "(%%c-(%.17g))^2", (sim.from + sim.to) / 2); }
                    for (int a = 0; a < r->dimensions; a++) { char one[100]; std::snprintf(one, sizeof one, text, "xyz"[a]); hill += (a ? "+" : "") + std::string(one); }
                    if (r->dimensions) { std::snprintf(text, sizeof text, ")/(%.17g))", std::pow(0.1 * (sim.to - sim.from), 2)); hill += text; }
                    n = parseStatement(hill, {}, {}).lhs;
                }
                q.start.push_back(n);
            }
            for (int k = 0; k < 2; k++) {
                const std::string side = k ? "right" : "left", edge = e.start[side + "edge"];
                q.sides[k].edge = edge == "1" ? R::Slope : edge == "2" ? R::Loop : R::Fixed;
                q.sides[k].value = r->dimensions ? formula(e, e.start[side]) : nullptr;
                if (!q.sides[k].value) continue;
                std::set<std::string> used;
                collectVariables(q.sides[k].value, used, &functions);
                for (const std::string& u : used) if (!constants.count(u) && u != "t" && !(q.sides[k].edge == R::Fixed && valid.count(u) && COORDINATES.count(u) && !unknowns.count(u)))
                    throw ExpressionError("The value at the end can only use t" + std::string(q.sides[k].edge == R::Fixed ? ", the place" : "") + " and numbers, and not " + u);
            }
            if (q.sides[0].edge == R::Loop || (r->dimensions == 1 && q.sides[1].edge == R::Loop)) q.sides[0].edge = q.sides[1].edge = R::Loop;
            e.kind = Kind::Evolution;
            r->equations.push_back(std::move(q));
        } catch (const ExpressionError& error) { fail(e, error.what()); }
    }
    // All the equations are joined or none is
    const auto loops = [](const R::Equation& q) { return q.sides[0].edge == R::Loop; };
    if (std::any_of(r->equations.begin(), r->equations.end(), loops)) for (R::Equation& q : r->equations) q.sides[0].edge = q.sides[1].edge = R::Loop;
    const bool points3 = std::any_of(r->measures.begin(), r->measures.end(), [](const R::Measure& m) { return m.parts.size() == 3; });
    is3D = r->dimensions > 1 || (!r->dimensions && sim.plane && points3);
    if (!good || r->equations.empty()) return;
    for (Expression& e : expressions) if (e.kind == Kind::Loading) return;
    r->makeKey();
    request = r;
}
