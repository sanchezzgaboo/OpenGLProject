// The lines of the list as equations that evolve in time. See simulation.h
#include "base/background.h"
#include "document/graph.h"
#include "algebra/series.h"
#include "algebra/symbolic.h"

#include <algorithm>
#include <cmath>
#include <regex>

static const long QUICK = 1500000;       // about 0.02 s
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

// The equation of a field, to read it
static std::string fieldLaw(const std::string& field, const NodePtr& right) {
    const std::string text = latexOf(right, {});
    if (text.empty()) return "";
    const auto write = [](const std::string& name) { const size_t under = name.find('_'); return under == std::string::npos ? name : name.substr(0, under) + "_{" + name.substr(under + 1) + "}"; };
    return write(derivativeName(field, "tt")) + "=" + text;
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

// The line with the Lagrangian L, that has speeds, or the Hamiltonian H, that has momenta, and what moves in it
struct Moving { int line = -1; bool hamiltonian = false; std::vector<std::string> q, v; };
static Moving findEnergy(const std::vector<std::string>& texts, const std::set<std::string>& unknowns, const std::set<std::string>& functionNames, const MathOptions& options) {
    std::map<std::string, std::pair<int, NodePtr>> defined;
    for (size_t i = 0; i < texts.size(); i++) try {
        if (texts[i].find('=') == std::string::npos) continue;
        const Statement s = parseStatement(texts[i], functionNames, options);
        if (!s.defines.empty() && s.params.empty() && s.point.empty()) defined.emplace(s.defines, std::pair<int, NodePtr>{(int)i, s.lhs});
    } catch (const ExpressionError&) {}
    for (const char* letter : {"L", "H"}) {
        const auto found = defined.find(letter);
        if (found == defined.end()) continue;
        // All that is inside, also through other lines, such as T and U in L = T - U
        std::set<std::string> seen = {letter}, names;
        std::vector<NodePtr> left = {found->second.second};
        while (!left.empty()) {
            std::set<std::string> used;
            collectVariables(left.back(), used);
            left.pop_back();
            for (const std::string& n : used) if (seen.insert(n).second) { if (const auto d = defined.find(n); d != defined.end()) left.push_back(d->second.second); else names.insert(n); }
        }
        Moving m;
        m.line = found->second.first;
        m.hamiltonian = *letter == 'H';
        if (!m.hamiltonian) {
            for (const std::string& n : names) if (const size_t under = n.find('_'); under != std::string::npos && n.back() == 't') {
                std::string q = n.substr(0, n.find_last_not_of('t') + 1);
                if (!q.empty() && q.back() == '_') q.pop_back();
                if (q.empty() || q == "t" || std::find(m.q.begin(), m.q.end(), q) != m.q.end()) continue;
                m.q.push_back(q);
                m.v.push_back(derivativeName(q, "t"));
            }
            // u_{tx} is of the field u, and not another one
            for (size_t i = 0; i < m.q.size();) {
                const std::string q = m.q[i];
                const bool part = std::any_of(m.q.begin(), m.q.end(), [&](const std::string& o) { return o != q && q.rfind(derivativeName(o, "t"), 0) == 0; });
                if (part) { m.q.erase(m.q.begin() + i); m.v.erase(m.v.begin() + i); } else i++;
            }
        } else for (const std::string& p : names) if (p == "p" || p.rfind("p_", 0) == 0) {
            const auto free = [&](const std::string& n) { return names.count(n) && n != "t" && n != "p" && n.rfind("p_", 0) != 0; };
            const std::string sub = p == "p" ? "" : p.substr(2);
            std::vector<std::string> options;
            if (sub.empty()) {
                options = {"q", "x", "theta", "phi", "r"};
                std::vector<std::string> rest;
                for (const std::string& n : names) if (free(n)) rest.push_back(n);
                if (rest.size() == 1) options.push_back(rest[0]);
            } else options = {sub, "q_" + sub, "x_" + sub, "theta_" + sub, "r_" + sub};
            std::string q = sub.empty() ? "q" : std::isdigit((unsigned char)sub[0]) ? "q_" + sub : sub;       // H does not depend on it
            for (const std::string& o : options) if (free(o)) { q = o; break; }
            m.q.push_back(q);
            m.v.push_back(p);
        }
        if (m.q.empty() || std::any_of(m.q.begin(), m.q.end(), [&](const std::string& q) { return unknowns.count(q) > 0; })) continue;    // it is only a value of other equations
        return m;
    }
    return {};
}

// The equations of the last systems, because a slider does not change them
static const MotionLaws& rememberedLaws(const Mechanics& m, const Functions& functions) {
    static std::map<std::string, MotionLaws> known;
    const std::string key = m.content({}, functions);
    const auto found = known.find(key);
    if (found != known.end()) return found->second;
    if (known.size() > 60) known.clear();
    return known[key] = lawsOf(m, functions);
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
    const Moving moving = findEnergy(texts, unknowns, functionNames, options);
    for (const std::string& q : moving.q) unknowns.insert(q);
    if (moving.hamiltonian) for (const std::string& p : moving.v) unknowns.insert(p);
    enum Role : char { None, Energy, Force, Friction, Restriction };
    std::vector<char> role(count, None);
    std::vector<int> pushes(count, -1);                              // of a Force: number of its coordinate
    if (moving.line >= 0) role[moving.line] = Energy;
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
    if (moving.line >= 0) for (size_t i = 0; i < count; i++) {
        if (found[i].order || expressions[i].text.find_first_not_of(' ') == std::string::npos) continue;
        try {
            const Statement s = parseStatement(texts[i], functionNames, options);
            if (role[i] == Energy) { statements[i] = s; continue; }
            if (!s.params.empty() || !s.point.empty()) continue;
            for (size_t k = 0; k < moving.q.size(); k++) {
                std::string sub = moving.q[k];
                sub.erase(std::remove(sub.begin(), sub.end(), '_'), sub.end());
                if (s.defines == "Q_" + sub || (s.defines == "Q" && moving.q.size() == 1)) { role[i] = Force; pushes[i] = (int)k; }
            }
            std::set<std::string> used;
            collectVariables(s.lhs, used);
            if (s.rhs) collectVariables(s.rhs, used);
            const bool some = std::any_of(used.begin(), used.end(), [&](const std::string& n) { return std::find(moving.q.begin(), moving.q.end(), n) != moving.q.end(); });
            const bool speed = std::any_of(used.begin(), used.end(), [&](const std::string& n) { return std::any_of(moving.v.begin(), moving.v.end(), [&](const std::string& v) { return n.rfind(v, 0) == 0; }); });      // also u_{tx}
            if (s.defines == "D" && speed && !moving.hamiltonian) role[i] = Friction;
            else if (s.relation == "=" && (unknowns.count(s.defines) || (s.defines.empty() && some))) role[i] = Restriction;
            if (role[i]) statements[i] = s;
        } catch (const ExpressionError&) {}
    }
    if (!unknowns.empty()) for (bool more = true; more;) {
        more = false;
        for (size_t i = 0; i < count; i++) {
            if (found[i].order || measure[i] || role[i] || expressions[i].text.find_first_not_of(' ') == std::string::npos) continue;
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
    for (size_t i = 0; i < count; i++) if (found[i].order || measure[i] || role[i]) written[i].swap(expressions[i].text);
    for (Expression& e : expressions) { e.order = 0; e.restricts = false; for (auto* list : {&e.coordinates, &e.speeds, &e.laws, &e.kept}) list->clear(); }
    analyzeLines();
    for (size_t i = 0; i < count; i++) if (found[i].order || measure[i] || role[i]) expressions[i].text.swap(written[i]);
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
    // The system of L or H. Its equations are found here when it is a field, and if not when it moves
    auto system = std::make_shared<Mechanics>();
    std::vector<NodePtr> pieces(count);
    if (moving.line >= 0) {
        system->hamiltonian = moving.hamiltonian;
        system->q = moving.q; system->v = moving.v;
        system->force.resize(moving.q.size());
        for (size_t i = 0; i < count; i++) if (role[i]) {
            Expression& e = expressions[i];
            const Statement& s = statements[i];
            e.name = s.defines;
            try {
                NodePtr n = open(s.lhs);
                if (role[i] == Restriction) {
                    // y = x^2 says the value of y
                    n = makeNode(Node::Type::Binary, "", {s.rhs ? open(s.rhs) : makeNode(Node::Type::Variable, s.defines, {}), n}, '-');
                    e.name.clear();
                    e.restricts = true;
                }
                pieces[i] = n;
                std::set<std::string> used;
                collectVariables(n, used, &functions);
                for (const std::string& u : used) space = std::max(space, inSpace(u, unknowns));
            } catch (const ExpressionError& error) { fail(e, error.what()); }
        }
    }
    r->dimensions = space ? std::max(space, dimensions) : 0;
    if (space) for (const std::string& q : moving.q) if (COORDINATES.count(q)) fail(expressions[moving.line], q + " is a place here, so it cannot move");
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
    for (size_t k = 0; k < moving.q.size(); k++) { valid.insert(moving.q[k]); valid.insert(moving.v[k]); }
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
    // The parts of L or H, before the line that has them
    if (moving.line >= 0) {
        for (size_t i = 0; i < count; i++) if (role[i] && expressions[i].error.empty()) {
            Expression& e = expressions[i];
            try {
                check(e, pieces[i], false);
                if (role[i] == Restriction) {
                    if (space) throw ExpressionError("What has a value in each place cannot have restrictions here");
                    if (moving.hamiltonian) throw ExpressionError("The restrictions need a Lagrangian, L, and not H");
                    std::set<std::string> used;
                    collectVariables(pieces[i], used, &functions);
                    if (std::any_of(moving.v.begin(), moving.v.end(), [&](const std::string& v) { return used.count(v) > 0; })) throw ExpressionError("A restriction can only use the places, and not the speeds");
                    r->measures.push_back({"\xCE\xBB", e.id, {nullptr}, (int)system->restrictions.size()});
                    system->restrictions.push_back(pieces[i]);
                    system->owners.push_back(e.id);
                } else if (role[i] != Energy) {
                    if (role[i] == Force) system->force[pushes[i]] = pieces[i]; else system->friction = pieces[i];
                    r->measures.push_back({e.name, e.id, {pieces[i]}});
                }
                if (role[i] != Energy) e.kind = Kind::Measure;
            } catch (const ExpressionError& error) { fail(e, error.what()); }
        }
        system->energy = pieces[moving.line];
    }
    std::vector<NodePtr> fields;
    if (moving.line >= 0 && good) {
        Expression& e = expressions[moving.line];
        e.coordinates = moving.q; e.speeds = moving.v;
        try {
            if (space) {
                static std::map<std::string, std::vector<NodePtr>> known;
                const std::string key = system->content({}, functions) + std::to_string(r->dimensions);
                if (known.size() > 60) known.clear();
                const auto before = known.find(key);
                fields = before != known.end() ? before->second : known[key] = fieldEquations(system->energy, system->q, system->force, system->friction, r->dimensions, functions);
                for (size_t k = 0; k < fields.size(); k++) e.laws.push_back(fieldLaw(system->q[k], fields[k]));
            } else {
                const MotionLaws& laws = rememberedLaws(*system, functions);
                e.laws = laws.equations;
                e.kept = laws.kept;
                r->mechanics = system;
            }
        } catch (const ExpressionError& error) { fail(e, error.what()); }
    }
    // One for each equation, or for each coordinate of L and H
    struct Unknown { size_t line; std::string name; int order, part; NodePtr right; std::vector<std::string> boxes; };
    std::vector<Unknown> all;
    for (size_t i = 0; i < count; i++) {
        if (measure[i]) all.push_back({i, "", 0, 0, nullptr, {}});
        else if (found[i].order) all.push_back({i, found[i].name, found[i].order, 0, right[i], {"start0", "start1", "start2", "start3"}});
        else if (role[i] == Energy) for (size_t k = 0; k < moving.q.size(); k++) {
            const std::string &q = moving.q[k], &v = moving.v[k];
            const int part = 2 * (int)k;
            if (moving.hamiltonian) { all.push_back({i, q, 1, part, nullptr, {q}}); all.push_back({i, v, 1, part + 1, nullptr, {v}}); }
            else all.push_back({i, q, 2, part, k < fields.size() ? fields[k] : nullptr, {q, v}});
        }
    }
    for (const Unknown& unknown : all) if (const size_t i = unknown.line; expressions[i].error.empty()) {
        Expression& e = expressions[i];
        try {
            if (measure[i]) {
                for (const NodePtr& p : statements[i].point) check(e, p, false);
                if (r->dimensions && statements[i].point.size() > 1) throw ExpressionError("A point can only use equations without derivatives in space");
                e.kind = Kind::Measure;
                r->measures.push_back({e.name, e.id, statements[i].point});
                continue;
            }
            if (unknown.right) check(e, unknown.right, false);
            R::Equation q;
            q.name = unknown.name; q.id = e.id; q.order = e.order = unknown.order; q.right = unknown.right; q.part = unknown.part;
            for (int k = 0; k < q.order; k++) {
                NodePtr n = formula(e, e.start[unknown.boxes[k]]);
                if (n) check(e, n, true);
                else if (!k && !(moving.hamiltonian && unknown.part % 2)) {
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
    if (!r->dimensions && !r->mechanics && options.formulas) findFormulas(*r);
    request = r;
}

void Graph::findFormulas(const SimulationRequest& r) {
    const size_t count = r.equations.size();
    if (count > 24) return;
    std::map<std::string, NodePtr> marks;                            // x_t is x' for dsolve
    std::map<std::string, size_t> owner;
    for (size_t i = 0; i < count; i++) for (int k = 0; k < r.equations[i].order; k++) {
        const std::string& u = r.equations[i].name;
        const std::string name = k ? derivativeName(u, std::string((size_t)k, 't')) : u;
        owner[name] = i;
        if (k) marks[name] = makeNode(Node::Type::Variable, u + std::string((size_t)k, '\''), {});
    }
    // The ones that need each other are solved together
    std::vector<size_t> group(count);
    for (size_t i = 0; i < count; i++) group[i] = i;
    for (size_t i = 0; i < count; i++) {
        std::set<std::string> used;
        collectVariables(r.equations[i].right, used, &functions);
        for (const std::string& n : used) if (const auto o = owner.find(n); o != owner.end()) { const size_t from = group[o->second], to = group[i]; for (size_t& g : group) if (g == from) g = to; }
    }
    static std::set<std::string> without;                            // the ones that have none are not tried in each frame
    for (size_t g = 0; g < count; g++) {
        std::vector<NodePtr> zeros;
        std::vector<std::string> names;
        std::vector<OdeStart> starts;
        std::vector<int> ids;
        int order = 0;
        std::string key;
        for (size_t i = 0; i < count; i++) if (group[i] == g) {
            const SimulationRequest::Equation& q = r.equations[i];
            zeros.push_back(makeNode(Node::Type::Binary, "", {makeNode(Node::Type::Variable, q.name + std::string((size_t)q.order, '\''), {}), renamed(q.right, marks)}, '-'));
            key += q.name + contentOf(q.right, constants, functions) + "|";
            for (int k = 0; k < q.order; k++) {
                const NodePtr start = (size_t)k < q.start.size() && q.start[(size_t)k] ? q.start[(size_t)k] : makeNode(Node::Type::Number, "", {});
                starts.push_back({names.size(), k, makeNode(Node::Type::Number, "", {}), start});
                key += contentOf(start, constants, functions) + "|";
            }
            names.push_back(q.name);
            ids.push_back(q.id);
            order += q.order;
        }
        if (names.empty() || names.size() > 4 || order > 6 || without.count(key)) continue;
        try {
            Budget budget(QUICK);
            const AnswerPtr a = odeAnswer(zeros, names, starts, "t", functions, constants);
            if (a->cells.size() != names.size() || a->rows.size() < names.size()) throw ExpressionError("");
            for (size_t i = 0; i < names.size(); i++) for (Expression& e : expressions) if (e.id == ids[i] && a->rows[i].latex.size() < 1200) {
                e.exactly = a->cells[i];
                e.found.push_back({"Formula", a->rows[i].latex, nullptr, "The exact answer of this equation, and the drawing is calculated with small steps in time. Each one checks the other.\n" + a->rows[i].help});
            }
        } catch (const TooHeavy&) { if (without.size() > 500) without.clear(); without.insert(key); }
        catch (const ExpressionError&) { if (without.size() > 500) without.clear(); without.insert(key); }
    }
}

double Graph::exactAt(const Expression& e, double t) const {
    if (!e.exactly) return NAN;
    Values v = constants;
    v["t"] = t;
    try { const Value r = compute(e.exactly, v, functions); return std::fabs(r.im) <= 1e-9 * std::fabs(r.re) + 1e-12 ? r.re : NAN; } catch (const std::exception&) { return NAN; }
}
