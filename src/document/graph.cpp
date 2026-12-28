#include "algebra/series.h"
#include "document/graph.h"
#include "algebra/facts.h"
#include "numeric/fit.h"
#include "numeric/region3d.h"

#include <numeric>
#include "algebra/vectors.h"
#include "drawing/colors.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <sstream>
#include <thread>

namespace {

bool isVariable(const NodePtr& n, const char* name) {
    return n && n->type == Node::Type::Variable && n->name == name;
}

bool isLiteral(const NodePtr& n) {
    if (n->type == Node::Type::Negate) return n->args[0]->type == Node::Type::Number;
    return n->type == Node::Type::Number;
}

NodePtr minus(const NodePtr& a, const NodePtr& b) {
    auto n = std::make_shared<Node>();
    n->type = Node::Type::Binary; n->op = '-'; n->args = {a, b};
    return n;
}

NodePtr plus(const NodePtr& a, const NodePtr& b) {
    auto n = std::make_shared<Node>();
    n->type = Node::Type::Binary; n->op = '+'; n->args = {a, b};
    return n;
}

NodePtr times(const NodePtr& a, double b) {
    auto number = std::make_shared<Node>(), n = std::make_shared<Node>();
    number->value = b;
    n->type = Node::Type::Binary; n->op = '*'; n->args = {a, number};
    return n;
}

NodePtr callOf(const std::string& name, const std::vector<std::string>& variables) {
    auto n = std::make_shared<Node>();
    n->type = Node::Type::UserCall; n->name = name;
    for (const std::string& v : variables) {
        auto a = std::make_shared<Node>();
        a->type = Node::Type::Variable; a->name = v;
        n->args.push_back(a);
    }
    return n;
}

const std::set<std::string> COORDINATES = {"x", "y", "z"};
const std::set<std::string> RADII = {"r", "rho"}, ANGLES = {"theta", "phi"};
bool polar(const std::string& name) { return RADII.count(name) || ANGLES.count(name); }
// They count things, so a function of them is not drawn over the x axis
bool counter(const std::string& name) { return name.size() == 1 && std::string("nmkli").find(name) != std::string::npos; }

NodePtr variable(const std::string& name) {
    auto n = std::make_shared<Node>();
    n->type = Node::Type::Variable; n->name = name;
    return n;
}

// The parts of a line that are calculated
std::vector<NodePtr*> sidesOf(Statement& s) {
    std::vector<NodePtr*> sides;
    if (s.point.empty()) { for (NodePtr* side : {&s.lhs, &s.rhs}) if (*side) sides.push_back(side); }
    else for (NodePtr& p : s.point) sides.push_back(&p);
    return sides;
}

// The letter of a text such as T or \theta_{1}, or nothing
std::string nameIn(const std::string& text) {
    try { const Statement s = parseStatement(text, {}); return s.lhs && s.lhs->type == Node::Type::Variable && s.relation.empty() && s.defines.empty() ? s.lhs->name : ""; } catch (const ExpressionError&) { return ""; }
}

const long QUICK = 1500000;              // steps that the window can wait for, about 0.02 s


} // namespace

static std::string numberText(const Value& v);
static std::string matrixText(const std::vector<std::string>& cells, int rows);
static const char* const PROJECTIONS[] = {"re", "im", "abs", "arg"};
static const char* const PROJECTION_NOTES[] = {"Complex values: showing the real part", "Complex values: showing the imaginary part",
                                               "Complex values: showing the magnitude", "Complex values: showing the argument"};

int Graph::add(const std::string& text, int position) {
    Expression e;
    e.text = text;
    e.id = nextId_++;
    e.sliderMin = defaultMin; e.sliderMax = defaultMax;
    // First color that no other expression uses
    int uses[PALETTE_SIZE] = {};
    for (const Expression& other : expressions) uses[other.color]++;
    e.color = (int)(std::min_element(uses, uses + PALETTE_SIZE) - uses);
    if (position < 0 || position > (int)expressions.size()) position = (int)expressions.size();
    expressions.insert(expressions.begin() + position, e);
    return position;
}

void Graph::move(int from, int to) {
    const auto b = expressions.begin();
    if (from < to) std::rotate(b + from, b + from + 1, b + to + 1);
    else std::rotate(b + to, b + from, b + from + 1);
}

void Graph::play(Expression& e, bool on) {
    e.playing = on;
    e.exactValue = e.value.re;
    if (!on) return;
    e.direction = 1;
    if (e.animation == Animation::Once && e.value.re >= e.sliderMax) { e.exactValue = e.sliderMin; setSlider(e, e.sliderMin); e.value = e.sliderMin; }
}

bool Graph::lookAt(double largest) {
    if (!(largest > 0) || !std::isfinite(largest)) return false;
    const double needed = std::pow(2.0, std::ceil(std::log2(largest * 1.05)));
    if (needed <= reach_ && needed >= reach_ / 4) return false;
    reach_ = needed;
    return usesReach_;
}

std::shared_ptr<const Graph::Result> Graph::calculate(const std::string& kind, const std::vector<NodePtr>& nodes,
                                                     std::function<void(Result&, const Values&, const Functions&)> work) {
    std::string key;
    auto makeKey = [&] {
        key = kind;
        for (const NodePtr& n : nodes) key += "|" + contentOf(n, constants, functions);
    };
    if (!tasks_.empty()) {
        makeKey();
        const auto known = tasks_.find(key);
        if (known != tasks_.end()) {
            Task& t = known->second;
            t.used = true;
            if (!t.job->done()) throw Loading{t.job};
            if (t.result->valid) {
                if (!t.result->error.empty()) throw ExpressionError(t.result->error);
                return t.result;
            }
            tasks_.erase(known);                       // it was cancelled
        }
    }
    auto result = std::make_shared<Result>();
    try {
        Budget budget(QUICK);
        work(*result, constants, functions);
        return result;
    } catch (const TooHeavy&) {}
    if (key.empty()) makeKey();
    result = std::make_shared<Result>();
    const JobPtr job = Background::start([result, work, c = constants, f = functions] {
        try { work(*result, c, f); }
        catch (const ExpressionError& error) { result->error = error.what(); }
        catch (const std::exception&) { result->error = "There is not enough memory for this calculation"; }
        result->valid = true;
    });
    tasks_[key] = {job, result, true, true};
    throw Loading{job};
}

std::shared_ptr<const Graph::Result> Graph::solve(const std::string& kind, const NodePtr& node, const Values& values, const Functions& all, std::function<void(Result&)> work) {
    const std::string key = kind + contentOf(node, {}, all);
    if (const auto known = solved_.find(key); known != solved_.end()) {
        Task& t = known->second;
        t.used = true;
        if (t.job && !t.job->done()) throw Loading{t.job};
        if (t.result->valid && holds(t.result->assumptions, values)) {
            if (!t.result->error.empty()) throw ExpressionError(t.result->error);
            return t.result;
        }
        solved_.erase(known);
    }
    auto result = std::make_shared<Result>();
    const auto run = [work](Result& r) {
        try { work(r); } catch (const ExpressionError& error) { r.error = error.what(); }
        r.valid = true;
    };
    try {
        Budget budget(QUICK);
        run(*result);
        solved_[key] = {nullptr, result, true, false};
        if (!result->error.empty()) throw ExpressionError(result->error);
        return result;
    } catch (const TooHeavy&) {}
    result = std::make_shared<Result>();
    const JobPtr job = Background::start([result, run] {
        try { run(*result); } catch (const std::bad_alloc&) { result->error = "There is not enough memory for this calculation"; result->valid = true; }
    });
    solved_[key] = {job, result, true, true};
    throw Loading{job};
}

bool Graph::finished() {
    bool some = false;
    for (auto* tasks : {&tasks_, &solved_}) for (auto& [key, t] : *tasks) if (t.waiting && t.job->done()) { t.waiting = false; some = true; }
    return some;
}

bool Graph::loading() const {
    const auto waits = [](const auto& t) { return t.second.waiting; };
    return std::any_of(tasks_.begin(), tasks_.end(), waits) || std::any_of(solved_.begin(), solved_.end(), waits);
}

void Graph::wait() {
    while (loading()) {
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
        if (finished()) analyze();
    }
}

void Graph::analyze() {
    if (quantum) is3D = quant.space == QuantumOptions::Atom;
    if (wave || motor) is3D = false;
    if (materials) is3D = mat.space;
    if (!simulate) { request = nullptr; analyzeLines(); return; }
    // The equations decide if the drawing has 3D, which changes the other lines
    const bool before = is3D;
    analyzeEquations();
    if (is3D != before) analyzeEquations();
}

void Graph::analyzeLines() {
    version_++;
    for (auto& [key, t] : tasks_) t.used = false;
    for (auto& [key, t] : solved_) t.used = false;
    usesReach_ = false;
    constants.clear();
    functions.clear();
    addSeries(functions);

    // 1. Names of the functions, needed to know if a(x) is a function or a product
    std::set<std::string> names;
    for (Expression& e : expressions) {
        std::string name;
        std::vector<std::string> params;
        if (!e.isPart() && !e.isCut() && !e.isTable() && functionHeader(e.text, name, params, options)) names.insert(name);
    }

    const auto isLetter = [&](std::initializer_list<const char*> ways) { return std::any_of(expressions.begin(), expressions.end(), [&](const Expression& e) {
        size_t i = e.text.find_first_not_of(" \t");
        for (const char* name : ways) if (i != std::string::npos && e.text.compare(i, std::strlen(name), name) == 0) { i = e.text.find_first_not_of(" \t", i + std::strlen(name)); return i != std::string::npos && e.text[i] == '='; }
        return false;
    }); };
    options.deltaIsLetter = isLetter({"\\delta", "delta", "\xCE\xB4"});
    options.zetaIsLetter = isLetter({"\\zeta", "zeta", "\xCE\xB6"});

    // 2. Syntax
    std::map<size_t, std::pair<NodePtr, NodePtr>> limits;   // of the sliders, when they are in the text
    std::vector<Statement> statements(expressions.size());
    std::map<std::string, size_t> definedBy;
    std::set<std::string> points;                           // their names
    tables_.clear();
    std::vector<size_t> polars;                             // r = ..., which can be a curve or a number
    std::vector<size_t> said;                               // assume(...)
    for (size_t i = 0; i < expressions.size(); i++) {
        Expression& e = expressions[i];
        e.error.clear(); e.missing.clear(); e.name.clear(); e.quantity = false; e.exactly = nullptr; e.solid = false; e.openAxis = -1; e.stems.clear(); e.function = nullptr; e.shape = nullptr;
        e.glsl.clear(); e.uniforms.clear(); e.tables.clear(); e.points.clear(); e.impulses.clear(); e.note.clear(); e.tape = e.exact = nullptr; e.period = 0; e.prepared = false; e.limited = false; e.terms = 0; e.slow = nullptr; e.content.clear(); e.job = nullptr; e.solution.clear(); e.tint.reset(); e.shades.clear(); e.paint.clear(); e.strict = false; e.unsolved = false; e.value = {}; e.result = false; e.arrows.clear(); e.rows = 0; e.cells.clear(); e.numbers.clear(); e.integer = false; e.inequality = 0; e.found.clear(); e.places.clear(); e.kind = Kind::Error;
        if (e.isTable()) { readTable(e, points); said.push_back(i); continue; }
        if (e.isPart() || e.isCut() || e.text.find_first_not_of(" \t") == std::string::npos) { e.kind = Kind::Empty; continue; }
        if (isAssumption(e.text)) { e.kind = Kind::Empty; said.push_back(i); continue; }
        try {
            Statement& s = statements[i];
            s = parseStatement(e.text, names, options);
            if (!s.point.empty()) {                        // x and y can be in its conditions
                std::map<std::string, NodePtr> places;
                static const char* const names3[] = {"x", "y", "z"};
                std::set<std::string> used;
                for (size_t k = 0; k < s.point.size(); k++) { places[names3[k]] = withoutConditions(s.point[k]); collectVariables(places[names3[k]], used); }
                if (!used.count("x") && !used.count("y") && !used.count("z")) { for (NodePtr& p : s.point) p = renamed(p, places); s.lhs = s.point[0]; }
            }
            if (s.params.empty() && s.point.empty() && polar(s.defines)) { polars.push_back(i); continue; }
            if (!s.defines.empty() && !s.point.empty()) {
                if (definedBy.count(s.defines) || !points.insert(s.defines).second) throw ExpressionError(s.defines + " is already defined in another line");
                e.name = s.defines;
            } else if (!s.defines.empty()) {
                // f(x, y) = g(x, y), when another line says what f is, is where both are equal
                const auto equation = [&](size_t k) {
                    const Statement& t = statements[k];
                    bool other = false;
                    const std::function<void(const NodePtr&)> look = [&](const NodePtr& n) { other = other || (n->type == Node::Type::UserCall && n->name != t.defines && std::find(names.begin(), names.end(), n->name) != names.end()); for (const NodePtr& c : n->args) if (c) look(c); };
                    if (is3D && !t.params.empty() && std::all_of(t.params.begin(), t.params.end(), [](const std::string& p) { return p == "x" || p == "y"; })) look(t.lhs);
                    return other;
                };
                const auto change = [&](size_t k) { Statement& t = statements[k]; t.rhs = t.lhs; t.lhs = callOf(t.defines, t.params); t.relation = "="; t.defines.clear(); t.params.clear(); expressions[k].name.clear(); };
                if (const auto first = definedBy.find(s.defines); first != definedBy.end()) {
                    if (equation(i)) { change(i); continue; }
                    if (equation(first->second)) { change(first->second); definedBy.erase(first); }
                }
                if (points.count(s.defines) || !definedBy.emplace(s.defines, i).second)
                    throw ExpressionError(s.defines + " is already defined in another line");
                e.name = s.defines;
                if (!s.params.empty()) functions[s.defines] = {s.params, s.lhs};
                else if (std::pair<NodePtr, NodePtr> l; sliderLimits(s.lhs, s.defines, l.first, l.second)) limits[i] = l;
            }
        } catch (const ExpressionError& error) {
            e.error = error.what();
        }
    }
    std::vector<bool> united;                               // lines with units
    readUnits(statements, definedBy, polars, names, united);
    // What is known of the letters. The values of the sliders must obey, because the formulas use it
    auto facts = std::make_shared<Facts>();
    for (const size_t i : said) {
        Expression& e = expressions[i];
        if (e.isTable()) continue;
        try {
            Facts more = *facts;
            for (const SaidFact& f : readFacts(e.text, more, options)) e.found.push_back({f.words.empty() ? "" : f.latex + " " + f.words, f.words.empty() ? f.latex : "", nullptr});
            for (Row& r : e.found) if (!r.label.empty() && r.label[0] == '\\') r.label.erase(0, 1);
            Values values;
            for (bool again = true; again;) {
                again = false;
                for (const std::string& n : more.letters) if (const auto d = definedBy.find(n); d != definedBy.end() && !values.count(n) && statements[d->second].params.empty())
                    try { Budget budget(QUICK / 20); values[n] = compute(statements[d->second].lhs, values, functions); again = true; } catch (const ExpressionError&) {} catch (const TooHeavy&) {}
            }
            if (const std::string wrong = disobeyed(more, values); !wrong.empty()) throw ExpressionError(wrong + " does not obey this, so it is not used");
            *facts = more;
        } catch (const ExpressionError& error) { e.error = error.what(); e.found.clear(); }
    }
    const UseFacts use(facts);
    struct Finish { std::vector<Expression>& all; const std::vector<size_t>& said; ~Finish() { for (const size_t i : said) all[i].kind = all[i].error.empty() ? Kind::Answers : Kind::Error; } } finish{expressions, said};


    // laplace(sin(t)) alone is a function of s, and y = laplace(sin(t)) is drawn with x
    for (size_t i = 0; i < expressions.size(); i++) {
        Statement& s = statements[i];
        if (!s.lhs || !s.defines.empty() || !s.params.empty() || !s.point.empty()) continue;
        const auto open = [&](const NodePtr& n) { return n->type == Node::Type::Transform && std::strchr("LlFf", n->op) && n->args[0]->type == Node::Type::Variable && !definedBy.count(n->args[0]->name) && !COORDINATES.count(n->args[0]->name); };
        if (s.relation.empty()) {
            std::string name;
            const std::function<void(const NodePtr&)> look = [&](const NodePtr& n) { if (name.empty() && open(n)) name = n->args[0]->name; for (const NodePtr& a : n->args) look(a); };
            look(s.lhs);
            if (name.empty()) continue;
            s.defines = "transform" + std::to_string(i);
            s.params = {name};
            functions[s.defines] = {s.params, s.lhs};
            definedBy.emplace(s.defines, i);
        } else if (s.rhs && s.relation == "=" && s.lhs->type == Node::Type::Variable && s.lhs->name == "y") {
            std::vector<std::string> inside;           // in invlaplace(H(s) laplace(u(t))) the second one is a function of the s of the first one
            const std::function<NodePtr(const NodePtr&)> change = [&](const NodePtr& n) -> NodePtr {
                if (!open(n) || std::count(inside.begin(), inside.end(), n->args[0]->name)) return nullptr;
                auto copy = std::make_shared<Node>(*n);
                copy->args[0] = variable("x");
                inside.push_back(n->name);
                copy->args[2] = rewrite(n->args[2], change);
                inside.pop_back();
                return copy;
            };
            s.rhs = rewrite(s.rhs, change);
        }
    }

    // r = 2 is a number when another line uses r, and if not a circle. r = 1 + cos(theta) is always a curve
    if (!polars.empty()) {
        const auto uses = [&](size_t i) {
            std::set<std::string> names;
            Statement& s = statements[i];
            // In r < 2 it is a coordinate, and in y = r a number
            const bool line = COORDINATES.count(s.lhs->name) || (s.rhs && COORDINATES.count(s.rhs->name));
            for (const NodePtr* side : sidesOf(s)) if (s.relation.empty() || line || !((*side)->type == Node::Type::Variable && polar((*side)->name))) collectVariables(*side, names, &functions);
            for (const std::string& p : s.params) names.erase(p);
            return names;
        };
        std::set<std::string> numbers;
        std::vector<bool> isNumber(polars.size());
        for (bool more = true; more;) {
            more = false;
            for (size_t k = 0; k < polars.size(); k++) {
                if (isNumber[k]) continue;
                const std::string& name = statements[polars[k]].defines;
                const std::set<std::string> names = uses(polars[k]);
                bool curve = false;
                for (const std::string& n : RADII.count(name) ? std::vector<std::string>{"theta", "phi", "z"} : is3D ? std::vector<std::string>{"r", "rho", "theta", "phi", "z"} : std::vector<std::string>{"r", "rho"})
                    curve = curve || (n != name && names.count(n) && !numbers.count(n) && !definedBy.count(n));
                if (!curve) { isNumber[k] = more = true; numbers.insert(name); }
            }
        }
        std::set<std::string> used;
        for (size_t i = 0; i < expressions.size(); i++) if (statements[i].lhs) { const auto names = uses(i); used.insert(names.begin(), names.end()); }
        for (size_t k = 0; k < polars.size(); k++) {
            Statement& s = statements[polars[k]];
            Expression& e = expressions[polars[k]];
            if (isNumber[k] && (used.count(s.defines) || ANGLES.count(s.defines))) {
                if (!definedBy.emplace(s.defines, polars[k]).second) { e.error = s.defines + " is already defined in another line"; continue; }
                e.name = s.defines;
                if (std::pair<NodePtr, NodePtr> l; sliderLimits(s.lhs, s.defines, l.first, l.second)) limits[polars[k]] = l;
                continue;
            }
            s.rhs = s.lhs; s.lhs = variable(s.defines); s.relation = "="; s.defines.clear();
        }
    }

    std::vector<Tensor> tensors(expressions.size());        // the lines whose value is a vector or a matrix
    std::vector<char> forms(expressions.size(), 0);         // see lowerVectors
    lowerVectors(statements, definedBy, points, tensors, forms);

    // 3. Every function must exist, receive the right number of values and not call itself
    std::map<std::string, std::string> functionErrors;
    std::function<std::string(const NodePtr&, std::vector<std::string>&)> check =
        [&](const NodePtr& n, std::vector<std::string>& stack) -> std::string {
        if (n->type == Node::Type::UserCall) {
            const auto it = functions.find(n->name);
            if (points.count(n->name)) return n->name + " is a point or a vector, and it cannot be used here";
            if (it == functions.end()) return "The definition of " + n->name + " has an error";
            if (it->second.params.size() != n->args.size())
                return n->name + " needs " + std::to_string(it->second.params.size()) +
                       (it->second.params.size() == 1 ? " value" : " values");
            if (std::find(stack.begin(), stack.end(), n->name) != stack.end())
                return n->name + " cannot depend on itself";
            stack.push_back(n->name);
            const std::string inner = check(it->second.body, stack);
            stack.pop_back();
            if (!inner.empty()) return inner;
        }
        if (n->type == Node::Type::Call && isColorSpace(n->name)) return "Give a name to the color, such as C = " + n->name + "( )";
        for (const NodePtr& a : n->args) {
            const std::string inner = check(a, stack);
            if (!inner.empty()) return inner;
        }
        return "";
    };
    std::vector<std::set<std::string>> needs(expressions.size()), own(expressions.size());
    for (size_t i = 0; i < expressions.size(); i++) {
        Expression& e = expressions[i];
        const Statement& s = statements[i];
        if (e.kind == Kind::Empty || !e.error.empty() || e.job || forms[i] == 'd') continue;
        std::vector<std::string> stack;
        if (!s.params.empty()) stack.push_back(s.defines);
        const bool color = !s.defines.empty() && s.params.empty() && s.lhs->type == Node::Type::Call && isColorSpace(s.lhs->name);
        if (color) for (const NodePtr& a : s.lhs->args) { if (e.error.empty()) e.error = check(a, stack); }
        else for (const NodePtr* side : sidesOf(statements[i])) if (e.error.empty()) e.error = check(*side, stack);
        if (color && e.error.empty()) e.kind = Kind::Color;
        if (!e.error.empty()) continue;
        for (const NodePtr* side : sidesOf(statements[i])) collectVariables(*side, needs[i], &functions);
        if (limits.count(i)) for (const NodePtr& l : {limits[i].first, limits[i].second}) if (l) collectVariables(l, needs[i], &functions);
        for (const std::string& p : s.params) needs[i].erase(p);
        // The names that are coordinates or parameters of this line
        const auto open = [&](const char* name) { return needs[i].count(name) && !definedBy.count(name); };
        const auto take = [&](std::initializer_list<const char*> names, size_t most) { for (const char* n : names) if (own[i].size() < most && open(n)) own[i].insert(n); };
        if (forms[i] == 'f' || forms[i] == 'm' || forms[i] == 'o' || forms[i] == 'r') {                  // a field, or a matrix that can use x
            for (const std::string& c : COORDINATES) if (needs[i].count(c)) own[i].insert(c);
        } else if (!s.point.empty()) {
            const size_t most = is3D ? 2 : 1;
            for (const char* c : {"x", "y", "z"}) if (needs[i].count(c)) e.error = is3D ? "Use t for a curve, such as (cos(t), sin(t), t), and u and v for a surface" : "Use t, such as (t, t^2)";
            if (s.params.size() > most) e.error = is3D ? "A surface has two parameters" : "A curve has one parameter";
            for (const std::string& p : s.params) own[i].insert(p);
            if (s.params.empty()) {
                take({"t", "u", "v"}, most);
                take({"theta"}, most);
                if (own[i].empty() || own[i].count("theta")) take({"phi", "r", "rho"}, most);
            }
        } else if (!s.relation.empty()) {
            const auto alone = [](const NodePtr& n) { return n->type == Node::Type::Variable && polar(n->name); };
            const bool height = is3D && (isVariable(s.lhs, "z") || isVariable(s.rhs, "z"));
            std::set<std::string> outside;                         // of the conditions
            for (const NodePtr* side : sidesOf(statements[i])) collectVariables(withoutConditions(*side), outside, &functions);
            if (alone(s.lhs) || alone(s.rhs) || (!outside.count("x") && !outside.count("y"))) {
                if (is3D && !height) take({"r", "rho", "theta", "phi"}, 4);
                else { take({"r", "rho"}, 1); const size_t n = own[i].size(); take({"theta", "phi"}, n + 1); }
            }
        }
        if (!e.error.empty()) continue;
        for (const std::string& v : needs[i]) {
            if (own[i].count(v)) continue;
            const bool coordinate = COORDINATES.count(v) != 0;
            if (points.count(v)) { e.error = v + " is a point or a vector, and it cannot be used here"; break; }
            if (coordinate && !s.params.empty()) {
                e.error = "Add " + v + " to the variables: " + s.defines + "(" + s.params[0] + ", " + v + ")";
                break;
            }
            if (coordinate && !s.defines.empty() && !color) {
                e.error = s.defines + " must be a number. For a function write " +
                          (s.defines == "f" ? "f" : s.defines) + "(" + v + ") = ...";
                break;
            }
            if (!coordinate && (!definedBy.count(v) || !statements[definedBy[v]].params.empty() || isColorSpace(statements[definedBy[v]].lhs ? statements[definedBy[v]].lhs->name : "")))
                e.missing.push_back(v);
        }
        if (e.error.empty() && !e.missing.empty()) {
            e.error = "No value for ";
            for (size_t k = 0; k < e.missing.size(); k++) e.error += (k ? ", " : "") + e.missing[k];
            if (std::count(e.missing.begin(), e.missing.end(), "i")) e.note = "The imaginary unit is j";
        }
    }

    // The derivatives and the integrals without limits become normal expressions, so they can be drawn.
    // Their formulas can depend on the sign of the sliders
    const Functions written = functions;
    std::vector<bool> calculus(expressions.size());
    bool sums = false;                                      // some of them can have a shorter formula
    for (size_t i = 0; i < expressions.size(); i++) {
        if (expressions[i].kind != Kind::Empty && !expressions[i].job && statements[i].lhs && (expressions[i].error.empty() || !expressions[i].missing.empty()))
            for (const NodePtr* side : sidesOf(statements[i])) calculus[i] = calculus[i] || hasCalculus(*side, written);
        if (options.exact && expressions[i].kind != Kind::Empty && !expressions[i].job && statements[i].lhs && expressions[i].error.empty()) for (const NodePtr* side : sidesOf(statements[i])) sums = sums || (!calculus[i] && hasLongSum(*side));
    }
    if (sums || std::count(calculus.begin(), calculus.end(), true)) {
        Values known;
        for (bool more = true; more;) {
            more = false;
            for (const auto& [name, i] : definedBy) {
                const Statement& s = statements[i];
                if (known.count(name) || !s.params.empty() || expressions[i].kind == Kind::Color || calculus[i] || !expressions[i].error.empty() || !std::all_of(needs[i].begin(), needs[i].end(), [&](const std::string& n) { return known.count(n) > 0; })) continue;
                try { Budget budget(QUICK / 20); known[name] = compute(s.lhs, known, functions); more = true; } catch (const ExpressionError&) {} catch (const TooHeavy&) {}
            }
        }
        JobPtr pending;
        const std::vector<Statement> before = statements;
        for (const bool definitions : {true, false}) for (size_t i = 0; i < expressions.size(); i++) {
            Expression& e = expressions[i];
            Statement& s = statements[i];
            if (!calculus[i] || !e.error.empty() || s.params.empty() == definitions) continue;
            s.solved = true;
            try {
                for (NodePtr* side : sidesOf(s)) {
                    const auto r = solve("replace ", *side, known, written, [node = *side, known, written](Result& r) {
                        try { r.node = withoutCalculus(node, written, known, r.assumptions); }
                        catch (const NoValue& none) { if (hasCalculus(node, {}) && !isWholeAnswer(node)) throw; r.note = none.what(); r.node = makeNode(Node::Type::Number, "", {}, 0, std::nan("")); }
                    });
                    *side = r->node;
                    if (!r->note.empty()) { e.note = r->note; s.none = true; }
                }
                if (definitions && s.point.empty()) functions[s.defines].body = s.lhs;
            } catch (const ExpressionError& error) { e.error = error.what(); e.unsolved = true; }
            catch (const Loading& l) { e.job = pending = l.job; e.kind = Kind::Loading; }
            if (!e.error.empty() || e.kind == Kind::Loading || !options.formulas) continue;
            // The integrals with limits are calculated with numbers until their formulas are ready
            for (NodePtr* side : sidesOf(s)) if (hasCalculus(*side, {})) {
                try { *side = solve("formulas ", *side, known, functions, [node = *side, known, all = functions](Result& r) { r.node = withFormulas(node, all, known, r.assumptions); })->node; }
                catch (const ExpressionError&) {} catch (const Loading&) {}
                const std::string theorem = theoremIn(*side);
                if (!theorem.empty()) e.note = theorem == "Gradient" ? "Calculated with the gradient theorem" : "Calculated with the theorem of " + theorem;
            }
            if (definitions && s.point.empty()) functions[s.defines].body = s.lhs;
        }
        // The lines that use a function that is not ready
        std::function<bool(const NodePtr&, int)> open = [&](const NodePtr& n, int depth) {
            if (n->type == Node::Type::Derivative || n->type == Node::Type::Antiderivative) return true;
            if (n->type == Node::Type::UserCall && depth < 40) if (const auto f = functions.find(n->name); f != functions.end() && open(f->second.body, depth + 1)) return true;
            return std::any_of(n->args.begin(), n->args.end(), [&](const NodePtr& a) { return open(a, depth); });
        };
        for (size_t i = 0; pending && i < expressions.size(); i++) {
            Expression& e = expressions[i];
            if (calculus[i] && e.error.empty() && !e.job) for (const NodePtr* side : sidesOf(statements[i])) if (open(*side, 0)) { e.job = pending; e.kind = Kind::Loading; }
        }
        if (options.exact) for (size_t i = 0; i < expressions.size(); i++) {
            Expression& e = expressions[i];
            const Statement& s = before[i];
            if (statements[i].none || (!calculus[i] && !(sums && s.lhs)) || !s.point.empty() || (!e.error.empty() && e.missing.empty())) continue;
            const NodePtr node = s.relation.empty() || !s.defines.empty() ? s.lhs : s.lhs->type == Node::Type::Variable && (COORDINATES.count(s.lhs->name) || polar(s.lhs->name)) ? s.rhs : nullptr;
            const bool sum = node && !hasCalculus(node, written) && hasLongSum(node);
            if (!node || (!sum && !hasCalculus(node, written)) || e.kind == Kind::Color || !e.solution.empty() || (node->type == Node::Type::Loop && node->op == 'L')) continue;
            try {
                const Exact exact = solve("exact ", node, known, written, [node, known, written](Result& r) { r.exact = exactForm(node, written, known, r.assumptions); })->exact;
                const bool found = exact.found && !exact.partial;
                e.unsolved = !found && !sum && hasCalculus(node, {});     // when it is only in a function, that line already says it
                if (found) e.solution = exact.latex + (exact.constant ? "+C" : "");
                if (e.note.empty()) e.note = exact.note;
            } catch (const ExpressionError&) {} catch (const Loading&) {}
        }
    }

    // A letter that only has an assumption stays as a letter, and its formula is the answer
    for (size_t i = 0; i < expressions.size(); i++) {
        Expression& e = expressions[i];
        if (e.missing.empty() || (e.solution.empty() && e.found.empty()) || !statements[i].defines.empty() || !std::all_of(e.missing.begin(), e.missing.end(), [&](const std::string& n) { return facts->letters.count(n) > 0; })) continue;
        e.error.clear(); e.missing.clear();
        statements[i] = {};
        statements[i].lhs = makeNode(Node::Type::Number, "", {});
        needs[i].clear();
        tensors[i] = {};
        forms[i] = 'r';
    }

    // 4. Constants, in the order in which they depend on each other
    std::set<std::string> visiting;
    std::map<std::string, JobPtr> waiting;                  // constants that a Job is calculating
    std::function<bool(const std::string&)> resolve = [&](const std::string& name) {
        if (constants.count(name)) return true;
        if (waiting.count(name)) return false;
        const auto it = definedBy.find(name);
        if (it == definedBy.end()) return false;
        Expression& e = expressions[it->second];
        if (e.job) { waiting[name] = e.job; return false; }
        if (!e.error.empty() || e.kind == Kind::Color || !visiting.insert(name).second) return false;
        bool ok = true;
        for (const std::string& v : needs[it->second]) {
            ok = ok && resolve(v);
            if (waiting.count(v)) { waiting[name] = waiting[v]; break; }
        }
        visiting.erase(name);
        if (!ok) return false;
        try {
            const NodePtr node = statements[it->second].lhs;
            Value v = node->type == Node::Type::Number ? Value(node->value)
                    : calculate("value", {node}, [node](Result& r, const Values& c, const Functions& f) { r.value = compute(node, c, f); })->value;
            if (v.complex && v.im == 0) v = v.re;
            if (const auto l = limits.find(it->second); l != limits.end()) {
                Budget budget(QUICK);
                const auto limit = [&](const NodePtr& n, double other) {
                    if (!n) return other;
                    const Value r = compute(n, constants, functions);
                    if (r.im != 0 || !std::isfinite(r.re)) throw ExpressionError("The limits must be real numbers");
                    return r.re;
                };
                const double range = std::max(std::fabs(e.sliderMax - e.sliderMin), 1e-9);
                const double low = limit(l->second.first, NAN), high = limit(l->second.second, NAN);
                if (low >= high) throw ExpressionError("The first limit must be smaller than the last one");
                e.limited = true;
                e.sliderMin = !std::isnan(low) ? low : e.sliderMin < high ? e.sliderMin : high - range;
                e.sliderMax = !std::isnan(high) ? high : e.sliderMax > low ? e.sliderMax : low + range;
                if (v.re < e.sliderMin || v.re > e.sliderMax) {
                    v = std::clamp(v.re, e.sliderMin, e.sliderMax);
                    char text[64];
                    std::snprintf(text, sizeof text, "Outside of its limits, so it is %.6g", v.re);
                    e.note = text;
                }
            }
            constants[name] = v;
        }
        catch (const ExpressionError& error) { e.error = error.what(); return false; }
        catch (const TooHeavy&) { e.error = "The limits take too long to calculate"; return false; }
        catch (const Loading& l) { waiting[name] = l.job; return false; }
        return true;
    };
    for (size_t i = 0; i < expressions.size(); i++) {
        Expression& e = expressions[i];
        if (e.kind == Kind::Empty || e.kind == Kind::Loading || !e.error.empty()) continue;
        if (e.job) { e.kind = Kind::Loading; continue; }
        if (forms[i] == 'd') { e.kind = Kind::Definition; continue; }
        for (const std::string& v : needs[i]) {
            if (COORDINATES.count(v) || own[i].count(v) || resolve(v)) continue;
            if (const auto w = waiting.find(v); w != waiting.end()) e.job = w->second;
            else { e.job = nullptr; e.error = "The definition of " + v + " has an error"; break; }
        }
        if (e.job) { e.kind = Kind::Loading; continue; }
        try {
            if (e.error.empty() && e.kind == Kind::Color) { paintColor(e, statements[i].lhs); continue; }
            if (e.error.empty() && !statements[i].defines.empty() && statements[i].params.empty() && statements[i].point.empty() && !resolve(statements[i].defines) && waiting.count(statements[i].defines)) throw Loading{waiting[statements[i].defines]};
            for (const auto& [name, written] : e.domain) for (const std::string& text : {written.first, written.second}) {
                std::set<std::string> names;                // the limits can use other lines
                try { if (!text.empty()) collectVariables(parseStatement(text, {}, options).lhs, names, &functions); } catch (const ExpressionError&) {}
                for (const std::string& n : names) if (!COORDINATES.count(n)) resolve(n);
            }
            // The decimals of each answer
            for (Row& r : e.found) if (r.value && e.error.empty()) {
                std::set<std::string> letters;
                collectVariables(r.value, letters, &functions);
                if (!std::all_of(letters.begin(), letters.end(), [&](const std::string& n) { return resolve(n); })) continue;
                try { Budget budget(QUICK / 20); const Value v = compute(r.value, constants, functions); if (std::isfinite(v.re) && std::isfinite(v.im)) r.latex += "\\approx " + numberText(std::fabs(v.im) < 1e-12 * std::fabs(v.re) ? Value(v.re) : v); } catch (const ExpressionError&) {} catch (const TooHeavy&) {}
            }
            if (e.error.empty() && forms[i]) interpretTensor(e, statements[i], tensors[i], forms[i], own[i]);
            else if (e.error.empty() && (!statements[i].point.empty() || !own[i].empty())) interpretShape(e, statements[i], own[i]);
            else if (e.error.empty()) interpret(e, statements[i]);
            if (e.error.empty() && e.function) {
                // A function of another letter that cannot be drawn is still useful in other lines
                const Statement& s = statements[i];
                takeImpulses(e);
                try { generate(e); } catch (const ExpressionError&) { if (s.params.empty() || s.params[0] == "x") throw; e.kind = Kind::Definition; e.function = nullptr; }
            }
        } catch (const ExpressionError& error) {
            e.error = error.what();
        } catch (const Loading& l) {
            e.job = l.job;
            e.kind = Kind::Loading;
            e.function = nullptr;
            e.shape = nullptr;
            e.note.clear();
        }
        if (!e.error.empty()) e.kind = Kind::Error;
    }
    applyStyles();
    // The results that no line needs now. The last ones stay, to go back to them
    for (auto it = tasks_.begin(); it != tasks_.end();) {
        Task& t = it->second;
        if (!t.used && !t.job->done()) t.job->cancel();
        if (!t.used && (t.waiting || tasks_.size() > 100)) it = tasks_.erase(it); else ++it;
    }

    for (auto it = solved_.begin(); it != solved_.end();) {
        Task& t = it->second;
        if (!t.used && t.job && !t.job->done()) { t.job->cancel(); it = solved_.erase(it); }
        else if (!t.used && solved_.size() > 200) it = solved_.erase(it);
        else ++it;
    }

    // 5. The limits of the sums are integers, so their sliders move from one to the next
    std::set<std::string> counters;
    // In floor(x/T) the period T is not an integer
    const std::function<void(const NodePtr&)> count = [&](const NodePtr& n) {
        if (n->type == Node::Type::Call && (n->name == "floor" || n->name == "ceil" || n->name == "round")) return;
        if (n->type == Node::Type::Variable) counters.insert(n->name);
        for (const NodePtr& a : n->args) count(a);
    };
    std::function<void(const NodePtr&)> findLimits = [&](const NodePtr& n) {
        if (!n) return;
        if (n->type == Node::Type::Loop && std::strchr("+*L", n->op)) { count(n->args[0]); count(n->args[1]); }
        for (const NodePtr& a : n->args) findLimits(a);
    };
    for (Statement& s : statements) for (const NodePtr* side : sidesOf(s)) findLimits(*side);
    for (Expression& e : expressions) {
        if (e.kind != Kind::Slider || !counters.count(e.name)) continue;
        e.integer = true;
        if (!e.limited && e.sliderMin == defaultMin && e.sliderMax == defaultMax) { e.sliderMin = 0; e.sliderMax = 50; }
    }
}

// Surface with two of its cylindrical coordinates as parameters. place: the one that value gives
static Shape cylindrical(const std::string& radius, const std::string& angle, const std::string& height, const NodePtr& value, int place) {
    Shape s;
    s.system = Shape::System::Cylindrical;
    const std::string names[] = {radius, angle, height};
    for (int k = 0; k < 3; k++) {
        s.parts.push_back(k == place ? value : variable(names[k]));
        if (k != place) { Shape::Parameter p; p.name = names[k]; s.parameters.push_back(p); }
    }
    return s;
}

// Points, and curves and surfaces with parameters or in polar, cylindrical or spherical coordinates.
// own: the coordinates and parameters that it uses
void Graph::interpretShape(Expression& e, const Statement& s, const std::set<std::string>& own) {
    if (!s.point.empty()) {
        Shape shape;
        shape.parts = s.point;
        if (shape.parts.size() == 3 && !is3D) { e.error = "Switch to 3D to see this expression"; return; }
        e.flat = shape.parts.size() == 2;
        if (e.flat && is3D) shape.parts.push_back(std::make_shared<Node>());       // z = 0
        // In the order of the function, or in the alphabet
        const std::vector<std::string> names = s.params.empty() ? std::vector<std::string>(own.begin(), own.end()) : s.params;
        for (const std::string& n : names) { Shape::Parameter p; p.name = n; shape.parameters.push_back(p); }
        makeShape(e, shape);
        return;
    }
    NodePtr a = s.lhs, b = s.rhs;
    std::string name;                              // r in r = f(theta)
    if (s.relation == "=") {
        const auto uses = [&](const NodePtr& n, const std::string& v) { std::set<std::string> names; collectVariables(n, names, &functions); return names.count(v) != 0; };
        const auto isolated = [&](const NodePtr& one, const NodePtr& other) {
            return one->type == Node::Type::Variable && (own.count(one->name) || (is3D && one->name == "z")) && !uses(replaceInConditions(other, one->name), one->name);
        };
        if (!isolated(a, b) && isolated(b, a)) std::swap(a, b);
        if (isolated(a, b)) { name = a->name; b = replaceInConditions(b, name); }
        // Without its conditions, because rho = 4 {z > 0} is half a sphere
        const NodePtr value = withoutConditions(b);
        if (uses(value, "x") || uses(value, "y")) name.clear();
        const bool z = uses(value, "z");
        // The conditions with x, y and z are written with the coordinates of the shape
        const auto draw = [&](Shape shape) {
            std::map<std::string, NodePtr> places, parts;
            const auto isB = [&](size_t i) { return i < shape.parts.size() && shape.parts[i] == b; };
            const char* const letters[] = {"A", "B", "C"};
            for (size_t i = 0; i < shape.parts.size(); i++) parts[letters[i]] = isB(i) ? value : shape.parts[i];
            const bool round = shape.system != Shape::System::Cylindrical;
            const char* const across = !round ? "A" : shape.system == Shape::System::Spherical ? "A sin(C)" : "A sin(B)";
            const std::string around = !round || shape.system == Shape::System::Spherical ? "(B)" : "(C)";
            const auto write = [&](const std::string& text) { return renamed(parseStatement(text, {}, options).lhs, parts); };
            places["x"] = write(across + (" cos" + around)); places["y"] = write(across + (" sin" + around));
            if (round) places["z"] = write(shape.system == Shape::System::Spherical ? "A cos(C)" : "A cos(B)");
            for (size_t i = 0; i < shape.parts.size(); i++) if (isB(i)) { shape.parts[i] = renamed(b, places); break; }
            makeShape(e, shape);
        };
        const auto has = [&](const char* n) { return own.count(n) && uses(b, n); };
        const bool theta = has("theta"), phi = has("phi"), radius = RADII.count(name) != 0;
        const std::string angle = theta || !phi ? "theta" : "phi";
        if (!is3D && !name.empty() && !z) {
            Shape shape;
            shape.system = Shape::System::Cylindrical;
            Shape::Parameter p;
            p.name = radius ? angle : has("rho") ? "rho" : "r";
            if (radius || has(p.name.c_str())) {
                shape.parameters = {p};
                if (radius) shape.parts = {b, variable(p.name)}; else shape.parts = {variable(p.name), b};
                draw(shape);
                return;
            }
        }
        if (is3D && !name.empty()) {
            // A surface has the two coordinates that are not name, and nothing else
            const auto spherical = [&](Shape::System system, const std::string& radial, int place) {
                Shape shape;
                shape.system = system;
                const std::string names[] = {radial, "theta", "phi"};
                for (int k = 0; k < 3; k++) {
                    shape.parts.push_back(k == place ? b : variable(names[k]));
                    if (k != place) { Shape::Parameter p; p.name = names[k]; shape.parameters.push_back(p); }
                }
                return shape;
            };
            std::optional<Shape> shape;
            if (radius) {
                const std::string other = name == "r" ? "rho" : "r";
                if (has(other.c_str())) {}
                else if (theta && phi) { if (!z) shape = spherical(name == "r" ? Shape::System::Physics : Shape::System::Spherical, name, 0); }
                else if (name == "r" || z) shape = cylindrical(name, angle, "z", b, 0);
                else shape = spherical(Shape::System::Spherical, name, 0);
            } else if (name == "z") {
                if (!z) shape = cylindrical(has("rho") ? "rho" : "r", angle, "z", b, 2);
            } else {
                const bool r = has("r"), rho = has("rho"), other = name == "theta" ? phi : theta;
                if (!r && !z && (rho || other)) shape = spherical(Shape::System::Spherical, "rho", name == "theta" ? 1 : 2);
                else if (!other && !(r && rho)) shape = cylindrical(rho ? "rho" : "r", name, "z", b, 1);
            }
            if (shape) { draw(*shape); return; }
        }
    }
    // Any other equation: each coordinate is written with x, y and z
    static const std::map<std::string, const char*> flat = {{"r", "sqrt(x^2+y^2)"}, {"rho", "sqrt(x^2+y^2)"}, {"theta", "mod(arg(x+j y),"}, {"phi", "mod(arg(x+j y),"}},
                                                   space = {{"r", "sqrt(x^2+y^2)"}, {"rho", "sqrt(x^2+y^2+z^2)"}, {"theta", "mod(arg(x+j y),"}, {"phi", "arccos(z/sqrt(x^2+y^2+z^2))"}};
    std::map<std::string, NodePtr> names;
    for (const std::string& n : own) {
        std::string text = (is3D ? space : flat).at(n);
        if (text.back() == ',') text += options.degrees ? "360)" : "2pi)";
        names[n] = parseStatement(text, {}, options).lhs;
    }
    Statement plain = s;
    // The functions that this line uses have their coordinates as values, so only the names of the line change
    plain.lhs = renamed(s.lhs, names); plain.rhs = renamed(s.rhs, names);
    interpret(e, plain);
}

// Its limits and its functions
void Graph::makeShape(Expression& e, Shape shape) {
    const size_t count = shape.parameters.size();
    e.kind = count == 0 ? Kind::Point : count == 1 ? Kind::Curve : Kind::Patch;
    std::vector<std::string> names;
    for (const Shape::Parameter& p : shape.parameters) names.push_back(p.name);
    const bool direct = shape.system == Shape::System::Cartesian;
    char id[80];
    std::snprintf(id, sizeof id, "shape %d %d %d ", options.complexAs, options.degrees, (int)shape.system);
    std::string kind = id;
    for (const std::string& n : names) kind += n + " ";
    const double turn = options.degrees ? 360 : 6.283185307179586476925;
    const auto result = calculate(kind, shape.parts, [=, parts = shape.parts, options = options](Result& r, const Values& c, const Functions& f) {
        for (const NodePtr& p : parts) r.functions.push_back(LongFunction::build(p, c, f, names, options.complexAs));
        // (cos(t), sin(t)) is drawn once, and also r = cos(theta/3)
        for (const std::string& n : names) {
            NodePtr all = parts[0];
            if (direct) for (size_t i = 1; i < parts.size(); i++) all = plus(all, parts[i]);
            else if (count == 1) all = plus(all, callBuiltin("cos", options.degrees ? times(variable(n), 3.14159265358979323846 / 180) : variable(n)));
            double period = direct || count == 1 ? findPeriod(all, n, c, f) : 0;
            // A helix does not repeat, but one turn is a good start
            if (direct && count == 1 && period <= 0) for (const NodePtr& p : parts) period = std::max(period, findPeriod(p, n, c, f));
            r.periods.push_back(period);
        }
    });
    shape.functions = result->functions;
    shape.degrees = options.degrees;
    shape.content = kind;
    for (const NodePtr& p : shape.parts) shape.content += contentOf(p, constants, functions) + "|";
    for (const auto& f : shape.functions) if (f->complex()) e.note = PROJECTION_NOTES[options.complexAs];
    if (shape.system == Shape::System::Physics) e.note = "Here theta is the angle from the z axis";

    const auto limit = [&](const NodePtr& n) {
        Budget budget(QUICK);
        std::set<std::string> letters;
        collectVariables(n, letters, &functions);
        for (const std::string& l : letters) if (!constants.count(l)) throw ExpressionError("No value for " + l + " in the limits");
        const Value v = compute(n, constants, functions);
        if (v.im != 0 || std::isnan(v.re)) throw ExpressionError("The limits must be real numbers");
        return v.re;
    };
    std::vector<NodePtr> free;
    if (direct && count == 2) for (const NodePtr& p : shape.parts) free.push_back(withoutConditions(p));
    const int half = free.empty() ? -1 : halfTurn(free, names, turn, constants, functions);
    for (size_t i = 0; i < count; i++) {
        Shape::Parameter& p = shape.parameters[i];
        using Edge = Shape::Parameter;
        // The angle from the z axis is phi, or theta in the other convention
        const bool down = (shape.system == Shape::System::Spherical && p.name == "phi") || (shape.system == Shape::System::Physics && p.name == "theta");
        if (direct) {
            const double period = result->periods[i];
            p.high = ANGLES.count(p.name) ? (p.name == "phi" && count == 2 ? turn / 2 : turn) : 1;
            if (period > 0 && period <= 200 * turn && !ANGLES.count(p.name)) p.high = period;
            if (ANGLES.count(p.name)) p.line = turn / 24;
            else if (std::fabs(p.high / turn - std::round(p.high / turn)) < 1e-9) p.line = p.high / 24;
        } else if (ANGLES.count(p.name)) {
            p.high = down ? turn / 2 : turn;
            if (count == 1) { const double period = result->periods[i]; p.high = period > 0 && period <= 50 * turn ? period : 6 * turn; }
            p.line = turn / 24;
        } else {
            p.highEdge = Edge::Reach;
            if (p.name == "z") p.lowEdge = Edge::MinusReach;
        }
        NodePtr low, high;
        for (const NodePtr& part : shape.parts) readLimits(part, p.name, low, high);
        if (half == (int)i && !low && !high) { p.high = turn / 2; if (p.line > 0) p.line = turn / 24; }
        e.shape = std::make_shared<Shape>(shape);                  // so the limits can be corrected, also when they are half written
        try {
            const auto written = e.domain.find(p.name);
            const auto read = [&](const std::string& text, NodePtr& n) {
                std::string only;
                for (const char c : text) if (c != ' ' && c != '\\') only += c;
                if (only == "infty" || only == "+infty" || only == "-infty") {
                    auto edge = std::make_shared<Node>();
                    edge->value = only[0] == '-' ? -INFINITY : INFINITY;
                    n = edge;
                }
                else if (text.find_first_not_of(' ') != std::string::npos) n = parseStatement(text, {}, options).lhs;
            };
            if (written != e.domain.end()) { read(written->second.first, low); read(written->second.second, high); }
            // Infinity is the edge of the graph
            if (low) { p.low = limit(low); p.lowEdge = p.low == -INFINITY ? Edge::MinusReach : Edge::Number; }
            if (high) { p.high = limit(high); p.highEdge = p.high == INFINITY ? Edge::Reach : Edge::Number; }
        } catch (const TooHeavy&) { throw ExpressionError("The limits take too long to calculate"); }
        if (p.lowEdge == Edge::Number && p.highEdge == Edge::Number && !(p.low < p.high)) throw ExpressionError("The first limit must be smaller than the last one");
        char text[80];
        std::snprintf(text, sizeof text, "%d %.17g %d %.17g ", p.lowEdge, p.low, p.highEdge, p.high);
        shape.content += text;
    }
    e.shape = std::make_shared<Shape>(shape);
    if (count > 0) return;
    e.place = shape.run(nullptr, 1)[0];
    if (!e.result) return;
    std::vector<std::string> texts;                                // the result of an operation
    bool complex = false;
    for (const NodePtr& p : shape.parts) {
        Budget budget(QUICK);
        try { const Value v = compute(p, constants, functions); complex = complex || (v.complex && v.im != 0); texts.push_back(numberText(v)); } catch (const TooHeavy&) { return; }
    }
    if (e.flat && texts.size() == 3) texts.pop_back();             // written with two values
    e.numbers = matrixText(texts, (int)texts.size());
    if (complex) { e.kind = Kind::Matrix; e.shape = nullptr; e.note.clear(); }      // it has no place
}

void Graph::interpret(Expression& e, const Statement& s) {
    std::set<std::string> v;
    collectVariables(s.lhs, v);
    if (s.rhs) collectVariables(s.rhs, v);
    const bool x = v.count("x"), y = v.count("y"), z = v.count("z");
    const char* only3D = "Switch to 3D to see this expression";

    if (!s.params.empty()) {                       // f(x) = ... or f(x, y) = ...
        const size_t count = s.params.size();
        // c(n) is a function to use in other lines. The others are drawn, with any letter in the place of x
        if (counter(s.params[0]) || (count == 2 && counter(s.params[1]))) { e.kind = Kind::Definition; return; }
        if (is3D && RADII.count(s.params[0]) && (count == 1 || (count == 2 && ANGLES.count(s.params[1])))) {
            makeShape(e, cylindrical(s.params[0], count == 2 ? s.params[1] : "theta", "", callOf(s.defines, s.params), 2));
            return;
        }
        if (is3D && s.params[0] != "x" && (count == 1 || ANGLES.count(s.params[0]) || ANGLES.count(s.params[1]))) { e.kind = Kind::Definition; return; }
        if (count == 1 && !is3D) { e.kind = Kind::CurveY; e.function = callOf(s.defines, {"x"}); }
        else if (count == 1) { e.kind = Kind::Surface; e.function = callOf(s.defines, {"x"}); }
        else if (count == 2 && is3D) { e.kind = Kind::Surface; e.function = callOf(s.defines, {"x", "y"}); }
        else e.kind = Kind::Definition;
        return;
    }
    if (!s.defines.empty()) {
        if (s.lhs->type == Node::Type::Loop && s.lhs->op == 'L') { e.error = "Write stem without a name"; return; }
        e.kind = isLiteral(s.lhs) && !s.solved ? Kind::Slider : Kind::Constant;
        e.value = constants[s.defines];
        return;
    }
    if (s.relation.empty() && s.lhs->type == Node::Type::Loop && s.lhs->op == 'L') { calculateStems(e, s.lhs); return; }
    if (s.relation.empty()) {                      // only an expression
        if (!x && !y && !z) {
            e.kind = Kind::Constant;
            e.value = calculate("value", {s.lhs}, [node = s.lhs](Result& r, const Values& c, const Functions& f) { r.value = compute(node, c, f); })->value;
            if (e.value.complex && e.value.im == 0) e.value = e.value.re;
            return;
        }
        if (e.result && (z || (y && !is3D))) { e.kind = Kind::Definition; return; }      // its solution is what matters
        if (z) { e.error = is3D ? "Write an equation, such as z = x + y" : only3D; return; }
        if (y && !is3D) { e.error = "Write an equation, or switch to 3D"; return; }
        e.kind = is3D ? Kind::Surface : Kind::CurveY;
        e.function = s.lhs;
        return;
    }

    NodePtr a = s.lhs, b = s.rhs;
    if (s.relation == "=" && !is3D) {               // y = x^2 {1 < y < 5}
        if (isVariable(a, "y")) b = replaceInConditions(b, "y");
        else if (isVariable(a, "x")) b = replaceInConditions(b, "x");
    } else if (s.relation == "=" && isVariable(a, "z")) b = replaceInConditions(b, "z");
    if (s.relation[0] == '<') e.inequality = -1;
    if (s.relation[0] == '>') e.inequality = 1;
    e.strict = s.relation == "<" || s.relation == ">";
    const bool body = is3D && e.inequality && materials && mat.study == FemProblem::Gas;       // a solid in the wind
    if (is3D && e.inequality && !body && materials) { e.error = "Inequalities are only drawn in 2D"; return; }
    if (!x && !y && !z) { e.error = "This equation has no x, y or z"; return; }
    if (is3D && e.inequality && !body) { interpretSolid(e, a, b); return; }

    auto uses = [](const NodePtr& n, const char* name) {
        std::set<std::string> vars; collectVariables(n, vars); return vars.count(name) != 0;
    };
    // name = f(others), also when it is written as f(others) = name
    auto isolated = [&](const char* name) {
        if (isVariable(b, name) && !uses(a, name)) { std::swap(a, b); e.inequality = -e.inequality; }
        return isVariable(a, name) && !uses(b, name);
    };
    if (body) { e.kind = Kind::Implicit3D; e.function = minus(a, b); }
    else if (is3D) {
        const auto flat = [&](const NodePtr& n) { return uses(n, "x") || uses(n, "y"); };
        if (isolated("z")) { e.kind = Kind::Surface; e.function = b; }
        // Two heights that are equal. y = x^2 and x^2 + y^2 = 9 are still surfaces
        else if (s.relation == "=" && !z && !e.wall && flat(a) && flat(b) && !isolated("x") && !isolated("y")) { e.kind = Kind::Crossing; e.sides = {a, b}; e.function = minus(a, b); }
        else { e.kind = Kind::Implicit3D; e.function = minus(a, b); }
    } else if (z) {
        e.error = only3D;
    } else if (isolated("y")) { e.kind = Kind::CurveY; e.function = b; }
    else if (isolated("x")) { e.kind = Kind::CurveX; e.function = b; }
    else { e.kind = Kind::Implicit; e.function = minus(a, b); }
}

// x^2 + y^2 + z^2 < 4 {z > 0}: where F, the largest of all the differences, is negative
void Graph::interpretSolid(Expression& e, const NodePtr& a, const NodePtr& b) {
    const auto minus = [](const NodePtr& p, const NodePtr& q) { return makeNode(Node::Type::Binary, "", {p, q}, '-'); };
    const NodePtr p = withoutConditions(a), q = withoutConditions(b);
    NodePtr F = e.inequality < 0 ? minus(p, q) : minus(q, p);
    const std::function<void(const NodePtr&)> look = [&](const NodePtr& n) {
        if (n->type == Node::Type::Choose && n->args[1]->type == Node::Type::Number && n->args[2]->type == Node::Type::Number && std::isnan(n->args[2]->value)) F = callBuiltin("max", {F, regionFunction(n->args[0])});
        for (const NodePtr& c : n->args) if (c) look(c);
    };
    look(a); look(b);
    e.kind = Kind::Implicit3D;
    e.function = F;
    e.inequality = -1;
    e.solid = true;
    if (hasCalculus(F, {})) return;
    try {
        const auto r = calculate("solid", {F}, [F](Result& r, const Values& c, const Functions& f) {
            const auto tape = Tape::build(F, c, f, {"x", "y", "z"});
            if (!tape || tape->complex()) return;
            const SolidSize s = measureSolid(*tape);
            if (!s.unsure) r.values = {s.closed ? 1.0 : 0.0, s.empty ? 1.0 : 0.0, s.volume, s.centre.x, s.centre.y, s.centre.z};
        });
        if (r->values.empty()) return;
        const auto short_ = [](double v) { char t[40]; std::snprintf(t, sizeof t, "%.4g", v); std::string s = t; if (const size_t at = s.find('e'); at != std::string::npos) s = s.substr(0, at) + "\\cdot 10^{" + std::to_string(std::atoi(s.c_str() + at + 1)) + "}"; return s; };
        if (r->values[0].re == 0) e.found.push_back({"It goes on without end, so it has no volume", "", nullptr, "The box of the view is what is drawn. With a restriction such as {0 < z < 2} it would have an end"});
        else if (r->values[1].re != 0) e.note = "No point obeys this, so there is nothing to draw";
        else {
            e.found.push_back({"Volume", short_(r->values[2].re), nullptr, "Calculated with small boxes, so its last digit can be wrong. iiint_R 1 dV gives the exact one of a region R = {...}"});
            e.found.push_back({"Centre", "\\left(" + short_(r->values[3].re) + ",\\ " + short_(r->values[4].re) + ",\\ " + short_(r->values[5].re) + "\\right)", nullptr, "Where it would be in balance, when it has the same density everywhere"});
        }
    } catch (const Loading&) {}
}

void Graph::generate(Expression& e) {
    if (e.kind == Kind::Crossing) return;                          // the processor finds it
    const Kind kind = e.kind;
    const bool implicit = kind == Kind::Implicit || kind == Kind::Implicit3D;
    // Sums that are geometric series, and formulas with many decimals, such as the ones of a filter of order 3
    if (options.formulas) {
        const NodePtr closed = withoutSeries(e.function, constants, functions);
        const std::function<bool(const NodePtr&)> decimals = [&](const NodePtr& n) { return n->type == Node::Type::Number ? std::fabs(n->value * 1e8 - std::round(n->value * 1e8)) > 1e-3 : std::any_of(n->args.begin(), n->args.end(), decimals); };
        if (closed != e.function || (!constants.empty() && decimals(closed))) e.function = withConstants(closed, "0k" + std::to_string(std::abs(e.id)) + "_", functions, constants);
    }
    char id[120];
    std::snprintf(id, sizeof id, "graph %d %d %d %d %d", (int)kind, options.complexAs, options.maxTerms, options.degrees, options.alsoI);
    const std::string name = id;
    std::snprintf(id, sizeof id, " %.17g", reach_);
    const auto result = calculate(name + id, {e.function}, [=, node = e.function, options = options, reach = reach_](Result& r, const Values& c, const Functions& f) {
        // Work for each frame that a modest graphics card can do. Curves need few points, the others all the pixels
        const double most = kind == Kind::Implicit3D ? 30 : kind == Kind::Surface || kind == Kind::Implicit ? 600 : 20000;
        try {
            const std::string projection = implicit ? "" : PROJECTIONS[options.complexAs];
            try { r.code = toGLSL(node, c, f, options, projection, reach); }
            catch (const NeedsProcessor&) { if (kind != Kind::Implicit3D) throw; r.code = toGLSL(node, c, f, options, projection, reach, true); }
            if (r.code.terms > most) {
                char text[160];
                std::snprintf(text, sizeof text, "This needs %.0f terms for each point, and the maximum here is %.0f. Use fewer terms", r.code.terms, most);
                throw TooManyTerms(text);
            }
            if (implicit) r.tape = Tape::build(node, c, f, {"x", "y", "z"});
            if (r.tape && r.tape->complex()) r.tape = nullptr;
        } catch (const TooManyTerms& reason) {
            if (kind == Kind::Implicit3D && dynamic_cast<const NeedsProcessor*>(&reason)) throw ExpressionError(reason.what());
            if (kind == Kind::Implicit3D) throw ExpressionError("An equation in 3D can have up to 30 terms. A surface such as z = f(x, y) can have more");
            r.code = {};
            const std::vector<std::string> inputs = kind == Kind::CurveY ? std::vector<std::string>{"x"} : kind == Kind::CurveX ? std::vector<std::string>{"y"} : std::vector<std::string>{"x", "y"};
            r.slow = LongFunction::build(node, c, f, inputs, implicit ? -1 : options.complexAs);
            r.code.complex = r.slow->complex() && !implicit;
        }
    });
    const ShaderCode& code = result->code;
    e.glsl = code.source;
    e.uniforms = code.uniforms;
    e.tables = code.tables;
    e.terms = result->slow ? result->slow->terms() : code.terms;
    e.tape = result->tape;
    e.slow = result->slow;
    if (e.slow) e.content = name + contentOf(e.function, constants, functions);
    usesReach_ = usesReach_ || code.usesReach;
    if (code.complex) {
        e.function = callBuiltin(PROJECTIONS[options.complexAs], e.function);
        e.note = PROJECTION_NOTES[options.complexAs];
    }
}

// C = hsv(40x, 1, 1): the components can use x, y and z, and then the shaders calculate it in each point
void Graph::paintColor(Expression& e, const NodePtr& color) {
    std::set<std::string> names;
    collectVariables(color, names, &functions);
    Budget budget(QUICK);
    const auto at = [&](double p) {
        Values values = constants;
        for (const std::string& c : COORDINATES) values[c] = p;
        glm::vec3 c;
        for (int i = 0; i < 3; i++) {
            const Value v = compute(color->args[i], values, functions);
            if (v.im != 0) throw ExpressionError("The parts of a color must be real numbers");
            c[i] = std::isfinite(v.re) ? (float)v.re : 0;
        }
        return toRgb(color->name, c);
    };
    try {
        e.tint = at(0);
        if (std::none_of(names.begin(), names.end(), [](const std::string& n) { return COORDINATES.count(n) > 0; })) return;
        for (int i = 0; i < 16; i++) e.shades.push_back(at((i - 7.5) * 0.4));
        std::string parts[3];
        for (int i = 0; i < 3; i++) {
            const ShaderCode code = toGLSL(color->args[i], constants, functions, options, PROJECTIONS[0], reach_, true);
            if (!code.tables.empty() || code.terms > 60) throw ExpressionError("This color has too many terms");
            // The names cannot be the ones of the function that uses the color
            // Other names for its functions: f_ and s_ at the start of a word, and F
            const std::string number = std::to_string(i), &from = code.source;
            const auto start = [&](size_t k) { return k == 0 || !(std::isalnum((unsigned char)from[k - 1]) || from[k - 1] == '_'); };
            std::string source;
            for (size_t k = 0; k < from.size(); k++) {
                if ((from[k] == 'f' || from[k] == 's') && k + 1 < from.size() && from[k + 1] == '_' && start(k)) source += "k" + number;
                if (from.compare(k, 8, "float F(") == 0 && start(k)) { source += "float k_part" + number + "("; k += 7; } else source += from[k];
            }
            std::istringstream lines(source);
            for (std::string line; std::getline(lines, line);) if (line.rfind("uniform", 0) != 0 || e.paint.find(line) == std::string::npos) e.paint += line + "\n";
            for (const std::string& u : code.uniforms) e.uniforms.insert(u);
        }
        e.paint += "vec3 paint(vec3 p) { return k_" + color->name + "(vec3(k_part0(p.x, p.y, p.z), k_part1(p.x, p.y, p.z), k_part2(p.x, p.y, p.z))); }\n";
    } catch (const TooHeavy&) { throw ExpressionError("This color takes too long to calculate"); }
    catch (const NeedsProcessor& error) { throw ExpressionError(error.what()); }
    catch (const TooManyTerms&) { throw ExpressionError("This color has too many terms"); }
}

// 3e7 in a box is a number, although in a line it is 3 e 7
static bool plainNumber(const std::string& text, double& v) {
    if (text.find_first_not_of("0123456789.eE+- ") != std::string::npos || text.find_first_of("0123456789") == std::string::npos) return false;
    const char* start = text.c_str();
    char* end = nullptr;
    v = std::strtod(start, &end);
    while (*end == ' ') end++;
    return end != start && !*end;
}

// Colors and numbers of the styles
void Graph::applyStyles() {
    const auto number = [&](const std::string& text, float otherwise, float low, float high) {
        if (text.find_first_not_of(' ') == std::string::npos) return otherwise;
        if (double v; plainNumber(text, v)) return std::clamp((float)v, low, high);
        try {
            Budget budget(QUICK / 20);
            const Value v = compute(parseStatement(text, {}, options).lhs, constants, functions);
            return std::isfinite(v.re) ? std::clamp((float)v.re, low, high) : otherwise;
        } catch (const std::exception&) { return otherwise; } catch (const TooHeavy&) { return otherwise; }
    };
    const auto numberExactly = [&](const std::string& text) -> double {
        if (double v; plainNumber(text, v)) return v;
        try {
            Budget budget(QUICK / 20);
            const Value v = compute(parseStatement(text, {}, options).lhs, constants, functions);
            return v.im == 0 ? v.re : NAN;
        } catch (const std::exception&) { return NAN; } catch (const TooHeavy&) { return NAN; }
    };
    field.offset = number(field.at, 0, -1e9f, 1e9f);
    field.thickness = number(field.radius, (float)FieldOptions().thickness, 1e-9f, 1e9f);
    field.degrees = number(field.temperature, 20, -200, 1500);
    field.hertz = number(field.frequency, 0, 0, 1e12f);
    if (antenna) {
        const AntennaOptions normal;
        ant.megahertz = number(ant.frequency, (float)normal.megahertz, 1e-6f, 1e7f);
        ant.thickness = number(ant.radius, (float)normal.thickness, 1e-9f, 1e6f);
        ant.from = number(ant.low, (float)(ant.megahertz * 0.5), 1e-6f, 1e7f);
        ant.to = number(ant.high, (float)(ant.megahertz * 1.5), 1e-6f, 1e7f);
        ant.offset = number(ant.at, 0, -1e9f, 1e9f);
    }
    if (wave) analyzeLine([&](const std::string& text) { return (double)numberExactly(text); });
    if (motor) analyzeMotor([&](const std::string& text) { return (double)numberExactly(text); });
    if (quantum) analyzeQuantum([&](const std::string& text) { return (double)numberExactly(text); });
    for (Expression& e : expressions) e.piece = nullptr;
    analyzeCuts(numberExactly);
    // The smoke of a piece has the color of its line, so the colors are known before the pieces
    for (Expression& e : expressions) {
        if (e.kind == Kind::Color) continue;
        if (e.style.custom >= 0) e.tint = fromHex(e.style.custom);
        if (!e.style.colorName.empty()) for (const Expression& c : expressions) if (c.kind == Kind::Color && c.name == e.style.colorName) e.tint = c.tint;
    }
    if (materials) { analyzeParts(numberExactly); analyzePieces(numberExactly); }
    for (Expression& e : expressions) if (e.solid) {
        const auto axis = e.start.find("open"), at = e.start.find("openat");
        e.openAxis = axis == e.start.end() || axis->second.size() != 1 || axis->second[0] < 'x' || axis->second[0] > 'z' ? -1 : axis->second[0] - 'x';
        e.openAt = at == e.start.end() || at->second.empty() ? 0 : numberExactly(at->second);
    }
    for (Expression& e : expressions) {
        if (e.kind == Kind::Color) continue;
        if (magnetic && e.kind == Kind::Curve)
            e.amperes = number(e.current, e.current.find_first_not_of(' ') == std::string::npos ? 1 : NAN, -1e12f, 1e12f);
        if (antenna && e.kind == Kind::Curve) {
            const auto at = e.start.find("feed");
            e.feed = at == e.start.end() ? -1 : number(at->second, -1, 0, 1);
            e.volts = 1;
            if (e.current.find_first_not_of(' ') != std::string::npos) try {
                Budget budget(QUICK / 20);
                const Value v = compute(parseStatement(e.current, {}, options).lhs, constants, functions);
                e.volts = std::isfinite(v.re) && std::isfinite(v.im) ? std::complex<double>(v.re, v.im) : NAN;
            } catch (const std::exception&) { e.volts = NAN; } catch (const TooHeavy&) { e.volts = NAN; }
        }
        e.opacity = number(e.style.opacity, 1, 0, 1);
        e.lineWidth = number(e.style.width, -1, 0, 50);
        e.fillOpacity = number(e.style.fillOpacity, -1, 0, 1);
        if (e.style.colorName.empty()) continue;
        for (const Expression& c : expressions) {
            if (c.kind != Kind::Color || c.name != e.style.colorName) continue;
            e.tint = c.tint;
            e.shades = c.shades;
            if (!e.function && !e.shape) break;
            e.paint = c.paint;
            e.uniforms.insert(c.uniforms.begin(), c.uniforms.end());
        }
    }
}

void Graph::prepareExact(const Expression& e) const {
    if (e.prepared || e.slow) return;
    e.prepared = true;
    if (e.kind == Kind::CurveY || e.kind == Kind::CurveX) {
        e.period = findPeriod(e.function, e.kind == Kind::CurveY ? "x" : "y", constants, functions);
        e.exact = Tape::build(e.function, constants, functions, {e.kind == Kind::CurveY ? "x" : "y"});
        if (e.exact && e.exact->complex()) e.exact = nullptr;
    }
}

// The deltas of a curve become arrows, and the curve is drawn without them
void Graph::takeImpulses(Expression& e) {
    if (!mentionsImpulses(e.function, functions)) return;
    if (e.kind != Kind::CurveY && e.kind != Kind::CurveX) throw ExpressionError("A delta is only drawn in a curve, such as y = delta(x)");
    const std::string x = e.kind == Kind::CurveY ? "x" : "y";
    const auto result = calculate("arrows " + x, {e.function}, [x, node = e.function](Result& r, const Values& c, const Functions& f) { r.arrows = arrowsOf(node, x, f, c); });
    Budget budget(QUICK);
    std::map<double, Value> all;
    bool complex = false;
    try {
        for (const DeltaArrow& a : result->arrows) {
            Values v = constants;
            std::function<void(size_t)> next = [&](size_t k) {
                if (k < a.sums.size()) {
                    const NodePtr& s = a.sums[k];
                    const double first = std::round(compute(s->args[0], v, functions).re), last = std::round(compute(s->args[1], v, functions).re);
                    if (!(last - first < 5000)) throw ExpressionError("There are too many deltas");
                    for (double i = first; i <= last; i++) { v[s->name] = i; next(k + 1); }
                    v.erase(s->name);
                    return;
                }
                const Value place = compute(a.place, v, functions), weight = compute(a.weight, v, functions);
                if (!std::isfinite(place.re) || std::fabs(place.im) > 1e-9 || !std::isfinite(weight.re) || !std::isfinite(weight.im)) return;
                Value& total = all[place.re];
                total = Value(total.re + weight.re, total.im + weight.im);
                complex = complex || std::fabs(weight.im) > 1e-12;
            };
            next(0);
        }
    } catch (const TooHeavy&) { throw ExpressionError("These deltas take too long to calculate"); }
    for (const auto& [place, w] : all) {
        const double shown = !complex ? w.re : options.complexAs == 0 ? w.re : options.complexAs == 1 ? w.im : options.complexAs == 2 ? std::hypot(w.re, w.im) : std::atan2(w.im, w.re);
        if (std::fabs(shown) > 1e-12) e.impulses.push_back({place, shown});
    }
    if (complex) e.note = PROJECTION_NOTES[options.complexAs];
    e.function = withoutImpulses(e.function, functions);
}

void Graph::calculateStems(Expression& e, const NodePtr& loop) {
    if (mentionsImpulses(loop, functions)) throw ExpressionError("With whole numbers write delta[n], which is 1 at n = 0");
    std::set<std::string> names;
    collectVariables(loop, names);
    for (const std::string& name : names)
        if (COORDINATES.count(name)) throw ExpressionError("A stem cannot depend on " + name);
    const auto result = calculate((is3D ? "stem in space " : "stem ") + std::to_string(options.complexAs) + " " + std::to_string(options.maxTerms), {loop},
                                  [loop, options = options, space = is3D](Result& r, const Values& c, const Functions& f) {
        const Value first = compute(loop->args[0], c, f), last = compute(loop->args[1], c, f);
        if (first.im != 0 || last.im != 0) throw ExpressionError("The limits must be real numbers");
        const double a = std::floor(first.re + 0.5), b = std::floor(last.re + 0.5);
        if (b - a >= options.maxTerms) throw ExpressionError("There are too many stems. You can change the maximum in Settings");
        if (space) {                                   // with two letters they stand on the plane, and complex ones turn around the axis of n
            const NodePtr inner = loop->args[2]->type == Node::Type::Loop && loop->args[2]->op == 'L' ? loop->args[2] : nullptr;
            Values v = c;
            for (double n = a; n <= b; n++) {
                v[loop->name] = n;
                if (!inner) { const Value w = compute(loop->args[2], v, f); r.arrows3.push_back({{n, 0, 0}, {n, w.re, w.im}}); if (std::fabs(w.im) > 1e-12 * std::fabs(w.re)) r.note = "Complex values: the real part goes with y, and the imaginary one with z"; continue; }
                const double low = std::floor(compute(inner->args[0], v, f).re + 0.5), high = std::floor(compute(inner->args[1], v, f).re + 0.5);
                if ((b - a + 1) * (high - low + 1) > 10000) throw ExpressionError("There are too many stems");
                for (double m = low; m <= high; m++) { v[inner->name] = m; const Value w = compute(inner->args[2], v, f); r.arrows3.push_back({{n, m, 0}, {n, m, w.complex && w.im != 0 ? std::hypot(w.re, w.im) : w.re}}); if (w.complex && w.im != 0) r.note = "Complex values: showing the magnitude"; }
            }
            if (!inner && r.note.empty()) for (auto& [from, to] : r.arrows3) to = {to.x, 0, to.y};
            return;
        }
        // The body is calculated as a function of the index
        Functions all = f;
        all["stem"] = {{loop->name}, loop->args[2]};
        for (double k = a; k <= b; k++) {
            auto index = std::make_shared<Node>();
            index->value = k;
            auto call = std::make_shared<Node>();
            call->type = Node::Type::UserCall; call->name = "stem"; call->args = {index};
            Value v = compute(call, c, all);
            if (v.complex && v.im != 0) {
                v = compute(callBuiltin(PROJECTIONS[options.complexAs], call), c, all);
                r.note = PROJECTION_NOTES[options.complexAs];
            }
            r.points.push_back({k, v.re});
            Background::progress((k - a + 1) / (b - a + 1));
        }
    });
    e.points = result->points;
    e.note = result->note;
    e.stems = result->arrows3;
    e.kind = Kind::Stem;
}

// "V = 24{4 <= V <= 48}" as "V = 24" and the part of the limits, which is empty when there are none. The limits can be written inside or
// after an exponent, and there can be other braces before them, such as the ones of a fraction
static std::pair<std::string, std::string> splitLimits(const std::string& text) {
    const size_t equal = text.find('=');
    if (equal == std::string::npos) return {text, ""};
    size_t brace = text.find("\\left\\{", equal);
    if (brace == std::string::npos) brace = text.find("\\{", equal);
    for (size_t i = equal + 1, depth = 0; brace == std::string::npos && i < text.size(); i++) {
        if (text[i] != '{') continue;
        size_t end = i;                                // a brace with a comparison directly inside
        for (depth = 0; end < text.size(); end++) {
            if (text[end] == '{') depth++;
            else if (text[end] == '}' && --depth == 0) break;
            else if (depth == 1 && (text[end] == '<' || text[end] == '>' || text.compare(end, 3, "\\le") == 0 || text.compare(end, 3, "\\ge") == 0) && text.compare(end, 5, "\\left") != 0) { brace = i; break; }
        }
    }
    if (brace == std::string::npos) return {text, ""};
    std::string before = text.substr(0, brace), limits = text.substr(brace);
    const auto trim = [&] { while (!before.empty() && before.back() == ' ') before.pop_back(); };
    const auto ends = [&](const char* s) { const size_t n = std::strlen(s); return before.size() >= n && before.compare(before.size() - n, n, s) == 0; };
    int open = 0;
    for (const char c : before) open += (c == '{') - (c == '}');
    for (; open > 0; open--) {                         // the ones that close after the limits
        trim();
        if (ends("^{")) before.erase(before.size() - 2); else before += "}";
        while (!limits.empty() && limits.back() == ' ') limits.pop_back();
        if (!limits.empty() && limits.back() == '}') limits.pop_back();
    }
    trim();
    for (const char* empty : {"^{}", "^{ }", "^"}) if (ends(empty)) { before.erase(before.size() - std::strlen(empty)); trim(); }
    return {before, limits};
}

void Graph::setSlider(Expression& e, double value) {
    const double range = std::fabs(e.sliderMax - e.sliderMin);
    // Three digits more than the range are enough to move smoothly
    const double step = e.step > 0 ? e.step : e.integer ? 1 : std::pow(10.0, std::floor(std::log10(range > 0 ? range : 1.0)) - 2);
    // With a step written by the user, the values are counted from the first one
    const double origin = e.step > 0 ? e.sliderMin : 0;
    value = std::clamp(origin + std::round((value - origin) / step) * step, e.sliderMin, e.sliderMax);
    if (e.step > 0 && value == e.sliderMax) value = origin + std::floor((value - origin) / step + 1e-9) * step;
    char text[64];
    std::snprintf(text, sizeof text, "%.*f", e.step > 0 ? 10 : std::clamp((int)std::ceil(-std::log10(step)), 0, 12), value);
    std::string number = text;
    if (number.find('.') != std::string::npos) {
        number.erase(number.find_last_not_of('0') + 1);
        if (number.back() == '.') number.pop_back();
    }
    if (number == "-0") number = "0";
    const std::string limits = e.limited ? splitLimits(e.text).second : "";       // { } with the limits stays as it was written
    // Braces keep a long subscript together: x_{12}
    const size_t subscript = e.name.find('_');
    e.text = (subscript == std::string::npos ? e.name : e.name.substr(0, subscript) + "_{" + e.name.substr(subscript + 1) + "}") + " = " + number + limits;
}

// A part of a point can move when it is a number, or only the name of a slider
bool Graph::movable(const Graph& graph, const Expression& e, int part) {
    if (e.kind != Kind::Point || !e.shape || part >= (int)e.shape->parts.size()) return false;
    const NodePtr& n = e.shape->parts[part];
    if (isLiteral(n)) return true;
    return n->type == Node::Type::Variable && std::any_of(graph.expressions.begin(), graph.expressions.end(), [&](const Expression& s) { return s.kind == Kind::Slider && s.name == n->name; });
}

void Graph::moveTo(Expression& e, glm::dvec2 place, glm::dvec2 pixel) {
    std::string texts[2];
    const std::shared_ptr<const Shape> shape = e.shape;
    bool numbers = false;
    for (int k = 0; k < 2; k++) {
        if (!movable(*this, e, k)) continue;
        const NodePtr& n = shape->parts[k];
        if (n->type == Node::Type::Variable) {
            for (Expression& s : expressions) if (s.kind == Kind::Slider && s.name == n->name) { s.playing = false; setSlider(s, place[k]); }
            continue;
        }
        // Only the digits that can be seen
        const int digits = std::clamp((int)std::ceil(-std::log10(pixel[k])), 0, 12);
        char text[64];
        std::snprintf(text, sizeof text, "%.*f", digits, place[k]);
        texts[k] = text;
        if (texts[k].find('.') != std::string::npos) { texts[k].erase(texts[k].find_last_not_of('0') + 1); if (texts[k].back() == '.') texts[k].pop_back(); }
        if (texts[k] == "-0") texts[k] = "0";
        numbers = true;
    }
    if (!numbers) return;
    // The other part stays as it was written
    size_t open = e.text.find('('), close = e.text.rfind(')'), comma = std::string::npos;
    if (open == std::string::npos || close == std::string::npos) return;
    if (close >= 6 && e.text.compare(close - 6, 6, "\\right") == 0) close -= 6;
    for (size_t i = open + 1, depth = 0; i < close; i++) {
        const char c = e.text[i];
        if (c == '(' || c == '{' || c == '[') depth++;
        if (c == ')' || c == '}' || c == ']') depth--;
        if (c == ',' && depth == 0) { comma = i; break; }
    }
    if (comma == std::string::npos) return;
    if (texts[0].empty()) texts[0] = e.text.substr(open + 1, comma - open - 1);
    if (texts[1].empty()) texts[1] = e.text.substr(comma + 1, close - comma - 1);
    e.text = e.text.substr(0, open + 1) + texts[0] + "," + texts[1] + e.text.substr(close);
}

bool Graph::setLimits(Expression& e, const std::string& low, const std::string& high, const std::string& step) {
    auto calculate = [&](const std::string& text, double& out) {
        try {
            Budget budget(QUICK);
            const Value v = compute(parseStatement(text, {}, options).lhs, constants, functions);
            if (v.im != 0 || !std::isfinite(v.re)) return false;
            out = v.re;
            return true;
        } catch (const ExpressionError&) { return false; }
        catch (const TooHeavy&) { return false; }
    };
    double a = 0, b = 0, c = 0;
    if (!calculate(low, a) || !calculate(high, b) || !(a < b)) return false;
    if (step.find_first_not_of(' ') != std::string::npos && (!calculate(step, c) || c < 0)) return false;
    const bool changed = a != e.sliderMin || b != e.sliderMax;
    e.step = c;
    if (e.limited && changed) {                    // they are also in the text
        const auto [before, limits] = splitLimits(e.text);
        if (!limits.empty()) e.text = before + "\\left\\{" + low + "\\le " + e.text.substr(0, e.text.find('=')) + "\\le " + high + "\\right\\}";
    }
    e.sliderMin = a; e.sliderMax = b;
    return true;
}

bool Graph::animate(double seconds) {
    bool changed = false;
    for (Expression& e : expressions) {
        if (e.kind == Kind::Empty && !e.text.empty()) continue;            // the list is new
        if (e.kind != Kind::Slider) { e.playing = false; continue; }
        if (!e.playing) continue;
        double& v = e.exactValue;
        const double range = e.sliderMax - e.sliderMin;
        if (std::fabs(v - e.value.re) > std::max(std::fabs(range) * 0.02, std::max(e.integer ? 1.0 : 0.0, e.step))) v = e.value.re;
        v += (e.animation == Animation::Bounce ? e.direction : 1) * seconds * e.speed * range / sweepTime;
        if (v >= e.sliderMax) switch (e.animation) {
        case Animation::Bounce: v = e.sliderMax; e.direction = -1; break;
        case Animation::Repeat: v = e.sliderMin + std::fmod(v - e.sliderMin, range); break;
        case Animation::Once: v = e.sliderMax; e.playing = false; break;
        case Animation::Forever: if (e.limited) { v = e.sliderMax; e.playing = false; } else { e.sliderMin += v - e.sliderMax; e.sliderMax = v; } break;
        }
        if (v <= e.sliderMin) { v = e.sliderMin; e.direction = 1; }
        const std::string before = e.text;
        setSlider(e, v);
        changed = changed || e.text != before;
    }
    return changed;
}

// Each line has its properties, " : " and the text. The ones with their normal value are not written
bool Graph::save(const std::string& path) const {
    std::ofstream file(std::filesystem::u8path(path));
    write(file);
    file.flush();
    return file.good();
}

void Graph::write(std::ostream& file, Written what) const {
    file << "OpenGLGrapher 3\n";
    if (what == Everything) { std::istringstream in(notes); for (std::string line; std::getline(in, line);) file << "# " << line << '\n'; }
    file << (motor ? "Motor " + mot.text() : wave ? "Line " + tl.text() : quantum ? "Quantum " + quant.text() : simulate ? "Equations " + sim.text() : materials ? "Materials " + mat.text() : antenna ? "Antenna " + ant.text() : magnetic ? "Magnetic " + field.text() : is3D ? "3D" : "2D");
    if (cutPart) file << " cutpart=" << cutPart;
    if (cutLog) file << " cutlog=1";
    if (what == Everything && !view.empty()) file << " view=" << view;
    file << '\n';
    file.precision(17);
    const auto text = [&](const char* name, std::string value) {
        value.erase(std::remove(value.begin(), value.end(), ' '), value.end());
        if (!value.empty()) file << name << '=' << value << ' ';
    };
    for (const Expression& e : expressions) {
        const Style& s = e.style;
        const bool moves = (what == Still && e.playing) || (what == Lines && e.kind == Kind::Slider);
        file << "color=" << e.color << ' ';
        if (!e.visible) file << "hidden=1 ";
        if (!moves && (e.sliderMin != -10 || e.sliderMax != 10)) file << "min=" << e.sliderMin << " max=" << e.sliderMax << ' ';
        if (e.step != 0) file << "step=" << e.step << ' ';
        if (e.animation != Animation::Bounce) file << "animation=" << (int)e.animation << ' ';
        if (e.speed != 1) file << "speed=" << e.speed << ' ';
        if (what == Everything && e.playing) file << "playing=1 ";
        if (!s.lines) file << "lines=0 ";
        if (!s.fill) file << "fill=0 ";
        if (s.dash) file << "dash=" << s.dash << ' ';
        if (s.custom >= 0) file << "custom=" << s.custom << ' ';
        text("current", e.current);
        if (e.probe) file << "probe=1 ";
        if (e.wall) file << "wall=1 ";
        for (auto [name, value] : e.start) if (value.find_first_not_of(' ') != std::string::npos) { std::replace(value.begin(), value.end(), ' ', '~'); file << "at_" << name << '=' << value << ' '; }
        text("opacity", s.opacity); text("width", s.width); text("fillopacity", s.fillOpacity); text("colorname", s.colorName);
        for (const auto& [name, limits] : e.domain) { text(("from_" + name).c_str(), limits.first); text(("to_" + name).c_str(), limits.second); }
        file << ": " << (moves ? e.name : e.text) << '\n';
    }
}

void Graph::setProperty(Expression& e, const std::string& name, const std::string& value) {
    Style& s = e.style;
    const double number = std::atof(value.c_str());
    const int whole = (int)std::clamp(number, -1.0, 16777215.0);
    if (name == "color") e.color = whole;
    else if (name == "hidden") e.visible = whole == 0;
    else if (name == "min") e.sliderMin = number;
    else if (name == "max") e.sliderMax = number;
    else if (name == "step") e.step = number;
    else if (name == "animation") e.animation = (Animation)std::clamp(whole, 0, 3);
    else if (name == "playing") e.playing = whole != 0;
    else if (name == "speed") e.speed = std::clamp(number, 0.05, 20.0);
    else if (name == "lines") s.lines = whole != 0;
    else if (name == "fill") s.fill = whole != 0;
    else if (name == "dash") s.dash = std::clamp(whole, 0, 3);
    else if (name == "custom") s.custom = whole;
    else if (name == "current") e.current = value;
    else if (name == "probe") e.probe = whole != 0;
    else if (name == "wall") e.wall = whole != 0;
    else if (name.rfind("at_", 0) == 0) { std::string& t = e.start[name.substr(3)]; t = value; std::replace(t.begin(), t.end(), '~', ' '); }
    else if (name == "opacity") s.opacity = value;
    else if (name == "width") s.width = value;
    else if (name == "fillopacity") s.fillOpacity = value;
    else if (name == "colorname") s.colorName = value;
    else if (name.rfind("from_", 0) == 0) e.domain[name.substr(5)].first = value;
    else if (name.rfind("to_", 0) == 0) e.domain[name.substr(3)].second = value;
}

bool Graph::load(const std::string& path) {
    std::ifstream file(std::filesystem::u8path(path));
    return read(file);
}

bool Graph::read(std::istream& file) {
    std::string line;
    if (!std::getline(file, line) || line.rfind("OpenGLGrapher ", 0) != 0 || line.size() < 15 || line[14] < '1' || line[14] > '3') return false;
    const int version = line[14] - '0';
    std::string text;
    while (std::getline(file, line) && line[0] == '#') {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        text += (text.empty() ? "" : "\n") + line.substr(std::min<size_t>(line.size(), line.size() > 1 && line[1] == ' ' ? 2 : 1));
    }
    if (!file) return false;
    notes = text;
    view.clear();
    magnetic = line.rfind("Magnetic", 0) == 0;
    antenna = line.rfind("Antenna", 0) == 0;
    materials = line.rfind("Materials", 0) == 0;
    mat = MaterialOptions{};
    cutPart = 0; cutLog = false;
    quantum = line.rfind("Quantum", 0) == 0;
    quant = QuantumOptions{};
    wave = line.rfind("Line", 0) == 0;
    tl = LineOptions{};
    motor = line.rfind("Motor", 0) == 0;
    mot = MotorOptions{};
    is3D = magnetic || antenna || line.rfind("3D", 0) == 0;
    simulate = line.rfind("Equations", 0) == 0;
    field = FieldOptions{};
    ant = AntennaOptions{};
    sim = SimulationOptions{};
    {
        std::istringstream in(line);
        for (std::string word; in >> word;) if (const size_t equal = word.find('='); equal != std::string::npos) {
            if (word.rfind("view=", 0) == 0) view = word.substr(5);
            else if (word.rfind("cutpart=", 0) == 0) cutPart = std::clamp(std::atoi(word.c_str() + 8), 0, 3);
            else if (word.rfind("cutlog=", 0) == 0) cutLog = word[7] == '1';
            else if (motor) mot.set(word.substr(0, equal), word.substr(equal + 1));
            else if (wave) tl.set(word.substr(0, equal), word.substr(equal + 1));
            else if (quantum) quant.set(word.substr(0, equal), word.substr(equal + 1));
            else if (materials) mat.set(word.substr(0, equal), word.substr(equal + 1));
            else if (antenna) ant.set(word.substr(0, equal), word.substr(equal + 1));
            else if (magnetic) field.set(word.substr(0, equal), word.substr(equal + 1));
            else if (simulate) sim.set(word.substr(0, equal), word.substr(equal + 1));
        }
    }
    expressions.clear();
    while (std::getline(file, line)) {
        std::istringstream in(line);
        Expression e;
        if (version < 3) {                             // the first one did not have the step
            if (!(in >> e.color >> e.visible >> e.sliderMin >> e.sliderMax) || (version == 2 && !(in >> e.step))) continue;
        } else {
            for (std::string word; in >> word && word != ":";) {
                const size_t equal = word.find('=');
                if (equal == std::string::npos) continue;
                const std::string name = word.substr(0, equal), value = word.substr(equal + 1);
                setProperty(e, name, value);
            }
        }
        std::getline(in >> std::ws, e.text);
        if (!e.text.empty() && e.text.back() == '\r') e.text.pop_back();
        e.color = std::clamp(e.color, 0, PALETTE_SIZE - 1);
        if (!(e.sliderMin < e.sliderMax)) { e.sliderMin = -10; e.sliderMax = 10; }
        if (!(e.step >= 0)) e.step = 0;
        e.id = nextId_++;
        expressions.push_back(e);
    }
    return true;
}

// ------------------------------------------------------------------ Vectors and matrices

// A number such as 0.5, 3 or 1.41421, as LaTeX
static std::string numberText(const Value& v) {
    const auto real = [](double x) {
        if (std::isnan(x)) return std::string("?");
        if (std::isinf(x)) return std::string(x > 0 ? "\\infty" : "-\\infty");
        char text[64];
        std::snprintf(text, sizeof text, "%.6g", x == 0 ? 0.0 : x);
        std::string s = text;
        const size_t e = s.find('e');
        if (e == std::string::npos) return s;
        return s.substr(0, e) + "\\cdot10^{" + std::to_string(std::atoi(s.c_str() + e + 1)) + "}";
    };
    if (!v.complex || v.im == 0 || std::isnan(v.im)) return real(v.re);
    const std::string im = std::fabs(v.im) == 1 ? "" : real(std::fabs(v.im));
    return (v.re == 0 ? (v.im < 0 ? "-" : "") : real(v.re) + (v.im < 0 ? "-" : "+")) + im + "j";
}

static std::string matrixText(const std::vector<std::string>& cells, int rows) {
    const size_t cols = cells.size() / rows;
    std::string s = "\\begin{bmatrix}";
    for (size_t i = 0; i < cells.size(); i++) s += (i ? i % cols ? "&" : "\\\\" : "") + cells[i];
    return s + "\\end{bmatrix}";
}

static bool hasTensors(const NodePtr& n, const std::set<std::string>& points) {
    if (n->type == Node::Type::Matrix || n->type == Node::Type::Operation || n->type == Node::Type::Reference || (n->type == Node::Type::Binary && n->name == "x")) return true;
    if ((n->type == Node::Type::Variable || n->type == Node::Type::UserCall) && points.count(n->name.substr(0, n->name.find('_')))) return true;
    return std::any_of(n->args.begin(), n->args.end(), [&](const NodePtr& a) { return hasTensors(a, points); });
}

// Writes the vectors of all the lines with numbers. forms: f for a field, m for a matrix, a for an arrow, o for lagrange, d for a
// line that only other lines can use, r for the answers of solve, and 0 for the others. The cells of the first three go to Statement::point
// The points of a table. In 2D each column after the first one is a group of points, and in 3D the columns are x, y and z
void Graph::readTable(Expression& e, std::set<std::string>& points) {
    e.kind = Kind::Empty;                                   // until the end of the analysis
    e.places.clear(); e.found.clear();
    try {
        const std::string name = e.text.empty() ? "" : nameIn(e.text);
        const std::string& data = e.start["data"];
        if (data.find_first_not_of(" \t\n") == std::string::npos) throw ExpressionError("Copy the numbers in a spreadsheet and paste them here, or write them");
        const std::string kept = keepTable(data);
        const auto t = keptTable(kept);
        if (name.empty() || tables_.count(name)) throw ExpressionError(name.empty() ? "Give it a name, such as T" : name + " is already defined in another line");
        for (const Expression& other : expressions) if (&other != &e && !other.isTable()) {
            const size_t p = other.text.find('=');
            if (p != std::string::npos && nameIn(other.text.substr(0, p)) == name) throw ExpressionError(name + " is already defined in another line");
        }
        tables_[name] = makeNode(Node::Type::Operation, "table", {variable(kept)});
        points.insert(name);
        e.name = name;
        const size_t rows = t->rows(), cols = (size_t)t->cols;
        for (size_t i = 0; i < rows; i++) {
            const double* r = &t->cells[i * cols];
            if (cols == 1) e.places.push_back({(double)i + 1, r[0], 0});
            else if (is3D && cols > 2) e.places.push_back({r[0], r[1], r[2]});
            else for (size_t c = 1; c < cols; c++) if (e.places.size() < 200000) e.places.push_back({r[0], r[c], 0});
        }
    } catch (const ExpressionError& error) { e.error = error.what(); }
}
int Graph::addTable(const std::string& data, int position) {
    std::set<std::string> used;
    for (const Expression& e : expressions) used.insert(e.isTable() ? e.text : nameIn(e.text.substr(0, e.text.find('='))));
    std::string name;
    for (const char* c : {"T", "D", "M", "Q", "U", "T_1", "T_2", "T_3", "T_4", "T_5", "T_6", "T_7", "T_8", "T_9"}) if (name.empty() && !used.count(c)) name = c;
    const int i = add(name, position);
    expressions[i].start["table"] = "1";
    expressions[i].start["data"] = data;
    return i;
}

void Graph::lowerVectors(std::vector<Statement>& statements, std::map<std::string, size_t>& definedBy, std::set<std::string>& points, std::vector<Tensor>& tensors, std::vector<char>& forms) {
    const size_t count = expressions.size();
    const auto works = [&](size_t i) { return expressions[i].kind != Kind::Empty && expressions[i].error.empty() && statements[i].lhs; };
    // (-y, x) is a field
    const auto isField = [&](const Statement& s) {
        if (s.point.size() < 2) return false;
        const auto coordinate = [](const std::string& p) { return COORDINATES.count(p) > 0; };
        if (s.params.size() > 1 && s.params.size() == s.point.size()) return true;
        if (std::any_of(s.params.begin(), s.params.end(), coordinate)) return true;
        std::set<std::string> names;
        for (const NodePtr& p : s.point) collectVariables(withoutConditions(p), names, &functions);
        return s.params.empty() && std::any_of(names.begin(), names.end(), coordinate);
    };
    bool some = false;
    for (size_t i = 0; i < count; i++) if (works(i)) {
        Statement& s = statements[i];
        some = some || isField(s) || (s.point.empty() && s.relation.empty() && !s.defines.empty() && s.params.empty() && isRegionNode(s.lhs));
        for (const NodePtr* side : sidesOf(s)) some = some || hasTensors(*side, points);
    }
    if (!some) return;

    std::map<std::string, Definition> definitions;
    std::string key = "vectors " + std::to_string(is3D) + std::to_string(options.degrees);
    std::vector<NodePtr> all;
    std::vector<Statement> lines(count);
    for (size_t i = 0; i < count; i++) if (works(i)) {
        const Statement& s = lines[i] = statements[i];
        key += "\n" + std::to_string(i) + s.defines + "(";
        for (const std::string& p : s.params) key += p + ",";
        key += ")" + s.relation;
        for (const NodePtr* side : sidesOf(statements[i])) key += "|" + contentOf(*side, {}, {});
        if (s.defines.empty()) continue;
        Definition d;
        d.params = s.params;
        d.node = s.point.empty() ? s.lhs : makeNode(Node::Type::Matrix, "", s.point, 'v', (double)s.point.size());
        d.domain = expressions[i].domain;
        for (const auto& [name, limits] : d.domain) key += name + ":" + limits.first + "," + limits.second + ";";
        definitions[s.defines] = d;
    }
    for (size_t i = 0; i < count; i++) if (!statements[i].defines.empty() && !works(i)) definitions[statements[i].defines] = {};
    for (const auto& [name, node] : tables_) if (!definitions.count(name)) { definitions[name] = {{}, node, {}}; key += "\n" + name + "=" + node->args[0]->name; }
    std::shared_ptr<const Result> result;
    JobPtr pending;
    std::vector<char> fields(count);
    for (size_t i = 0; i < count; i++) fields[i] = works(i) && isField(statements[i]);
    try {
        result = solve(key, makeNode(Node::Type::Number, "", {}), {}, {}, [=, functions = functions, options = options, is3D = is3D](Result& r) {
            Vectors vectors(definitions, functions, is3D, options);
            r.lines.assign(count, {});
            for (size_t i = 0; i < count; i++) {
                Statement s = lines[i];
                if (!s.lhs) continue;
                Result::Line& line = r.lines[i];
                vectors.note.clear();
                try {
                    std::vector<NodePtr> sides;
                    for (const NodePtr* side : sidesOf(s)) sides.push_back(*side);
                    if (!fields[i] && std::none_of(sides.begin(), sides.end(), [&](const NodePtr& n) { return vectors.needed(n); })) continue;
                    if (!s.defines.empty() && s.point.empty() && s.params.empty() && isRegionNode(s.lhs)) continue;
                    if (!s.defines.empty()) {
                        line.sides = {vectors.value(s.defines)};
                        if (vectors.later(s.defines)) { line.later = true; continue; }
                    } else if (!s.point.empty()) line.sides = {vectors.lower(makeNode(Node::Type::Matrix, "", s.point, 'v', (double)s.point.size()))};
                    else for (const NodePtr& side : sides) line.sides.push_back(vectors.lower(side));
                    Tensor& t = line.sides[0];
                    if (sides.size() > 1 && s.point.empty()) for (const Tensor& side : line.sides) if (!side.scalar()) throw ExpressionError("An equation needs numbers at both sides, and this has a vector or a matrix");
                    // A field in other coordinates is shown with them, and drawn with x, y and z
                    if (t.solved && s.point.empty()) {
                        std::vector<std::string> texts;
                        size_t length = 0;
                        for (const NodePtr& c : t.cells) { texts.push_back(hasCalculus(c, {}) ? "" : latexOf(c, functions)); length += texts.back().size(); if (texts.back().empty()) length = 100000; }
                        const bool numeric = std::any_of(t.cells.begin(), t.cells.end(), [](const NodePtr& c) { return c->type == Node::Type::Numeric; });
                        if (length < 1500 && !numeric) line.solution = t.scalar() ? texts[0] : matrixText(texts, t.rows);
                    }
                    if (t.vector && !t.list) {
                        std::vector<std::string> names = t.basis.empty() ? s.params : t.basis;
                        if (t.basis.empty() && fields[i] == 0) names.clear();
                        if (!names.empty()) t = vectors.cartesian(t, names);
                    }
                } catch (const ExpressionError& error) { line.error = error.what(); }
                line.note = vectors.note;
            }
        });
    } catch (const Loading& l) { pending = l.job; }

    std::set<std::string> open;                             // names that are not ready
    for (size_t i = 0; i < count; i++) {
        if (!works(i)) continue;
        Expression& e = expressions[i];
        Statement& s = statements[i];
        const auto forget = [&] { if (s.point.empty()) { definedBy.erase(s.defines); functions.erase(s.defines); } };
        if (s.point.empty() && s.relation.empty() && s.params.empty() && !s.defines.empty() && isRegionNode(s.lhs)) {
            std::set<std::string> names;
            collectVariables(s.lhs, names);
            const NodePtr c = s.lhs;
            forget();
            if (is3D && !names.count("z")) { forms[i] = 'd'; continue; }
            s.lhs = regionFunction(c);
            s.rhs = makeNode(Node::Type::Number, "", {});
            s.relation = is3D ? (magnetic || materials || quantum || antenna || simulate ? "=" : "<") : c->args[0]->op == 'L' || c->args[0]->op == 'G' ? "<=" : "<";
            s.defines.clear();
            continue;
        }
        if (pending) {
            bool uses = fields[i] != 0;
            for (const NodePtr* side : sidesOf(s)) uses = uses || hasTensors(*side, points);
            if (uses) { e.job = pending; if (!s.defines.empty()) { open.insert(s.defines); if (!s.params.empty()) functions.erase(s.defines); } }
            continue;
        }
        const Result::Line& line = result->lines[i];
        if (!line.error.empty()) { e.error = line.error; if (s.point.empty()) functions.erase(s.defines); continue; }
        if (line.sides.empty()) continue;
        e.note = line.note;
        e.solution = line.solution;
        e.result = line.sides[0].solved;
        for (const Tensor& side : line.sides) if (e.found.empty()) e.found = side.found;
        if (line.later) { forms[i] = 'd'; if (s.point.empty()) functions.erase(s.defines); continue; }
        if (line.sides.size() > 1) { s.lhs = line.sides[0].cells[0]; s.rhs = line.sides[1].cells[0]; continue; }
        const Tensor& t = tensors[i] = line.sides[0];
        if (!t.found.empty() && s.defines.empty() && s.relation.empty()) {      // only the rows, and what they need to be drawn
            const auto ready = [&](const NodePtr& n) { std::set<std::string> names; collectVariables(n, names, &functions); return std::all_of(names.begin(), names.end(), [&](const std::string& v) { return definedBy.count(v) && statements[definedBy.at(v)].params.empty(); }); };
            if (t.function) {                          // f(x) is also drawn, when its letters have a value
                std::set<std::string> names;
                for (const NodePtr& c : t.cells) collectVariables(c, names, &functions);
                // f(t) is drawn with t at the horizontal axis, and x(t), y(t) as a curve
                const bool time = names.count("t") && !names.count("x") && !definedBy.count("t");
                if (time) names.erase("t");
                for (const std::string& n : COORDINATES) names.erase(n);
                NodePtr rest = makeNode(Node::Type::Number, "", {});
                for (const std::string& n : names) rest = makeNode(Node::Type::Binary, "", {rest, makeNode(Node::Type::Variable, n, {})}, '+');
                if (ready(rest) && t.cells.size() == 1) { s.lhs = time ? renamed(t.cells[0], {{"t", makeNode(Node::Type::Variable, "x", {})}}) : t.cells[0]; continue; }
                if (ready(rest) && time && t.cells.size() == (is3D ? 3u : 2u)) { s.point = t.cells; s.lhs = t.cells[0]; continue; }
            }
            forms[i] = 'r';
            s.lhs = makeNode(Node::Type::Number, "", {});
            for (const Row& r : t.found) if (r.value && ready(r.value)) s.point.push_back(r.value);
            std::vector<std::vector<NodePtr>> places;
            for (const auto& p : t.places) if (std::all_of(p.begin(), p.end(), ready)) { places.push_back(p); s.point.insert(s.point.end(), p.begin(), p.end()); }
            tensors[i].places = places;
            continue;
        }
        if (t.scalar() && t.restrictions.empty()) {
            s.lhs = t.cells[0];
            if (!s.params.empty()) functions[s.defines] = {s.params, s.lhs};
            continue;
        }
        if (!s.defines.empty() && s.point.empty()) { forget(); points.insert(s.defines); }
        s.point = t.cells;
        s.lhs = t.cells[0];
        Statement plain = s;
        if (!t.restrictions.empty()) {
            forms[i] = 'o';
            if (!s.defines.empty()) e.error = "The result of lagrange has several points, so it cannot have a name";
        } else if (t.arrow) forms[i] = 'a';
        else if (!t.vector || t.list || t.cells.size() > 3) forms[i] = 'm';
        else if (!t.basis.empty() || fields[i] || isField(plain)) { forms[i] = 'f'; s.params.clear(); }
        e.name = s.defines;
    }
    if (!pending) return;
    for (bool more = true; more;) {
        more = false;
        for (size_t i = 0; i < count; i++) {
            if (!works(i) || expressions[i].job) continue;
            std::set<std::string> names;
            for (const NodePtr* side : sidesOf(statements[i])) { collectFunctions(*side, names); collectVariables(*side, names); }
            if (std::none_of(names.begin(), names.end(), [&](const std::string& n) { return open.count(n.substr(0, n.find('_'))) || open.count(n); })) continue;
            expressions[i].job = pending;
            more = true;
            if (!statements[i].defines.empty()) { open.insert(statements[i].defines); if (!statements[i].params.empty()) functions.erase(statements[i].defines); }
        }
    }
}

// 2, 3/4, 2 sqrt(3), 1/sqrt(2)... or 6 digits, and then exact is false
static std::string shortText(double x, bool& exact) {
    const auto fraction = [](double v, int most, double& p, double& q) {
        for (q = 1; q <= most; q++) { p = std::round(v * q); if (std::fabs(v * q - p) < 1e-10 * std::max(1.0, std::fabs(p))) return true; }
        return false;
    };
    const auto write = [](double p, double q, const std::string& factor) {
        char text[80];
        const std::string top = factor.empty() ? "" : std::fabs(p) == 1 ? factor : "";
        std::snprintf(text, sizeof text, "%.0f", std::fabs(p));
        const std::string above = top.empty() ? text + factor : top;
        std::snprintf(text, sizeof text, "%.0f", q);
        return (p < 0 ? "-" : "") + (q == 1 ? above : "\\frac{" + above + "}{" + text + "}");
    };
    double p, q;
    if (!std::isfinite(x)) { exact = false; return numberText(Value(x)); }
    if (std::fabs(x) < 1e6 && fraction(x, 200, p, q)) return write(p, q, "");
    if (std::fabs(x) < 1e3 && fraction(x * x, 1000, p, q) && p < 20000) {      // sqrt(p/q) = sqrt(p q)/q
        double in = p * q, out = 1;
        for (double k = 2; k * k <= in; k++) while (std::fmod(in, k * k) == 0) { in /= k * k; out *= k; }
        const double common = (double)std::gcd((long long)out, (long long)q);
        return write((x < 0 ? -1 : 1) * out / common, q / common, "\\sqrt{" + write(in, 1, "") + "}");
    }
    if (std::fabs(x) < 1e3 && fraction(x / 3.14159265358979323846, 24, p, q)) return write(p, q, "\\pi");
    if (std::fabs(x) < 100) for (int half = 1; half <= 40; half++) for (const double a : {half / 2.0, -half / 2.0}) {     // 1 + sqrt(2)
        if (!fraction((x - a) * (x - a), 16, p, q) || p > 400) continue;
        bool same = true;
        const std::string root = shortText(std::fabs(x - a), same);
        return shortText(a, same) + (x < a ? "-" : "+") + root;
    }
    exact = false;
    return numberText(Value(x));
}

void Graph::interpretExtremes(Expression& e, const std::vector<NodePtr>& cells, const std::string& signs, const std::set<std::string>& own) {
    if (own.count("z") && !is3D) { e.error = "Switch to 3D to see this expression"; return; }
    const std::vector<std::string> names(own.begin(), own.end());      // in alphabetical order: x, y, z
    if (names.empty()) { e.error = "The function must use x, y or z"; return; }
    const auto result = calculate("extremes " + signs, cells, [cells, names, signs](Result& r, const Values& c, const Functions& f) {
        std::vector<Restriction> g;
        for (size_t i = 1; i < cells.size(); i++) g.push_back({cells[i], signs[i - 1] != '=', signs[i - 1] == '<'});
        r.extremes = findExtremes(cells[0], g, names, c, f);
    });
    e.kind = Kind::Extremes;
    e.extremes.clear();
    bool families = false, singular = false;
    for (const Extreme& x : result->extremes.points) {
        Expression::Found found{x.type, x.singular, "", "", glm::dvec3(0), x.value, x.local};
        bool exact = true;
        std::string place;
        for (size_t i = 0; i < names.size(); i++) {
            place += (i ? "," : "") + shortText(x.place[i], exact);
            found.place[names[i][0] - 'x'] = x.place[i];
        }
        // With one coordinate less than the graph, the other one is the value of the function
        const size_t size = is3D ? 3 : 2;
        if (names.size() + 1 == size) for (size_t i = 0; i < size; i++) if (!own.count(std::string(1, (char)('x' + i)))) found.place[(int)i] = x.value;
        bool plain = true;
        const std::string value = shortText(x.value, plain);
        found.text = value + "\\operatorname{at}" + (names.size() == 1 ? names[0] + "=" + place : "\\left(" + place + "\\right)");
        int equations = 0;
        for (const auto& [i, l] : x.multipliers) {
            bool same = true;
            if (!std::isfinite(l)) continue;
            equations++;
            found.multipliers += (found.multipliers.empty() ? "" : ",") + std::string("\\lambda") + (cells.size() > 2 ? "_{" + std::to_string(i + 1) + "}" : "") + "=" + shortText(l, same);
        }
        families = families || x.equal; singular = singular || x.singular;
        e.extremes.push_back(found);
    }
    if (e.extremes.empty()) e.note = "No maximums or minimums were found";
    if (result->extremes.more) e.note = "There are many. These are the nearest to the origin";
    else if (families) e.note = "There is a whole curve or surface with the same value, and this shows one of its points";
    else if (singular) e.note = "Without a multiplier: the gradient of the restriction is zero there, or they are parallel";
}

void Graph::interpretTensor(Expression& e, const Statement& s, const Tensor& t, char form, const std::set<std::string>& own) {
    std::vector<NodePtr> cells = s.point;
    const auto values = [&] {
        const auto r = calculate("values", cells, [cells](Result& r, const Values& c, const Functions& f) { for (const NodePtr& n : cells) r.values.push_back(compute(n, c, f)); });
        return r->values;
    };
    if (form == 'a') {
        const std::vector<Value> v = values();
        const size_t n = v.size() / 2;
        if (n == 3 && !is3D) { e.error = "Switch to 3D to see this expression"; return; }
        glm::dvec3 a(0), b(0);
        for (size_t i = 0; i < n; i++) { a[(int)i] = v[i].re; b[(int)i] = v[i + n].re; }
        e.kind = Kind::Field;
        e.arrows = {{a, b}};
        return;
    }
    if (form == 'r') {
        e.kind = Kind::Answers;
        Budget budget(QUICK);
        for (const auto& p : t.places) {
            glm::dvec3 at(0);
            bool real = true;
            for (int i = 0; i < 3; i++) try { const Value v = compute(p[i], constants, functions); real = real && std::fabs(v.im) < 1e-9 * (1 + std::fabs(v.re)) && std::isfinite(v.re); at[i] = v.re; } catch (const ExpressionError&) { real = false; } catch (const TooHeavy&) { real = false; }
            if (real) e.places.push_back(at);
        }
        return;
    }
    if (form == 'o') { interpretExtremes(e, cells, t.restrictions, own); return; }
    if (form == 'm') {
        e.rows = t.rows;
        e.kind = Kind::Matrix;
        e.name = s.defines;
        if (!own.empty() || !s.params.empty()) {              // it changes from point to point
            if (e.solution.empty()) {
                std::vector<std::string> texts;
                for (const NodePtr& c : t.cells) texts.push_back(latexOf(c, functions));
                if (std::none_of(texts.begin(), texts.end(), [](const std::string& x) { return x.empty(); })) e.solution = matrixText(texts, t.rows);
            }
            e.kind = Kind::Definition;
            return;
        }
        e.cells = values();
        std::vector<std::string> texts;
        for (const Value& v : e.cells) texts.push_back(numberText(v));
        e.numbers = e.cells.size() <= 400 ? matrixText(texts, t.rows) : "";
        return;
    }
    // A field
    const size_t size = is3D ? 3 : 2;
    if (cells.size() > size) { if (is3D || !e.result) e.error = "Switch to 3D to see this field"; else e.kind = Kind::Definition; return; }
    if (own.count("z") && !is3D) { e.error = "Switch to 3D to see this field"; return; }
    while (cells.size() < size) cells.push_back(makeNode(Node::Type::Number, "", {}));
    std::vector<std::string> names = {"x", "y", "z"};
    names.resize(size);
    char id[40];
    std::snprintf(id, sizeof id, "field %d ", options.complexAs);
    const auto result = calculate(id, cells, [cells, names, as = options.complexAs](Result& r, const Values& c, const Functions& f) {
        for (const NodePtr& p : cells) r.functions.push_back(LongFunction::build(p, c, f, names, as));
    });
    Shape shape;
    shape.parts = cells;
    shape.functions = result->functions;
    for (const std::string& n : names) { Shape::Parameter p; p.name = n; shape.parameters.push_back(p); }
    shape.content = id;
    for (const NodePtr& p : cells) shape.content += contentOf(p, constants, functions) + "|";
    for (const auto& f : shape.functions) if (f->complex()) e.note = PROJECTION_NOTES[options.complexAs];
    e.shape = std::make_shared<Shape>(shape);
    e.kind = Kind::Field;
}
