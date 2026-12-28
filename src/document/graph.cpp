// The list of lines: how it changes, what each name is, and the calculations that other threads do. See graph_parts.h for the other files
#include "document/graph_parts.h"
#include "algebra/facts.h"
#include "algebra/series.h"
#include "algebra/vectors.h"
#include "drawing/colors.h"
#include "numeric/fit.h"
#include "numeric/region3d.h"

#include <numeric>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <sstream>
#include <thread>

using namespace reading;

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

Graph::Asked Graph::asked(const Expression& e) const {
    Asked out;
    const size_t i = (size_t)(&e - expressions.data());
    if (i < written_.size()) out.statement = written_[i];
    out.definitions = definitions_; out.functions = functions; out.values = constants; out.options = options; out.is3D = is3D;
    if (e.kind == Kind::Evolution) out.request = request;
    return out;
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

    written_ = statements;
    definitions_.clear();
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
