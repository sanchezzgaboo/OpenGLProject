// The lines with units: a = 5 mm + 2 cm, P = V I and 5 inch -> mm. See units.h
#include "base/background.h"
#include "algebra/facts.h"
#include "document/graph.h"
#include "language/units.h"

#include <algorithm>
#include <cmath>
#include <cstring>

namespace {

const std::set<std::string> PLACES = {"x", "y", "z"};

// Where the arrow of 5 inch -> mm starts and ends. False when it is inside of something, as in a limit
bool arrowIn(const std::string& text, size_t& start, size_t& end) {
    int depth = 0;
    for (size_t i = 0; i < text.size(); i++) {
        if (std::strchr("([{", text[i])) depth++;
        if (std::strchr(")]}", text[i])) depth--;
        if (depth) continue;
        for (const char* a : {"->", "\\to", "\\rightarrow", "\\longrightarrow", "\xE2\x86\x92"}) {
            const size_t n = std::strlen(a);
            if (text.compare(i, n, a) != 0 || (a[0] == '\\' && i + n < text.size() && std::isalpha((unsigned char)text[i + n]))) continue;
            start = i; end = i + n;
            return true;
        }
    }
    return false;
}
void count(const NodePtr& n, int& units, int& letters, bool& divided, const std::set<std::string>& defined) {
    if (isUnit(n)) { units++; if (defined.count(n->name.substr(1))) letters++; }
    if (n->type == Node::Type::Binary && n->op == '/') divided = true;
    for (const NodePtr& a : n->args) count(a, units, letters, divided, defined);
}

// 3 m/s, 5 mm + 2 cm and -40 degF: there is a number before the units. V/2 and m g h are of letters
bool literal(const NodePtr& n) {
    if (n->type == Node::Type::Number) return true;
    if (n->type == Node::Type::Negate) return literal(n->args[0]);
    return n->type == Node::Type::Binary && (n->op == '*' || n->op == '^') && literal(n->args[0]) && literal(n->args[1]);
}
bool onlyUnits(const NodePtr& n) {
    if (isUnit(n)) return true;
    if (n->type != Node::Type::Binary) return false;
    return n->op == '^' ? onlyUnits(n->args[0]) && !hasUnits(n->args[1]) : (n->op == '*' || n->op == '/') && onlyUnits(n->args[0]) && onlyUnits(n->args[1]);
}
bool long_(const NodePtr& n) { return isUnit(n) ? n->name.size() > 2 || n->name == "\"s" : std::any_of(n->args.begin(), n->args.end(), long_); }
bool amount(const NodePtr& n) {
    if (n->type == Node::Type::Negate) return amount(n->args[0]);
    if (n->type != Node::Type::Binary) return false;
    const NodePtr &a = n->args[0], &b = n->args[1];
    if (n->op == '+' || n->op == '-') return (amount(a) && (amount(b) || literal(b))) || (literal(a) && amount(b));
    if (n->op == '*') return ((literal(a) || amount(a)) && (onlyUnits(b) || amount(b))) || (amount(a) && literal(b));
    if (n->op == '/') return (amount(a) && (onlyUnits(b) || literal(b) || amount(b))) || (literal(a) && onlyUnits(b) && long_(b));
    return false;
}
bool hasAmount(const NodePtr& n) { return amount(n) || std::any_of(n->args.begin(), n->args.end(), hasAmount); }

} // namespace

void Graph::readUnits(std::vector<Statement>& statements, std::map<std::string, size_t>& definedBy, std::vector<size_t>& polars, const std::set<std::string>& names, std::vector<bool>& done) {
    done.assign(expressions.size(), false);
    // Only numbers and definitions of numbers
    const auto number = [&](size_t i) {
        const Statement& s = statements[i];
        return s.lhs && s.params.empty() && s.point.empty() && s.relation.empty();
    };
    std::set<std::string> letters;                         // that have a value
    for (size_t i = 0; i < expressions.size(); i++) if (number(i) && !statements[i].defines.empty()) letters.insert(statements[i].defines);
    std::map<size_t, NodePtr> target;                      // of 5 inch -> mm
    std::map<size_t, NodePtr> read;                        // the lines that have units
    const auto parse = [&](const std::string& text, bool pure, const std::string& self) {
        MathOptions o = options;
        o.units = pure ? 2 : 1;
        std::set<std::string> own = letters;
        own.erase(self);
        o.letters = &own;
        return parseStatement(text, names, o);
    };
    for (const auto& [name, node] : tables_) letters.insert(name);
    const std::function<bool(const NodePtr&)> plain = [&](const NodePtr& n) { return n->type != Node::Type::Operation && n->type != Node::Type::Matrix && n->type != Node::Type::Reference && n->type != Node::Type::Transform && std::all_of(n->args.begin(), n->args.end(), [&](const NodePtr& a) { return !a || plain(a); }); };
    const auto unknown = [&](const NodePtr& n, const std::string& self) {
        if (!plain(n)) return true;
        std::set<std::string> v;
        collectVariables(n, v, &functions);
        return std::any_of(v.begin(), v.end(), [&](const std::string& name) { return name[0] != '"' && (name == self || !letters.count(name)); });
    };
    const auto accept = [&](size_t i, Statement s) {
        Expression& e = expressions[i];
        read[i] = s.lhs;
        s.lhs = withoutUnits(s.lhs);
        if (!s.defines.empty()) {
            const auto d = definedBy.find(s.defines);
            if (d != definedBy.end() && d->second != i) { e.error = s.defines + " is already defined in another line"; read.erase(i); target.erase(i); return; }
            definedBy[s.defines] = i;
            letters.insert(s.defines);
            e.name = s.defines;
            polars.erase(std::remove(polars.begin(), polars.end(), i), polars.end());
        }
        statements[i] = s;
        e.error.clear();
        done[i] = true;
    };
    const auto pure = [&](const NodePtr& n) {
        int units = 0, same = 0;
        bool divided = false;
        count(n, units, same, divided, letters);
        return hasUnits(n) && amount(n) && (divided || units == 1 || same < units);
    };
    // 1. The lines that have no sense without units. Some of them give a value to the letters of others
    for (bool more = true; more;) {
        more = false;
        for (size_t i = 0; i < expressions.size(); i++) {
            const Expression& e = expressions[i];
            if (read.count(i) || e.blank() || e.isTable() || e.isPart() || e.isCut() || isAssumption(e.text) || e.text.find_first_not_of(" \t") == std::string::npos) continue;
            const Statement& before = statements[i];
            const bool wrong = !e.error.empty();
            size_t start = 0, end = 0;
            const bool arrow = wrong && arrowIn(e.text, start, end);
            if (!wrong && (!number(i) || (!unknown(before.lhs, before.defines)))) continue;
            if (wrong && e.error.find("already defined") != std::string::npos) continue;
            try {
                const std::string text = arrow ? e.text.substr(0, start) : e.text;
                Statement s = parse(text, true, "");       // v = 3 m/s is a speed also after m = 2 kg
                if (s.lhs && !s.defines.empty()) s = parse(text, true, s.defines);
                if (!s.lhs || !pure(s.lhs)) s = parse(text, false, "");
                if (!s.lhs || !s.params.empty() || !s.point.empty() || !s.relation.empty() || PLACES.count(s.defines)) continue;
                if (!pure(s.lhs) && !s.defines.empty()) s = parse(text, false, s.defines);
                if ((!hasUnits(s.lhs) && !arrow) || (hasUnits(s.lhs) && !hasAmount(s.lhs)) || unknown(s.lhs, s.defines)) continue;
                if (arrow) {
                    const NodePtr to = parse(e.text.substr(end), true, "").lhs;
                    std::set<std::string> others;
                    collectVariables(to, others);
                    if (!to || !hasUnits(to) || !unitOf(to) || std::any_of(others.begin(), others.end(), [](const std::string& v) { return v[0] != '"'; })) continue;
                    target[i] = to;
                }
                accept(i, s);
                more = true;
            } catch (const ExpressionError&) {}
        }
    }
    if (read.empty()) return;
    // 2. In a list with units, L = 3 m is a length also when another line says that m = 2 kg
    for (size_t i = 0; i < expressions.size(); i++) if (!read.count(i) && number(i) && expressions[i].error.empty() && !expressions[i].isTable()) {
        try {
            const Statement s = parse(expressions[i].text, true, statements[i].defines);
            if (s.lhs && pure(s.lhs)) { accept(i, s); continue; }
            const Statement mixed = parse(expressions[i].text, false, statements[i].defines);
            if (mixed.lhs && hasUnits(mixed.lhs) && hasAmount(mixed.lhs) && !unknown(mixed.lhs, mixed.defines)) accept(i, mixed);
        } catch (const ExpressionError&) {}
    }

    // 3. The values and the dimensions, from the lines that others use
    Values values;
    std::map<std::string, UnitPowers> dimensions;
    std::set<std::string> wrong;
    for (bool more = true; more;) {
        more = false;
        for (size_t i = 0; i < expressions.size(); i++) {
            Expression& e = expressions[i];
            if (!number(i) || !e.error.empty() || e.quantity || (e.name.empty() ? false : values.count(e.name) || wrong.count(e.name))) continue;
            const NodePtr n = read.count(i) ? read[i] : statements[i].lhs;
            std::set<std::string> uses;
            collectVariables(n, uses, &functions);
            bool ready = true, broken = false, some = read.count(i) != 0;
            for (const std::string& v : uses) if (v[0] != '"') { ready = ready && (values.count(v) || wrong.count(v)); broken = broken || wrong.count(v); if (const auto d = dimensions.find(v); d != dimensions.end()) some = some || !d->second.none(); }
            if (!ready || broken) continue;
            UnitPowers is;
            Value value;
            try {
                Budget budget(1500000);
                value = compute(statements[i].lhs, values, functions);
                if (some) is = dimensionOf(n, dimensions, functions, values);
            } catch (const ExpressionError& error) {
                if (!some) continue;                       // the rest of the program says what is wrong
                e.error = error.what();
                if (!e.name.empty()) wrong.insert(e.name);
                continue;
            } catch (const TooHeavy&) { continue; }
            if (!e.name.empty()) { values[e.name] = value; dimensions[e.name] = is; more = true; }
            if (!some || value.complex) continue;
            const auto to = target.find(i);
            if (to != target.end()) {
                const UnitPowers wanted = dimensionOf(to->second, {}, functions, {});
                if (!wanted.same(is) && !is.any) {
                    e.error = "This is " + is.name() + ", and the unit after the arrow is of " + wanted.name();
                    if (!e.name.empty()) wrong.insert(e.name);
                    continue;
                }
            }
            if (is.none() && !hasUnits(n)) continue;
            // The unit that was asked for, or the one that was written, or one that gives a number that is easy to read
            const NodePtr unit = to != target.end() ? to->second : unitOf(n);
            const std::string plain = is.none() ? "" : is.what();
            std::vector<UnitText> ways;
            if (unit && dimensionOf(unit, {}, functions, {}).same(is)) ways.push_back(::written(value.re, unit));
            if (to == target.end() || is.none()) ways.push_back(::written(value.re, is));
            ways.push_back(writtenPlain(value.re, is));
            const std::string typed = [&] { std::string t; for (const char c : e.text) if (c != ' ' && c != '\\') t += c; return t; }();
            for (const UnitText& w : ways) {
                if (std::any_of(e.found.begin(), e.found.end(), [&](const Row& r) { return r.latex == "=" + w.latex; })) continue;
                std::string help = plain.empty() ? "" : "It is " + is.name() + ". ";
                if (!w.words.empty()) help += "The unit is the " + w.words + ". ";
                help += "The rest of the program uses it in the units of the SI";
                e.found.push_back({"", "=" + w.latex, nullptr, help});
            }
            for (const std::string& v : uses) if (v[0] == '"' && letters.count(v.substr(1)) && v.substr(1) != e.name) e.note = v.substr(1) + " is the unit " + unitNamed(v.substr(1))->words + " here, and not the letter of the other line. For that one write *" + v.substr(1);
            e.quantity = true;
        }
    }
}
