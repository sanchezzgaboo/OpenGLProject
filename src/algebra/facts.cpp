// What assume(...) says about the letters, and what follows from it: signs, whole numbers, and between which numbers an expression is. See facts.h
#include "algebra/facts.h"
#include "algebra/algebra.h"
#include "base/background.h"

#include <algorithm>
#include <cmath>

using List = std::vector<Ex>;

const FactsPtr& factsNow() { return Background::facts(); }
UseFacts::UseFacts(FactsPtr facts) : before_(Background::facts()) { Background::facts() = facts && !facts->letters.empty() ? facts : nullptr; }
UseFacts::~UseFacts() { Background::facts() = before_; }

// ------------------------------------------------------------------ What a line says

static std::string trimmed(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t"), b = s.find_last_not_of(" \t");
    return a == std::string::npos ? "" : s.substr(a, b - a + 1);
}
// The text without the commands of LaTeX
static std::string plain(std::string s) {
    for (const std::string name : {"\\operatorname{", "\\mathrm{", "\\text{"}) for (size_t p = 0; (p = s.find(name, p)) != std::string::npos;) {
        s.erase(p, name.size());
        if (const size_t end = s.find('}', p); end != std::string::npos) s.erase(end, 1);
    }
    for (const std::string name : {"\\left", "\\right"}) for (size_t p = 0; (p = s.find(name, p)) != std::string::npos;) if (p + name.size() < s.size() && std::isalpha((unsigned char)s[p + name.size()])) p++; else s.erase(p, name.size());
    for (const std::string name : {"\\ ", "\\,"}) for (size_t p = 0; (p = s.find(name, p)) != std::string::npos;) s.replace(p, 2, " ");
    return trimmed(s);
}
bool isAssumption(const std::string& text) {
    const std::string s = plain(text);
    if (s.compare(0, 6, "assume") != 0) return false;
    const size_t p = s.find_first_not_of(' ', 6);
    return p != std::string::npos && s[p] == '(';
}

std::vector<SaidFact> readFacts(const std::string& text, Facts& facts, const MathOptions& options) {
    std::string s = plain(text);
    s = trimmed(s.substr(s.find('(') + 1));
    if (s.empty() || s.back() != ')') throw ExpressionError("A closing ) is missing");
    s.pop_back();
    std::vector<std::string> pieces{""};
    int depth = 0;
    for (const char c : s) {
        depth += c == '(' || c == '{' || c == '['; depth -= c == ')' || c == '}' || c == ']';
        if (c == ',' && depth == 0) pieces.push_back(""); else pieces.back() += c;
    }
    static const std::map<std::string, std::string> kinds = {{"integer", "a whole number"}, {"integers", "a whole number"}, {"whole", "a whole number"}, {"natural", "a whole number from 1"}, {"even", "an even number"}, {"odd", "an odd number"},
        {"positive", "positive"}, {"negative", "negative"}, {"real", "a real number"}};
    const auto letter = [&](const std::string& name) {
        const NodePtr n = parseStatement(name, {}, options).lhs;
        if (!n || n->type != Node::Type::Variable) throw ExpressionError("assume needs a letter or a comparison, such as assume(n, integer) or assume(a > 0). It cannot read " + name);
        return n;
    };
    std::vector<SaidFact> said;
    std::vector<NodePtr> pending;
    const auto more = [&](char op, NodePtr a, NodePtr b) { facts.conditions.push_back(makeNode(Node::Type::Compare, "", {a, b}, op)); };
    const auto number = [](double v) { return makeNode(Node::Type::Number, "", {}, 0, v); };
    for (const std::string& piece : pieces) {
        std::string p = trimmed(piece);
        if (p.empty()) throw ExpressionError("Write what is known, such as assume(n, integer) or assume(a > 0)");
        // Also "n integer"
        const size_t space = p.find_last_of(' ');
        if (space != std::string::npos && kinds.count(p.substr(space + 1)) && p.find_first_of("<>=") == std::string::npos) { pending.push_back(letter(trimmed(p.substr(0, space)))); p = p.substr(space + 1); }
        if (const auto k = kinds.find(p); k != kinds.end()) {
            if (pending.empty()) throw ExpressionError("Say first which letter is " + p + ", such as assume(n, " + p + ")");
            for (const NodePtr& n : pending) {
                facts.letters.insert(n->name);
                const std::string& what = k->first;
                if (what != "positive" && what != "negative" && what != "real") facts.whole.insert(n->name);
                if (what == "even") facts.even.insert(n->name);
                if (what == "odd") facts.odd.insert(n->name);
                if (what == "positive") more('>', n, number(0));
                if (what == "negative") more('<', n, number(0));
                if (what == "natural") more('G', n, number(1));
                Algebra algebra;
                said.push_back({termText(symbol(n->name)), "is " + k->second});
            }
            pending.clear();
            continue;
        }
        if (p.find_first_of("<>=") == std::string::npos && p.find("\\le") == std::string::npos && p.find("\\ge") == std::string::npos) { pending.push_back(letter(p)); continue; }
        const NodePtr n = parseStatement("solve(" + p + ")", {}, options).lhs;
        const std::function<void(const NodePtr&)> put = [&](const NodePtr& c) {
            if (c->type == Node::Type::Compare && c->op == '&') { put(c->args[0]); put(c->args[1]); return; }
            if (c->type != Node::Type::Compare || c->op == '=') throw ExpressionError("assume needs < or >, such as assume(a > 0). For an equality write another line, such as b = 2a");
            std::set<std::string> names;
            collectVariables(c, names);
            if (names.empty()) throw ExpressionError("assume needs a letter, such as assume(a > 0)");
            facts.letters.insert(names.begin(), names.end());
            facts.conditions.push_back(c);
            Algebra algebra;
            try { said.push_back({termText(compare(c->op, fromNode(c->args[0], {}, nullptr), fromNode(c->args[1], {}, nullptr))), ""}); }
            catch (const AlgebraError&) { throw ExpressionError("This condition cannot be used"); }
        };
        put(n->args[0]);
    }
    if (!pending.empty()) throw ExpressionError("Say what " + pending[0]->name + " is, such as assume(" + pending[0]->name + ", integer) or assume(" + pending[0]->name + " > 0)");
    for (const std::string& n : facts.even) if (facts.odd.count(n)) throw ExpressionError(n + " cannot be even and odd");
    facts.text += "assume" + s + ";";
    // Some number must obey
    const FactsPtr copy = std::make_shared<Facts>(facts);
    UseFacts use(copy);
    Values v;
    obey(v, facts.letters);
    if (!disobeyed(facts, v).empty()) throw ExpressionError("No number was found that obeys all of this");
    return said;
}

std::string disobeyed(const Facts& facts, const Values& values) {
    const auto show = [&](const std::string& n) { char t[60]; std::snprintf(t, sizeof t, " = %.6g", values.at(n).re); return n + t; };
    for (const std::string& n : facts.whole) if (const auto it = values.find(n); it != values.end()) {
        const double v = it->second.re;
        if (std::fabs(v - std::round(v)) > 1e-9 || (facts.even.count(n) && std::fmod(std::round(v), 2) != 0) || (facts.odd.count(n) && std::fmod(std::round(v), 2) == 0)) return show(n);
    }
    for (const NodePtr& c : facts.conditions) {
        std::set<std::string> names;
        collectVariables(c, names);
        if (!std::all_of(names.begin(), names.end(), [&](const std::string& n) { return values.count(n) > 0; })) continue;
        try {
            const double a = compute(c->args[0], values, {}).re, b = compute(c->args[1], values, {}).re;
            if (c->op == '<' ? a < b : c->op == '>' ? a > b : c->op == 'L' ? a <= b : a >= b) continue;
        } catch (const ExpressionError&) {}
        std::string all;
        for (const std::string& n : names) all += (all.empty() ? "" : " and ") + show(n);
        return all;
    }
    return "";
}

// ------------------------------------------------------------------ Between which numbers an expression is

namespace {

struct Range {
    double low = -INFINITY, high = INFINITY;
    bool openLow = true, openHigh = true;              // the end is not reached
    int sign() const { return low > 0 || (low == 0 && openLow) ? 1 : high < 0 || (high == 0 && openHigh) ? -1 : 0; }
};
Range only(double v) { return {v, v, false, false}; }
Range less(const Range& a, const Range& b) {           // what is in both
    Range r = a;
    if (b.low > r.low || (b.low == r.low && b.openLow)) { r.low = b.low; r.openLow = b.openLow; }
    if (b.high < r.high || (b.high == r.high && b.openHigh)) { r.high = b.high; r.openHigh = b.openHigh; }
    return r;
}
Range sum(const Range& a, const Range& b) {
    Range r{a.low + b.low, a.high + b.high, a.openLow || b.openLow, a.openHigh || b.openHigh};
    // 0.1 + 0.2 - 0.3 is 0
    const auto clean = [](double& v, double x, double y, bool& open) { if (v != 0 && std::fabs(v) < 1e-13 * (std::fabs(x) + std::fabs(y))) { v = 0; open = false; } };
    clean(r.low, a.low, b.low, r.openLow); clean(r.high, a.high, b.high, r.openHigh);
    return r;
}
Range product(const Range& a, const Range& b) {
    Range r{INFINITY, -INFINITY, true, true};
    const auto put = [&](double x, bool openX, double y, bool openY) {
        const double v = x == 0 || y == 0 ? 0 : x * y;
        const bool open = (x == 0 && !openX) || (y == 0 && !openY) ? false : openX || openY;
        if (v < r.low || (v == r.low && !open)) { r.openLow = v == r.low ? r.openLow && open : open; r.low = v; }
        if (v > r.high || (v == r.high && !open)) { r.openHigh = v == r.high ? r.openHigh && open : open; r.high = v; }
    };
    put(a.low, a.openLow, b.low, b.openLow); put(a.low, a.openLow, b.high, b.openHigh);
    put(a.high, a.openHigh, b.low, b.openLow); put(a.high, a.openHigh, b.high, b.openHigh);
    return r;
}
Range inverse(const Range& a) {                        // 1/a
    if (!a.sign()) return {};
    const auto one = [](double v) { return v == 0 ? INFINITY : 1 / v; };
    if (a.sign() > 0) return {std::isinf(a.high) ? 0 : 1 / a.high, one(a.low), a.openHigh, a.openLow};
    return {-one(-a.high), std::isinf(a.low) ? 0 : 1 / a.low, a.openHigh, a.openLow};
}
template <class F> Range through(const Range& a, F f) { return {f(a.low), f(a.high), a.openLow, a.openHigh}; }      // of a function that grows

} // namespace

// What an Algebra knows, with its own expressions
struct FactTools {
    std::map<std::string, Range> letters;
    std::set<std::string> whole, even, odd;
    std::vector<std::pair<Ex, Range>> sums;            // a - b > 0: without its number, and divided by the first coefficient
    std::map<Ex, Range> known;

    static void split(Ex e, Ex& rest, double& number, double& scale) {
        number = 0;
        List terms;
        for (Ex t : e->form == Form::Sum ? e->args : List{e}) if (t->isNumber()) number += t->number.value(); else terms.push_back(t);
        const Rational c = terms.empty() ? Rational(1) : coefficient(terms[0]);
        scale = c.value();
        for (Ex& t : terms) t = times(num(Rational(1) / c), t);
        rest = add(terms);
    }
    Range of(Ex e) {
        if (const auto it = known.find(e); it != known.end()) return it->second;
        const Range r = find(e);
        return known[e] = r;
    }
    Range find(Ex e) {
        if (e->unit) return {};
        switch (e->form) {
        case Form::Number: return only(e->number.value());
        case Form::Constant: { const Value v = compute(toNode(e), {}, {}); return only(v.re); }
        case Form::Symbol: { const auto it = letters.find(e->name); return it == letters.end() ? Range{} : it->second; }
        case Form::Sum: {
            Range r = only(0);
            for (Ex t : e->args) r = sum(r, of(t));
            Ex rest; double number, scale;
            split(e, rest, number, scale);
            for (const auto& [f, range] : sums) if (f == rest) r = less(r, sum(product(range, only(scale)), only(number)));
            if (r.low < 0 && r.high > 0) {             // 4 z^2 w^2 - 4 w^2 = 4 w^2 (z^2 - 1)
                std::vector<Ex> common;
                Ex inside = e;
                for (Ex f : e->args[0]->form == Form::Product ? e->args[0]->args : std::vector<Ex>{e->args[0]}) {
                    const Ex b = f->form == Form::Power ? f->args[0] : f;
                    if (f->isNumber()) continue;
                    int64_t most = 99;
                    for (Ex t : e->args) {
                        int64_t here = 0;
                        for (Ex g : t->form == Form::Product ? t->args : std::vector<Ex>{t}) if (g == b) here = 1; else if (g->form == Form::Power && g->args[0] == b && g->args[1]->isNumber() && g->args[1]->number.integer() && g->args[1]->number.n > 0) here = g->args[1]->number.n;
                        most = std::min(most, here);
                    }
                    if (most > 0 && most < 99) { common.push_back(power(b, num(most))); inside = expand(over(inside, common.back())); }
                }
                if (!common.empty() && inside != e) { Range q = of(inside); for (Ex c : common) q = product(q, of(c)); r = less(r, q); }
            }
            return r;
        }
        case Form::Product: { Range r = only(1); for (Ex f : e->args) r = product(r, of(f)); return r; }
        case Form::Power: return raised(e);
        case Form::Call: return called(e);
        default: return {};
        }
    }
    Range raised(Ex e) {
        const Ex p = e->args[1];
        const Range b = of(e->args[0]);
        if (p->isNumber() && p->number.integer() && std::abs(p->number.n) < 60) {
            const int n = (int)std::abs(p->number.n);
            Range r;
            if (n % 2) r = through(b, [&](double v) { return std::pow(v, n); });
            else {
                const bool lowIsNear = std::fabs(b.low) < std::fabs(b.high);
                const double near = lowIsNear ? b.low : b.high, far = lowIsNear ? b.high : b.low;
                r = {std::pow(near, n), std::pow(far, n), lowIsNear ? b.openLow : b.openHigh, lowIsNear ? b.openHigh : b.openLow};
                if (b.low < 0 && b.high > 0) { r.low = 0; r.openLow = false; }
                if (-b.low == b.high) r.openHigh = b.openLow && b.openHigh;
            }
            if (p->number.n > 0) return r;
            return n % 2 == 0 && !r.sign() ? Range{0, INFINITY, true, true} : inverse(r);
        }
        if (e->args[0]->is(-1)) return {-1, 1, false, false};
        if (b.low < 0) return {};                      // it can be complex
        const auto grows = [](double v) { return v == 0 ? -INFINITY : std::log(v); };
        const Range r = through(product(through(b, grows), of(p)), [](double v) { return std::exp(v); });
        return less(r, {0, INFINITY, b.sign() > 0, true});
    }
    Range called(Ex e) {
        const std::string& f = e->name;
        const Range a = of(e->args[0]);
        if (e->args.size() > 1) return {};
        if (f == "abs") {
            if (a.sign() > 0 || a.low >= 0) return a;
            if (a.sign() < 0 || a.high <= 0) return {-a.high, -a.low, a.openHigh, a.openLow};
            return {0, std::max(-a.low, a.high), false, true};
        }
        if (f == "cosh") return {1, INFINITY, a.sign() != 0, true};
        if (f == "sin" || f == "cos") return {-1, 1, false, false};
        if (f == "tanh" || f == "erf") return less({-1, 1, true, true}, a.sign() > 0 ? Range{0, 1, true, true} : a.sign() < 0 ? Range{-1, 0, true, true} : Range{});
        if (f == "atan") return less({-PI_ / 2, PI_ / 2, true, true}, a.sign() > 0 ? Range{0, 2, true, true} : a.sign() < 0 ? Range{-2, 0, true, true} : Range{});
        if (f == "ln" && a.low >= 0) return through(a, [](double v) { return v == 0 ? -INFINITY : std::log(v); });
        if (f == "sinh" || f == "asinh" || f == "erfi" || f == "cbrt") return a.sign() > 0 ? Range{0, INFINITY, true, true} : a.sign() < 0 ? Range{-INFINITY, 0, true, true} : Range{};
        if (f == "fact" && a.low >= 0) return {0, INFINITY, true, true};
        if (f == "sign") return a.sign() ? only(a.sign()) : Range{-1, 1, false, false};
        return {};
    }
    static constexpr double PI_ = 3.14159265358979323846;

    bool isWhole(Ex e) const {
        switch (e->form) {
        case Form::Number: return e->number.integer();
        case Form::Symbol: return whole.count(e->name) > 0;
        case Form::Sum: return std::all_of(e->args.begin(), e->args.end(), [&](Ex a) { return isWhole(a); });
        case Form::Product: {
            if (std::all_of(e->args.begin(), e->args.end(), [&](Ex a) { return isWhole(a); })) return true;
            // n (n + 1)/2, and n/2 with n even
            if (!e->args[0]->isNumber() || e->args[0]->number.d != 2) return false;
            const List rest(e->args.begin() + 1, e->args.end());
            if (!std::all_of(rest.begin(), rest.end(), [&](Ex a) { return isWhole(a); })) return false;
            for (size_t i = 0; i < rest.size(); i++) { if (parity(rest[i]) == 0) return true; for (size_t k = 0; k < i; k++) { const Ex d = minus(rest[i], rest[k]); if (d->isNumber() && d->number.n % 2) return true; } }
            return false;
        }
        case Form::Power: return isWhole(e->args[0]) && isWhole(e->args[1]) && const_cast<FactTools*>(this)->of(e->args[1]).low >= 0;
        case Form::Call: return e->name == "floor" || e->name == "ceil" || e->name == "round" || e->name == "sign" || (e->name == "abs" && !e->unit && isWhole(e->args[0]));
        default: return false;
        }
    }
    // With these letters even or odd
    static int parityWith(Ex e, const std::map<std::string, int>& at) {
        switch (e->form) {
        case Form::Number: return e->number.integer() ? (int)(std::abs(e->number.n) % 2) : -1;
        case Form::Symbol: { const auto it = at.find(e->name); return it == at.end() ? -1 : it->second; }
        case Form::Sum: case Form::Product: { int r = e->form == Form::Product; for (Ex a : e->args) { const int p = parityWith(a, at); if (p < 0) return -1; r = e->form == Form::Sum ? (r + p) % 2 : r * p; } return r; }
        case Form::Power: return e->args[1]->isNumber() && e->args[1]->number.integer() && e->args[1]->number.n > 0 ? parityWith(e->args[0], at) : -1;
        default: return -1;
        }
    }
    int parity(Ex e) const {                           // 0 even, 1 odd, -1 not known
        if (const int p = quickParity(e); p >= 0) return p;
        // n^2 + n is always even
        std::vector<std::string> names;
        for (const std::string& n : whole) if (has(e, n)) names.push_back(n);
        if (names.empty() || names.size() > 5) return -1;
        int all = -1;
        for (int k = 0; k < 1 << names.size(); k++) {
            std::map<std::string, int> at;
            bool possible = true;
            for (size_t i = 0; i < names.size(); i++) { at[names[i]] = k >> i & 1; possible = possible && !(at[names[i]] ? even : odd).count(names[i]); }
            if (!possible) continue;
            const int p = parityWith(e, at);
            if (p < 0 || (all >= 0 && p != all)) return -1;
            all = p;
        }
        return all;
    }
    int quickParity(Ex e) const {
        switch (e->form) {
        case Form::Number: return e->number.integer() ? (int)(std::abs(e->number.n) % 2) : -1;
        case Form::Symbol: return even.count(e->name) ? 0 : odd.count(e->name) ? 1 : -1;
        case Form::Sum: { int s = 0; for (Ex a : e->args) { const int p = quickParity(a); if (p < 0) return -1; s += p; } return s % 2; }
        case Form::Product: {
            if (!std::all_of(e->args.begin(), e->args.end(), [&](Ex a) { return isWhole(a); })) return -1;
            int r = 1;
            for (Ex a : e->args) { const int p = quickParity(a); if (p == 0) return 0; if (p < 0) r = -1; }
            for (size_t i = 0; i < e->args.size(); i++) for (size_t k = 0; k < i; k++) { const Ex d = minus(e->args[i], e->args[k]); if (d->isNumber() && d->number.n % 2) return 0; }      // n (n + 1)
            return r;
        }
        case Form::Power: return e->args[1]->isNumber() && e->args[1]->number.integer() && e->args[1]->number.n > 0 ? quickParity(e->args[0]) : -1;
        default: return -1;
        }
    }
};

std::shared_ptr<FactTools> prepareFacts() {
    const FactsPtr facts = factsNow();
    if (!facts) return nullptr;
    auto t = std::make_shared<FactTools>();
    for (const std::string& n : facts->letters) t->letters[n] = {};
    const auto rounded = [&](const std::string& n) {   // n > 0 is n >= 1
        Range& r = t->letters[n];
        if (std::isfinite(r.low)) { const double v = std::ceil(r.low); r.low = v == r.low && r.openLow ? v + 1 : v; r.openLow = false; }
        if (std::isfinite(r.high)) { const double v = std::floor(r.high); r.high = v == r.high && r.openHigh ? v - 1 : v; r.openHigh = false; }
        for (const bool up : {true, false}) { double& v = up ? r.low : r.high; if (std::isfinite(v) && ((facts->even.count(n) && std::fmod(v, 2) != 0) || (facts->odd.count(n) && std::fmod(v, 2) == 0))) v += up ? 1 : -1; }
    };
    std::vector<std::pair<Ex, Range>> all;             // each one is more than 0
    for (const NodePtr& c : facts->conditions) try {
        const bool less_ = c->op == '<' || c->op == 'L';
        const Ex a = fromNode(c->args[0], {}, nullptr), b = fromNode(c->args[1], {}, nullptr);
        all.push_back({expand(less_ ? minus(b, a) : minus(a, b)), {0, INFINITY, c->op == '<' || c->op == '>', true}});
    } catch (const AlgebraError&) {} catch (const ExpressionError&) {}
    for (int pass = 0; pass < 4; pass++) for (const auto& [e, range] : all) {              // from a > b and b > 0, also a > 0
        const List terms = e->form == Form::Sum ? e->args : List{e};
        for (Ex term : terms) {
            Ex letter;
            const Rational c = coefficient(term, &letter);
            if (letter->form != Form::Symbol) continue;
            Range others = only(0);
            bool alone = true;
            for (Ex o : terms) if (o != term) { alone = alone && !has(o, letter->name); others = sum(others, t->of(o)); }
            if (!alone) continue;
            Range& r = t->letters[letter->name];
            r = less(r, product(sum(range, product(others, only(-1))), only(1 / c.value())));
            if (facts->whole.count(letter->name)) rounded(letter->name);
            t->known.clear();
        }
    }
    for (const auto& [e, range] : all) if (e->form == Form::Sum) {
        Ex rest; double number, scale;
        FactTools::split(e, rest, number, scale);
        t->sums.push_back({rest, product(sum(range, only(-number)), only(1 / scale))});
    }
    t->known.clear();
    t->whole = facts->whole; t->even = facts->even; t->odd = facts->odd;
    return t;
}

static FactTools* tools() { return currentAlgebra() ? currentAlgebra()->facts.get() : nullptr; }
bool hasFacts() { return tools() != nullptr; }
bool neverNegative(Ex e) { FactTools* t = tools(); return t && !e->unit && t->of(e).low >= 0; }
int provenSign(Ex e) { FactTools* t = tools(); return t && !e->unit ? t->of(e).sign() : 0; }
bool isWhole(Ex e) { const FactTools* t = tools(); return t && t->isWhole(e); }
int parityOf(Ex e) { const FactTools* t = tools(); return t ? t->parity(e) : -1; }

void obey(Values& values, const std::set<std::string>& letters) {
    const FactsPtr facts = factsNow();
    if (!facts) return;
    std::vector<std::string> names;
    for (const std::string& n : letters) if (facts->letters.count(n)) names.push_back(n);
    if (names.empty()) return;
    std::map<std::string, Range> ranges;
    { Algebra algebra; if (algebra.facts) ranges = algebra.facts->letters; }
    double u = 0.377;
    for (const auto& [n, v] : values) u += std::fabs(v.re) * 0.7310585;
    const auto random = [&] { u = std::fmod(u * 97.31 + 0.2137, 1); return u; };
    Values best = values;
    for (int tries = 0; tries < 200; tries++) {
        Values v = values;
        for (const std::string& n : names) {
            const Range r = ranges.count(n) ? ranges[n] : Range{};
            const double wide = 1 + tries * 0.1;
            double a;
            if (std::isfinite(r.low) && std::isfinite(r.high)) a = r.low + (r.high - r.low) * (0.02 + 0.96 * random());
            else if (std::isfinite(r.low)) a = r.low + (0.08 + 3 * random()) * wide;
            else if (std::isfinite(r.high)) a = r.high - (0.08 + 3 * random()) * wide;
            else a = tries == 0 && values.count(n) ? values.at(n).re : (6 * random() - 3) * wide;
            if (facts->whole.count(n)) {
                a = std::round(a);
                if ((facts->even.count(n) && std::fmod(a, 2) != 0) || (facts->odd.count(n) && std::fmod(a, 2) == 0)) a += random() < 0.5 ? 1 : -1;
                if (a < r.low) a += facts->even.count(n) || facts->odd.count(n) ? 2 : 1;
                if (a > r.high) a -= facts->even.count(n) || facts->odd.count(n) ? 2 : 1;
            }
            // The formulas with a letter are for the general case, and 0 is where they fail
            if (a == 0) a = facts->whole.count(n) ? (r.high > 1 ? 1 : -1) * (facts->even.count(n) ? 2 : 1) : 0.41;
            if (a < r.low || a > r.high) a = 0;
            v[n] = a;
        }
        if (tries == 0) best = v;
        if (disobeyed(*facts, v).empty()) { values = v; return; }
    }
    values = best;
}
