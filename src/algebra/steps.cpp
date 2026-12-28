// The rules of an integral by hand, and how each line is written. See steps.h
#include "algebra/steps.h"
#include "base/background.h"
#include "algebra/facts.h"
#include "algebra/solve.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <functional>
#include <memory>

using List = std::vector<Ex>;

std::vector<std::pair<std::vector<Rational>, int>> factorsOf(std::vector<Rational> p);       // in symbolic.cpp
Ex wavesOf(Ex e);
Ex integralOf(Ex body, const std::string& x, Ex first, Ex last);

// ------------------------------------------------------------------ Text

// The text of a formula in LaTeX, as somebody would type it
static std::string typed(const std::string& s, size_t& i) {
    std::string out;
    const auto letter = [](char c) { return std::isalpha((unsigned char)c) != 0; };
    const auto put = [&](const std::string& w) {       // 2x, x sin(x), (x + 1) e^x
        if (!out.empty() && !w.empty() && (letter(w[0]) || std::isdigit((unsigned char)w[0]) || w[0] == '(')) {
            const char b = out.back();
            const bool number = std::isdigit((unsigned char)b) && (out.size() < 2 || std::isdigit((unsigned char)out[out.size() - 2]) || std::strchr("+-(/ ", out[out.size() - 2]));
            if (w[0] == '(' ? b == ')' : letter(b) || b == ')' || b == '|' || (number ? w.size() > 1 && letter(w[1]) : std::isdigit((unsigned char)b) != 0)) out += ' ';
        }
        out += w;
    };
    const auto group = [&]() -> std::string {
        if (i < s.size() && s[i] == '{') { i++; const std::string a = typed(s, i); if (i < s.size()) i++; return a; }
        return i < s.size() ? std::string(1, s[i++]) : "";
    };
    const auto loose = [](const std::string& a, const char* marks) {        // one of these is outside of the brackets
        int depth = 0;
        for (size_t k = 0; k < a.size(); k++) { if (a[k] == '(') depth++; if (a[k] == ')') depth--; if (!depth && k && std::strchr(marks, a[k])) return true; }
        return false;
    };
    while (i < s.size() && s[i] != '}') {
        const char c = s[i];
        if (c == '^' || c == '_') {
            i++;
            const std::string p = group();
            const bool simple = std::all_of(p.begin(), p.end(), [](char q) { return std::isdigit((unsigned char)q) != 0; }) || (p.size() == 1 && letter(p[0])) || c == '_';
            out += c + (simple ? p : "(" + p + ")");
            continue;
        }
        if (c != '\\') {
            i++;
            if (c == '{') { put(typed(s, i)); if (i < s.size()) i++; continue; }
            if (c == '+' || c == '<' || c == '>' || c == '=' || (c == '-' && !out.empty() && out.back() != '(')) out += std::string(" ") + c + " ";
            else if (c != ' ') put(std::string(1, c));
            if (std::isdigit((unsigned char)c) || c == '.') while (i < s.size() && (std::isdigit((unsigned char)s[i]) || s[i] == '.')) out += s[i++];
            continue;
        }
        std::string word;
        for (i++; i < s.size() && letter(s[i]); i++) word += s[i];
        if (word.empty()) { if (i < s.size()) { const char m = s[i++]; if (m == '{' || m == '}' || m == '|') out += m; } continue; }
        if (word == "left" || word == "right") { if (i < s.size() && s[i] == '|') { if (word == "left") put("abs("); else out += ")"; i++; } else if (i < s.size() && s[i] == '(') { put("("); i++; } continue; }
        if (word == "cdot") { out += " "; continue; }
        if (word == "frac") {
            const std::string a = group(), b = group();
            put((loose(a, "+-") ? "(" + a + ")" : a) + "/" + (b.size() > 1 && (loose(b, "+-/ ") || (std::isdigit((unsigned char)b[0]) && std::any_of(b.begin(), b.end(), letter))) ? "(" + b + ")" : b));
            continue;
        }
        if (word == "sqrt") {
            std::string order;
            if (i < s.size() && s[i] == '[') { for (i++; i < s.size() && s[i] != ']'; i++) order += s[i]; i++; }
            const std::string a = group();
            put(order.empty() ? "sqrt(" + a + ")" : "(" + a + ")^(1/" + order + ")");
            continue;
        }
        if (word == "operatorname") word = group();
        if (word == "infty") word = "infinity";
        if (word == "le" || word == "ge") { out += word == "le" ? " <= " : " >= "; continue; }
        put(word);
    }
    return out;
}
std::string typedText(Ex e) { const std::string s = termText(e); size_t i = 0; return typed(s, i); }

namespace {

const Rational HALF(1, 2);
List factorsIn(Ex e) { return e->form == Form::Product ? e->args : List{e}; }
List termsIn(Ex e) { return e->form == Form::Sum ? e->args : List{e}; }
Ex shorter(Ex e) {
    if (e->isNumber() || sizeOf(e) < 3) return e;
    Ex best = e;
    for (int i = 0; i < 2; i++) try { const Ex o = i ? together(expand(e)) : expand(e); if (sizeOf(o) < sizeOf(best)) best = o; } catch (const AlgebraError&) {}
    return best;
}
bool isPower(Ex e, Ex base) { return e->form == Form::Power && e->args[0] == base; }

// What an integral is equal to after a rule. The integrals that are still open are the letters I'0, I'1...
struct Way;
using WayPtr = std::shared_ptr<const Way>;
struct Open { Ex f; std::string x; WayPtr way; };
struct Way {
    struct Line { std::string rule, help; Ex e; };     // some rules need several lines
    std::vector<Line> lines;
    std::vector<Open> open;                            // I'0 is the first one
    std::string letter;                                // of a substitution, and what it is
    Ex means = nullptr;
    int cost = 1;
};
Ex hole(size_t i) { return symbol("I'" + std::to_string(i)); }

class Teacher {
public:
    WayPtr go(Ex f, const std::string& x) {
        const auto key = std::make_pair(f, x);
        if (const auto it = done_.find(key); it != done_.end()) return it->second;
        if (depth_ > deepest || spent_ > most || sizeOf(f) > 160) return nullptr;
        spent_++;
        Background::spend(3000);
        done_[key] = nullptr;                          // so it does not turn around
        struct Deeper { int& d; explicit Deeper(int& a) : d(a) { d++; } ~Deeper() { d--; } } deeper(depth_);
        const std::string before = x_;
        const Ex X = X_;
        x_ = x; X_ = symbol(x);
        WayPtr best;
        try { best = find(f); } catch (...) { x_ = before; X_ = X; throw; }
        x_ = before; X_ = X;
        return done_[key] = best;
    }

private:
    std::string x_ = "x";
    Ex X_ = nullptr;
    int depth_ = 0, spent_ = 0, letters_ = 0;
    std::map<std::pair<Ex, std::string>, WayPtr> done_;

    bool in(Ex e) const { return has(e, x_); }
    Ex d(Ex e) const { return differentiate(e, x_); }
    bool linear(Ex e, Ex& a, Ex& b) const {
        if (!in(e)) return false;
        a = shorter(d(e));
        if (in(a)) return false;
        b = shorter(substitute(e, X_, num(0)));
        return true;
    }
    std::string text(Ex e) const { return typedText(e); }

    static WayPtr closed(const std::string& rule, Ex answer, const std::string& help) { auto w = std::make_shared<Way>(); w->lines.push_back({rule, help, answer}); return w; }
    // The rule leaves these integrals. Null when some of them cannot be done
    WayPtr leaves(const std::string& rule, Ex e, std::vector<std::pair<Ex, std::string>> open, const std::string& help) {
        auto w = std::make_shared<Way>();
        w->lines.push_back({rule, help, e});
        for (const auto& [f, x] : open) {
            const WayPtr way = go(f, x);
            if (!way) return nullptr;
            w->open.push_back({f, x, way});
            w->cost += way->cost;
        }
        return w;
    }

    WayPtr find(Ex f) {
        using Method = WayPtr (Teacher::*)(Ex);
        for (const Method m : {&Teacher::table, &Teacher::constants, &Teacher::sums, &Teacher::cycle, &Teacher::identities, &Teacher::products, &Teacher::defined, &Teacher::clean, &Teacher::fractions, &Teacher::parts, &Teacher::squares, &Teacher::roots, &Teacher::others}) {
            WayPtr w;
            try { w = (this->*m)(f); } catch (const AlgebraError&) {} catch (const ExpressionError&) {}
            if (w && right(*w, f)) return w;
        }
        return nullptr;
    }
    // The derivative of each line is f
    bool right(const Way& w, Ex f) const {
        for (const Way::Line& l : w.lines) {
            List t{d(l.e)};
            for (size_t i = 0; i < w.open.size(); i++) if (has(l.e, "I'" + std::to_string(i))) {
                const Ex k = differentiate(l.e, "I'" + std::to_string(i));
                Ex g = w.open[i].f;
                if (!w.letter.empty()) g = times(substitute(g, symbol(w.letter), w.means), d(w.means));
                t.push_back(times(k, g));
            }
            if (!equal(add(t), f)) return false;
        }
        return true;
    }
    static bool equal(Ex a, Ex b) {
        if (a == b) return true;
        std::set<std::string> names;
        const NodePtr p = toNode(a), q = toNode(b);
        collectVariables(p, names); collectVariables(q, names);
        int good = 0;
        for (int i = 0; i < 40 && good < 5; i++) {
            Values v;
            for (const std::string& n : names) {
                const uint64_t h = (std::hash<std::string>()(n) * 31 + (uint64_t)(i + 1) * 2654435761ull) * 0x9E3779B97F4A7C15ull;
                const auto it = valuesNow().find(n);
                v[n] = it != valuesNow().end() ? it->second : Value((i % 3 == 2 ? -1 : 1) * (i % 2 ? 0.93 : 3.1) * ((double)(h >> 40) / 16777216.0 + 0.03));
            }
            if (hasFacts()) { std::set<std::string> free; for (const std::string& n : names) if (!valuesNow().count(n)) free.insert(n); obey(v, free); }
            Value x, y;
            try { x = compute(p, v, {}); y = compute(q, v, {}); } catch (const ExpressionError&) { continue; }
            if (!std::isfinite(x.re) || !std::isfinite(y.re) || std::fabs(y.im) > 1e-9 * (1 + std::fabs(y.re))) continue;
            if (std::hypot(x.re - y.re, x.im - y.im) > 1e-7 * (1e-3 + std::fabs(x.re) + std::fabs(y.re))) return false;
            good++;
        }
        return good > 1;
    }

    // ------------------------------------------------------ The table

    WayPtr table(Ex f) {
        const std::string X = x_;
        if (!in(f)) return closed("The integral of a constant", times(f, X_), "int c dx = c x");
        // The numbers go with it
        List constant, rest;
        for (Ex p : factorsIn(f)) (in(p) ? rest : constant).push_back(p);
        const Ex g = mul(rest), c = mul(constant);
        Ex a, b;
        const auto give = [&](const std::string& rule, Ex answer, const std::string& help) { return closed(rule, times(c, answer), help); };
        const auto name = [&](Ex u, const std::string& rule) { return u == X_ ? rule : rule + ", divided by the slope " + text(a) + " of " + text(u); };
        const Ex base = g->form == Form::Power ? g->args[0] : g, p = g->form == Form::Power ? g->args[1] : num(1);
        if (!in(p) && linear(base, a, b)) {
            if (p->is(-1)) return give(name(base, "The integral of 1/" + (base == X_ ? X : "(" + text(base) + ")") + " is the logarithm"), over(ln(call("abs", {base})), a), "int 1/x dx = ln|x|");
            const Ex n = plus(p, num(1));
            if (n->is(0)) return nullptr;
            return give(name(base, "Power: add 1 to the exponent, and divide by it"), over(power(base, n), times(n, a)), "int x^n dx = x^(n+1)/(n+1)");
        }
        if (g->form == Form::Power && !in(g->args[0]) && linear(p, a, b)) {
            if (g->args[0] == constantE()) return give(name(p, "The exponential is its own integral"), over(g, a), "int e^x dx = e^x");
            return give(name(p, "An exponential with another base"), over(g, times(ln(g->args[0]), a)), "int a^x dx = a^x/ln(a)");
        }
        if (base->form == Form::Call && base->args.size() == 1 && linear(base->args[0], a, b)) {
            const std::string& n = base->name;
            const Ex u = base->args[0], s = call("sin", {u}), k = call("cos", {u});
            struct Rule { const char* f; int p; const char *rule, *help; std::function<Ex()> r; };
            const Rule rules[] = {
                {"sin", 1, "The integral of sin is -cos", "int sin(x) dx = -cos(x)", [&] { return negative(k); }},
                {"cos", 1, "The integral of cos is sin", "int cos(x) dx = sin(x)", [&] { return s; }},
                {"tan", 1, "The integral of tan is -ln|cos|", "int tan(x) dx = -ln|cos(x)|, from sin/cos with u = cos(x)", [&] { return negative(ln(call("abs", {k}))); }},
                {"cos", -2, "The integral of sec^2 is tan", "int 1/cos(x)^2 dx = tan(x)", [&] { return call("tan", {u}); }},
                {"sin", -2, "The integral of csc^2 is -cot", "int 1/sin(x)^2 dx = -cos(x)/sin(x)", [&] { return negative(over(k, s)); }},
                {"cos", -1, "The integral of sec is ln|sec + tan|", "int 1/cos(x) dx = ln|(1 + sin(x))/cos(x)|", [&] { return ln(call("abs", {over(plus(num(1), s), k)})); }},
                {"sin", -1, "The integral of csc is ln|tan(x/2)|", "int 1/sin(x) dx = ln|tan(x/2)|", [&] { return ln(call("abs", {call("tan", {over(u, num(2))})})); }},
                {"sinh", 1, "The integral of sinh is cosh", "int sinh(x) dx = cosh(x)", [&] { return call("cosh", {u}); }},
                {"cosh", 1, "The integral of cosh is sinh", "int cosh(x) dx = sinh(x)", [&] { return call("sinh", {u}); }},
                {"tanh", 1, "The integral of tanh is ln(cosh)", "int tanh(x) dx = ln(cosh(x))", [&] { return ln(call("cosh", {u})); }},
                {"cosh", -2, "The integral of 1/cosh^2 is tanh", "int 1/cosh(x)^2 dx = tanh(x)", [&] { return call("tanh", {u}); }},
            };
            for (const Rule& r : rules) if (n == r.f && p->is(r.p)) return give(name(u, r.rule), over(r.r(), a), r.help);
        }
        // sec tan, and the ones with a square
        if (g->form == Form::Product && g->args.size() == 2) for (int i = 0; i < 2; i++) {
            const Ex s = g->args[i], q = g->args[1 - i];
            if (!(q->form == Form::Power && q->args[1]->is(-2)) || s->form != Form::Call || q->args[0]->form != Form::Call || s->args != q->args[0]->args || !linear(s->args[0], a, b)) continue;
            if (s->name == "sin" && q->args[0]->name == "cos") return give("The integral of sec tan is sec", over(power(q->args[0], num(-1)), a), "int sin(x)/cos(x)^2 dx = 1/cos(x)");
        }
        List k;
        if (g->form == Form::Power && (p->is(-1) || (p->isNumber() && p->number == Rational(-1, 2))) && polynomialIn(base, x_, k) && k.size() == 3 && k[1]->is(0)) {
            const int s0 = signOf(k[0]), s2 = signOf(k[2]);
            if (!s0 || !s2) return nullptr;
            const Ex big = root(s0 > 0 ? k[0] : negative(k[0])), m = root(s2 > 0 ? k[2] : negative(k[2])), u = over(times(m, X_), big);
            const std::string with = k[0]->is(1) && k[2]->is(s2) ? "" : ", with " + text(u) + " inside";
            if (p->is(-1) && s0 * s2 > 0) return give("The integral of 1/(1 + x^2) is arctan" + with, over(times(num(s0), call("atan", {u})), times(m, big)), "int 1/(a^2 + x^2) dx = arctan(x/a)/a");
            if (!p->is(-1) && s0 > 0 && s2 < 0) return give("The integral of 1/sqrt(1 - x^2) is arcsin" + with, over(call("asin", {u}), m), "int 1/sqrt(a^2 - x^2) dx = arcsin(x/a)");
            if (!p->is(-1) && s0 > 0 && s2 > 0) return give("The integral of 1/sqrt(1 + x^2) is arsinh" + with, over(call("asinh", {u}), m), "int 1/sqrt(a^2 + x^2) dx = arsinh(x/a), or ln(x + sqrt(a^2 + x^2))");
            if (!p->is(-1) && s0 < 0 && s2 > 0) return give("The integral of 1/sqrt(x^2 - a^2) is a logarithm", over(ln(call("abs", {plus(times(m, X_), power(base, num(HALF)))})), m), "int 1/sqrt(x^2 - a^2) dx = ln|x + sqrt(x^2 - a^2)|");
        }
        return nullptr;
    }

    // ------------------------------------------------------ Rules that do not change the variable

    WayPtr constants(Ex f) {
        List constant, rest;
        for (Ex p : factorsIn(f)) (in(p) ? rest : constant).push_back(p);
        if (constant.empty()) return nullptr;
        return leaves("A constant goes out of the integral", times(mul(constant), hole(0)), {{mul(rest), x_}}, "int c f(x) dx = c int f(x) dx");
    }
    WayPtr sums(Ex f) {
        if (f->form != Form::Sum) return nullptr;
        std::vector<std::pair<Ex, std::string>> open;
        List t;
        List fixed;                                    // numbers go together
        for (Ex a : f->args) if (in(a)) { const bool less = coefficient(a).n < 0; open.push_back({less ? negative(a) : a, x_}); t.push_back(less ? negative(hole(open.size() - 1)) : hole(open.size() - 1)); } else fixed.push_back(a);
        if (!fixed.empty()) { open.push_back({add(fixed), x_}); t.push_back(hole(open.size() - 1)); }
        if (open.size() < 2) return nullptr;
        return leaves("The integral of a sum is the sum of the integrals", add(t), open, "int (f + g) dx = int f dx + int g dx");
    }
    static bool polynomial(Ex e, const std::string& x) { List k; return polynomialIn(e, x, k); }
    // (x + 1)(x - 2) and (x^2 + 1)/x as sums
    WayPtr products(Ex f) {
        if (f->form != Form::Product && f->form != Form::Power) return nullptr;
        const Ex g = expand(f);
        if (g == f || g->form != Form::Sum || g->args.size() > 6) return nullptr;
        const auto simple = [&](Ex t) {                // c x^p e^(k x) and similar ones
            int others = 0;
            for (Ex p : factorsIn(t)) { if (!in(p) || p == X_ || (isPower(p, X_) && !in(p->args[1]))) continue; others++; if (p->form == Form::Power && in(p->args[0]) && !p->args[1]->isNumber()) return false; if (p->form == Form::Power && p->args[0]->form == Form::Sum && in(p->args[0])) return false; }
            return others < 2;
        };
        if (!std::all_of(g->args.begin(), g->args.end(), simple)) return nullptr;
        for (Ex p : factorsIn(f)) if (p->form == Form::Power && p->args[1]->isNumber() && p->args[1]->number.n > 3) return nullptr;
        return leaves("Multiply it, to have a sum", hole(0), {{g, x_}}, "(a + b) c = a c + b c");
    }

    // ------------------------------------------------------ Waves

    WayPtr identities(Ex f) {
        // sin(a)^2 = (1 - cos(2a))/2, and sin(a) cos(b)
        List rest, waves;
        for (Ex p : factorsIn(f)) {
            const Ex b = p->form == Form::Power ? p->args[0] : p;
            if ((b->isCall("sin") || b->isCall("cos")) && in(b) && (p == b || (p->args[1]->isNumber() && p->args[1]->number.integer() && p->args[1]->number.n > 0))) waves.push_back(p); else rest.push_back(p);
        }
        const auto order = [](Ex p) { return p->form == Form::Power ? p->args[1]->number.n : 1; };
        const auto baseOf = [](Ex p) { return p->form == Form::Power ? p->args[0] : p; };
        if (!waves.empty()) {
            const bool even = std::all_of(waves.begin(), waves.end(), [&](Ex p) { return order(p) % 2 == 0; });
            const bool one = std::all_of(waves.begin(), waves.end(), [&](Ex p) { return baseOf(p)->args[0] == baseOf(waves[0])->args[0]; });
            const Ex others = mul(rest);
            if (even && one && polynomial(others, x_)) {
                const Ex a = baseOf(waves[0])->args[0], twice = call("cos", {times(num(2), a)});
                List t = rest;
                for (Ex p : waves) t.push_back(power(times(num(HALF), baseOf(p)->isCall("sin") ? minus(num(1), twice) : plus(num(1), twice)), num(order(p) / 2)));
                const Ex g = expand(mul(t));
                const bool sine = baseOf(waves[0])->isCall("sin");
                return leaves(waves.size() > 1 ? "Even powers of waves use the double angle" : sine ? "sin^2 = (1 - cos of the double angle)/2" : "cos^2 = (1 + cos of the double angle)/2", hole(0), {{g, x_}}, "sin(x)^2 = (1 - cos(2x))/2 and cos(x)^2 = (1 + cos(2x))/2");
            }
            if (waves.size() == 2 && !one && order(waves[0]) == 1 && order(waves[1]) == 1 && polynomial(others, x_)) {
                Ex p = waves[0], q = waves[1];
                if (p->isCall("cos") && q->isCall("sin")) std::swap(p, q);
                const Ex a = p->args[0], b = q->args[0], less = expand(minus(a, b)), more = expand(plus(a, b));
                const Ex g = p->isCall("cos") ? plus(call("cos", {less}), call("cos", {more})) : q->isCall("sin") ? minus(call("cos", {less}), call("cos", {more})) : plus(call("sin", {less}), call("sin", {more}));
                return leaves("A product of waves is a sum of waves", hole(0), {{expand(mul({num(HALF), others, g})), x_}}, "sin(a) cos(b) = (sin(a-b) + sin(a+b))/2, sin(a) sin(b) = (cos(a-b) - cos(a+b))/2, cos(a) cos(b) = (cos(a-b) + cos(a+b))/2");
            }
        }
        if (f->form == Form::Power && (f->args[0]->isCall("cosh") || f->args[0]->isCall("sinh")) && f->args[1]->isNumber() && f->args[1]->number.integer() && f->args[1]->number.n > 0 && f->args[1]->number.n % 2 == 0) {
            const Ex twice = call("cosh", {times(num(2), f->args[0]->args[0])});
            const bool sine = f->args[0]->isCall("sinh");
            return leaves(sine ? "sinh^2 = (cosh of the double - 1)/2" : "cosh^2 = (cosh of the double + 1)/2", hole(0), {{expand(power(times(num(HALF), plus(twice, num(sine ? -1 : 1))), num(f->args[1]->number.n / 2))), x_}}, "cosh(x)^2 = (cosh(2x) + 1)/2 and sinh(x)^2 = (cosh(2x) - 1)/2");
        }
        // tan(x)^2 = 1/cos(x)^2 - 1
        if (f->form == Form::Power && f->args[0]->isCall("tan") && f->args[1]->isNumber() && f->args[1]->number.integer() && f->args[1]->number.n > 1) {
            const Ex t = f->args[0], sec = power(call("cos", t->args), num(-2));
            const int64_t n = f->args[1]->number.n;
            if (n == 2) return leaves("tan^2 = sec^2 - 1", hole(0), {{minus(sec, num(1)), x_}}, "sin(x)^2 + cos(x)^2 = 1, divided by cos(x)^2");
            return leaves("Take out tan^2 = sec^2 - 1", minus(hole(0), hole(1)), {{times(power(t, num(n - 2)), sec), x_}, {power(t, num(n - 2)), x_}}, "sin(x)^2 + cos(x)^2 = 1, divided by cos(x)^2");
        }
        return nullptr;
    }

    // ------------------------------------------------------ A new variable

    std::string newLetter() const {
        for (const char* c : {"u", "v", "w", "s", "p", "q"}) if (!used.count(c)) return c;
        return "u_" + std::to_string(letters_);
    }
    WayPtr changed(const std::string& rule, Ex g, Ex means, const std::string& u, const std::string& help) {
        used.insert(u);
        const WayPtr way = go(g, u);
        used.erase(u);
        if (!way) return nullptr;
        auto w = std::make_shared<Way>();
        w->letter = u; w->means = means;
        w->lines.push_back({rule, help, hole(0)});
        w->open.push_back({g, u, way});
        w->cost += way->cost + 1;
        return w;
    }
public:
    std::set<std::string> used;
    int deepest = 7, most = 900;
private:
    WayPtr clean(Ex f) { return substitution(f, true); }
    WayPtr others(Ex f) { return substitution(f, false); }
    // simple: the x disappears alone, without the inverse of the new variable
    WayPtr substitution(Ex f, bool simple) {
        List all;
        const std::function<void(Ex)> look = [&](Ex e) {
            if (!in(e) || e == X_) return;
            Ex a, b;
            if (std::find(all.begin(), all.end(), e) == all.end() && !(linear(e, a, b) && e->form == Form::Product)) all.push_back(e);
            for (Ex p : e->args) look(p);
        };
        for (Ex p : factorsIn(f)) look(p);
        for (size_t i = 0, n = all.size(); i < n; i++) if (all[i]->isCall("sin") || all[i]->isCall("cos")) { const Ex o = call(all[i]->isCall("sin") ? "cos" : "sin", all[i]->args); if (std::find(all.begin(), all.end(), o) == all.end()) all.push_back(o); }
        // x^2 when only even powers and one more x are there
        for (int n = 2; n <= 4; n++) all.push_back(power(X_, num(n)));
        std::vector<std::pair<size_t, std::pair<Ex, Ex>>> ways;       // size of what stays, g, and its integrand
        const std::string u = newLetter();
        const Ex U = symbol(u);
        for (Ex g : all) {
            if (g == f || (g->form == Form::Power && g->args[1]->isNumber() && g->args[1]->number.n < 0)) continue;
            const Ex slope = d(g);
            if (slope->is(0)) continue;
            Ex a, b;
            Ex h = nullptr;
            const Ex q = shorter(over(f, slope));
            for (Ex from : {q, expand(q)}) {
                h = substitute(from, g, U);
                if (!has(h, x_)) break;
                // sin(x)^4 = (1 - u^2)^2 with u = cos(x)
                if (g->isCall("sin") || g->isCall("cos")) { const Ex o = call(g->isCall("sin") ? "cos" : "sin", g->args); h = rebuildEven(h, o, minus(num(1), power(U, num(2)))); if (!has(h, x_)) break; }
                if (g->isCall("tan")) { const Ex o = call("cos", g->args); h = rebuildEven(h, o, power(plus(num(1), power(U, num(2))), num(-1))); if (!has(h, x_)) break; }
                // The x that stays, from u = a x + b, x^2 or sqrt(a x + b)
                const Ex inner = g->form == Form::Power && !in(g->args[1]) ? g->args[0] : g;
                if (!simple && g->isCall("ln") && linear(g->args[0], a, b)) {
                    h = shorter(substitute(h, X_, over(minus(exponential(U), b), a)));
                    if (!has(h, x_)) break;
                }
                if (!simple && linear(inner, a, b)) {
                    const Ex back = over(minus(inner == g ? U : power(U, power(g->args[1], num(-1))), b), a);
                    h = shorter(substitute(h, X_, back));
                    if (!has(h, x_)) break;
                }
                h = nullptr;
            }
            if (!h || has(h, x_)) continue;
            h = shorter(h);
            Ex A, B;
            if (linear(g, A, B) && sizeOf(h) >= sizeOf(f)) continue;
            // u = x^2 is clearer than u = e^(x^2)
            const bool exponent = g->form == Form::Power && !in(g->args[0]) && !linear(g->args[1], A, B);
            const bool guessed = !has(h, u) && (g->isCall("sin") || g->isCall("cos"));      // nobody sees it before
            ways.push_back({(guessed ? 40 : 0) + sizeOf(h) * 4 + sizeOf(g) + (linear(g, A, B) ? 3 : 0) + (exponent ? 20 : 0), {g, h}});
        }
        std::stable_sort(ways.begin(), ways.end(), [](const auto& p, const auto& q) { return p.first < q.first; });
        WayPtr best;
        for (size_t i = 0; i < ways.size() && i < 5; i++) {
            const auto& [g, h] = ways[i].second;
            if (sizeOf(h) > 2 * sizeOf(f) + 6) continue;
            const WayPtr w = changed("Substitution: " + u + " = " + text(g) + ", so d" + u + " = " + (d(g)->is(1) ? "" : d(g)->form == Form::Sum ? "(" + text(d(g)) + ") " : text(d(g)) + " ") + "d" + x_, h, g, u, "int f(g(x)) g'(x) dx = int f(u) du, with u = g(x)");
            if (w && (!best || w->cost < best->cost)) best = w;
            if (best && best->cost <= 3) break;
        }
        return best;
    }
    // The even powers of o are these ones
    static Ex rebuildEven(Ex e, Ex o, Ex square) {
        const std::function<Ex(Ex)> change = [&](Ex a) -> Ex {
            if (isPower(a, o) && a->args[1]->isNumber() && a->args[1]->number.integer() && a->args[1]->number.n % 2 == 0) return power(square, num(a->args[1]->number.n / 2));
            return a->args.empty() ? a : rebuild(a, change);
        };
        return change(e);
    }

    // ------------------------------------------------------ Parts

    static int rank(Ex e, const std::string& x) {      // which one is derived: logarithms, then arctan, then powers of x
        const Ex b = e->form == Form::Power && e->args[1]->isNumber() && e->args[1]->number.n > 0 ? e->args[0] : e;
        if (b->isCall("ln")) return 0;
        if (b->isCall("atan") || b->isCall("asin") || b->isCall("acos") || b->isCall("asinh") || b->isCall("acosh") || b->isCall("atanh") || b->isCall("erf")) return 1;
        if (polynomial(e, x)) return 2;
        return 5;
    }
    WayPtr parts(Ex f) {
        List factors;
        for (Ex p : factorsIn(f)) factors.push_back(p);
        std::vector<std::pair<int, size_t>> order;
        for (size_t i = 0; i < factors.size(); i++) order.push_back({rank(factors[i], x_), i});
        std::stable_sort(order.begin(), order.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        for (const auto& [r, i] : order) {
            if (r > 2) break;
            List rest;
            for (size_t k = 0; k < factors.size(); k++) if (k != i) rest.push_back(factors[k]);
            const Ex u = factors[i], dv = mul(rest);
            if (r == 2 && rest.empty()) continue;
            Ex v = simple(dv);
            if (!v) continue;
            const Ex next = shorter(times(v, d(u)));
            if (r == 2 && sizeOf(next) > 3 * sizeOf(f)) continue;
            const Ex first = times(u, v);
            const Rational c = next->isNumber() ? Rational(1) : coefficient(next);
            Ex inside = next;
            Ex out = negative(hole(0));
            if (c != Rational(1)) { inside = times(num(Rational(1) / c), next); out = times(num(-c), hole(0)); }
            const std::string dvText = dv->is(1) ? "d" + x_ : (dv->form == Form::Sum ? "(" + text(dv) + ")" : text(dv)) + " d" + x_;
            if (r == 2 && u->form == Form::Power && !go(inside, x_)) {     // x^2 e^(-x^2) = x (x e^(-x^2))
                const Ex less = power(X_, minus(u->args[1], num(1))), dw = times(X_, dv), w = simple(dw);
                if (w) if (const WayPtr way = leaves("By parts, with u = " + typedText(less) + " and dv = " + typedText(dw) + " d" + x_, minus(times(less, w), hole(0)), {{shorter(times(w, d(less))), x_}}, "int u dv = u v - int v du. Here v = " + typedText(w))) return way;
                continue;
            }
            if (const WayPtr w = leaves("By parts, with u = " + text(u) + " and dv = " + dvText, plus(first, out), {{inside, x_}}, "int u dv = u v - int v du. Here v = " + text(v))) return w;
        }
        return nullptr;
    }
    // An integral with only one step
    Ex simple(Ex f) {
        if (f->is(1)) return X_;
        const WayPtr w = go(f, x_);
        if (!w) return nullptr;
        const Ex r = answerOf(*w);
        return r && sizeOf(r) < 40 ? shorter(r) : nullptr;
    }
    // e^(a x) sin(b x): the same integral appears again
    WayPtr cycle(Ex f) {
        const List p = factorsIn(f);
        if (p.size() != 2) return nullptr;
        const int i = p[0]->form == Form::Power && !in(p[0]->args[0]) ? 0 : 1;
        const Ex e = p[i], w = p[1 - i];
        Ex a, b, k, c;
        if (e->form != Form::Power || in(e->args[0]) || !linear(e->args[1], a, b) || !(w->isCall("sin") || w->isCall("cos")) || !linear(w->args[0], k, c)) return nullptr;
        a = times(a, ln(e->args[0]));                  // of 2^x
        const bool sine = w->isCall("sin");
        const Ex other = call(sine ? "cos" : "sin", w->args), v = over(e, a);
        const Ex first = times(w, v), m = over(sine ? k : negative(k), a);          // I = w v - m J
        const Ex second = times(other, v), n = over(sine ? negative(k) : k, a);     // J = o v - n I
        auto way = std::make_shared<Way>();
        way->open.push_back({times(e, other), x_, nullptr});
        way->open.push_back({f, x_, nullptr});
        const std::string help = "int u dv = u v - int v du. Here v = " + text(v);
        way->lines.push_back({"By parts, with u = " + text(w) + " and dv = " + text(e) + " d" + x_, help, minus(first, times(m, hole(0)))});
        way->lines.push_back({"By parts again, with u = " + text(other), help, plus(minus(first, times(m, second)), mul({m, n, hole(1)}))});
        way->lines.push_back({"The same integral is at both sides: put it at the left, and divide", "I = A + k I gives I = A/(1 - k)", shorter(times(e, expand(over(over(minus(first, times(m, second)), e), minus(num(1), times(m, n))))))});
        way->cost = 3;
        return way;
    }

    // ------------------------------------------------------ Fractions

    WayPtr fractions(Ex f) {
        const Ex g = together(f);
        List top, bottom, p, q;
        for (Ex a : factorsIn(g)) if (a->form == Form::Power && a->args[1]->isNumber() && a->args[1]->number.n < 0) bottom.push_back(power(a, num(-1))); else top.push_back(a);
        if (bottom.empty() || !polynomialIn(expand(mul(top)), x_, p) || !polynomialIn(expand(mul(bottom)), x_, q) || q.size() < 2) return nullptr;
        if (p.size() >= q.size()) {                    // first the division
            List left = p, whole(p.size() - q.size() + 1, num(0));
            for (size_t i = whole.size(); i-- > 0;) {
                const Ex c = shorter(over(left[i + q.size() - 1], q.back()));
                whole[i] = c;
                for (size_t k = 0; k < q.size(); k++) left[i + k] = shorter(minus(left[i + k], times(c, q[k])));
            }
            left.resize(q.size() - 1);
            const Ex g2 = plus(written(whole), over(written(left), written(q)));
            return leaves("Divide: the top has the same degree or more", hole(0), {{g2, x_}}, "p/q = whole part + rest/q");
        }
        std::vector<Rational> n;
        for (Ex e : q) { if (!e->isNumber()) return nullptr; n.push_back(e->number); }
        const auto factors = factorsOf(n);
        if (factors.size() == 1 && factors[0].second == 1) {
            if (q.size() != 3) return nullptr;
            // (2x + 5)/(x^2 + 2x + 5): the part that is the slope of the denominator, and a number
            if (p.size() == 2 && !p[1]->is(0)) {
                const Ex k = over(p[1], times(num(2), q[2])), rest = shorter(minus(p[0], times(k, q[1])));
                const Ex slope = plus(mul({num(2), q[2], X_}), q[1]);
                if (rest->is(0)) return nullptr;       // a substitution does it
                return leaves("Separate the part that has the slope of the denominator", hole(0), {{plus(mul({k, slope, power(written(q), num(-1))}), over(rest, written(q))), x_}}, "The first one is a logarithm, and the other one an arctan");
            }
            return nullptr;
        }
        // A/(x - r) + B/(x - r)^2 + (C x + D)/(x^2 + ...)
        List unknowns, t;
        std::vector<std::string> names;
        const auto letter = [&] { names.push_back("A'" + std::to_string(names.size())); return symbol(names.back()); };
        for (const auto& [c, order] : factors) {
            if (c.size() > 3 || c.size() < 2) return nullptr;
            List k;
            for (const Rational& r : c) k.push_back(num(r));
            for (int i = 1; i <= order; i++) t.push_back(times(c.size() == 2 ? letter() : plus(times(letter(), X_), letter()), power(written(k), num(-i))));
        }
        List zeros, k;
        List pieces;
        for (Ex a : t) pieces.push_back(expandOver(a, q));
        if (!polynomialIn(expand(minus(add(pieces), written(p))), x_, k)) return nullptr;
        for (Ex e : k) if (!e->is(0)) zeros.push_back(e);
        const Solved s = solveEquations(zeros, names);
        if (s.answers.size() != 1 || s.answers[0].exact.empty()) return nullptr;
        List out;
        for (Ex a : t) { for (size_t i = 0; i < names.size(); i++) a = substitute(a, symbol(names[i]), s.answers[0].exact[i]); if (!a->is(0)) out.push_back(a); }
        return leaves("Partial fractions: one for each factor of the denominator", hole(0), {{add(out), x_}}, "The numbers above come from multiplying both sides by the denominator");
    }
    Ex written(const List& k) const { List t; for (size_t i = 0; i < k.size(); i++) t.push_back(times(k[i], power(X_, num((int64_t)i)))); return add(t); }
    // a q where a = (...)/d^i and d^i divides q: with the division of polynomials
    Ex expandOver(Ex a, const List& q) const {
        List top, d;
        Ex below = num(1);
        for (Ex p : factorsIn(a)) if (p->form == Form::Power && p->args[1]->isNumber() && p->args[1]->number.n < 0) below = times(below, power(p, num(-1))); else top.push_back(p);
        if (!polynomialIn(expand(below), x_, d)) throw AlgebraError("not a fraction");
        List left = q, whole(q.size() - d.size() + 1, num(0));
        for (size_t i = whole.size(); i-- > 0;) { const Ex c = over(left[i + d.size() - 1], d.back()); whole[i] = c; for (size_t k = 0; k < d.size(); k++) left[i + k] = minus(left[i + k], times(c, d[k])); }
        return expand(times(mul(top), written(whole)));
    }

    // ------------------------------------------------------ Squares and roots

    // x^2 + b x + c = (x + b/2)^2 + ..., under a root or alone below
    WayPtr squares(Ex f) {
        Ex found = nullptr;
        List k;
        const std::function<void(Ex)> look = [&](Ex e) { if (!found && e->form == Form::Sum && polynomialIn(e, x_, k) && k.size() == 3 && !k[1]->is(0)) found = e; for (Ex a : e->args) look(a); };
        look(f);
        if (!found || !polynomialIn(found, x_, k)) return nullptr;
        const std::string u = newLetter();
        const Ex move = shorter(over(k[1], times(num(2), k[2]))), U = symbol(u);
        const Ex plain = shorter(minus(k[0], times(k[2], power(move, num(2)))));
        const std::function<Ex(Ex)> change = [&](Ex e) -> Ex { if (e == found) return plus(times(k[2], power(U, num(2))), plain); if (e == X_) return minus(U, move); return e->args.empty() ? e : rebuild(e, change); };
        const Ex g = change(f);
        if (has(g, x_)) return nullptr;
        return changed("Complete the square: " + text(found) + " = " + (k[2]->is(1) ? "" : text(k[2]) + " ") + "(" + text(plus(X_, move)) + ")^2 " + (signOf(plain) < 0 ? "- " + text(negative(plain)) : "+ " + text(plain)) + ", and " + u + " = " + text(plus(X_, move)), g, plus(X_, move), u, "x^2 + b x = (x + b/2)^2 - b^2/4");
    }
    // sqrt(a^2 - x^2) with x = a sin(t), and the other two
    WayPtr roots(Ex f) {
        Ex found = nullptr;
        List k;
        const std::function<void(Ex)> look = [&](Ex e) { if (!found && e->form == Form::Power && e->args[1]->isNumber() && e->args[1]->number.d == 2 && polynomialIn(e->args[0], x_, k) && k.size() == 3 && k[1]->is(0)) found = e->args[0]; for (Ex a : e->args) look(a); };
        look(f);
        if (!found || !polynomialIn(found, x_, k)) return nullptr;
        const int s0 = signOf(k[0]), s2 = signOf(k[2]);
        if (!s0 || !s2 || (s0 < 0 && s2 < 0)) return nullptr;
        const std::string t = !used.count("t") && !has(f, "t") ? "t" : newLetter();
        const Ex T = symbol(t), m = over(root(s0 > 0 ? k[0] : negative(k[0])), root(s2 > 0 ? k[2] : negative(k[2])));
        const Ex size = root(s0 > 0 ? k[0] : negative(k[0]));
        const char* wave = s2 < 0 ? "sin" : s0 > 0 ? "sinh" : "cosh";
        const char* other = s2 < 0 ? "cos" : s0 > 0 ? "cosh" : "sinh";
        const Ex inside = times(m, call(wave, {T})), C = times(size, call(other, {T}));
        const std::function<Ex(Ex)> change = [&](Ex e) -> Ex {
            if (e->form == Form::Power && e->args[0] == found && e->args[1]->isNumber()) return power(C, num(Rational(2) * e->args[1]->number));
            if (e == X_) return inside;
            return e->args.empty() ? e : rebuild(e, change);
        };
        const Ex g = shorter(times(change(f), differentiate(inside, t)));
        if (has(g, x_)) return nullptr;
        return changed(std::string("Substitution: ") + x_ + " = " + text(inside) + ", so the root is " + text(C), g, call(std::string("a") + wave, {over(X_, m)}), t, "1 - sin(t)^2 = cos(t)^2 and cosh(t)^2 - sinh(t)^2 = 1, so the root goes away");
    }

    // ------------------------------------------------------ Functions that are an integral

    WayPtr defined(Ex f) {
        List constant, rest;
        for (Ex p : factorsIn(f)) (in(p) ? rest : constant).push_back(p);
        const Ex g = mul(rest), c = mul(constant);
        Ex a, b;
        for (Ex p : rest) {
            const Ex other = over(g, p);
            const bool one = other == power(X_, num(-1));
            if (one && p->isCall("sin") && linear(p->args[0], a, b) && b->is(0)) return closed("There is no formula with the usual functions: Si is defined as this integral", times(c, call("Si", {p->args[0]})), "Si(x) = int_0^x sin(t)/t dt");
            if (one && p->isCall("cos") && linear(p->args[0], a, b) && b->is(0)) return closed("There is no formula with the usual functions: Ci is defined as this integral", times(c, call("Ci", {call("abs", {p->args[0]})})), "Ci(x) = gamma + ln(x) + int_0^x (cos(t) - 1)/t dt");
            if (one && p->form == Form::Power && p->args[0] == constantE() && linear(p->args[1], a, b)) return closed("There is no formula with the usual functions: Ei is defined as this integral", mul({c, exponential(b), call("Ei", {times(a, X_)})}), "Ei(x) has the slope e^x/x");
        }
        List k;
        if (g->form == Form::Power && g->args[0] == constantE() && polynomialIn(g->args[1], x_, k) && k.size() == 3 && k[1]->is(0)) {
            const bool less = signOf(k[2]) < 0;
            const Ex m = root(less ? negative(k[2]) : k[2]);
            return closed(std::string("There is no formula with the usual functions: ") + (less ? "erf" : "erfi") + " is defined as this integral", mul({c, exponential(k[0]), root(constantPi()), call(less ? "erf" : "erfi", {times(m, X_)}), power(times(num(2), m), num(-1))}), "erf(x) = 2/sqrt(pi) int_0^x e^(-t^2) dt");
        }
        return nullptr;
    }

public:
    static Ex answerOf(const Way& w) {
        Ex e = w.lines.back().e;
        for (size_t i = 0; i < w.open.size(); i++) if (has(e, "I'" + std::to_string(i))) {
            if (!w.open[i].way) return nullptr;
            const Ex a = answerOf(*w.open[i].way);
            if (!a) return nullptr;
            e = substitute(e, hole(i), a);
        }
        return w.letter.empty() ? e : substitute(e, symbol(w.letter), w.means);
    }
};

// ------------------------------------------------------------------ The lines

class Writer {
public:
    Writer(Ex f, const std::string& x, IntegralSteps& out) : f_(f), x_(x), out_(out) {}

    void write(const WayPtr& w) {
        Ex e = symbol("J'0");
        pending_.push_back({"J'0", f_, x_, w});
        std::vector<std::pair<std::string, Ex>> letters;     // of the substitutions that are not undone, from the outside to the inside
        while (!pending_.empty() && out_.lines.size() < 60) {
            // All of the ones that the table does are only one line
            std::vector<std::string> rules, helps;
            for (size_t i = 0; i < pending_.size();) {
                const Piece p = pending_[i];
                if (!p.way || !p.way->open.empty() || p.way->lines.size() > 1) { i++; continue; }
                e = substitute(e, symbol(p.name), p.way->lines[0].e);
                const std::string& r = p.way->lines[0].rule;
                if (std::find(rules.begin(), rules.end(), r) == rules.end()) { rules.push_back(r); helps.push_back(p.way->lines[0].help); }
                pending_.erase(pending_.begin() + i);
            }
            if (!rules.empty()) {
                std::string all, help;
                for (size_t i = 0; i < rules.size(); i++) { all += (i ? ". " : "") + rules[i]; if (help.find(helps[i]) == std::string::npos) help += (help.empty() ? "" : "\n") + helps[i]; }
                line(all, help, e, letters);
                back(e, letters);
                continue;
            }
            const Piece p = pending_[0];
            pending_.erase(pending_.begin());
            const Way& way = *p.way;
            if (!way.letter.empty()) letters.push_back({way.letter, way.means});
            std::vector<Piece> added;
            for (size_t i = 0; i < way.open.size(); i++) added.push_back({"J'" + std::to_string(++count_), way.open[i].f, way.open[i].x, way.open[i].way});
            for (size_t k = 0; k < way.lines.size(); k++) {
                Ex g = way.lines[k].e;
                std::vector<Piece> here;
                for (size_t i = 0; i < added.size(); i++) if (has(g, "I'" + std::to_string(i))) { g = substitute(g, hole(i), symbol(added[i].name)); here.push_back(added[i]); }
                const Ex now = substitute(e, symbol(p.name), g);
                std::vector<Piece> rest = pending_;
                pending_.insert(pending_.begin(), here.begin(), here.end());
                line(way.lines[k].rule, way.lines[k].help, now, letters);
                if (k + 1 < way.lines.size()) pending_ = rest; else e = now;
            }
            back(e, letters);
        }
        out_.answer = e;
    }

private:
    struct Piece { std::string name; Ex f; std::string x; WayPtr way; };
    const Ex f_;
    const std::string x_;
    IntegralSteps& out_;
    std::vector<Piece> pending_;
    int count_ = 0;

    // The substitutions whose integrals are done
    void back(Ex& e, std::vector<std::pair<std::string, Ex>>& letters) {
        std::string all;
        const Ex before = e;
        while (!letters.empty() && std::none_of(pending_.begin(), pending_.end(), [&](const Piece& p) { return p.x == letters.back().first || has(p.f, letters.back().first); })) {
            const auto [u, means] = letters.back();
            letters.pop_back();
            if (!has(e, u)) continue;
            all += (all.empty() ? "" : ", ") + u + " = " + typedText(means);
            e = substitute(e, symbol(u), means);
        }
        if (e != before) line("Go back: " + all, "Put the function in the place of its letter", e, letters);
    }
    void line(const std::string& rule, const std::string& help, Ex e, const std::vector<std::pair<std::string, Ex>>& letters) {
        std::string text = termText(e);
        for (const Piece& p : pending_) if (has(e, p.name)) {
            const std::string mark = termText(symbol(p.name));
            std::string f = termText(p.f);
            const std::string d = "\\,d" + termText(symbol(p.x));
            const bool sum = p.f->form == Form::Sum;
            const std::string all = "\\int " + (sum ? "\\left(" + f + "\\right)" : p.f->is(1) ? "" : f) + d;
            for (size_t i = 0; (i = text.find(mark, i)) != std::string::npos; i += all.size()) text.replace(i, mark.size(), all);
        }
        // Its derivative: the open ones give their function
        const auto undone = [&](Ex a) { for (size_t i = letters.size(); i-- > 0;) a = substitute(a, symbol(letters[i].first), letters[i].second); return a; };
        const auto whole = [&](const std::string& x) { Ex a = symbol(x); return undone(a); };
        List t{differentiate(undone(e), x_)};
        for (const Piece& p : pending_) if (has(e, p.name)) t.push_back(mul({undone(differentiate(e, p.name)), undone(p.f), differentiate(whole(p.x), x_)}));
        out_.lines.push_back({rule, text, toNode(add(t)), help});
    }
};

} // namespace

IntegralSteps stepsOf(Ex f, const std::string& x, int patience) {
    IntegralSteps out;
    std::set<std::string> names;
    collectVariables(toNode(f), names);
    names.insert(x);
    WayPtr w;
    for (const auto& [deepest, most] : {std::pair<int, int>{3, 60}, {6, 200}, {10, 600}}) if (!w && most <= patience) {      // first the short ways
        Teacher teacher;
        teacher.used = names;
        teacher.deepest = deepest; teacher.most = most;
        w = teacher.go(f, x);
    }
    if (w) {
        Writer(f, x, out).write(w);
        // The one of the program can be shorter
        try {
            const Ex other = integralOf(f, x, nullptr, nullptr);
            const Ex mine = shorter(out.answer);
            const Ex best = other && sizeOf(other) < sizeOf(mine) ? other : mine;
            if (sizeOf(best) + 2 < sizeOf(out.answer)) { out.answer = best; out.lines.push_back({"The same, shorter", termText(best), toNode(differentiate(best, x)), "Both have the same slope, so they are equal except for a constant"}); }
        } catch (const AlgebraError&) {} catch (const ExpressionError&) {}
        return out;
    }
    out.known = false;
    try { out.answer = integralOf(f, x, nullptr, nullptr); } catch (const AlgebraError&) {} catch (const ExpressionError&) {}
    if (out.answer) out.lines.push_back({"The program knows this integral, but not with the rules of a first course", termText(out.answer), toNode(differentiate(out.answer, x)), "Its derivative was compared with the function"});
    return out;
}
