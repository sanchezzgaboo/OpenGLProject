// An expression as LaTeX, in the order of a book: 2 pi a x^2 sqrt(x) e^x sin(x)
#include "algebra/algebra.h"
#include "algebra/facts.h"
#include "algebra/impulses.h"
#include "algebra/limit.h"
#include "algebra/sums.h"
#include "algebra/transforms.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <cstdio>
#include <limits>
#include <numeric>

double degree(Ex e);                                   // in algebra.cpp: it orders the terms of a sum

namespace {

const Rational HALF(1, 2);

// Place of a factor in a product: 2 pi a x sqrt(x) (x + 1) e^x sin(x)
int place(Ex e) {
    const Ex b = e->form == Form::Power ? e->args[0] : e;
    if (e->form == Form::Power && b->isNumber()) return 1;
    if (b->form == Form::Constant && e->form != Form::Power) return 2;
    if (b->form == Form::Unit) return 2;
    if (b->form == Form::Constant && b->name == "pi") return 2;
    if (e->form == Form::Power && e->args[1]->isNumber() && !e->args[1]->number.integer()) return 6;
    if (b->form == Form::Symbol) return degree(b) > 0.5 ? 4 : 3;
    if (b->form == Form::Sum) return 5;
    return e->form == Form::Loop ? 9 : b->form == Form::Constant ? 7 : 8;
}

std::string name(const std::string& s) {
    const size_t mark = s.find('_');
    std::string letter = s.substr(0, mark);
    if (std::find(GREEK_LETTERS.begin(), GREEK_LETTERS.end(), letter) != GREEK_LETTERS.end()) letter = "\\" + letter;
    return mark == std::string::npos ? letter : letter + "_{" + s.substr(mark + 1) + "}";
}
// Joins without making a new command: \pi x and not \pix
void append(std::string& out, const std::string& s, bool product = false) {
    if (s.empty()) return;
    const auto letter = [](char c) { return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z'); };
    size_t i = out.size();
    while (i > 0 && letter(out[i - 1])) i--;
    if (product && !out.empty() && s[0] >= '0' && s[0] <= '9') out += "\\cdot ";
    else if (i > 0 && i < out.size() && out[i - 1] == '\\' && letter(s[0])) out += ' ';
    out += s;
}

std::string write(Ex e);
std::string brackets(const std::string& s) { return "\\left(" + s + "\\right)"; }

std::string writePower(Ex b, Ex p) {
    if (p->isNumber() && p->number.d > 1 && p->number.n > 0) {
        const std::string order = p->number.d == 2 ? "" : "[" + std::to_string(p->number.d) + "]";
        if (p->number.n == 1) return "\\sqrt" + order + "{" + write(b) + "}";
    }
    if (b->form == Form::Call && p->isNumber() && p->number.integer() && p->number.n > 1 && b->args.size() == 1 && b->name != "abs" && b->name != "cbrt" && b->name != "fact") {
        const std::string whole = write(b);
        const size_t open = whole.find("\\left(");
        if (open != std::string::npos) return whole.substr(0, open) + "^{" + write(p) + "}" + whole.substr(open);
    }
    const bool simple = b->form == Form::Symbol || b->form == Form::Constant || b->form == Form::Unit || (b->isNumber() && b->number.integer() && b->number.n >= 0) || b->isCall("abs");
    return (simple ? write(b) : brackets(write(b))) + "^{" + write(p) + "}";
}

std::string writeProduct(std::vector<Ex> factors) {
    if (factors.empty()) return "";
    std::stable_sort(factors.begin(), factors.end(), [](Ex a, Ex b) { return place(a) < place(b); });
    std::string out;
    int64_t inside = 1;                                // sqrt(2) sqrt(3) = sqrt(6)
    for (Ex f : factors) if (f->form == Form::Power && f->args[0]->isNumber() && f->args[0]->number.integer() && f->args[1]->isNumber() && f->args[1]->number == HALF) inside *= f->args[0]->number.n;
    if (inside > 1) out = "\\sqrt{" + std::to_string(inside) + "}";
    for (size_t i = 0; i < factors.size(); i++) {
        const Ex f = factors[i];
        if (f->form == Form::Power && f->args[0]->isNumber() && f->args[0]->number.integer() && f->args[1]->isNumber() && f->args[1]->number == HALF) continue;
        const bool wrap = (f->form == Form::Sum && factors.size() > 1) || (f->form == Form::Loop && i + 1 < factors.size());
        append(out, wrap ? brackets(write(f)) : write(f), true);
    }
    return out;
}

// The value of a root that is not known in another way, or empty when it needs a power of 10
std::string decimal(Rational r) {
    char text[40];
    std::snprintf(text, sizeof text, "%.6g", r.value());
    return std::strchr(text, 'e') ? "" : text;
}

std::string write(Ex e) {
    switch (e->form) {
    case Form::Number:
        if (e->number.integer()) return std::to_string(e->number.n);
        if (e->number.d > 20000) {                     // a root that only has a decimal value
            const std::string text = decimal(e->number);
            if (!text.empty()) return text;
        }
        return (e->number.n < 0 ? "-" : "") + ("\\frac{" + std::to_string(std::abs(e->number.n))) + "}{" + std::to_string(e->number.d) + "}";
    case Form::Constant: return e->name == "e" ? "e" : "\\" + e->name;
    case Form::Unit: return "j";
    case Form::Undefined: return "undefined";
    case Form::Symbol: return name(e->name);
    case Form::Sum: {
        std::vector<Ex> terms;
        double together_ = 1;                          // ln 2 + ln 5 = ln 10
        int logarithms = 0;
        for (Ex t : e->args) {
            Ex rest;
            const Rational c = coefficient(t, &rest);
            if (rest->isCall("ln") && rest->args[0]->isNumber() && c.integer() && c.n > 0) { together_ *= std::pow(rest->args[0]->number.value(), (double)c.n); logarithms++; } else terms.push_back(t);
        }
        if (logarithms < 2 || together_ > 1e9) terms = e->args; else terms.push_back(ln(num(std::llround(together_))));
        if (terms.size() == 1) return write(terms[0]);
        std::stable_sort(terms.begin(), terms.end(), [](Ex a, Ex b) {
            const double x = degree(a), y = degree(b);
            return std::fabs(x - y) > 1e-9 ? x > y : false;
        });
        // 1 - x instead of -x + 1
        if (coefficient(terms[0]).n < 0)
            if (const auto it = std::find_if(terms.begin(), terms.end(), [](Ex t) { return coefficient(t).n > 0; }); it != terms.end()) std::rotate(terms.begin(), it, it + 1);
        std::string out;
        for (Ex t : terms) {
            const bool less = coefficient(t).n < 0;
            if (less || !out.empty()) out += less ? "-" : "+";
            const std::string s = write(less ? negative(t) : t);
            append(out, less && t->form == Form::Product && negative(t)->form == Form::Sum ? brackets(s) : s);
        }
        return out;
    }
    case Form::Power:
        if (e->args[1]->isNumber() && e->args[1]->number.n < 0) return "\\frac{1}{" + writeProduct({power(e, num(-1))}) + "}";
        return writePower(e->args[0], e->args[1]);
    case Form::Product: {
        std::vector<Ex> top, bottom;
        Rational c = 1;
        for (Ex f : e->args) {
            if (f->isNumber()) c = f->number;
            else if (f->form == Form::Power && f->args[1]->isNumber() && f->args[1]->number.n < 0) bottom.push_back(power(f, num(-1)));
            else top.push_back(f);
        }
        // 1/(1 - x^2) instead of -1/(x^2 - 1)
        for (std::vector<Ex>* side : {&bottom, &top}) for (Ex& f : *side)
            if (c.n < 0 && f->form == Form::Sum && std::any_of(f->args.begin(), f->args.end(), [](Ex t) { return coefficient(t).n < 0; })) { f = negative(f); c = -c; }
        if (c.d > 20000) for (Ex& f : top) if (f->form == Form::Sum) {      // 0.5 (1.2 x + 3) as 0.6 x + 1.5
            std::vector<Ex> t;
            for (Ex a : f->args) t.push_back(times(num(c), a));
            f = add(t); c = 1;
            break;
        }
        std::string sign = c.n < 0 ? "-" : "";
        if (c.d > 20000) if (const std::string text = decimal(c); !text.empty()) {
            if (top.empty() && bottom.empty()) return text;
            c = Rational(1);
            append(sign, text[0] == '-' ? text.substr(1) : text);
            if (top.empty() || !bottom.empty()) sign += "\\cdot ";
        }
        const int64_t n = std::abs(c.n);
        if (n != 1) top.insert(top.begin(), num(n));
        if (c.d != 1) bottom.insert(bottom.begin(), num(c.d));
        auto side = [](std::vector<Ex> f) {
            std::string number;
            if (!f.empty() && f[0]->isNumber()) { number = std::to_string(f[0]->number.n); f.erase(f.begin()); if (f.size() == 1 && f[0]->form == Form::Sum) return number + brackets(write(f[0])); }
            append(number, writeProduct(f), true);
            return number.empty() ? std::string("1") : number;
        };
        return bottom.empty() ? sign + side(top) : sign + "\\frac{" + side(top) + "}{" + side(bottom) + "}";
    }
    case Form::Call: {
        if (e->name == "ln") {                         // ln|u/v|
            std::vector<Ex> parts;
            for (Ex f : e->args[0]->form == Form::Product ? e->args[0]->args : std::vector<Ex>{e->args[0]}) {
                const Ex b = f->form == Form::Power ? f->args[0] : f;
                if (b->isCall("abs")) parts.push_back(f == b ? b->args[0] : power(b->args[0], f->args[1])); else if (f->isNumber()) parts.push_back(f); else { parts.clear(); break; }
            }
            if (!parts.empty() && !(parts.size() == 1 && parts[0]->isNumber())) return "\\ln\\left|" + write(mul(parts)) + "\\right|";
        }
        std::string inside;
        for (Ex a : e->args) inside += (inside.empty() ? "" : ",") + write(a);
        if (e->name == "abs") return "\\left|" + inside + "\\right|";
        if (e->name == "cbrt") return "\\sqrt[3]{" + inside + "}";
        if (e->name == "fact") return (e->args[0]->form == Form::Symbol ? inside : brackets(inside)) + "!";
        if (e->name == "dirac") return "\\delta" + brackets(inside);
        if (e->name == "zeta") return "\\zeta" + brackets(inside);
        if (e->name == "lambertw" && e->args.size() == 2 && e->args[0]->isNumber()) return "\\operatorname{lambertw}" + brackets(inside);
        if (e->name == "kronecker") return "\\delta\\begin{bmatrix}" + inside + "\\end{bmatrix}";
        static const std::set<std::string> latex = {"sin", "cos", "tan", "sinh", "cosh", "tanh", "ln", "min", "max", "arg"};
        if (e->name == "asin" || e->name == "acos" || e->name == "atan") return "\\arc" + e->name.substr(1) + brackets(inside);
        return (latex.count(e->name) ? "\\" + e->name : "\\operatorname{" + e->name + "}") + brackets(inside);
    }
    case Form::Loop: {
        const std::string index = name(e->name);
        std::string body = write(e->args[2]);
        if (e->args[2]->form == Form::Sum) body = brackets(body);
        if (std::strchr("bpm", e->op)) return "\\lim_{" + index + "\\to " + write(e->args[0]) + (e->op == 'p' ? "^{+}" : e->op == 'm' ? "^{-}" : "") + "}" + body;
        if (e->op == 'S') { std::string out = "\\int_{" + write(e->args[0]) + "}^{" + write(e->args[1]) + "}" + body; append(out, "d" + index); return out; }
        return (e->op == '+' ? "\\sum_{" : "\\prod_{") + index + "=" + write(e->args[0]) + "}^{" + write(e->args[1]) + "}" + body;
    }
    case Form::Compare: {
        const Ex a = e->args[0], b = e->args[1];
        if (e->op == '&') {                            // 0 < x and x < 5 is 0 < x < 5
            const std::string first = write(a), second = write(b), middle = b->form == Form::Compare ? write(b->args[0]) : "";
            const bool chain = first.size() >= middle.size() && first.compare(first.size() - middle.size(), middle.size(), middle) == 0;
            return chain ? first + second.substr(middle.size()) : first + "," + second;
        }
        return write(a) + (e->op == 'L' ? "\\le " : e->op == 'G' ? "\\ge " : std::string(1, e->op)) + write(b);
    }
    default: {
        const std::string condition = write(e->args[0]);
        if (e->args[2]->form == Form::Undefined) {
            const std::string value = write(e->args[1]);
            return (e->args[1]->form == Form::Sum ? brackets(value) : value) + "\\left\\{" + condition + "\\right\\}";
        }
        std::string out = "\\left\\{" + condition + ":" + write(e->args[1]);
        Ex rest = e->args[2];
        for (; rest->form == Form::Choose; rest = rest->args[2]) out += "," + write(rest->args[0]) + ":" + write(rest->args[1]);
        if (rest->form != Form::Undefined) out += "," + write(rest);
        return out + "\\right\\}";
    }
    }
}

} // namespace

std::string termText(Ex e) { return write(e); }
