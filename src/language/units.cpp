// The table of the units, the dimension of a formula, and with which unit a result is written. See units.h
#include "language/units.h"

#include <algorithm>
#include <cmath>
#include <cstring>

std::string decimals(double x, int digits);            // in answers.cpp

namespace {

using Type = Node::Type;

UnitPowers dim(double m, double kg = 0, double s = 0, double A = 0, double K = 0, double mol = 0, double cd = 0) { UnitPowers d; d.of = {m, kg, s, A, K, mol, cd}; return d; }

struct Known { const char* name; double size; UnitPowers is; const char* latex; const char* words; const char* prefixes; };     // prefixes: the ones that it can have
const double DEGREE = 0.017453292519943295;
const UnitPowers LENGTH = dim(1), MASS = dim(0, 1), TIME = dim(0, 0, 1), FORCE = dim(1, 1, -2), PRESSURE = dim(-1, 1, -2), ENERGY = dim(2, 1, -2), POWER = dim(2, 1, -3), CHARGE = dim(0, 0, 1, 1), VOLT = dim(2, 1, -3, -1),
    OHM = dim(2, 1, -3, -2), FARAD = dim(-2, -1, 4, 2), WEBER = dim(2, 1, -2, -1), TESLA = dim(0, 1, -2, -1), HENRY = dim(2, 1, -2, -2), HERTZ = dim(0, 0, -1), VOLUME = dim(3), SPEED = dim(1, 0, -1);
const char* const ALL = "TGMkmunp";

// The sizes are the exact definitions, when there is one. Others: NIST Special Publication 811, 2008, appendix B
const std::vector<Known>& table() {
    static const std::vector<Known> t = {
        {"m", 1, LENGTH, "m", "metre", "Mkcdmunp"}, {"g", 1e-3, MASS, "g", "gram", "kmunp"}, {"s", 1, TIME, "s", "second", "munp"}, {"A", 1, dim(0, 0, 0, 1), "A", "ampere", "kmunp"},
        {"K", 1, dim(0, 0, 0, 0, 1), "K", "kelvin", "m"}, {"mol", 1, dim(0, 0, 0, 0, 0, 1), "mol", "mole", "km"}, {"cd", 1, dim(0, 0, 0, 0, 0, 0, 1), "cd", "candela", ""},
        {"N", 1, FORCE, "N", "newton", "Mkmun"}, {"Pa", 1, PRESSURE, "Pa", "pascal", "GMkhm"}, {"J", 1, ENERGY, "J", "joule", "TGMkmun"}, {"W", 1, POWER, "W", "watt", "TGMkmunp"},
        {"C", 1, CHARGE, "C", "coulomb", "kmunp"}, {"V", 1, VOLT, "V", "volt", "MkmunG"}, {"ohm", 1, OHM, "\\Omega", "ohm", "GMkmu"}, {"Omega", 1, OHM, "\\Omega", "ohm", "GMkmu"}, {"S", 1, dim(-2, -1, 3, 2), "S", "siemens", "kmun"},
        {"F", 1, FARAD, "F", "farad", "munp"}, {"Wb", 1, WEBER, "Wb", "weber", "mun"}, {"T", 1, TESLA, "T", "tesla", "mun"}, {"H", 1, HENRY, "H", "henry", "munp"}, {"Hz", 1, HERTZ, "Hz", "hertz", "TGMkm"},
        {"VA", 1, POWER, "VA", "volt ampere", "Mk"}, {"lm", 1, dim(0, 0, 0, 0, 0, 0, 1), "lm", "lumen", "k"}, {"lx", 1, dim(-2, 0, 0, 0, 0, 0, 1), "lx", "lux", "k"},
        {"rad", 1, dim(0), "rad", "radian", "m"}, {"deg", DEGREE, dim(0), "deg", "degree", ""}, {"rev", 360 * DEGREE, dim(0), "rev", "revolution", ""}, {"rpm", 6 * DEGREE, HERTZ, "rpm", "revolution per minute", "k"},
        {"degC", 1, dim(0, 0, 0, 0, 1), "{}^{\\circ}C", "degree Celsius", ""}, {"degF", 5.0 / 9, dim(0, 0, 0, 0, 1), "{}^{\\circ}F", "degree Fahrenheit", ""},
        {"min", 60, TIME, "min", "minute", ""}, {"h", 3600, TIME, "h", "hour", ""}, {"hour", 3600, TIME, "h", "hour", ""}, {"day", 86400, TIME, "day", "day", ""}, {"week", 604800, TIME, "week", "week", ""}, {"year", 31557600, TIME, "year", "year of 365.25 days", ""},
        {"L", 1e-3, VOLUME, "L", "litre", "hcdmun"}, {"gal", 3.785411784e-3, VOLUME, "gal", "gallon of the United States", ""},
        {"inch", 0.0254, LENGTH, "in", "inch", ""}, {"in", 0.0254, LENGTH, "in", "inch", ""}, {"ft", 0.3048, LENGTH, "ft", "foot", ""}, {"foot", 0.3048, LENGTH, "ft", "foot", ""}, {"yd", 0.9144, LENGTH, "yd", "yard", ""}, {"mile", 1609.344, LENGTH, "mi", "mile", ""},
        {"mi", 1609.344, LENGTH, "mi", "mile", ""}, {"mil", 2.54e-5, LENGTH, "mil", "thousandth of an inch", ""}, {"nmi", 1852, LENGTH, "nmi", "nautical mile", ""}, {"au", 149597870700.0, LENGTH, "au", "astronomical unit", ""}, {"ly", 9460730472580800.0, LENGTH, "ly", "light year", ""},
        {"acre", 4046.8564224, dim(2), "acre", "acre", ""}, {"ha", 1e4, dim(2), "ha", "hectare", ""},
        {"lb", 0.45359237, MASS, "lb", "pound", ""}, {"oz", 0.028349523125, MASS, "oz", "ounce", ""}, {"tonne", 1000, MASS, "t", "tonne", ""}, {"Da", 1.66053906892e-27, MASS, "Da", "dalton", "k"},
        {"lbf", 4.4482216152605, FORCE, "lbf", "pound of force", ""}, {"kgf", 9.80665, FORCE, "kgf", "kilogram of force", ""}, {"dyn", 1e-5, FORCE, "dyn", "dyne", ""},
        {"bar", 1e5, PRESSURE, "bar", "bar", "m"}, {"atm", 101325, PRESSURE, "atm", "atmosphere", ""}, {"psi", 6894.757293168361, PRESSURE, "psi", "pound of force per square inch", "k"}, {"mmHg", 133.322387415, PRESSURE, "mmHg", "millimetre of mercury", ""}, {"torr", 101325.0 / 760, PRESSURE, "torr", "torr", "m"},
        {"eV", 1.602176634e-19, ENERGY, "eV", "electronvolt", "TGMkm"}, {"cal", 4.184, ENERGY, "cal", "calorie", "k"}, {"Wh", 3600, ENERGY, "Wh", "watt hour", "TGMkm"}, {"Btu", 1055.05585262, ENERGY, "Btu", "British thermal unit", ""}, {"erg", 1e-7, ENERGY, "erg", "erg", ""},
        {"hp", 745.6998715822702, POWER, "hp", "horsepower", ""}, {"Ah", 3600, CHARGE, "Ah", "ampere hour", "km"},
        {"gauss", 1e-4, TESLA, "G", "gauss", "km"}, {"Oe", 79.57747154594767, dim(-1, 0, 0, 1), "Oe", "oersted", "k"}, {"mph", 0.44704, SPEED, "mph", "mile per hour", ""}, {"kph", 1 / 3.6, SPEED, "km/h", "kilometre per hour", ""}, {"knot", 1852.0 / 3600, SPEED, "knot", "knot", ""},
        {"metre", 1, LENGTH, "m", "metre", ""}, {"meter", 1, LENGTH, "m", "metre", ""}, {"gram", 1e-3, MASS, "g", "gram", ""}, {"second", 1, TIME, "s", "second", ""}, {"volt", 1, VOLT, "V", "volt", ""}, {"ampere", 1, dim(0, 0, 0, 1), "A", "ampere", ""},
        {"newton", 1, FORCE, "N", "newton", ""}, {"watt", 1, POWER, "W", "watt", ""}, {"joule", 1, ENERGY, "J", "joule", ""}, {"tesla", 1, TESLA, "T", "tesla", ""}, {"farad", 1, FARAD, "F", "farad", ""}, {"henry", 1, HENRY, "H", "henry", ""}, {"kelvin", 1, dim(0, 0, 0, 0, 1), "K", "kelvin", ""},
    };
    return t;
}
struct Prefix { char letter; double size; const char* latex; const char* words; };
const Prefix PREFIXES[] = {{'T', 1e12, "T", "tera"}, {'G', 1e9, "G", "giga"}, {'M', 1e6, "M", "mega"}, {'k', 1e3, "k", "kilo"}, {'h', 1e2, "h", "hecto"}, {'d', 0.1, "d", "deci"}, {'c', 0.01, "c", "centi"}, {'m', 1e-3, "m", "milli"},
                           {'u', 1e-6, "\\mu ", "micro"}, {'n', 1e-9, "n", "nano"}, {'p', 1e-12, "p", "pico"}};

const std::map<std::string, Unit>& all() {
    static const std::map<std::string, Unit> m = [] {
        std::map<std::string, Unit> r;
        const auto text = [](const std::string& prefix, const std::string& latex) {
            const auto upright = [](const std::string& s) { return s.empty() ? s : s[0] == '\\' ? s : "\\mathrm{" + s + "}"; };
            if (latex.compare(0, 3, "{}^") == 0) return "\\mathrm{deg" + latex.substr(latex.size() - 1) + "}";
            if (latex == "km/h") return std::string("\\frac{\\mathrm{km}}{\\mathrm{h}}");
            return prefix.empty() || (prefix[0] != '\\' && latex[0] != '\\') ? upright(prefix + latex) : upright(prefix) + upright(latex);
        };
        for (const Known& k : table()) {
            r[k.name] = {k.size, k.is, 0, text("", k.latex), k.words};
            for (const char* c = k.prefixes; *c; c++) for (const Prefix& p : PREFIXES) if (p.letter == *c) {
                const std::string name = p.letter + std::string(k.name);
                if (!r.count(name)) r[name] = {p.size * k.size, k.is, 0, text(p.latex, k.latex), std::string(p.words) + k.words};
            }
        }
        r["degC"].zero = 273.15; r["degF"].zero = 459.67 * 5 / 9;
        return r;
    }();
    return m;
}
bool letter(char c) { return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z'); }
bool plainUnit(const NodePtr& n, const char* name) { return n->type == Type::Variable && n->name == std::string("\"") + name; }
bool scale(const NodePtr& n) { return isUnit(n) && unitNamed(n->name.substr(1))->zero != 0; }

struct Quantity { const char* what; UnitPowers is; };
const std::vector<Quantity>& quantities() {
    static const std::vector<Quantity> q = {{"length", LENGTH}, {"mass", MASS}, {"time", TIME}, {"current", dim(0, 0, 0, 1)}, {"temperature", dim(0, 0, 0, 0, 1)}, {"amount of substance", dim(0, 0, 0, 0, 0, 1)}, {"force", FORCE}, {"pressure", PRESSURE},
        {"energy", ENERGY}, {"power", POWER}, {"charge", CHARGE}, {"voltage", VOLT}, {"resistance", OHM}, {"capacitance", FARAD}, {"magnetic flux", WEBER}, {"magnetic field", TESLA}, {"inductance", HENRY}, {"frequency", HERTZ}, {"volume", VOLUME},
        {"area", dim(2)}, {"speed", SPEED}, {"acceleration", dim(1, 0, -2)}, {"density", dim(-3, 1)}, {"electric field", dim(1, 1, -3, -1)}, {"conductance", dim(-2, -1, 3, 2)}, {"stiffness", dim(0, 1, -2)}, {"momentum", dim(1, 1, -1)}, {"moment of inertia", dim(2, 1)}, {"viscosity", dim(-1, 1, -1)}};
    return q;
}

// The text of m^2 kg/s^3
std::string powers(const std::vector<std::pair<std::string, double>>& units, bool plain) {
    std::string up, down;
    const auto one = [&](const std::string& u, double p) {
        std::string s = u;
        if (p != 1) s += plain ? "^" + decimals(p, 6) : "^{" + decimals(p, 6) + "}";
        return s;
    };
    int below = 0;
    for (const auto& [u, p] : units) { std::string& to = p > 0 ? up : down; if (p == 0) continue; below += p < 0; to += (to.empty() ? "" : plain ? " " : "\\ ") + one(u, std::fabs(p)); }
    if (down.empty()) return up;
    if (up.empty()) up = "1";
    return plain ? up + "/" + (below > 1 ? "(" + down + ")" : down) : "\\frac{" + up + "}{" + down + "}";
}
// A product of units with a name. Its latex and words
bool named(const UnitPowers& d, std::vector<std::pair<std::string, double>>& units) {
    static const std::vector<std::pair<const char*, UnitPowers>> main = {{"m", LENGTH}, {"kg", MASS}, {"s", TIME}, {"A", dim(0, 0, 0, 1)}, {"K", dim(0, 0, 0, 0, 1)}, {"mol", dim(0, 0, 0, 0, 0, 1)}, {"cd", dim(0, 0, 0, 0, 0, 0, 1)}, {"N", FORCE}, {"Pa", PRESSURE}, {"J", ENERGY}, {"W", POWER},
        {"C", CHARGE}, {"V", VOLT}, {"ohm", OHM}, {"F", FARAD}, {"Wb", WEBER}, {"T", TESLA}, {"H", HENRY}, {"S", dim(-2, -1, 3, 2)}};
    const auto whole = [](double p) { return std::fabs(p - std::round(p)) < 1e-9 && std::fabs(p) < 5; };
    // Only one, with a power
    for (const auto& [u, is] : main) for (const double p : {1.0, 2.0, 3.0, 4.0, -1.0, -2.0, -3.0, 0.5}) if (UnitPowers().times(is, p).same(d) && (p == 1 || std::strlen(u) == 1)) {
        if (p < 0 && !std::strchr("msK", *u)) continue;
        units = {{u, p}};
        return true;
    }
    // Speeds, accelerations and densities with the simple ones
    int simple = 0; bool good = true;
    for (size_t i = 0; i < 7; i++) if (std::fabs(d.of[i]) > 1e-9) { simple++; good = good && whole(d.of[i]); }
    if (simple == 2 && good && std::none_of(main.begin() + 7, main.end(), [&](const auto& m) { return m.second.same(d); }) && !(d.of[1] == 1 && d.of[2] == -2) && !(d.of[1] == 1 && d.of[2] == -3)) return false;
    // N/m, V/m, J/K, Pa s, W/m^2
    for (const auto& [u, is] : main) if (is.of[1] != 0 && is.of[2] != 0) for (const auto& [v, other] : {main[0], main[2], main[4], main[3], main[1]}) for (const double p : {-1.0, 1.0, -2.0, 2.0, -3.0})
        if (is.times(other, p).same(d)) { units = {{u, 1.0}, {v, p}}; return true; }
    for (const auto& [u, is] : main) if (is.of[1] != 0 && is.of[2] != 0) for (size_t a = 0; a < 5; a++) for (size_t b = 0; b < 5; b++) for (const double p : {-1.0, -2.0}) if (a != b && is.times(main[a].second, p).times(main[b].second, -1).same(d)) {
        units = {{u, 1.0}, {main[a].first, p}, {main[b].first, -1.0}};
        return true;
    }
    return false;
}
std::vector<std::pair<std::string, double>> unitsFor(const UnitPowers& d) {
    std::vector<std::pair<std::string, double>> units;
    if (named(d, units)) return units;
    const char* const base[] = {"m", "kg", "s", "A", "K", "mol", "cd"};
    for (const size_t i : {1, 0, 2, 3, 4, 5, 6}) if (std::fabs(d.of[i]) > 1e-9) units.push_back({base[i], d.of[i]});
    return units;
}
UnitText with(double value, const std::string& latex, const std::string& words) { return {decimals(value, 10) + (latex.empty() ? "" : "\\ " + latex), words}; }
std::vector<std::pair<std::string, double>> latexOfUnits(std::vector<std::pair<std::string, double>> u) { for (auto& [name, p] : u) name = unitNamed(name)->latex; return u; }

} // namespace

const Unit* unitNamed(const std::string& name) { const auto it = all().find(name); return it == all().end() ? nullptr : &it->second; }

// ------------------------------------------------------------------ Dimensions

bool UnitPowers::none() const { return std::all_of(of.begin(), of.end(), [](double p) { return std::fabs(p) < 1e-9; }); }
bool UnitPowers::same(const UnitPowers& o) const { for (size_t i = 0; i < 7; i++) if (std::fabs(of[i] - o.of[i]) > 1e-9) return false; return true; }
UnitPowers UnitPowers::times(const UnitPowers& o, double power) const { UnitPowers d; for (size_t i = 0; i < 7; i++) d.of[i] = of[i] + power * o.of[i]; return d; }
std::string UnitPowers::what() const { for (const Quantity& q : quantities()) if (q.is.same(*this)) return q.what; return ""; }
std::string UnitPowers::name() const {
    if (none()) return "a number without units";
    const std::string w = what();
    if (!w.empty()) return (std::strchr("aeio", w[0]) ? "an " : "a ") + w;
    return "a quantity in " + powers(unitsFor(*this), true);
}

// ------------------------------------------------------------------ Text

std::vector<std::string> unitsAt(const std::string& s, size_t i, size_t& next) {
    std::vector<std::string> out;
    if (i >= s.size() || !letter(s[i]) || (i && (letter(s[i - 1]) || s[i - 1] == '_'))) return out;
    size_t p = i;
    while (p < s.size() && letter(s[p])) {
        size_t end = p;
        while (end < s.size() && letter(s[end])) end++;
        std::string best;
        size_t after = p;
        for (size_t n = 1; n <= end - p; n++) if (unitNamed(s.substr(p, n))) { best = s.substr(p, n); after = p + n; }
        // k Omega and mu F are written with a space
        const std::string run = s.substr(p, end - p);
        size_t space = end;
        while (space < s.size() && s[space] == ' ') space++;
        if (run == "mu" || (run.size() == 1 && std::strchr("GMkmu", run[0]) && s.compare(space, 5, "Omega") == 0)) {
            size_t stop = space;
            while (stop < s.size() && letter(s[stop])) stop++;
            const std::string word = (run == "mu" ? "u" : run) + s.substr(space, stop - space);
            if (space < stop && unitNamed(word)) { best = word; after = stop; }
        }
        if (best.empty()) return {};
        out.push_back(best);
        p = after;
        if (after > end) break;
    }
    if (p < s.size() && s[p] == '_') return {};        // m_1 is a letter
    if (size_t q = s.find_first_not_of(' ', p); q != std::string::npos && s[q] == '(' && out.size() == 1 && (out[0] == "min" || out[0] == "deg")) return {};      // min(a, b)
    next = p;
    return out;
}
bool isUnit(const NodePtr& n) { return n && n->type == Type::Variable && !n->name.empty() && n->name[0] == '"'; }
bool hasUnits(const NodePtr& n) { return n && (isUnit(n) || std::any_of(n->args.begin(), n->args.end(), hasUnits)); }

NodePtr withoutUnits(const NodePtr& n) {
    const auto number = [](double v) { return makeNode(Type::Number, "", {}, 0, v); };
    return rewrite(n, [&](const NodePtr& a) -> NodePtr {
        // 20 degC is a place in the scale, and also -5 degC
        const bool less = a->type == Type::Negate;
        const NodePtr& b = less ? a->args[0] : a;
        if (b->type == Type::Binary && b->op == '*' && scale(b->args[1])) {
            const bool minus = b->args[0]->type == Type::Negate;
            const NodePtr& c = minus ? b->args[0]->args[0] : b->args[0];
            const Unit& u = *unitNamed(b->args[1]->name.substr(1));
            if (c->type == Type::Number) return number((less != minus ? -1 : 1) * c->value * u.size + u.zero);
        }
        return isUnit(a) ? number(unitNamed(a->name.substr(1))->size) : nullptr;
    });
}

// ------------------------------------------------------------------ The dimension of an expression

namespace {
class Follower {
public:
    Follower(const Functions& functions, const Values& values) : functions_(functions), values_(values) {}

    UnitPowers of(const NodePtr& n, const std::map<std::string, UnitPowers>& known) {
        const auto arg = [&](size_t i) { return of(n->args[i], known); };
        const auto equal = [&](const UnitPowers& a, const UnitPowers& b, const char* what) {
            if (a.any) return b;
            if (!b.any && !a.same(b)) throw ExpressionError(sentence(a, b, what));
            return a;
        };
        switch (n->type) {
        case Type::Number: { UnitPowers d; d.any = n->value == 0 || std::isnan(n->value) || std::isinf(n->value); return d; }
        case Type::Imaginary: return {};
        case Type::Variable: {
            if (isUnit(n)) return unitNamed(n->name.substr(1))->is;
            const auto it = known.find(n->name);
            return it == known.end() ? UnitPowers() : it->second;
        }
        case Type::Negate: return arg(0);
        case Type::Compare: { equal(arg(0), arg(1), "compared"); return {}; }
        case Type::Binary: {
            const UnitPowers a = arg(0), b = arg(1);
            switch (n->op) {
            case '+': return equal(a, b, "added");
            case '-': return equal(a, b, "subtracted");
            case '*': { UnitPowers d = a.times(b); d.any = a.any || b.any; return d; }
            case '/': { UnitPowers d = a.times(b, -1); d.any = a.any; return d; }
            default: {
                if (!b.none()) throw ExpressionError("An exponent must be a number without units, and this one is " + b.name());
                if (a.none()) return a;
                double p = NAN;
                try { p = compute(withoutUnits(n->args[1]), values_, functions_).re; } catch (const ExpressionError&) {}
                if (!std::isfinite(p)) throw ExpressionError("The exponent of " + a.name() + " must have a value");
                return UnitPowers().times(a, p);
            }
            }
        }
        case Type::Choose: { arg(0); const UnitPowers a = arg(1); return n->args.size() > 2 && n->args[2] ? equal(a, arg(2), "in the same place") : a; }
        case Type::UserCall: {
            const auto f = functions_.find(n->name);
            if (f == functions_.end() || !f->second.body || ++depth_ > 60) throw ExpressionError("The units of " + n->name + " cannot be followed");
            std::map<std::string, UnitPowers> inside = known;
            for (size_t i = 0; i < f->second.params.size() && i < n->args.size(); i++) inside[f->second.params[i]] = arg(i);
            const UnitPowers d = of(f->second.body, inside);
            depth_--;
            return d;
        }
        case Type::Loop: {
            std::map<std::string, UnitPowers> inside = known;
            if (n->op == 'S' && n->args.size() >= 3) {
                const UnitPowers x = equal(arg(0), arg(1), "the ends of the same integral");
                inside[n->name] = x;
                return of(n->args[2], inside).times(x);
            }
            inside[n->name] = {};
            const UnitPowers d = of(n->args.back(), inside);
            if (n->op == '+' || n->op == 'L' || d.none()) return d;
            throw ExpressionError("The units of this product cannot be followed");
        }
        case Type::Call: {
            const std::string& f = n->name;
            const auto among = [&](std::initializer_list<const char*> names) { return std::any_of(names.begin(), names.end(), [&](const char* m) { return f == m; }); };
            if (f == "sqrt") return UnitPowers().times(arg(0), 0.5);
            if (f == "cbrt") return UnitPowers().times(arg(0), 1.0 / 3);
            if (among({"abs", "re", "im", "conj"})) return arg(0);
            if (among({"min", "max", "mod"})) { UnitPowers d = arg(0); for (size_t i = 1; i < n->args.size(); i++) d = equal(d, arg(i), "compared"); return d; }
            if (among({"sign", "step", "arg"})) { arg(0); return {}; }
            if (among({"atan", "arctan"}) && n->args.size() == 2) { equal(arg(0), arg(1), "the sides of an angle"); return {}; }
            for (size_t i = 0; i < n->args.size(); i++) if (const UnitPowers d = arg(i); !d.none()) throw ExpressionError(f + " needs " + (among({"sin", "cos", "tan", "sec", "csc", "cot"}) ? "an angle" : "a number without units") + ", and this is " + d.name());
            return {};
        }
        default: throw ExpressionError("The units of this cannot be followed. They work with numbers, functions, sums and integrals");
        }
    }

private:
    const Functions& functions_;
    const Values& values_;
    int depth_ = 0;

    static std::string sentence(const UnitPowers& a, const UnitPowers& b, const std::string& what) {
        std::string s = a.name() + " and " + b.name() + " cannot be " + what;
        s[0] = (char)std::toupper(s[0]);
        return s;
    }
};
} // namespace

UnitPowers dimensionOf(const NodePtr& n, const std::map<std::string, UnitPowers>& known, const Functions& functions, const Values& values) { return Follower(functions, values).of(n, known); }

// ------------------------------------------------------------------ How it is written

NodePtr unitOf(const NodePtr& n) {
    switch (n->type) {
    case Type::Variable: return isUnit(n) ? n : nullptr;
    case Type::Negate: return unitOf(n->args[0]);
    case Type::Binary: {
        if (n->op == '+' || n->op == '-') return unitOf(n->args[0]);
        const auto plain = [](const NodePtr& a) { return !hasUnits(a) && [&] { std::set<std::string> names; collectVariables(a, names); return names.empty(); }(); };
        const NodePtr& a = n->args[0];
        const NodePtr& b = n->args[1];
        if (n->op == '^') return isUnit(a) && b->type == Type::Number ? n : nullptr;
        if (plain(b)) return unitOf(a);
        const NodePtr v = unitOf(b);
        if (!v) return nullptr;
        if (plain(a)) return n->op == '*' ? v : makeNode(Type::Binary, "", {makeNode(Type::Number, "", {}, 0, 1), v}, '/');
        const NodePtr u = unitOf(a);
        return u ? makeNode(Type::Binary, "", {u, v}, n->op) : nullptr;
    }
    default: return nullptr;
    }
}

namespace {
void collect(const NodePtr& n, double power, std::vector<std::pair<std::string, double>>& out) {
    if (isUnit(n)) {
        for (auto& [name, p] : out) if (name == n->name.substr(1)) { p += power; return; }
        out.push_back({n->name.substr(1), power});
    } else if (n->type == Type::Binary && n->op == '^') collect(n->args[0], power * n->args[1]->value, out);
    else if (n->type == Type::Binary) { collect(n->args[0], power, out); collect(n->args[1], n->op == '/' ? -power : power, out); }
}
} // namespace

UnitText written(double value, const NodePtr& unit) {
    std::vector<std::pair<std::string, double>> u;
    collect(unit, 1, u);
    double size = 1, zero = 0;
    std::string words;
    for (const auto& [name, p] : u) { const Unit& one = *unitNamed(name); size *= std::pow(one.size, p); if (u.size() == 1 && p == 1) { zero = one.zero; words = one.words; } }
    return with((value - zero) / size, powers(latexOfUnits(u), false), words);
}
UnitText writtenPlain(double value, const UnitPowers& is) {
    const auto u = unitsFor(is);
    return with(value, powers(latexOfUnits(u), false), u.size() == 1 && u[0].second == 1 ? unitNamed(u[0].first)->words : "");
}
UnitText written(double value, const UnitPowers& is) {
    const auto u = unitsFor(is);
    if (u.size() != 1 || u[0].second != 1 || value == 0 || !std::isfinite(value)) return writtenPlain(value, is);
    std::string name = u[0].first;
    if (name == "kg") { if (std::fabs(value) >= 1) return writtenPlain(value, is); name = "g"; }
    std::string best = name;
    for (const char* p : {"p", "n", "u", "m", "", "k", "M", "G", "T"}) if (const Unit* one = unitNamed(p + name)) { if (best == name || std::fabs(value) / one->size >= 1 - 1e-12) if (std::fabs(value) / one->size >= 1 - 1e-12 || *p == 'p') best = p + name; }
    const Unit& one = *unitNamed(best);
    return with(value / one.size, one.latex, one.words);
}
