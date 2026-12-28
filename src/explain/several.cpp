// With several letters: gradients, divergence, curl, extremes, and integrals over curves and surfaces
#include "algebra/vectors.h"
#include "explain/parts.h"
#include "numeric/optimize.h"

#include <algorithm>

namespace byhand {

static std::string partial(const std::string& f, const std::string& x) { return "\\frac{\\partial " + f + "}{\\partial " + letter(x) + "}"; }
static std::string columnOf(const std::vector<Ex>& v) { std::string t = "\\begin{bmatrix}"; for (size_t i = 0; i < v.size(); i++) t += (i ? "\\\\" : "") + termText(v[i]); return t + "\\end{bmatrix}"; }

void fieldSteps(Worked& out, const Question& q, const Context& c) {
    const std::vector<std::string>& x = q.names;
    Values values = c.values;
    for (const std::string& n : x) values.erase(n);
    const Context here{c.functions, values};
    std::vector<Ex> f;
    for (const NodePtr& n : q.grids[0].cells) f.push_back(withValues(read(n, here), values, x));
    const size_t n = x.size();
    if (f.empty() || f.size() > 3 || n > 3) return;
    static const char* const names[] = {"P", "Q", "R"};
    const bool curved = !q.text.empty(), field = f.size() > 1;
    const std::string title = q.what == "grad" ? "The gradient" : q.what == "div" ? "The divergence" : q.what == "curl" ? "The curl" : q.what == "laplacian" ? "The laplacian" : q.what == "jacobian" ? "The jacobian" : "The hessian";
    Writer w(out, "gradient", title);
    std::string list;
    for (size_t i = 0; i < f.size(); i++) list += (i ? ",\\ \\ " : "") + std::string(field ? names[i] : "f") + "=" + termText(f[i]);
    w.say(field ? "The parts of the field." : "The function.", {list});
    const auto name = [&](size_t i) { return std::string(field ? names[i] : "f"); };
    const auto d = [&](size_t i, size_t k) { return shortest(differentiate(f[i], x[k])); };
    if (curved) {
        std::vector<std::string> lines;
        for (size_t i = 0; i < f.size(); i++) for (size_t k = 0; k < n; k++) lines.push_back(partial(name(i), x[k]) + "=" + termText(d(i, k)));
        w.say("These coordinates are not straight: a small change of one letter is not a distance. So each derivative is divided by the size of that letter, which is 1 for a radius, r for an angle, and r times the sine of the other angle for the one around the axis.", lines);
        w.say("The program puts these sizes in the formula, and the answer is in the directions of the coordinates.");
        return;
    }
    if (q.what == "grad" && !field) {
        std::vector<std::string> lines;
        std::vector<Ex> g;
        for (size_t k = 0; k < n; k++) { g.push_back(d(0, k)); lines.push_back(partial("f", x[k]) + "=" + termText(g.back())); }
        w.say("One derivative for each letter. In each one the other letters are only numbers.", lines);
        w.say("Together they are the gradient. It points to where the function grows most.", {"\\nabla f=" + columnOf(g)});
    } else if (q.what == "jacobian" || q.what == "grad") {
        std::string t = "\\begin{bmatrix}";
        for (size_t i = 0; i < f.size(); i++) for (size_t k = 0; k < n; k++) t += (k ? "&" : i ? "\\\\" : "") + termText(d(i, k));
        w.say("One row for each part, and one column for each letter.", {"J=" + t + "\\end{bmatrix}"});
    } else if (q.what == "hessian") {
        std::vector<std::string> lines;
        for (size_t k = 0; k < n; k++) lines.push_back(partial("f", x[k]) + "=" + termText(d(0, k)));
        w.say("First the derivatives of order one.", lines);
        std::string t = "\\begin{bmatrix}";
        for (size_t i = 0; i < n; i++) for (size_t k = 0; k < n; k++) t += (k ? "&" : i ? "\\\\" : "") + termText(shortest(differentiate(d(0, i), x[k])));
        w.say("Then each of them with each letter. The order does not matter, so the matrix is symmetric.", {"H=" + t + "\\end{bmatrix}"});
    } else if (q.what == "div") {
        std::vector<std::string> lines;
        std::string sum;
        Ex s = num(0);
        for (size_t k = 0; k < std::min(n, f.size()); k++) { const Ex e = d(k, k); s = plus(s, e); lines.push_back(partial(name(k), x[k]) + "=" + termText(e)); sum += (k ? "+" : "") + inside(e); }
        w.say("How much each part grows in its own direction.", lines);
        s = shortest(s);
        w.say("Add them." + std::string(s->is(0) ? " It is 0: what comes into any region goes out of it." : ""), {"\\nabla \\cdot F=" + equal(sum, termText(s))});
    } else if (q.what == "curl") {
        const auto e = [&](size_t i, size_t k) { return i < f.size() && k < n ? d(i, k) : num(0); };
        if (f.size() == 2 && n == 2) {
            const Ex a = e(1, 0), b = e(0, 1), r = shortest(minus(a, b));
            w.say("How much each part changes in the direction of the other one.", {partial("Q", x[0]) + "=" + termText(a) + ",\\ \\ " + partial("P", x[1]) + "=" + termText(b)});
            w.say("Their difference is how much the field turns." + std::string(r->is(0) ? " It is 0, so the field is the gradient of some function." : ""), {termText(a) + "-" + inside(b) + "=" + termText(r)});
        } else {
            std::vector<Ex> r;
            std::vector<std::string> lines;
            for (size_t i = 0; i < 3; i++) {
                const size_t j = (i + 1) % 3, k = (i + 2) % 3;
                const Ex a = e(k, j), b = e(j, k);
                r.push_back(shortest(minus(a, b)));
                lines.push_back(std::string(1, "xyz"[i]) + ":\\ \\ " + partial(names[k], j < n ? x[j] : "z") + "-" + partial(names[j], k < n ? x[k] : "z") + "=" + termText(a) + "-" + inside(b) + "=" + termText(r.back()));
            }
            w.say("Each part compares the other two, with their directions crossed.", lines);
            w.say(std::all_of(r.begin(), r.end(), [](Ex v) { return v->is(0); }) ? "It is 0 everywhere, so the field is the gradient of some function." : "Together.", {"\\nabla \\times F=" + columnOf(r)});
        }
    } else if (q.what == "laplacian") {
        std::vector<Ex> r;
        for (size_t i = 0; i < f.size(); i++) {
            std::vector<std::string> lines;
            Ex s = num(0);
            for (size_t k = 0; k < n; k++) { const Ex e = shortest(differentiate(d(i, k), x[k])); s = plus(s, e); lines.push_back("\\frac{\\partial ^{2}" + name(i) + "}{\\partial " + letter(x[k]) + "^{2}}=" + termText(e)); }
            w.say("Two times the derivative with each letter.", lines);
            r.push_back(shortest(s));
        }
        w.say("Add them." + std::string(!field && r[0]->is(0) ? " It is 0: at each point the function is the mean of what is around it." : ""), {"\\nabla ^{2}" + std::string(field ? "F=" : "f=") + (field ? columnOf(r) : termText(r[0]))});
    }
}

void extremeSteps(Worked& out, const Question& q, const Context& c) {
    std::set<std::string> used;
    for (const NodePtr& n : q.nodes) collectVariables(n, used, &c.functions);
    std::vector<std::string> x;
    for (const char* n : {"x", "y", "z"}) if (used.count(n)) x.push_back(n);
    if (x.empty() || q.nodes.empty()) return;
    Values values = c.values;
    for (const std::string& n : x) values.erase(n);
    const Context here{c.functions, values};
    std::vector<Ex> e;
    for (const NodePtr& n : q.nodes) e.push_back(withValues(read(n, here), values, x));
    std::vector<Restriction> g;
    for (size_t i = 0; i < q.text.size() && i + 1 < q.nodes.size(); i++) g.push_back({q.nodes[i + 1], q.text[i] != '=', q.text[i] == '<'});
    const Extremes found = findExtremes(q.nodes[0], g, x, values, c.functions);
    const Ex f = e[0];
    const auto placeText = [&](const std::vector<double>& p) { std::string t; for (size_t i = 0; i < x.size(); i++) t += (i ? ",\\ \\ " : "") + letter(x[i]) + "=" + shortest(p[i]); return t; };
    static const char* const types[] = {"maximum", "minimum", "saddle", "it is not known"};
    {
    Writer w(out, "lagrange", g.empty() ? "The extremes, by hand" : "The multipliers of Lagrange, by hand");
    std::vector<std::string> gradient;
    for (const std::string& n : x) gradient.push_back("f_{" + n + "}=" + termText(shortest(differentiate(f, n))));
    if (g.empty()) {
        w.say("At a maximum or a minimum the function is flat, so all its slopes are 0.", {"f=" + termText(f)});
        w.say("The slope with each letter:", gradient);
        std::vector<std::string> zeros;
        for (const std::string& n : x) zeros.push_back(termText(shortest(differentiate(f, n))) + "=0");
        w.say("All of them must be 0 at the same time.", zeros);
        std::vector<std::string> lines;
        for (const Extreme& p : found.points) if (lines.size() < 8) lines.push_back(placeText(p.place));
        if (lines.empty()) { w.say("The program did not find a place where this happens."); return; }
        w.say("The places where that is true:", lines);
        // The second derivatives
        std::vector<std::vector<Ex>> H(x.size(), std::vector<Ex>(x.size()));
        for (size_t i = 0; i < x.size(); i++) for (size_t k = 0; k < x.size(); k++) H[i][k] = shortest(differentiate(differentiate(f, x[i]), x[k]));
        std::vector<std::string> second;
        for (size_t i = 0; i < x.size(); i++) for (size_t k = i; k < x.size(); k++) second.push_back("f_{" + x[i] + " " + x[k] + "}=" + termText(H[i][k]));
        if (x.size() == 1) w.say("The second derivative says if the curve opens up or down there.", second);
        else if (x.size() == 2) { second.push_back("D=f_{x x}f_{y y}-f_{x y}^{2}"); if (x[0] != "x" || x[1] != "y") second.back() = "D=f_{" + x[0] + " " + x[0] + "}f_{" + x[1] + " " + x[1] + "}-f_{" + x[0] + " " + x[1] + "}^{2}"; w.say("The second derivatives say how it bends there.", second); }
        else w.say("The second derivatives say how it bends there. With three letters it is a matrix, and its eigenvalues are the ones that matter: all more than 0 is a minimum, all less than 0 a maximum, and both signs a saddle.", second);
        auto& step = w.say(x.size() == 2 ? "With D more than 0 it is a minimum if the first one is more than 0, and a maximum if it is less. With D less than 0 it is a saddle." : "At each place:");
        std::vector<std::string> head;
        for (const std::string& n : x) head.push_back(letter(n));
        head.push_back("f");
        if (x.size() == 2) head.push_back("D");
        head.push_back("f_{" + x[0] + " " + x[0] + "}");
        head.push_back(words("what it is"));
        step.table.push_back(head);
        for (const Extreme& p : found.points) {
            if (step.table.size() > 10) break;
            const Values at = with(values, x, p.place);
            std::vector<std::string> line;
            for (const double v : p.place) line.push_back(shortest(v));
            line.push_back(shortest(p.value));
            const double a = numberOf(H[0][0], at);
            if (x.size() == 2) { const double D = a * numberOf(H[1][1], at) - std::pow(numberOf(H[0][1], at), 2); line.push_back(shortest(D, 5)); }
            line.push_back(shortest(a, 5));
            line.push_back(words(types[p.type]));
            step.table.push_back(line);
        }
        for (const Extreme& p : found.points) w.part.result.push_back(p.value);
    } else {
        std::vector<std::string> G, all = {"f=" + termText(f)};
        for (size_t i = 0; i < g.size(); i++) {
            const std::string name = g.size() > 1 ? "g_{" + std::to_string(i + 1) + "}" : "g";
            all.push_back(name + "=" + termText(e[i + 1]) + (g[i].inequality ? (g[i].open ? "<0" : "\\le 0") : "=0"));
            for (const std::string& n : x) G.push_back((g.size() > 1 ? "\\frac{\\partial " + name + "}{\\partial " + n + "}" : "g_{" + n + "}") + "=" + termText(shortest(differentiate(e[i + 1], n))));
        }
        w.say("Write each restriction with 0 at one side.", all);
        w.say("The slopes of the function:", gradient);
        w.say(g.size() > 1 ? "The slopes of the restrictions:" : "The slopes of the restriction:", G);
        std::vector<std::string> system;
        for (const std::string& n : x) {
            std::string right;
            for (size_t i = 0; i < g.size(); i++) right += (i ? "+" : "") + std::string(g.size() > 1 ? "\\lambda _{" + std::to_string(i + 1) + "}" : "\\lambda ") + "\\cdot " + inside(shortest(differentiate(e[i + 1], n)));
            system.push_back(termText(shortest(differentiate(f, n))) + "=" + right);
        }
        const bool inequality = std::any_of(g.begin(), g.end(), [](const Restriction& r) { return r.inequality; });
        for (size_t i = 0; i < g.size(); i++) system.push_back(termText(e[i + 1]) + "=0" + (g[i].inequality ? "\\ \\ \\operatorname{or}\\ \\ \\lambda " + std::string(g.size() > 1 ? "_{" + std::to_string(i + 1) + "}" : "") + "=0" : ""));
        w.say(std::string("At an extreme both gradients are in the same line, and the number between them is the multiplier. With the restriction, there are as many equations as letters.") + (inequality ? " An inequality only counts when the point is at its border. Inside of the region its multiplier is 0." : ""), system);
        if (found.points.empty()) { w.say("The program did not find a place where this happens."); return; }
        auto& step = w.say("The answers of this system, with the value of the function at each one.");
        std::vector<std::string> head;
        for (const std::string& n : x) head.push_back(letter(n));
        for (size_t i = 0; i < g.size(); i++) head.push_back("\\lambda " + std::string(g.size() > 1 ? "_{" + std::to_string(i + 1) + "}" : ""));
        head.push_back("f"); head.push_back(words("what it is"));
        step.table.push_back(head);
        const Extreme* example = nullptr;
        for (const Extreme& p : found.points) {
            if (step.table.size() > 10) break;
            std::vector<std::string> line;
            for (const double v : p.place) line.push_back(shortest(v));
            std::vector<std::string> l(g.size(), "0");
            for (const auto& [i, v] : p.multipliers) if (i >= 0 && i < (int)g.size()) l[i] = shortest(v);
            line.insert(line.end(), l.begin(), l.end());
            line.push_back(shortest(p.value));
            line.push_back(words(std::string(p.type == Extreme::Unknown || p.type == Extreme::Saddle || !p.local ? "" : "local ") + types[p.type]));
            step.table.push_back(line);
            w.part.result.push_back(p.value);
            if (!p.singular && !p.multipliers.empty() && (!example || std::fabs(p.place[0]) > std::fabs(example->place[0]))) example = &p;
        }
        if (example) {
            const Values at = with(values, x, example->place);
            std::vector<double> F, S(x.size(), 0.0);
            for (const std::string& n : x) F.push_back(numberOf(differentiate(f, n), at));
            for (const auto& [i, l] : example->multipliers) if (i >= 0 && i < (int)g.size()) for (size_t k = 0; k < x.size(); k++) S[k] += l * numberOf(differentiate(e[i + 1], x[k]), at);
            std::string a, b;
            for (size_t k = 0; k < x.size(); k++) { a += (k ? ",\\ " : "") + shortest(F[k], 5); b += (k ? ",\\ " : "") + shortest(S[k], 5); }
            w.say("A test at one of them: the gradient of the function, and the one of the restriction by its multiplier.", {placeText(example->place), "\\nabla f=(" + a + "),\\ \\ \\lambda \\nabla g=(" + b + ")"});
            w.say("The multiplier also says how much the best value would change if the number of the restriction grew by 1.");
        }
    }
    w.part.note = "The program solves this system with the method of Newton from 420 places at the same time, with exact derivatives. Then it goes a little to each side of every answer to say what it is.";
    }
    // The same with Newton, step by step
    for (const Extreme& p : found.points) {
        if (p.singular) continue;
        std::vector<std::string> unknowns = x;
        std::vector<double> answer = p.place;
        Ex L = f;
        std::vector<Ex> zeros;
        std::vector<Ex> on;
        for (const auto& [i, l] : p.multipliers) if (i >= 0 && i < (int)g.size() && !(g[i].inequality && l == 0)) { const std::string name = g.size() > 1 ? "lambda_" + std::to_string(i + 1) : "lambda"; unknowns.push_back(name); answer.push_back(l); L = minus(L, times(symbol(name), e[i + 1])); on.push_back(e[i + 1]); }
        if (unknowns.size() > 5) break;
        for (const std::string& n : x) zeros.push_back(shortest(differentiate(L, n)));
        zeros.insert(zeros.end(), on.begin(), on.end());
        const size_t before = out.parts.size();
        newtonSystem(out, zeros, unknowns, answer, values);
        if (out.parts.size() > before) { out.parts.back().title = "One of these answers, with Newton-Raphson"; break; }
    }
}

void pathSteps(Worked& out, const Question& q, const Context& c) {
    const bool surface = q.what == "surface";
    Values values = c.values;
    for (const std::string& n : q.names) values.erase(n);
    for (const char* n : {"x", "y", "z"}) values.erase(n);
    const Context here{c.functions, values};
    std::vector<Ex> r, F;
    for (const NodePtr& n : q.grids[0].cells) r.push_back(withValues(read(n, here), values, q.names));
    for (const NodePtr& n : q.grids[1].cells) F.push_back(withValues(read(n, here), values, {"x", "y", "z"}));
    static const char* const xyz[] = {"x", "y", "z"};
    std::vector<Ex> at;
    for (const Ex f : F) { Ex g = f; for (size_t i = 0; i < r.size() && i < 3; i++) g = substitute(g, symbol(xyz[i]), symbol("place" + std::to_string(i))); for (size_t i = 0; i < r.size() && i < 3; i++) g = substitute(g, symbol("place" + std::to_string(i)), r[i]); at.push_back(shortest(g)); }
    const auto dot = [](const std::vector<Ex>& a, const std::vector<Ex>& b) { Ex s = num(0); for (size_t i = 0; i < std::min(a.size(), b.size()); i++) s = plus(s, times(a[i], b[i])); return shortest(s); };
    std::vector<Ex> ends;
    for (const NodePtr& n : q.nodes) ends.push_back(n ? withValues(read(n, here), values, q.names) : num(0));
    Writer w(out, "theorems", surface ? "The integral over the surface, with parameters" : "The integral along the curve, with a parameter");
    std::string R = "r(" + letter(q.names[0]) + (surface ? "," + letter(q.names[1]) : "") + ")=" + columnOf(r);
    w.say(surface ? "Each point of the surface has two numbers." : "Each point of the curve has one number.", {R, "F=" + columnOf(F)});
    if (!surface) {
        std::vector<Ex> d;
        for (const Ex e : r) d.push_back(shortest(differentiate(e, q.names[0])));
        const Ex body = dot(at, d);
        w.say("The field at the points of the curve, and the derivative of the curve, which is its direction.", {"F(r)=" + columnOf(at) + ",\\ \\ r'=" + columnOf(d)});
        w.say("Their product says how much the field helps at each place. Now it is an integral with one letter.", {"\\int _{" + termText(ends[0]) + "}^{" + termText(ends[1]) + "}" + inside(body) + "d" + letter(q.names[0])});
    } else if (r.size() == 3) {
        std::vector<Ex> u, v;
        for (const Ex e : r) { u.push_back(shortest(differentiate(e, q.names[0]))); v.push_back(shortest(differentiate(e, q.names[1]))); }
        std::vector<Ex> n;
        for (int i = 0; i < 3; i++) { const int j = (i + 1) % 3, k = (i + 2) % 3; n.push_back(shortest(minus(times(u[j], v[k]), times(u[k], v[j])))); }
        w.say("The derivatives with each parameter go along the surface. Their cross product goes out of it, and its length is how much area there is.", {"r_{" + letter(q.names[0]) + "}=" + columnOf(u) + ",\\ \\ r_{" + letter(q.names[1]) + "}=" + columnOf(v), "n=r_{" + letter(q.names[0]) + "}\\times r_{" + letter(q.names[1]) + "}=" + columnOf(n)});
        w.say("The field at the points of the surface, and its product with that direction. Now they are two usual integrals.", {"F(r)=" + columnOf(at), "\\int _{" + termText(ends[0]) + "}^{" + termText(ends[1]) + "}\\int _{" + termText(ends[2]) + "}^{" + termText(ends[3]) + "}" + inside(dot(at, n)) + "d" + letter(q.names[1]) + "d" + letter(q.names[0])});
    }
}

} // namespace byhand
