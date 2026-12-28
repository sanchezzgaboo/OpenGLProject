// From L or H to the equations of the movement, and its steps that keep the energy. See mechanics.h
#include "physics/equations/mechanics.h"
#include "algebra/algebra.h"
#include "base/background.h"
#include "algebra/symbolic.h"
#include "language/tape.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <sstream>

std::string derivativeName(const std::string& name, const std::string& letters) {
    return letters.empty() ? name : name + (name.find('_') == std::string::npos ? "_" : "") + letters;
}

std::string Mechanics::content(const Values& constants, const Functions& functions) const {
    std::ostringstream out;
    out << (hamiltonian ? "H" : "L") << contentOf(energy, constants, functions);
    for (const std::string& n : q) out << ' ' << n;
    for (const NodePtr& f : force) out << '|' << (f ? contentOf(f, constants, functions) : "0");
    out << '|' << (friction ? contentOf(friction, constants, functions) : "0");
    for (const NodePtr& g : restrictions) out << "|=" << contentOf(g, constants, functions);
    return out.str();
}

// ------------------------------------------------------------------ The equations, with algebra

namespace {
// By rows. P: the momentum of each coordinate. K: what changes it. With H, P is q' and K is p'
struct System {
    std::vector<Ex> P, K, Pq, Pv, Kq, Kv, Pt, g, G, gt, bend;
    Ex energy = nullptr;
};

System systemOf(const Mechanics& m, const Functions& functions) {
    const size_t n = m.q.size(), r = m.restrictions.size();
    const auto read = [&](const NodePtr& node) { return node ? fromNode(node, functions, nullptr) : num(0); };
    System s;
    const Ex e = read(m.energy), d = read(m.friction);
    for (size_t i = 0; i < n; i++) {
        const Ex q = i < m.force.size() ? read(m.force[i]) : num(0);
        s.P.push_back(differentiate(e, m.v[i]));
        s.K.push_back(m.hamiltonian ? minus(q, differentiate(e, m.q[i])) : add({differentiate(e, m.q[i]), q, negative(differentiate(d, m.v[i]))}));
    }
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            s.Pq.push_back(differentiate(s.P[i], m.q[j])); s.Pv.push_back(differentiate(s.P[i], m.v[j]));
            s.Kq.push_back(differentiate(s.K[i], m.q[j])); s.Kv.push_back(differentiate(s.K[i], m.v[j]));
        }
        s.Pt.push_back(differentiate(s.P[i], "t"));
    }
    for (size_t k = 0; k < r; k++) {
        const Ex g = read(m.restrictions[k]);
        s.g.push_back(g);
        std::vector<Ex> speed = {differentiate(g, "t")};
        s.gt.push_back(speed[0]);
        for (size_t j = 0; j < n; j++) { s.G.push_back(differentiate(g, m.q[j])); speed.push_back(times(s.G.back(), symbol(m.v[j]))); }
        const Ex moves = add(speed);
        std::vector<Ex> bend = {differentiate(moves, "t")};
        for (size_t j = 0; j < n; j++) bend.push_back(times(differentiate(moves, m.q[j]), symbol(m.v[j])));
        s.bend.push_back(add(bend));
    }
    if (m.hamiltonian) s.energy = e;
    else {
        std::vector<Ex> all = {negative(e)};
        for (size_t i = 0; i < n; i++) all.push_back(times(symbol(m.v[i]), s.P[i]));
        s.energy = add(all);
    }
    return s;
}

[[noreturn]] void cannot(const AlgebraError& e) { throw ExpressionError(std::string("The equations of this movement cannot be found. ") + e.what()); }

// x_t as x', to read it
struct Marks {
    std::vector<std::pair<std::string, std::string>> all;
    void name(const std::string& q) { for (int k = 4; k > 0; k--) all.push_back({termText(symbol(derivativeName(q, std::string(k, 't')))), termText(symbol(q)) + std::string(k, '\'')}); }
    std::string operator()(std::string text) const {
        for (const auto& [from, to] : all) for (size_t at = 0; (at = text.find(from, at)) != std::string::npos; at += to.size()) text.replace(at, from.size(), to);
        return text;
    }
};
}

MotionLaws lawsOf(const Mechanics& m, const Functions& functions) {
    MotionLaws laws;
    try {
        Algebra algebra;
        const System s = systemOf(m, functions);
        const size_t n = m.q.size(), r = m.restrictions.size();
        Marks marks;
        for (const std::string& q : m.q) marks.name(q);
        const auto text = [&](Ex e) { const std::string t = latexOf(toNode(e), {}); return marks(t.empty() ? termText(e) : t); };
        const auto uses = [&](Ex e) { bool used = has(e, "t"); for (size_t i = 0; i < n; i++) used = used || has(e, m.q[i]) || has(e, m.v[i]); return used; };
        if (m.hamiltonian) for (size_t i = 0; i < n; i++) {
            laws.equations.push_back(termText(symbol(m.q[i])) + "'=" + text(s.P[i]));
            laws.equations.push_back(termText(symbol(m.v[i])) + "'=" + text(s.K[i]));
        } else {
            // What is at the right side when only the accelerations stay at the left one
            std::vector<Ex> rest(n);
            for (size_t i = 0; i < n; i++) {
                std::vector<Ex> all = {s.K[i], negative(s.Pt[i])};
                for (size_t j = 0; j < n; j++) all.push_back(negative(times(s.Pq[i * n + j], symbol(m.v[j]))));
                for (size_t k = 0; k < r; k++) all.push_back(times(symbol(r > 1 ? "lambda_" + std::to_string(k + 1) : "lambda"), s.G[k * n + i]));
                rest[i] = add(all);
            }
            const auto at = [&](size_t i, size_t j) { return s.Pv[i * n + j]; };
            std::vector<Ex> alone(n, nullptr);
            for (size_t i = 0; i < n; i++) {
                bool diagonal = true;
                for (size_t j = 0; j < n; j++) diagonal = diagonal && (i == j || (at(i, j)->is(0) && at(j, i)->is(0)));
                if (diagonal && !at(i, i)->is(0)) alone[i] = over(rest[i], at(i, i));
            }
            if (n == 2 && !alone[0] && !r) {
                const Ex determinant = minus(times(at(0, 0), at(1, 1)), times(at(0, 1), at(1, 0)));
                if (!determinant->is(0)) {
                    alone[0] = over(minus(times(rest[0], at(1, 1)), times(at(0, 1), rest[1])), determinant);
                    alone[1] = over(minus(times(at(0, 0), rest[1]), times(at(1, 0), rest[0])), determinant);
                }
            }
            for (size_t i = 0; i < n; i++) {
                const std::string name = termText(symbol(m.q[i]));
                std::string t = alone[i] ? text(alone[i]) : "";
                if (!t.empty() && t.size() < 170) { laws.equations.push_back(name + "''=" + t); continue; }
                std::vector<Ex> left;
                for (size_t j = 0; j < n; j++) left.push_back(times(at(i, j), symbol(derivativeName(m.q[j], "tt"))));
                laws.equations.push_back(text(add(left)) + "=" + text(rest[i]));
            }
        }
        // A coordinate that is not in L, only its speed, has a momentum that does not change (Noether)
        bool still = !m.friction && !has(s.energy, "t");
        for (const NodePtr& f : m.force) still = still && !f;
        for (const Ex g : s.gt) still = still && g->is(0);
        for (size_t i = 0; i < n; i++) {
            bool free = s.K[i]->is(0) || isZero(toNode(s.K[i]), {});
            for (size_t k = 0; k < r; k++) free = free && s.G[k * n + i]->is(0);
            const Ex momentum = m.hamiltonian ? symbol(m.v[i]) : s.P[i];
            if (free && uses(momentum)) laws.kept.push_back(text(momentum));
        }
        if (still) laws.kept.push_back("E");
    } catch (const AlgebraError& e) { cannot(e); }
    return laws;
}

std::vector<NodePtr> fieldEquations(const NodePtr& density, const std::vector<std::string>& fields, const std::vector<NodePtr>& force, const NodePtr& friction,
                                    int dimensions, const Functions& functions) {
    try {
        Algebra algebra;
        const Ex L = fromNode(density, functions, nullptr), D = friction ? fromNode(friction, functions, nullptr) : num(0);
        const auto letters = [](std::string t) { std::sort(t.begin(), t.end(), [](char a, char b) { return (a == 't' ? '!' : a) < (b == 't' ? '!' : b); }); return t; };      // t first
        // All the derivatives that can appear until the fourth one
        std::vector<std::string> kinds = {""};
        const std::string axes = std::string("t") + std::string("xyz").substr(0, dimensions);
        for (size_t from = 0, order = 0; order < 5; order++) for (size_t to = kinds.size(); from < to; from++) for (const char c : axes) {
            const std::string next = letters(kinds[from] + c);
            if (std::find(kinds.begin(), kinds.end(), next) == kinds.end()) kinds.push_back(next);
        }
        const auto whole = [&](Ex e, char axis) {
            std::vector<Ex> all = {differentiate(e, std::string(1, axis))};
            for (const std::string& u : fields) for (const std::string& k : kinds) if (const std::string name = derivativeName(u, k); has(e, name)) all.push_back(times(differentiate(e, name), symbol(derivativeName(u, letters(k + axis)))));
            return add(all);
        };
        std::vector<NodePtr> right;
        for (size_t i = 0; i < fields.size(); i++) {
            const std::string &u = fields[i], speed = derivativeName(u, "t"), faster = derivativeName(u, "tt");
            std::vector<Ex> all;
            for (const std::string& k : kinds) if (const std::string name = derivativeName(u, k); !k.empty() && k[0] == 't' && has(D, name)) {      // also the friction of what bends
                Ex part = negative(differentiate(D, name));
                for (size_t a = 1; a < k.size(); a++) part = negative(whole(part, k[a]));
                all.push_back(part);
            }
            if (i < force.size() && force[i]) all.push_back(fromNode(force[i], functions, nullptr));
            for (const std::string& k : kinds) if (const std::string name = derivativeName(u, k); has(L, name)) {
                Ex part = differentiate(L, name);
                for (const char axis : k) part = negative(whole(part, axis));
                all.push_back(part);
            }
            const Ex sum = add(all), slope = differentiate(sum, faster);
            if (slope->is(0) || isZero(toNode(slope), {})) throw ExpressionError("L does not have the square of " + u + "', so " + u + " has no equation");
            for (const std::string& other : fields) if (other != u && has(sum, derivativeName(other, "tt"))) throw ExpressionError("The speeds of " + u + " and " + other + " are multiplied in L. Write their equations");
            if (has(slope, faster)) throw ExpressionError("The equation of " + u + " is not linear in " + u + "''");
            right.push_back(simplified(toNode(expand(over(substitute(sum, symbol(faster), num(0)), negative(slope)))), {}));
        }
        return right;
    } catch (const AlgebraError& e) { cannot(e); }
}

// ------------------------------------------------------------------ The movement

namespace {
// A system of equations, by elimination
struct Elimination {
    int n = 0;
    std::vector<double> a;
    std::vector<int> order;
    double worst = 0;                            // smallest pivot, compared with its row
    void size(int count) { n = count; a.assign((size_t)n * n, 0); order.resize(n); }
    double& at(int i, int j) { return a[(size_t)i * n + j]; }
    bool factor() {
        worst = 1;
        std::vector<double> scale(n);
        for (int i = 0; i < n; i++) { order[i] = i; for (int j = 0; j < n; j++) scale[i] = std::max(scale[i], std::fabs(at(i, j))); if (!(scale[i] > 0)) { worst = 0; return false; } }
        for (int k = 0; k < n; k++) {
            int best = k;
            double most = -1;
            for (int i = k; i < n; i++) if (const double v = std::fabs(at(order[i], k)) / scale[order[i]]; v > most) { most = v; best = i; }
            if (!(most > 1e-14)) { worst = 0; return false; }
            worst = std::min(worst, most);
            std::swap(order[k], order[best]);
            const double* top = &a[(size_t)order[k] * n];
            for (int i = k + 1; i < n; i++) {
                double* row = &a[(size_t)order[i] * n];
                const double f = row[k] /= top[k];
                if (f != 0) for (int j = k + 1; j < n; j++) row[j] -= f * top[j];
            }
        }
        return true;
    }
    std::vector<double> solve(const std::vector<double>& b) const {
        std::vector<double> x(n);
        for (int i = 0; i < n; i++) { double s = b[order[i]]; const double* row = &a[(size_t)order[i] * n]; for (int j = 0; j < i; j++) s -= row[j] * x[j]; x[i] = s; }
        for (int i = n - 1; i >= 0; i--) { double s = x[i]; const double* row = &a[(size_t)order[i] * n]; for (int j = i + 1; j < n; j++) s -= row[j] * x[j]; x[i] = s / row[i]; }
        return x;
    }
};

struct Cell { std::shared_ptr<const Tape> tape; double value = 0; };
struct Failed {};                                // a step that is too long
}

struct Motion::Parts {
    int n = 0, r = 0;
    bool hamiltonian = false;
    std::vector<std::string> names;
    std::vector<Cell> P, K, Pq, Pv, Kq, Kv, Pt, g, G, gt, bend;
    Cell energy;
    State momentum, guess;                       // of the last place, to continue from it
    State lastQ, lastV;
    int level = 0, frame = 0, easy = 0;
    State sizeQ, sizeV;
    long* evaluations = nullptr;

    Cell compile(Ex e, const Values& constants) const {
        Cell c;
        if (e->is(0)) return c;
        const NodePtr node = toNode(e);
        std::set<std::string> used;
        collectVariables(node, used);
        const auto tape = Tape::build(node, constants, {}, names);
        if (!tape) throw ExpressionError("This formula cannot be used in a movement. Integrals and very long sums are not supported");
        if (tape->complex()) throw ExpressionError("The formulas of a movement must be real");
        if (std::any_of(names.begin(), names.end(), [&](const std::string& name) { return used.count(name) > 0; })) { c.tape = tape; return c; }
        const State zero(names.size(), 0);
        std::vector<const double*> in;
        for (const double& z : zero) in.push_back(&z);
        if (!tape->run(in.data(), 1, &c.value, nullptr)) c.value = NAN;
        return c;
    }
    void run(const std::vector<Cell>& cells, double t, const State& q, const State& v, State& out) const {
        const double* in[200];
        for (int i = 0; i < n; i++) { in[i] = &q[i]; in[n + i] = &v[i]; }
        in[2 * n] = &t;
        out.resize(cells.size());
        for (size_t i = 0; i < cells.size(); i++) if (!cells[i].tape) out[i] = cells[i].value; else if (!cells[i].tape->run(in, 1, &out[i], nullptr)) out[i] = NAN;
        ++*evaluations;
    }
    double one(const Cell& c, double t, const State& q, const State& v) const { State out; run({c}, t, q, v, out); return out[0]; }

    static double largest(const State& a) { double m = 0; for (const double x : a) { if (!std::isfinite(x)) return INFINITY; m = std::max(m, std::fabs(x)); } return m; }

    // The speed of a momentum. Newton
    void speedOf(double t, const State& q, const State& p, State& v) const {
        State now, slope;
        for (int i = 0; i < 40; i++) {
            run(P, t, q, v, now); run(Pv, t, q, v, slope);
            Elimination s;
            s.size(n);
            s.a = slope;
            for (int k = 0; k < n; k++) now[k] = p[k] - now[k];
            if (!s.factor()) throw Failed();
            const State change = s.solve(now);
            for (int k = 0; k < n; k++) v[k] += change[k];
            const double much = largest(change);
            if (!std::isfinite(much)) throw Failed();
            if (much <= 1e-14 * largest(v) || much == 0 || (i > 3 && much <= 1e-12 * largest(v))) return;
        }
        throw Failed();
    }

    // Between two places, the integral of L is taken as h L at the middle. p: the momentum, that is what continues from one step to the next
    // one. v: a guess at the start, and at the end the speed of the middle, or the one of the end when there are restrictions
    void step(double t, double h, State& q, State& p, State& v) {
        const double middle = t + h / 2, half = h / 2;
        const int size = n + r;
        State a = v, lambda(r, 0.0), there(n), end(n), now, change, push, G0, G1, away, mq, mv, kq, kv;
        if (r) run(G, t, q, v, G0);
        Elimination s;
        double before = INFINITY;
        bool fresh = false, good = false;
        // The places have 16 digits, so a speed that comes from two of them cannot have more than these
        const double least = r ? 2e-15 * largest(q) / std::fabs(h) : 0;
        for (int i = 0; i < 30 && !good; i++) {
            for (int k = 0; k < n; k++) { there[k] = q[k] + half * a[k]; end[k] = q[k] + h * a[k]; }
            if (!s.n || !fresh) {
                run(Pq, middle, there, a, mq); run(Pv, middle, there, a, mv); run(Kq, middle, there, a, kq); run(Kv, middle, there, a, kv);
                s.size(size);
                for (int k = 0; k < n; k++) for (int j = 0; j < n; j++) { const int c = k * n + j; s.at(k, j) = mv[c] + half * (mq[c] - kv[c] - half * kq[c]); }
                if (r) run(G, t + h, end, a, G1);
                for (int k = 0; k < r; k++) for (int j = 0; j < n; j++) { s.at(j, n + k) = -G0[k * n + j]; s.at(n + k, j) = G1[k * n + j]; }
                if (!s.factor()) throw Failed();
                fresh = true;
            }
            run(P, middle, there, a, now); run(K, middle, there, a, push);
            State wrong(size);
            for (int k = 0; k < n; k++) { wrong[k] = p[k] - now[k] + half * push[k]; for (int j = 0; j < r; j++) wrong[k] += G0[j * n + k] * lambda[j]; }
            if (r) { run(g, t + h, end, a, away); for (int k = 0; k < r; k++) wrong[n + k] = -away[k] / h; }
            change = s.solve(wrong);
            double much = 0, speed = 0;
            for (int k = 0; k < n; k++) { a[k] += change[k]; much = std::max(much, std::fabs(change[k])); speed = std::max(speed, std::fabs(a[k])); if (!std::isfinite(change[k])) throw Failed(); }
            for (int k = 0; k < r; k++) lambda[k] += change[n + k];
            good = much <= std::max(1e-15 * speed, least) || (i && much <= 1e-10 * speed && much <= 1e-3 * before) || (i > 1 && much <= 1e-13 * speed);
            if (much > 0.1 * before && much > 10 * least) { if (i > 12) throw Failed(); fresh = false; }
            before = much;
        }
        if (!good) throw Failed();
        for (int k = 0; k < n; k++) there[k] = q[k] + half * a[k];
        run(K, middle, there, a, push);
        // The speed of the start plus all the push. When nothing pushes, not even the last digit changes
        for (int k = 0; k < n; k++) { p[k] += h * push[k]; for (int j = 0; j < r; j++) p[k] += G0[j * n + k] * lambda[j]; q[k] += h * a[k]; }
        v = a;
        if (r) onSurface(t + h, q, p, v);
    }

    // The speed must also respect the restrictions
    void onSurface(double t, const State& q, State& p, State& v) const {
        State g1, away, now, slope, mu(r, 0.0);
        run(G, t, q, v, g1); run(gt, t, q, v, away);
        for (int i = 0; i < 30; i++) {
            run(P, t, q, v, now); run(Pv, t, q, v, slope);
            Elimination s;
            s.size(n + r);
            State wrong(n + r);
            for (int k = 0; k < n; k++) { for (int j = 0; j < n; j++) s.at(k, j) = slope[k * n + j]; wrong[k] = p[k] - now[k]; for (int j = 0; j < r; j++) { s.at(k, n + j) = -g1[j * n + k]; wrong[k] += g1[j * n + k] * mu[j]; } }
            for (int k = 0; k < r; k++) { wrong[n + k] = -away[k]; for (int j = 0; j < n; j++) { s.at(n + k, j) = g1[k * n + j]; wrong[n + k] -= g1[k * n + j] * v[j]; } }
            if (!s.factor()) throw Failed();
            const State change = s.solve(wrong);
            double much = 0;
            for (int k = 0; k < n; k++) { v[k] += change[k]; much = std::max(much, std::fabs(change[k])); if (!std::isfinite(change[k])) throw Failed(); }
            for (int k = 0; k < r; k++) mu[k] += change[n + k];
            const double speed = largest(v);
            if (much <= 1e-14 * speed || much == 0 || (i > 2 && much <= 1e-12 * std::max(speed, 1e-300)) || (i > 6 && much < 1e-13)) {
                for (int k = 0; k < n; k++) for (int j = 0; j < r; j++) p[k] += g1[j * n + k] * mu[j];
                return;
            }
        }
        throw Failed();
    }

    // The equations of Hamilton, with the slope at the middle. It also keeps the area of the plane of q and p
    void stepH(double t, double h, State& q, State& p) const {
        const double half = h / 2;
        State dq(n, 0.0), dp(n, 0.0), mq(n), mp(n), a, b, aq, ap, bq, bp;
        Elimination s;
        double before = INFINITY;
        for (int i = 0; i < 30; i++) {
            for (int k = 0; k < n; k++) { mq[k] = q[k] + dq[k] / 2; mp[k] = p[k] + dp[k] / 2; }
            if (!s.n) {
                run(Pq, t + half, mq, mp, aq); run(Pv, t + half, mq, mp, ap); run(Kq, t + half, mq, mp, bq); run(Kv, t + half, mq, mp, bp);
                s.size(2 * n);
                for (int k = 0; k < n; k++) for (int j = 0; j < n; j++) {
                    const int c = k * n + j;
                    s.at(k, j) = (k == j) - half * aq[c]; s.at(k, n + j) = -half * ap[c]; s.at(n + k, j) = -half * bq[c]; s.at(n + k, n + j) = (k == j) - half * bp[c];
                }
                if (!s.factor()) throw Failed();
            }
            run(P, t + half, mq, mp, a); run(K, t + half, mq, mp, b);
            State wrong(2 * n);
            for (int k = 0; k < n; k++) { wrong[k] = h * a[k] - dq[k]; wrong[n + k] = h * b[k] - dp[k]; }
            const State change = s.solve(wrong);
            double much = 0;
            for (int k = 0; k < n; k++) {
                dq[k] += change[k]; dp[k] += change[n + k];
                if (!std::isfinite(change[k] + change[n + k])) throw Failed();
                much = std::max({much, std::fabs(change[k]) / (std::fabs(q[k]) + std::fabs(dq[k]) + 1e-300), std::fabs(change[n + k]) / (std::fabs(p[k]) + std::fabs(dp[k]) + 1e-300)});
            }
            if (much <= 1e-15 || (i && much <= 1e-11 && much <= 1e-3 * before) || (i > 3 && much <= 1e-13) || (i > 8 && much <= 1e-11)) { for (int k = 0; k < n; k++) { q[k] += dq[k]; p[k] += dp[k]; } return; }
            if (much > 0.1 * before) { if (i > 12) throw Failed(); s.n = 0; }
            before = much;
        }
        throw Failed();
    }

    // level -1: five steps of order 4 (Suzuki). Then 1, 2, 4... groups of nine, of order 6
    void advance(double t, double to, int howFine, State& q, State& p, State& v, long& steps) {
        static const double nine[] = {0.39216144400731413928, 0.33259913678935943860, -0.70624617255763935981, 0.08221359629355080023, 0.79854399093482996340,
                                      0.08221359629355080023, -0.70624617255763935981, 0.33259913678935943860, 0.39216144400731413928};
        static const double s = 1 / (4 - std::cbrt(4.0)), five[] = {s, s, 1 - 4 * s, s, s};
        const int groups = howFine > 0 ? 1 << howFine : 1, count = howFine < 0 ? 5 : 9;
        const double h = (to - t) / groups;
        for (int k = 0; k < groups; k++) {
            double part = 0;
            for (int i = 0; i < count; i++) {
                const double f = howFine < 0 ? five[i] : nine[i];
                if (hamiltonian) stepH(t + (k + part) * h, f * h, q, p); else step(t + (k + part) * h, f * h, q, p, v);
                part += f;
            }
            steps += count;
            if (groups > 64 && k % 64 == 0) Background::spend(1000);
        }
    }
};

Motion::Motion(const Mechanics& m, const Values& constants, const Functions& functions) : parts_(std::make_unique<Parts>()) {
    Parts& p = *parts_;
    p.n = (int)m.q.size(); p.r = (int)m.restrictions.size();
    p.hamiltonian = m.hamiltonian;
    p.evaluations = &evaluations;
    if (p.n > 60) throw ExpressionError("There are too many coordinates");
    p.names = m.q;
    p.names.insert(p.names.end(), m.v.begin(), m.v.end());
    p.names.push_back("t");
    try {
        Algebra algebra;
        const System s = systemOf(m, functions);
        const auto all = [&](const std::vector<Ex>& from, std::vector<Cell>& to) { for (const Ex e : from) to.push_back(p.compile(e, constants)); };
        all(s.P, p.P); all(s.K, p.K); all(s.Pq, p.Pq); all(s.Pv, p.Pv); all(s.Kq, p.Kq); all(s.Kv, p.Kv); all(s.Pt, p.Pt);
        all(s.g, p.g); all(s.G, p.G); all(s.gt, p.gt); all(s.bend, p.bend);
        p.energy = p.compile(s.energy, constants);
    } catch (const AlgebraError& e) { cannot(e); }
    // A coordinate without its speed squared has no equation of second order
    if (!m.hamiltonian) for (int i = 0; i < p.n; i++) {
        bool some = false;
        for (int j = 0; j < p.n; j++) some = some || p.Pv[(size_t)i * p.n + j].tape || p.Pv[(size_t)i * p.n + j].value != 0;
        if (!some) throw ExpressionError("L does not have the square of the speed of " + m.q[i] + ", so nothing says how it moves");
    }
}
Motion::~Motion() = default;

bool Motion::begin(double t, State& q, State& v) {
    Parts& p = *parts_;
    const State q0 = q, v0 = v;
    State g, G, gt;
    if (p.r) {
        // Along the slope of the restrictions, which is the shortest way
        const auto nearest = [&](const State& missing, State& x) {
            Elimination s;
            s.size(p.r);
            for (int i = 0; i < p.r; i++) for (int j = 0; j < p.r; j++) for (int k = 0; k < p.n; k++) s.at(i, j) += G[i * p.n + k] * G[j * p.n + k];
            if (!s.factor() || s.worst < 1e-12) throw ExpressionError(p.r > 1 ? "Two restrictions say the same at the start, or one of them has no slope there. Change the start a little"
                                                                             : "The restriction has no slope at the start, so it does not say where to go. Change the start a little");
            const State c = s.solve(missing);
            for (int k = 0; k < p.n; k++) for (int i = 0; i < p.r; i++) x[k] -= G[i * p.n + k] * c[i];
        };
        bool good = false;
        for (int i = 0; i < 60 && !good; i++) {
            p.run(p.g, t, q, v, g); p.run(p.G, t, q, v, G);
            if (!std::isfinite(Parts::largest(g))) break;
            const State last = q;
            nearest(g, q);
            double much = 0;
            for (int k = 0; k < p.n; k++) much = std::max(much, std::fabs(q[k] - last[k]));
            good = much <= 1e-13 * Parts::largest(q) || much < 1e-15;
        }
        if (!good) throw ExpressionError("No place near the start respects all the restrictions");
        p.run(p.G, t, q, v, G); p.run(p.gt, t, q, v, gt);
        for (int i = 0; i < p.r; i++) for (int k = 0; k < p.n; k++) gt[i] += G[i * p.n + k] * v[k];
        nearest(gt, v);
    }
    if (!p.hamiltonian) {
        p.run(p.P, t, q, v, p.momentum);
        State m;
        p.run(p.Pv, t, q, v, m);
        Elimination s;
        s.size(p.n);
        s.a = m;
        if (Parts::largest(m) == INFINITY || Parts::largest(p.momentum) == INFINITY) throw ExpressionError("The Lagrangian has no real value at the start");
        if (!s.factor() || s.worst < 1e-13) throw ExpressionError("With these numbers some coordinate has no mass, so nothing says how it moves");
    } else p.momentum = v;
    p.guess = v;
    p.lastQ = q; p.lastV = v;
    p.sizeQ.assign(p.n, 0); p.sizeV.assign(p.n, 0);
    double moved = 0;
    for (int k = 0; k < p.n; k++) moved = std::max({moved, std::fabs(q[k] - q0[k]) / (1e-6 + Parts::largest(q)), std::fabs(v[k] - v0[k]) / (1e-6 + Parts::largest(v0) + Parts::largest(v))});
    p.level = 0; p.frame = p.easy = 0;
    return moved > 0.01;                         // the numbers of the start are usually rounded
}

void Motion::advance(double t, double to, State& q, State& v) {
    Parts& p = *parts_;
    const auto grows = [&](const State& a, const State& b) { for (int k = 0; k < p.n; k++) { p.sizeQ[k] = std::max(p.sizeQ[k], std::fabs(a[k])); p.sizeV[k] = std::max(p.sizeV[k], std::fabs(b[k])); } };
    grows(q, p.momentum);
    const auto stopped = [&] { char text[160]; std::snprintf(text, sizeof text, "The movement cannot continue near t = %.4g. Something becomes infinite there, or two bodies are at the same place", t); return ExpressionError(text); };
    // Sometimes the same part is also done with twice the steps. Between those times the steps do not change, because that is what keeps the energy
    bool check = p.frame++ % 4 == 0;
    for (;; check = true) {
        State q1 = q, p1 = p.momentum, v1 = p.guess, q2 = q, p2 = p.momentum, v2 = p.guess;
        double wrong = 0;
        try {
            p.advance(t, to, p.level + 1, q2, p2, v2, steps);
            if (check) {
                p.advance(t, to, p.level, q1, p1, v1, steps);
                double most = 0, fast = 0;
                for (int k = 0; k < p.n; k++) { most = std::max(most, std::max(p.sizeQ[k], std::fabs(q2[k]))); fast = std::max(fast, std::max(p.sizeV[k], std::fabs(p2[k]))); }
                for (int k = 0; k < p.n; k++) wrong = std::max({wrong, std::fabs(q1[k] - q2[k]) / (most + 1e-300), std::fabs(p1[k] - p2[k]) / (fast + 1e-300)});
            }
        } catch (const Failed&) { wrong = INFINITY; }
        // A push that jumps, such as the one of dry friction, never has a small error, but the error of one frame is enough small
        if (wrong <= 1e-10 || (p.level >= 7 && wrong <= 1e-6)) {
            if (check) { p.easy = wrong < 2e-13 ? p.easy + 1 : 0; if (p.easy > 8 && p.level > -1) { p.level--; p.easy = 0; } }
            q = q2; p.momentum = p2; p.guess = v2;
            break;
        }
        p.easy = 0;
        if (++p.level > 13) throw stopped();
    }
    v = p.momentum;
    if (!p.hamiltonian) {
        v = p.guess;
        try { if (!p.r) p.speedOf(to, q, p.momentum, v); } catch (const Failed&) { throw stopped(); }
        p.guess = v;
    }
}

double Motion::energy(double t, const State& q, const State& v) { return parts_->one(parts_->energy, t, q, v); }

std::vector<double> Motion::multipliers(double t, const State& q, const State& v) {
    const Parts& p = *parts_;
    State mass, G, bend, pq, pt, k;
    p.run(p.Pv, t, q, v, mass); p.run(p.G, t, q, v, G); p.run(p.bend, t, q, v, bend); p.run(p.Pq, t, q, v, pq); p.run(p.Pt, t, q, v, pt); p.run(p.K, t, q, v, k);
    Elimination s;
    s.size(p.n + p.r);
    State right(p.n + p.r);
    for (int i = 0; i < p.n; i++) {
        right[i] = k[i] - pt[i];
        for (int j = 0; j < p.n; j++) { s.at(i, j) = mass[i * p.n + j]; right[i] -= pq[i * p.n + j] * v[j]; }
        for (int j = 0; j < p.r; j++) { s.at(i, p.n + j) = -G[j * p.n + i]; s.at(p.n + j, i) = G[j * p.n + i]; }
    }
    for (int j = 0; j < p.r; j++) right[p.n + j] = -bend[j];
    if (!s.factor()) return State(p.r, NAN);
    const State x = s.solve(right);
    return State(x.begin() + p.n, x.end());
}
