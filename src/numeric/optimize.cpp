// Newton from many places at the same time, and what each answer is: maximum, minimum or saddle. See optimize.h
#include "numeric/optimize.h"

#include "base/background.h"
#include "algebra/symbolic.h"

#include <algorithm>
#include <array>
#include <cmath>

namespace {

const int MOST = 9;                              // unknowns: three coordinates, the multiplier of f and five more
using Vector = std::array<double, MOST>;
using Matrix = std::array<Vector, MOST>;

// A function, its gradient and its second derivatives
struct Local {
    std::shared_ptr<const LongFunction> value;
    std::vector<std::shared_ptr<const LongFunction>> slope, curve;
    double scale = 1;
};
struct Jet { double value; Vector slope; Matrix curve; };

int pairOf(int i, int j) { if (i < j) std::swap(i, j); return i * (i + 1) / 2 + j; }

class Search {
public:
    Search(const NodePtr& f, const std::vector<Restriction>& restrictions, const std::vector<std::string>& names, const Values& constants, const Functions& functions)
        : restrictions_(restrictions), n_((int)names.size()) {
        std::vector<NodePtr> nodes{f};
        for (const Restriction& r : restrictions) nodes.push_back(r.function);
        for (const NodePtr& node : nodes) {
            const auto build = [&](const NodePtr& x) { return LongFunction::build(x, constants, functions, names, -1); };
            Local l;
            const NodePtr plain = simplified(node, functions);
            l.value = build(plain);
            std::vector<NodePtr> slopes;
            for (const std::string& name : names) { slopes.push_back(derivativeOf(plain, name, functions)); l.slope.push_back(build(slopes.back())); }
            for (int i = 0; i < n_; i++) for (int j = 0; j <= i; j++) l.curve.push_back(build(derivativeOf(slopes[i], names[j], functions)));
            local_.push_back(l);
        }
    }

    Extremes run() {
        std::vector<int> equal, sides;
        for (int i = 0; i < (int)restrictions_.size(); i++) if (!restrictions_[i].inequality) equal.push_back(i); else if (!restrictions_[i].open) sides.push_back(i);
        starts();
        // Which inequalities are at their border
        std::vector<std::vector<int>> cases;
        for (unsigned mask = 0; mask < (1u << sides.size()); mask++) {
            std::vector<int> active = equal;
            for (size_t k = 0; k < sides.size(); k++) if (mask >> k & 1) active.push_back(sides[k]);
            if ((int)active.size() <= std::max(n_, (int)equal.size()) && (int)active.size() <= MOST - 1 - n_) cases.push_back(active);
        }
        if (cases.size() > 8) starts_.resize(std::max<size_t>(starts_.size() / 3, 1));
        for (size_t i = 0; i < cases.size(); i++) { solve(cases[i]); Background::progress((double)(i + 1) / cases.size()); }

        // The values of f in the region. A better one than all the solutions means that some are missing, or that there is no largest value
        double high = -INFINITY, low = INFINITY;
        const std::vector<Place> region = places();
        const auto better = [](double a, double b) { return a > b + 1e-6 * (1 + std::fabs(b)); };
        for (int turn = 0; turn < 3; turn++) {
            double most = -INFINITY, least = INFINITY;
            for (const Extreme& e : found_) { most = std::max(most, e.value); least = std::min(least, e.value); }
            starts_.clear();
            const int count = (int)region.size();              // sorted by their value
            for (int k = 0; k < 12 && k < count; k++) {
                if (const Place& p = region[count - 1 - k]; found_.empty() || better(p.value, most)) starts_.push_back(p.at);
                if (const Place& p = region[k]; found_.empty() || better(least, p.value)) starts_.push_back(p.at);
            }
            if (starts_.empty()) break;
            const size_t before = found_.size();
            for (const std::vector<int>& c : cases) solve(c);
            if (found_.size() == before) break;
        }
        for (const Extreme& e : found_) { high = std::max(high, e.value); low = std::min(low, e.value); }
        if (!region.empty()) { high = std::max(high, region.back().value); low = std::min(low, region.front().value); }

        Extremes out;
        families();
        // The nearest ones to the origin, but the largest and the smallest value are never left out
        const auto first = [&](const Extreme& e) { return e.value >= high || e.value <= low ? 0 : 1; };
        std::sort(found_.begin(), found_.end(), [&](const Extreme& a, const Extreme& b) { return std::pair(first(a), distance(a)) < std::pair(first(b), distance(b)); });
        const size_t most = 24;
        out.more = found_.size() > most;
        if (out.more) found_.resize(most);
        for (Extreme& e : found_) {
            if (e.type == Extreme::Unknown) sample(e);
            inactive(e);
            e.local = (e.type == Extreme::Maximum && better(high, e.value)) || (e.type == Extreme::Minimum && better(e.value, low));
        }
        std::sort(found_.begin(), found_.end(), [](const Extreme& a, const Extreme& b) {
            if (std::fabs(a.value - b.value) > 1e-9 * (1 + std::fabs(a.value))) return a.value > b.value;
            for (size_t i = 0; i < a.place.size(); i++) if (std::fabs(a.place[i] - b.place[i]) > 1e-9) return a.place[i] > b.place[i];
            return false;
        });
        out.points = std::move(found_);
        return out;
    }

private:
    std::vector<Restriction> restrictions_;
    int n_;
    std::vector<Local> local_;                   // f and then the restrictions
    std::vector<Vector> starts_;
    std::vector<Extreme> found_;

    // An inequality that is not at its border does not change the result, so its lambda is 0
    void inactive(Extreme& e) const {
        Vector at{};
        double far = 1;
        for (int k = 0; k < n_; k++) { at[k] = e.place[k]; far = std::max(far, std::fabs(at[k])); }
        for (int i = 0; i < (int)restrictions_.size(); i++) {
            if (!restrictions_[i].inequality || std::any_of(e.multipliers.begin(), e.multipliers.end(), [&](const auto& m) { return m.first == i; })) continue;
            if (jets(local_[i + 1], {at}, false)[0].value < -1e-7 * far) e.multipliers.push_back({i, 0.0});
        }
        std::sort(e.multipliers.begin(), e.multipliers.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    }

    struct Place { Vector at; double value; };
    // Places that satisfy the restrictions, near and far from the origin, sorted by the value of f
    std::vector<Place> places() const {
        std::vector<int> equal;
        for (int i = 0; i < (int)restrictions_.size(); i++) if (!restrictions_[i].inequality) equal.push_back(i);
        std::vector<Vector> at;
        for (const double size : {1.0, 40.0}) for (Vector p : starts_) { for (int k = 0; k < n_; k++) p[k] *= size; for (int k = n_; k < MOST; k++) p[k] = 0; at.push_back(p); }
        project(at, equal);
        std::vector<char> good(at.size(), 1);
        for (int i = 0; i < (int)restrictions_.size(); i++) {
            const std::vector<Jet> g = jets(local_[i + 1], at, false);
            for (size_t p = 0; p < at.size(); p++) {
                double far = 1;
                for (int k = 0; k < n_; k++) far = std::max(far, std::fabs(at[p][k]));
                if (!(restrictions_[i].inequality ? g[p].value <= 0 : std::fabs(g[p].value) < 1e-10 * far)) good[p] = 0;
            }
        }
        std::vector<Place> out;
        const std::vector<Jet> f = jets(local_[0], at, false);
        for (size_t p = 0; p < at.size(); p++) if (good[p] && std::isfinite(f[p].value)) out.push_back({at[p], f[p].value * local_[0].scale});
        std::sort(out.begin(), out.end(), [](const Place& a, const Place& b) { return a.value < b.value; });
        return out;
    }

    // Moves the points to the nearest place where the equations are true, more or less
    void project(std::vector<Vector>& at, const std::vector<int>& equal) const {
        for (int step = 0; step < 25 && !equal.empty(); step++) {
            std::vector<std::vector<Jet>> all;
            for (const int a : equal) all.push_back(jets(local_[a + 1], at, false));
            for (size_t p = 0; p < at.size(); p++) {
                Matrix g{};
                Vector b{}, l{};
                const int m = (int)equal.size();
                for (int i = 0; i < m; i++) { b[i] = -all[i][p].value; for (int q = 0; q < m; q++) for (int k = 0; k < n_; k++) g[i][q] += all[i][p].slope[k] * all[q][p].slope[k]; }
                if (!(linear(g, b, m, l) > 1e-14)) continue;
                for (int i = 0; i < m; i++) for (int k = 0; k < n_; k++) at[p][k] += l[i] * all[i][p].slope[k];
            }
        }
    }

    static double distance(const Extreme& e) { double s = 0; for (const double x : e.place) s += x * x; return s; }

    std::vector<Jet> jets(const Local& l, const std::vector<Vector>& at, bool curves = true) const {
        std::vector<std::vector<double>> columns(n_);
        std::vector<const double*> inputs;
        for (int i = 0; i < n_; i++) { for (const Vector& p : at) columns[i].push_back(p[i]); }
        for (const auto& c : columns) inputs.push_back(c.data());
        std::vector<Jet> out(at.size());
        std::vector<double> r(at.size());
        const auto each = [&](const LongFunction& f, const auto& put) { f.run(inputs.data(), at.size(), r.data()); for (size_t k = 0; k < r.size(); k++) put(out[k], r[k] / l.scale); };
        each(*l.value, [](Jet& j, double v) { j.value = v; });
        for (int i = 0; i < n_; i++) each(*l.slope[i], [i](Jet& j, double v) { j.slope[i] = v; });
        if (curves) for (int i = 0; i < n_; i++) for (int k = 0; k <= i; k++) each(*l.curve[pairOf(i, k)], [i, k](Jet& j, double v) { j.curve[i][k] = j.curve[k][i] = v; });
        return out;
    }

    // Points that fill several boxes around the origin, always the same ones
    void starts() {
        const auto halton = [](int i, int base) { double f = 1, r = 0; for (; i > 0; i /= base) { f /= base; r += f * (i % base); } return r; };
        static const int bases[] = {2, 3, 5};
        for (const auto& [size, count] : {std::pair{1.5, 100}, std::pair{5.0, 180}, std::pair{15.0, 100}, std::pair{80.0, 40}}) for (int i = 1; i <= count; i++) {
            Vector p{};
            for (int k = 0; k < n_; k++) p[k] = size * (2 * halton(i, bases[k]) - 1) * 1.0137;
            starts_.push_back(p);
        }
        // Mixed, so a part of them also has all the sizes
        std::vector<Vector> mixed;
        for (size_t k = 0; k < 7; k++) for (size_t i = k; i < starts_.size(); i += 7) mixed.push_back(starts_[i]);
        starts_ = mixed;
        for (Local& l : local_) {
            std::vector<double> sizes;
            for (const Jet& j : jets(l, starts_, false)) { double s = 0; for (int i = 0; i < n_; i++) s += j.slope[i] * j.slope[i]; if (std::isfinite(s) && s > 0) sizes.push_back(std::sqrt(s)); }
            if (sizes.empty()) continue;
            std::nth_element(sizes.begin(), sizes.begin() + sizes.size() / 3, sizes.end());
            l.scale = sizes[sizes.size() / 3];
        }
    }

    // Solves m x = b, and returns the smallest pivot compared with the largest one
    static double linear(Matrix m, Vector b, int size, Vector& x) {
        double least = INFINITY, most = 0;
        for (int c = 0; c < size; c++) {
            int p = c;
            for (int r = c + 1; r < size; r++) if (std::fabs(m[r][c]) > std::fabs(m[p][c])) p = r;
            std::swap(m[c], m[p]); std::swap(b[c], b[p]);
            const double pivot = std::fabs(m[c][c]);
            least = std::min(least, pivot); most = std::max(most, pivot);
            if (!(pivot > 0)) return 0;
            for (int r = c + 1; r < size; r++) { const double k = m[r][c] / m[c][c]; for (int i = c; i < size; i++) m[r][i] -= k * m[c][i]; b[r] -= k * b[c]; }
        }
        for (int r = size; r-- > 0;) { x[r] = b[r]; for (int i = r + 1; i < size; i++) x[r] -= m[r][i] * x[i]; x[r] /= m[r][r]; }
        return least / most;
    }

    // Unknowns: the place, and then a weight for f and for each restriction. The sum of the squares of the weights is 1, so
    // a place without a multiplier (weight 0 for f) is also a solution
    struct System { Vector miss; Matrix jacobian; double error; };
    std::vector<System> systems(const std::vector<int>& active, const std::vector<Vector>& at) const {
        const int m = (int)active.size(), size = n_ + (m ? m + 1 : 0);
        std::vector<std::vector<Jet>> all{jets(local_[0], at)};
        for (const int a : active) all.push_back(jets(local_[a + 1], at));
        std::vector<System> out(at.size());
        for (size_t p = 0; p < at.size(); p++) {
            System& s = out[p];
            s.miss = {}; s.jacobian = {};
            const Vector& x = at[p];
            for (int f = 0; f <= m; f++) {
                const Jet& j = all[f][p];
                const double w = m ? x[n_ + f] : 1;
                for (int i = 0; i < n_; i++) {
                    s.miss[i] += w * j.slope[i];
                    for (int k = 0; k < n_; k++) s.jacobian[i][k] += w * j.curve[i][k];
                    if (m) s.jacobian[i][n_ + f] = j.slope[i];
                }
                if (f) { s.miss[n_ + f - 1] = j.value; for (int k = 0; k < n_; k++) s.jacobian[n_ + f - 1][k] = j.slope[k]; }
                if (m) { s.miss[size - 1] += w * w; s.jacobian[size - 1][n_ + f] = 2 * w; }
            }
            if (m) s.miss[size - 1] -= 1;
            s.error = 0;
            for (int i = 0; i < size; i++) { s.error += s.miss[i] * s.miss[i]; for (int k = 0; k < size; k++) if (!std::isfinite(s.jacobian[i][k])) s.error = NAN; }
        }
        return out;
    }

    void solve(const std::vector<int>& active) {
        const int m = (int)active.size(), size = n_ + (m ? m + 1 : 0);
        std::vector<Vector> now = starts_;
        if (m) {                                 // the weights that fit best with each start
            std::vector<std::vector<Jet>> all{jets(local_[0], now, false)};
            for (const int a : active) all.push_back(jets(local_[a + 1], now, false));
            for (size_t p = 0; p < now.size(); p++) {
                Matrix g{};
                Vector b{}, l{};
                for (int i = 0; i < m; i++) for (int k = 0; k < n_; k++) { b[i] -= all[i + 1][p].slope[k] * all[0][p].slope[k]; for (int q = 0; q < m; q++) g[i][q] += all[i + 1][p].slope[k] * all[q + 1][p].slope[k]; }
                for (int i = 0; i < m; i++) g[i][i] += 1e-9 + 1e-9 * g[i][i];
                double length = 1;
                if (!(linear(g, b, m, l) > 0)) l = {};
                for (int i = 0; i < m; i++) length += l[i] * l[i];
                if (!std::isfinite(length)) { l = {}; length = 1; }
                now[p][n_] = 1 / std::sqrt(length);
                for (int i = 0; i < m; i++) now[p][n_ + 1 + i] = l[i] / std::sqrt(length);
            }
        }
        std::vector<System> here = systems(active, now);
        std::vector<double> damping(now.size(), 1e-3);
        std::vector<Vector> solved;
        std::vector<char> regular;
        for (int step = 0; step < 90 && !now.empty(); step++) {
            std::vector<Vector> next = now;
            std::vector<char> done(now.size());
            for (size_t p = 0; p < now.size(); p++) {
                const System& s = here[p];
                if (!std::isfinite(s.error)) { done[p] = 2; continue; }
                Matrix normal{};
                Vector side{}, move{};
                for (int i = 0; i < size; i++) for (int k = 0; k < size; k++) { side[k] -= s.jacobian[i][k] * s.miss[i]; for (int q = 0; q < size; q++) normal[k][q] += s.jacobian[i][k] * s.jacobian[i][q]; }
                const double l = s.error < 1e-14 ? 0 : damping[p];
                for (int k = 0; k < size; k++) normal[k][k] += l * (normal[k][k] + 1e-9);
                double pivot = linear(normal, side, size, move), length = 0, whole = 0;
                if (!(pivot > 0) && l == 0) { for (int k = 0; k < size; k++) normal[k][k] += 1e-12; linear(normal, side, size, move); }
                for (int k = 0; k < size; k++) { length += move[k] * move[k]; whole += now[p][k] * now[p][k]; }
                if (!std::isfinite(length)) { done[p] = 2; continue; }
                if (s.error < 1e-22 && length < 1e-20 * (1 + whole)) { done[p] = 1; continue; }
                if (s.error < 1e-26 && pivot < 1e-13) { done[p] = 1; continue; }      // on a curve of solutions, or where Newton is slow
                for (int k = 0; k < size; k++) next[p][k] += move[k];
            }
            const std::vector<System> after = systems(active, next);
            size_t kept = 0;
            for (size_t p = 0; p < now.size(); p++) {
                if (done[p] == 1) { solved.push_back(now[p]); regular.push_back(1); continue; }
                if (done[p] == 2 || damping[p] > 1e12) continue;
                Vector v = now[p];
                System s = here[p];
                double d = damping[p];
                if (after[p].error <= here[p].error * (here[p].error < 1e-20 ? 4 : 1)) { v = next[p]; s = after[p]; d = std::max(d / 9, 1e-15); }
                else d *= here[p].error < 1e-24 ? 1e6 : 6;
                now[kept] = v; here[kept] = s; damping[kept++] = d;
            }
            now.resize(kept); here.resize(kept); damping.resize(kept);
        }
        for (size_t p = 0; p < now.size(); p++) if (here[p].error < 1e-22) { solved.push_back(now[p]); regular.push_back(0); }

        for (const Vector& v : solved) add(v, active);
    }

    void add(const Vector& v, const std::vector<int>& active) {
        const int m = (int)active.size();
        Extreme e;
        e.place.assign(v.begin(), v.begin() + n_);
        double far = 0;
        for (double& x : e.place) { if (std::fabs(x) < 1e-12) x = 0; far = std::max(far, std::fabs(x)); }
        if (far > 1e6) return;                   // it goes to infinity
        const std::vector<Vector> at{snapped(v, e, active, m && std::fabs(v[n_]) < 1e-5)};
        e.singular = m && std::fabs(v[n_]) < 1e-5;
        const double near = (e.singular ? 1e-3 : 1e-6) * (1 + far);
        for (const Extreme& other : found_) {
            double d = 0;
            for (int i = 0; i < n_; i++) d = std::max(d, std::fabs(other.place[i] - e.place[i]));
            if (d < std::max(near, other.singular ? 1e-3 : 0)) return;
        }
        bool border = false;                     // of an inequality that this case does not use
        for (int i = 0; i < (int)restrictions_.size(); i++) if (std::find(active.begin(), active.end(), i) == active.end()) {
            const double g = jets(local_[i + 1], at, false)[0].value;
            if (!(g <= (restrictions_[i].open ? -1e-12 : 1e-9))) return;
            border = border || g > -1e-9;
        }
        const Jet f = jets(local_[0], at)[0];
        if (flat(at[0], f)) return;
        e.value = f.value * local_[0].scale;
        if (!std::isfinite(e.value)) return;
        for (int i = 0; i < m; i++) e.multipliers.push_back({active[i], e.singular ? NAN : -v[n_ + 1 + i] / v[n_] * local_[0].scale / local_[active[i] + 1].scale});
        for (auto& [i, l] : e.multipliers) {     // any lambda is good where the gradient is zero
            const Jet g = jets(local_[i + 1], at, false)[0];
            double size = 0;
            for (int k = 0; k < n_; k++) size = std::max(size, std::fabs(g.slope[k]));
            if (size < 1e-7) l = NAN;
        }
        if (!e.singular && !border) classify(e, at[0], active, f);
        found_.push_back(e);
    }

    // Where some derivatives are zero Newton has fewer digits, so it tries the simple numbers that are near
    Vector snapped(Vector v, Extreme& e, const std::vector<int>& active, bool singular) const {
        std::copy(e.place.begin(), e.place.end(), v.begin());
        Vector near = v;
        for (int i = 0; i < n_; i++) if (const double r = std::round(v[i] * 1000) / 1000; std::fabs(r - v[i]) < 1e-4) near[i] = r;
        for (const int a : active) if (!(std::fabs(jets(local_[a + 1], {near}, false)[0].value) < 1e-13)) return v;
        if (!singular && !(systems(active, {near})[0].error < 1e-26)) return v;
        for (int i = 0; i < n_; i++) e.place[i] = near[i] == 0 ? 0 : near[i];
        return near;
    }

    // e^(-x) far from the origin is almost a constant, but it has no maximum there. x^4 at 0 does change around it
    bool flat(const Vector& p, const Jet& f) const {
        double size = 0;
        for (int i = 0; i < n_; i++) { size = std::max(size, std::fabs(f.slope[i])); for (int k = 0; k < n_; k++) size = std::max(size, std::fabs(f.curve[i][k])); }
        if (size > 1e-6) return false;
        std::vector<Vector> around;
        for (int i = 0; i < n_; i++) for (const double d : {-0.4, 0.4}) { around.push_back(p); around.back()[i] += d; }
        for (const Jet& j : jets(local_[0], around, false)) for (int i = 0; i < n_; i++) if (std::fabs(j.slope[i]) > 1e-4) return false;
        return true;
    }

    // The second derivatives of f - lambda g along the directions that the restrictions allow
    void classify(Extreme& e, const Vector& v, const std::vector<int>& active, const Jet& f) const {
        const std::vector<Vector> at{v};
        Matrix h = f.curve;
        std::vector<Vector> basis;               // first the gradients, and then the allowed directions
        const auto extend = [&](Vector w) {
            double before = 0, length = 0;
            for (int i = 0; i < n_; i++) before += w[i] * w[i];
            for (int again = 0; again < 2; again++) for (const Vector& b : basis) { double d = 0; for (int i = 0; i < n_; i++) d += b[i] * w[i]; for (int i = 0; i < n_; i++) w[i] -= d * b[i]; }
            for (int i = 0; i < n_; i++) length += w[i] * w[i];
            if (!(length > 1e-12 * before) || (int)basis.size() == n_) return;
            for (int i = 0; i < n_; i++) w[i] /= std::sqrt(length);
            basis.push_back(w);
        };
        bool up = true, down = true;             // it can be a maximum, a minimum
        for (size_t k = 0; k < active.size(); k++) {
            const Jet g = jets(local_[active[k] + 1], at)[0];
            const double l = v[n_ + 1 + k] / v[n_];
            for (int i = 0; i < n_; i++) for (int j = 0; j < n_; j++) h[i][j] += l * g.curve[i][j];
            extend(g.slope);
            if (!restrictions_[active[k]].inequality) continue;
            // Towards the inside f must be smaller for a maximum. l is -lambda
            if (std::fabs(l) < 1e-7) return;
            up = up && l < 0; down = down && l > 0;
        }
        const size_t gradients = basis.size();
        for (int i = 0; i < n_; i++) { Vector w{}; w[i] = 1; extend(w); }
        const int d = (int)(basis.size() - gradients);
        if (d == 0) { if (std::none_of(active.begin(), active.end(), [&](int a) { return restrictions_[a].inequality; })) return; e.type = up == down ? Extreme::Saddle : up ? Extreme::Maximum : Extreme::Minimum; return; }
        double t[3][3] = {};
        double size = 1e-300;
        for (int i = 0; i < n_; i++) for (int j = 0; j < n_; j++) size = std::max(size, std::fabs(f.curve[i][j]));
        for (int a = 0; a < d; a++) for (int b = 0; b < d; b++) for (int i = 0; i < n_; i++) for (int j = 0; j < n_; j++) t[a][b] += basis[gradients + a][i] * h[i][j] * basis[gradients + b][j];
        for (size_t k = 0; k < active.size(); k++) {
            const Jet g = jets(local_[active[k] + 1], at)[0];
            for (int i = 0; i < n_; i++) for (int j = 0; j < n_; j++) size = std::max(size, std::fabs(g.curve[i][j] * v[n_ + 1 + k] / v[n_]));
        }
        for (int turn = 0; turn < 30; turn++) for (int a = 0; a < d; a++) for (int b = a + 1; b < d; b++) {     // Jacobi
            if (std::fabs(t[a][b]) < 1e-16 * size) continue;
            const double angle = 0.5 * std::atan2(2 * t[a][b], t[b][b] - t[a][a]), c = std::cos(angle), s = std::sin(angle);
            for (int i = 0; i < d; i++) { const double x = t[i][a], y = t[i][b]; t[i][a] = c * x - s * y; t[i][b] = s * x + c * y; }
            for (int i = 0; i < d; i++) { const double x = t[a][i], y = t[b][i]; t[a][i] = c * x - s * y; t[b][i] = s * x + c * y; }
        }
        bool zero = false;
        for (int a = 0; a < d; a++) {
            const double x = t[a][a] / size;
            if (std::fabs(x) < 1e-7) zero = true;
            else if (x > 0) up = false; else down = false;
        }
        if (!up && !down) e.type = Extreme::Saddle;
        else if (!zero) e.type = up ? Extreme::Maximum : Extreme::Minimum;
    }

    // Many places with the same value are a curve or a surface where f does not change. One of them is enough
    void families() {
        std::vector<Extreme> out;
        const auto alike = [](const Extreme& a, const Extreme& b) { return a.type == Extreme::Unknown && b.type == Extreme::Unknown && !a.singular && !b.singular && std::fabs(a.value - b.value) < 1e-8 * (1 + std::fabs(b.value)); };
        for (const Extreme& e : found_) {
            Extreme* same = nullptr;
            if (std::count_if(found_.begin(), found_.end(), [&](const Extreme& o) { return alike(o, e); }) > 5) for (Extreme& o : out) if (alike(o, e)) { same = &o; break; }
            if (!same) { out.push_back(e); continue; }
            same->equal++;
            for (const double x : e.place) same->place.push_back(x);
            // They only stay when they are the same in all the places
            bool equal = same->multipliers.size() == e.multipliers.size();
            for (size_t k = 0; equal && k < e.multipliers.size(); k++) equal = same->multipliers[k].first == e.multipliers[k].first && std::fabs(same->multipliers[k].second - e.multipliers[k].second) < 1e-7;
            if (!equal) same->multipliers.clear();
        }
        for (Extreme& e : out) if (e.equal) {    // the one that is easier to read
            size_t best = 0;
            double least = INFINITY;
            for (size_t i = 0; i < e.place.size(); i += n_) { double c = 0; for (int k = 0; k < n_; k++) c += std::fabs(e.place[i + k] - std::round(e.place[i + k])); if (c < least - 1e-9) { least = c; best = i; } }
            e.place = std::vector<double>(e.place.begin() + best, e.place.begin() + best + n_);
        }
        found_ = std::move(out);
    }

    // The second derivatives do not decide, as in x^4: it compares with places around it that satisfy the restrictions
    void sample(Extreme& e) const {
        std::vector<int> equal;
        for (int i = 0; i < (int)restrictions_.size(); i++) if (!restrictions_[i].inequality) equal.push_back(i);
        double far = 1;
        for (const double x : e.place) far = std::max(far, std::fabs(x));
        bool above = false, below = false, some = false;
        for (const double size : {1e-2, 1e-3}) {
            std::vector<Vector> at;
            for (int i = 1; i <= 200; i++) {
                Vector p{};
                double x = i * 0.61803398875, y = i * 0.7548776662, z = i * 0.5698402910;
                const double d[3] = {2 * (x - std::floor(x)) - 1, 2 * (y - std::floor(y)) - 1, 2 * (z - std::floor(z)) - 1};
                for (int k = 0; k < n_; k++) p[k] = e.place[k] + size * far * d[k];
                at.push_back(p);
            }
            project(at, equal);
            std::vector<char> good(at.size(), 1);
            for (int i = 0; i < (int)restrictions_.size(); i++) {
                const std::vector<Jet> g = jets(local_[i + 1], at, false);
                for (size_t p = 0; p < at.size(); p++) if (!(restrictions_[i].inequality ? g[p].value <= 1e-12 : std::fabs(g[p].value) < 1e-14)) good[p] = 0;
            }
            const std::vector<Jet> f = jets(local_[0], at, false);
            for (size_t p = 0; p < at.size(); p++) {
                double d = 0;
                for (int k = 0; k < n_; k++) d = std::max(d, std::fabs(at[p][k] - e.place[k]));
                if (!good[p] || !std::isfinite(f[p].value) || d > 4 * size * far || d < 0.1 * size * far) continue;
                some = true;
                const double x = f[p].value - e.value / local_[0].scale, tiny = 1e-13 * (1 + std::fabs(e.value / local_[0].scale));
                above = above || x > tiny; below = below || x < -tiny;
            }
        }
        if (some && above != below) e.type = above ? Extreme::Minimum : Extreme::Maximum;
        else if (above && below) e.type = Extreme::Saddle;
    }
};

} // namespace

Extremes findExtremes(const NodePtr& f, const std::vector<Restriction>& restrictions, const std::vector<std::string>& names, const Values& constants, const Functions& functions) {
    return Search(f, restrictions, names, constants, functions).run();
}
