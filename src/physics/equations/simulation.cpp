// The equations in time: the grid, the steps, and the frames that are kept. See simulation.h
#include "physics/equations/simulation.h"
#include "language/tape.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <set>
#include <sstream>

using State = std::vector<double>;

// ------------------------------------------------------------------ Options and request

std::string SimulationOptions::text() const {
    const SimulationOptions normal;
    std::ostringstream out;
    const auto clean = [](std::string s) { for (char& c : s) if (c == ' ') c = '~'; return s; };
    const auto number = [&](const char* name, double v, double usual) { if (v != usual) out << name << '=' << v << ' '; };
    number("dimensions", dimensions, normal.dimensions); number("points", points, normal.points); number("plane", plane, normal.plane);
    number("rods", rods, normal.rods); number("slice", slice, normal.slice);
    number("volume", volume, normal.volume); number("cut", cut, normal.cut); number("opacity", opacity, normal.opacity); number("colors", colors, normal.colors);
    for (const auto& [name, value] : {std::pair<const char*, const std::string*>{"low", &low}, {"high", &high}, {"time", &time}, {"at", &at}, {"rate", &rate}}) if (!value->empty()) out << name << '=' << clean(*value) << ' ';
    return out.str();
}

void SimulationOptions::set(const std::string& name, const std::string& value) {
    const double number = std::atof(value.c_str());
    std::string text = value;
    for (char& c : text) if (c == '~') c = ' ';
    if (name == "dimensions") dimensions = std::clamp((int)number, 1, 3);
    else if (name == "points") points = number <= 0 ? 0 : std::clamp((int)number, 5, 2001);
    else if (name == "plane") plane = number != 0;
    else if (name == "rods") rods = number != 0;
    else if (name == "slice") slice = std::clamp((int)number, 0, 2);
    else if (name == "volume") volume = number != 0;
    else if (name == "cut") cut = number != 0;
    else if (name == "opacity") opacity = std::clamp(std::isfinite(number) ? number : 0.5, 0.0, 1.0);
    else if (name == "colors") colors = number != 0;
    else if (name == "rate") rate = text;
    else if (name == "low") low = text;
    else if (name == "high") high = text;
    else if (name == "time") time = text;
    else if (name == "at") at = text;
}

void SimulationRequest::makeKey() {
    std::ostringstream out;
    out.precision(17);
    out << dimensions << ' ' << low << ' ' << high << ' ' << seconds << ' ' << points;
    const auto put = [&](const NodePtr& n) { out << '|' << (n ? contentOf(n, constants, functions) : "0"); };
    for (const Equation& e : equations) {
        out << "\n" << e.id << ' ' << e.name << ' ' << e.order;
        put(e.right);
        for (const NodePtr& n : e.start) put(n);
        for (const Side& s : e.sides) { out << ' ' << s.edge; put(s.value); }
    }
    for (const Measure& m : measures) { out << "\n" << m.id << ' ' << m.name << ' ' << m.restriction; for (const NodePtr& n : m.parts) put(n); }
    if (mechanics) out << "\n" << mechanics->content(constants, functions);
    key = out.str();
}

// ------------------------------------------------------------------ The equations on the grid

class Evolution {
public:
    explicit Evolution(Simulation& s);
    void run();

private:
    Simulation& s_;
    const SimulationRequest& r_;
    const int size_, dims_;
    const size_t cells_;
    size_t blocks_ = 0;                          // unknowns: u, u_t...
    struct Wanted { std::string name; int block; std::vector<std::pair<int, int>> operations; State values; };    // operations: axis and order
    std::vector<Wanted> wanted_;                 // derivatives in space
    std::vector<std::string> names_;             // inputs of the tapes: x, y, z, t, the unknowns and the derivatives
    std::vector<std::shared_ptr<const Tape>> right_, measures_;
    std::vector<int> first_;                     // block of each equation
    State coordinates_[3], times_;
    // Points whose value is given
    struct Given { int equation; std::vector<size_t> cells; State places[3], values; std::shared_ptr<const Tape> tape; bool moves; };
    std::vector<Given> given_;
    std::vector<std::array<std::shared_ptr<const Tape>, 2>> slopes_;
    std::vector<std::array<double, 2>> slope_;
    State work_;
    double smooth_ = 0;                          // see smooth()
    std::unique_ptr<Motion> motion_;

    std::shared_ptr<const Tape> compile(const NodePtr& node, const std::vector<std::string>& inputs) const;
    void calculate(const Tape& tape, const std::vector<const double*>& inputs, size_t count, double* out) const;
    std::vector<const double*> inputs(double t, const State& y);
    void prepare(double t, State& y);            // writes the given values
    void differentiate(const double* u, double* out, int axis, int order, const SimulationRequest::Equation& e, int equation, bool again) const;
    void derivatives(const State& y);
    void slope(double t, State& y, State& out);
    void smooth(const State& y, State& out) const;
    void store(int frame, double t, State& y);
    size_t total() const { return blocks_ * cells_; }
    double errorOf(const State& e, const State& a, const State& b, const State& f, double h, double tolerance) const;
    void explicitSteps(State& y);
    void motionSteps(State& y);
    void stabilizedSteps(State& y, double radius);
    double radius(double t, const State& y, const State& f, bool* parabolic);
};

std::shared_ptr<const Tape> Evolution::compile(const NodePtr& node, const std::vector<std::string>& inputs) const {
    const auto tape = Tape::build(node, r_.constants, r_.functions, inputs);
    if (!tape) throw ExpressionError("This formula cannot be used here. Integrals and very long sums are not supported");
    if (tape->complex()) throw ExpressionError("The formula must be real. Write the real and the imaginary part as two equations");
    return tape;
}

Evolution::Evolution(Simulation& s) : s_(s), r_(s.request), size_(s.size), dims_(r_.dimensions), cells_(s.cells) {
    names_ = {"x", "y", "z", "t"};
    for (const auto& e : r_.equations) for (std::string& n : names_) if (n == e.name) n = "place " + n;      // x'' = -x, without space
    for (const auto& e : r_.equations) {
        first_.push_back((int)blocks_);
        for (int k = 0; k < e.order; k++) names_.push_back(e.name + (k ? (e.name.find('_') == std::string::npos ? "_" : "") + std::string(k, 't') : ""));
        blocks_ += e.order;
    }
    // The derivatives that the formulas use
    std::set<std::string> used;
    for (const auto& e : r_.equations) if (e.right) collectVariables(e.right, used, &r_.functions);
    for (const auto& m : r_.measures) for (const NodePtr& p : m.parts) if (p) collectVariables(p, used, &r_.functions);
    for (const std::string& name : used) for (size_t i = 0; i < r_.equations.size(); i++) {
        const auto& e = r_.equations[i];
        if (name.rfind(e.name, 0) != 0) continue;
        std::string rest = name.substr(e.name.size());
        if (e.name.find('_') == std::string::npos) { if (rest.size() < 2 || rest[0] != '_') continue; rest.erase(0, 1); }
        const size_t space = rest.find_first_not_of('t');
        if (space == std::string::npos || rest.find_first_not_of("xyz", space) != std::string::npos || (int)space >= e.order) continue;
        Wanted w{name, first_[i] + (int)space, {}, State(cells_)};
        for (size_t k = space; k < rest.size(); k++) {
            const int axis = rest[k] - 'x';
            if (!w.operations.empty() && w.operations.back().first == axis && w.operations.back().second == 1) w.operations.back().second = 2;
            else w.operations.push_back({axis, 1});
        }
        wanted_.push_back(std::move(w));
        break;
    }
    for (const Wanted& w : wanted_) names_.push_back(w.name);
    for (const auto& e : r_.equations) right_.push_back(e.right ? compile(e.right, names_) : nullptr);
    for (const auto& m : r_.measures) for (const NodePtr& p : m.parts) measures_.push_back(p ? compile(p, names_) : nullptr);

    for (int a = 0; a < 3; a++) {
        coordinates_[a].assign(cells_, 0);
        const size_t stride = a == 0 ? 1 : a == 1 ? size_ : (size_t)size_ * size_;
        if (a < dims_) for (size_t c = 0; c < cells_; c++) coordinates_[a][c] = s_.place((int)(c / stride % size_));
    }
    times_.resize(cells_);
    work_.resize(cells_);
    slopes_.resize(r_.equations.size());
    slope_.assign(r_.equations.size(), {0, 0});
    const std::vector<std::string> places = {"x", "y", "z", "t"};
    if (dims_) for (size_t i = 0; i < r_.equations.size(); i++) for (int k = 0; k < (dims_ == 1 ? 2 : 1); k++) {
        const auto& side = r_.equations[i].sides[k];
        if (side.edge == SimulationRequest::Slope) { if (side.value) slopes_[i][k] = compile(side.value, places); }
        if (side.edge != SimulationRequest::Fixed) continue;
        Given g;
        g.equation = (int)i;
        for (size_t c = 0; c < cells_; c++) {
            bool on = false;
            size_t rest = c;
            for (int a = 0; a < dims_; a++, rest /= size_) { const int x = (int)(rest % size_); on = on || (dims_ == 1 ? x == (k ? size_ - 1 : 0) : x == 0 || x == size_ - 1); }
            if (!on) continue;
            g.cells.push_back(c);
            for (int a = 0; a < 3; a++) g.places[a].push_back(coordinates_[a][c]);
        }
        g.values.assign(g.cells.size(), 0);
        g.moves = true;
        if (side.value) g.tape = compile(side.value, places);
        given_.push_back(std::move(g));
    }
    // The ones that do not depend on the time are calculated once
    for (Given& g : given_) {
        std::set<std::string> names;
        const auto& side = r_.equations[g.equation].sides[dims_ == 1 && g.cells[0] ? 1 : 0];
        if (side.value) collectVariables(side.value, names, &r_.functions);
        if (g.tape) { const State zero(g.cells.size(), 0); calculate(*g.tape, {g.places[0].data(), g.places[1].data(), g.places[2].data(), zero.data()}, g.cells.size(), g.values.data()); }
        g.moves = names.count("t") > 0;
    }
}

// Real values, or NaN
void Evolution::calculate(const Tape& tape, const std::vector<const double*>& inputs, size_t count, double* out) const {
    const auto block = [&](size_t from) {
        const int n = (int)std::min<size_t>(Tape::BLOCK, count - from);
        std::vector<const double*> in(inputs);
        for (const double*& p : in) p += from;
        if (!tape.run(in.data(), n, out + from, nullptr)) {
            // Only the points without a real value are lost
            for (int i = 0; i < n; i++) {
                std::vector<const double*> one(in);
                for (const double*& p : one) p += i;
                if (!tape.run(one.data(), 1, out + from + i, nullptr)) out[from + i] = NAN;
            }
        }
    };
    const size_t blocks = (count + Tape::BLOCK - 1) / Tape::BLOCK;
    if (count < 8192) { for (size_t b = 0; b < blocks; b++) block(b * Tape::BLOCK); return; }
    const int parts = 16;
    parallelFor(parts, [&](int k) { for (size_t b = blocks * k / parts; b < blocks * (k + 1) / parts; b++) block(b * Tape::BLOCK); });
}

std::vector<const double*> Evolution::inputs(double t, const State& y) {
    std::fill(times_.begin(), times_.end(), t);
    std::vector<const double*> in = {coordinates_[0].data(), coordinates_[1].data(), coordinates_[2].data(), times_.data()};
    for (size_t b = 0; b < blocks_; b++) in.push_back(y.data() + b * cells_);
    for (const Wanted& w : wanted_) in.push_back(w.values.data());
    return in;
}

void Evolution::prepare(double t, State& y) {
    for (Given& g : given_) {
        if (g.moves && g.tape) { const State now(g.cells.size(), t); calculate(*g.tape, {g.places[0].data(), g.places[1].data(), g.places[2].data(), now.data()}, g.cells.size(), g.values.data()); }
        double* u = y.data() + first_[g.equation] * cells_;
        for (size_t i = 0; i < g.cells.size(); i++) u[g.cells[i]] = g.values[i];
        for (int k = 1; k < r_.equations[g.equation].order; k++) for (const size_t c : g.cells) y[(first_[g.equation] + k) * cells_ + c] = 0;
    }
    const double zero = 0;
    for (size_t i = 0; i < slopes_.size(); i++) for (int k = 0; k < 2; k++) if (slopes_[i][k]) calculate(*slopes_[i][k], {&zero, &zero, &zero, &t}, 1, &slope_[i][k]);
}

// Central differences along one axis. again: u is already a derivative, whose sides are not known
void Evolution::differentiate(const double* u, double* out, int axis, int order, const SimulationRequest::Equation& e, int equation, bool again) const {
    const size_t stride = axis == 0 ? 1 : axis == 1 ? size_ : (size_t)size_ * size_, group = stride * size_;
    const double h = s_.step, f = order == 1 ? 0.5 / h : 1 / (h * h);
    const int n = size_;
    const SimulationRequest::Edge edges[] = {e.sides[0].edge, dims_ == 1 ? e.sides[1].edge : e.sides[0].edge};
    // With more dimensions the slope is counted to the outside
    const double slopes[] = {dims_ == 1 ? slope_[equation][0] : -slope_[equation][0], dims_ == 1 ? slope_[equation][1] : slope_[equation][0]};
    const auto middle = [&](const double* a, double* o, size_t count) {
        if (order == 1) for (size_t i = 0; i < count; i++) o[i] = f * (a[i + stride] - a[(ptrdiff_t)i - (ptrdiff_t)stride]);
        else for (size_t i = 0; i < count; i++) o[i] = f * (a[i + stride] - 2 * a[i] + a[(ptrdiff_t)i - (ptrdiff_t)stride]);
    };
    const auto groups = [&](size_t from, size_t to) {
        for (size_t g = from; g < to; g++) {
            const double* a = u + g * group;
            double* o = out + g * group;
            middle(a + stride, o + stride, group - 2 * stride);
            for (size_t i = 0; i < stride; i++) for (int k = 0; k < 2; k++) {
                const size_t here = i + (k ? (n - 1) * stride : 0);
                const ptrdiff_t in = k ? -(ptrdiff_t)stride : (ptrdiff_t)stride;         // to the inside
                const double v = a[here], one = a[here + in], two = a[here + 2 * in], sign = k ? -1 : 1;
                if (edges[k] == SimulationRequest::Loop) {
                    const double other = a[i + (k ? 0 : (n - 1) * stride)];
                    o[here] = order == 1 ? sign * f * (one - other) : f * (one - 2 * v + other);
                } else if (edges[k] == SimulationRequest::Slope && !again) {
                    o[here] = order == 1 ? slopes[k] : f * 2 * (one - v - sign * h * slopes[k]);
                } else if (order == 1) o[here] = sign * f * (-3 * v + 4 * one - two);
                else o[here] = 2 * o[here + in] - o[here + 2 * in];                 // it continues straight
            }
        }
    };
    groups(0, cells_ / group);
}

void Evolution::derivatives(const State& y) {
    const auto one = [&](int k) {
        Wanted& w = wanted_[k];
        size_t equation = 0;
        while (equation + 1 < first_.size() && first_[equation + 1] <= w.block) equation++;
        const auto& e = r_.equations[equation];
        const double* from = y.data() + w.block * cells_;
        State before;
        for (size_t i = 0; i < w.operations.size(); i++) {
            if (i) {
                before = w.values;
                // A beam that only rests on its ends does not bend there
                if (i == 1 && w.operations[0] == std::pair<int, int>{0, 2} && dims_ == 1) for (int k = 0; k < 2; k++) if (e.sides[k].edge == SimulationRequest::Fixed) before[k ? size_ - 1 : 0] = 0;
                from = before.data();
            }
            differentiate(from, w.values.data(), w.operations[i].first, w.operations[i].second, e, (int)equation, i > 0);
        }
    };
    if (cells_ * wanted_.size() > 20000) parallelFor((int)wanted_.size(), one);
    else for (int k = 0; k < (int)wanted_.size(); k++) one(k);
}

void Evolution::slope(double t, State& y, State& out) {
    s_.evaluations_++;
    Background::spend((long)(total() / 4 + 1));
    prepare(t, y);
    derivatives(y);
    const auto in = inputs(t, y);
    for (size_t i = 0; i < r_.equations.size(); i++) {
        const int order = r_.equations[i].order;
        const size_t b = first_[i] * cells_;
        if (order > 1) std::copy(y.begin() + b + cells_, y.begin() + b + order * cells_, out.begin() + b);
        calculate(*right_[i], in, cells_, out.data() + b + (order - 1) * cells_);
    }
    if (smooth_ > 0) smooth(y, out);
    for (const Given& g : given_) for (int k = 0; k < r_.equations[g.equation].order; k++) for (const size_t c : g.cells) out[(first_[g.equation] + k) * cells_ + c] = 0;
}

// With only first derivatives, as in the equations of Maxwell, central differences do not see a value that alternates from one point
// to the next one, so any corner leaves a saw that never ends. A very small fourth difference removes it (Kreiss and Oliger). It is of
// order h^3, less than the error of the differences
void Evolution::smooth(const State& y, State& out) const {
    for (size_t i = 0; i < r_.equations.size(); i++) if (r_.equations[i].order == 1) for (int a = 0; a < dims_; a++) {
        const size_t stride = a == 0 ? 1 : a == 1 ? size_ : (size_t)size_ * size_, group = stride * size_, b = first_[i] * cells_;
        const bool loop = r_.equations[i].sides[0].edge == SimulationRequest::Loop;
        for (size_t g = 0; g < cells_; g += group) for (int x = loop ? 0 : 2; x < (loop ? size_ : size_ - 2); x++) {
            const auto row = [&](int k) { return y.data() + b + g + (size_t)(k < 0 ? k + size_ : k >= size_ ? k - size_ : k) * stride; };
            const double *l2 = row(x - 2), *l1 = row(x - 1), *here = row(x), *r1 = row(x + 1), *r2 = row(x + 2);
            double* o = out.data() + b + g + x * stride;
            for (size_t i2 = 0; i2 < stride; i2++) o[i2] -= smooth_ * (l2[i2] - 4 * l1[i2] + 6 * here[i2] - 4 * r1[i2] + r2[i2]);
        }
    }
}

void Evolution::store(int frame, double t, State& y) {
    prepare(t, y);
    std::vector<float>& f = s_.frames_[frame];
    f.resize(s_.series.size() * cells_);
    std::transform(y.begin(), y.end(), f.begin(), [](double v) { return (float)v; });
    if (!measures_.empty()) {
        derivatives(y);
        const auto in = inputs(t, y);
        std::vector<double> multipliers;
        std::vector<int> restrictions;
        if (motion_ && !r_.mechanics->restrictions.empty()) {
            State q, v;
            for (size_t b = 0; b < blocks_; b += 2) { q.push_back(y[b]); v.push_back(y[b + 1]); }
            multipliers = motion_->multipliers(t, q, v);
        }
        for (const auto& m : r_.measures) for (size_t p = 0; p < m.parts.size(); p++) restrictions.push_back(m.restriction);
        for (size_t m = 0; m < measures_.size(); m++) {
            if (measures_[m]) calculate(*measures_[m], in, cells_, work_.data());
            else work_[0] = restrictions[m] >= 0 && restrictions[m] < (int)multipliers.size() ? multipliers[restrictions[m]] : NAN;
            std::transform(work_.begin(), work_.end(), f.begin() + (blocks_ + m) * cells_, [](double v) { return (float)v; });
        }
    }
    auto& l = s_.limits_[frame];
    for (size_t s = 0; s < s_.series.size(); s++) {
        float low = INFINITY, high = -INFINITY;
        for (size_t c = 0; c < cells_; c++) if (const float v = f[s * cells_ + c]; std::isfinite(v)) { low = std::min(low, v); high = std::max(high, v); }
        l.push_back({low, high});
    }
    s_.ready_.store(frame + 1, std::memory_order_release);
    Background::progress((double)frame / std::max(s_.count - 1, 1));
    Background::changed();
}

// Less than 1 is good. Each unknown is compared with its own size
double Evolution::errorOf(const State& e, const State& a, const State& b, const State& f, double h, double tolerance) const {
    double worst = 0;
    for (size_t k = 0; k < blocks_; k++) {
        double size = 0, sum = 0;
        for (size_t i = k * cells_; i < (k + 1) * cells_; i++) { size = std::max(size, std::max(std::max(std::fabs(a[i]), std::fabs(b[i])), std::fabs(h * f[i]))); sum += e[i] * e[i]; }
        if (std::isnan(sum)) return NAN;
        if (sum > 0) worst = std::max(worst, std::sqrt(sum / cells_) / (tolerance * size + 1e-300));
    }
    return worst;
}

static ExpressionError stopped(double t, bool first) {
    char text[120];
    if (first) std::snprintf(text, sizeof text, "The equation has no real value at the start");
    else std::snprintf(text, sizeof text, "The solution grows without a limit, or stops being real, near t = %.4g", t);
    return ExpressionError(text);
}

// Dormand and Prince, of order 5, that changes its step to keep the error small. Also for waves
void Evolution::explicitSteps(State& y) {
    static const double c[] = {0, 1 / 5.0, 3 / 10.0, 4 / 5.0, 8 / 9.0, 1, 1};
    static const double a[7][6] = {{}, {1 / 5.0}, {3 / 40.0, 9 / 40.0}, {44 / 45.0, -56 / 15.0, 32 / 9.0}, {19372 / 6561.0, -25360 / 2187.0, 64448 / 6561.0, -212 / 729.0},
        {9017 / 3168.0, -355 / 33.0, 46732 / 5247.0, 49 / 176.0, -5103 / 18656.0}, {35 / 384.0, 0, 500 / 1113.0, 125 / 192.0, -2187 / 6784.0, 11 / 84.0}};
    static const double e[] = {71 / 57600.0, 0, -71 / 16695.0, 71 / 1920.0, -17253 / 339200.0, 22 / 525.0, -1 / 40.0};
    s_.method_ = "Dormand-Prince, order 5";
    const double tolerance = dims_ ? 1e-5 : 1e-9, all = r_.seconds;
    std::vector<State> k(7, State(total()));
    State next(total()), error(total());
    double t = 0, h = all / 1000, largest = 0;
    // A slope that jumps when the solution crosses a value, such as the one of a diode that stops, has no error as small as the
    // tolerance near 0. A step so short that nothing changes goes to the other side
    const auto crosses = [&](double step) {
        if (dims_ || step > 1e-10 * all) return false;
        double most = 0;
        for (size_t n = 0; n < y.size(); n++) { most = std::max(most, std::fabs(next[n] - y[n])); largest = std::max(largest, std::fabs(y[n])); }
        return most <= 1e-7 * largest;                // false with NaN
    };
    slope(0, y, k[0]);
    for (const double v : k[0]) if (!std::isfinite(v)) throw stopped(0, true);
    for (int frame = 1; frame < s_.count; frame++) {
        const double end = s_.time(frame);
        while (t < end) {
            const bool last = t + h * 1.0001 >= end;
            const double step = last ? end - t : h;
            for (int i = 1; i < 7; i++) {
                next = y;
                for (int j = 0; j < i; j++) if (a[i][j] != 0) { const double f = step * a[i][j]; const double* from = k[j].data(); for (size_t n = 0; n < next.size(); n++) next[n] += f * from[n]; }
                slope(t + c[i] * step, next, k[i]);
            }
            std::fill(error.begin(), error.end(), 0.0);
            for (int j = 0; j < 7; j++) if (e[j] != 0) { const double f = step * e[j]; for (size_t n = 0; n < error.size(); n++) error[n] += f * k[j][n]; }
            const double wrong = errorOf(error, y, next, k[0], step, tolerance);
            s_.steps_++;
            if (wrong <= 1 || (std::isfinite(wrong) && crosses(step))) {
                t = last ? end : t + step;
                y.swap(next);
                k[0].swap(k[6]);
                const double larger = step * std::clamp(0.9 * std::pow(std::max(wrong, 1e-10), -0.2), 0.3, 5.0);
                h = last ? std::max(h, larger) : larger;
            } else h = step * (std::isfinite(wrong) ? std::clamp(0.9 * std::pow(wrong, -0.2), 0.1, 0.9) : 0.1);
            if (h < 1e-13 * all) throw stopped(t, false);
        }
        store(frame, end, y);
    }
}

// The movement of L or H. The unknowns are in pairs: a coordinate, and its speed or its momentum
void Evolution::motionSteps(State& y) {
    const Mechanics& m = *r_.mechanics;
    s_.method_ = m.hamiltonian ? "Symplectic, order 6" : "Variational, order 6";
    State q, v;
    const auto put = [&] { for (size_t i = 0; i < q.size(); i++) { y[2 * i] = q[i]; y[2 * i + 1] = v[i]; } };
    for (size_t b = 0; b < blocks_; b += 2) { q.push_back(y[b]); v.push_back(y[b + 1]); }
    motion_ = std::make_unique<Motion>(m, r_.constants, r_.functions);
    s_.moved_ = motion_->begin(0, q, v);
    put();
    s_.energies_.resize(s_.count);
    s_.energies_[0] = motion_->energy(0, q, v);
    if (!std::isfinite(s_.energies_[0])) throw stopped(0, true);
    store(0, 0, y);
    for (int frame = 1; frame < s_.count; frame++) {
        if (frame % 16 == 0) Background::spend(1000);
        motion_->advance(s_.time(frame - 1), s_.time(frame), q, v);
        put();
        s_.energies_[frame] = motion_->energy(s_.time(frame), q, v);
        s_.steps_ = motion_->steps; s_.evaluations_ = motion_->evaluations;
        store(frame, s_.time(frame), y);
    }
}

// Largest number that multiplies a small change of y in its slope, by the method of the powers. parabolic: that it decreases, as heat does
double Evolution::radius(double t, const State& y, const State& f, bool* parabolic) {
    State v(total()), moved, w(total()), before;
    unsigned int random = 12345;
    double size = 0;
    for (const double x : y) size = std::max(size, std::fabs(x));
    const double small = 1e-6 * std::max(size, 1e-6);
    for (double& x : v) { random = random * 1664525u + 1013904223u; x = (random >> 16) / 32768.0 - 1; }
    for (const Given& g : given_) for (int k = 0; k < r_.equations[g.equation].order; k++) for (const size_t c : g.cells) v[(first_[g.equation] + k) * cells_ + c] = 0;
    const auto dot = [](const State& a, const State& b) { double s = 0; for (size_t i = 0; i < a.size(); i++) s += a[i] * b[i]; return s; };
    double result = 0, twice = 0, once = 0;
    State first;
    for (int i = 0; i < 60; i++) {
        double length = std::sqrt(dot(v, v) / v.size());
        if (!(length > 0) || !std::isfinite(length)) break;
        for (double& x : v) x /= length;
        moved = y;
        for (size_t n = 0; n < v.size(); n++) moved[n] += small * v[n];
        slope(t, moved, w);
        for (size_t n = 0; n < w.size(); n++) w[n] = (w[n] - f[n]) / small;
        const double now = std::sqrt(dot(w, w) / w.size());
        if (i % 2 == 0) { first = v; once = dot(v, w); before = w; }
        else {
            // Two times the same change: positive when it is real, and negative when it turns, as in a wave
            twice = dot(first, w);
            const double r = std::sqrt(now * std::sqrt(dot(before, before) / before.size()));
            const bool same = std::fabs(r - result) < 0.01 * r;
            result = r;
            if (parabolic) *parabolic = twice > 0.5 * std::sqrt(dot(w, w) * dot(first, first)) && once < 0;
            if (same && i > 8) break;
        }
        v = w;
    }
    return 1.15 * result;
}

// Runge, Kutta and Chebyshev, of order 2 (Sommeijer, Shampine and Verwer, 1998). With s evaluations its step can be about 0.65 s^2 / radius,
// when with FTCS it is 2 / radius for each one
void Evolution::stabilizedSteps(State& y, double radius) {
    s_.method_ = "Runge-Kutta-Chebyshev, order 2";
    const double tolerance = 1e-5, all = r_.seconds;
    const size_t n = total();
    State f0(n), f(n), one(n), two(n), now(n), f1(n), error(n);
    double t = 0, h = std::min(all / 1000, 10 / radius);
    slope(0, y, f0);
    int since = 0;
    for (int frame = 1; frame < s_.count; frame++) {
        const double end = s_.time(frame);
        while (t < end) {
            if (++since > 25) { since = 0; State copy = y; radius = this->radius(t, copy, f0, nullptr); }
            const int most = 300;
            h = std::min(h, 0.65 * most * most / radius);
            const bool last = t + h * 1.0001 >= end;
            const double step = last ? end - t : h;
            const int s = std::max(2, 1 + (int)std::sqrt(1 + 1.54 * step * radius));
            const double w0 = 1 + 2 / (13.0 * s * s), root = w0 * w0 - 1, angle = s * std::log(w0 + std::sqrt(root));
            const double w1 = std::sinh(angle) * root / (std::cosh(angle) * s * std::sqrt(root) - w0 * std::sinh(angle));
            double b1 = 1 / (4 * w0 * w0), b2 = b1, t1 = w0, t2 = 1, d1 = 1, d2 = 0, dd1 = 0, dd2 = 0, c1 = 0, c2 = 0;
            const double m1 = w1 * b1;
            for (size_t i = 0; i < n; i++) { two[i] = y[i]; one[i] = y[i] + step * m1 * f0[i]; }
            c1 = m1;
            for (int j = 2; j <= s; j++) {
                const double tj = 2 * w0 * t1 - t2, dj = 2 * w0 * d1 - d2 + 2 * t1, ddj = 2 * w0 * dd1 - dd2 + 4 * d1, bj = ddj / (dj * dj), a1 = 1 - t1 * b1;
                const double mu = 2 * w0 * bj / b1, nu = -bj / b2, more = 2 * w1 * bj / b1, gamma = -more * a1;
                slope(t + step * c1, one, f);
                const double k = 1 - mu - nu, fh = more * step, gh = gamma * step;
                for (size_t i = 0; i < n; i++) now[i] = k * y[i] + mu * one[i] + nu * two[i] + fh * f[i] + gh * f0[i];
                const double cj = mu * c1 + nu * c2 + more + gamma;
                two.swap(one); one.swap(now);
                b2 = b1; b1 = bj; t2 = t1; t1 = tj; d2 = d1; d1 = dj; dd2 = dd1; dd1 = ddj; c2 = c1; c1 = cj;
            }
            slope(t + step, one, f1);
            for (size_t i = 0; i < n; i++) error[i] = 0.8 * (y[i] - one[i]) + 0.4 * step * (f0[i] + f1[i]);
            for (const Given& g : given_) for (int k = 0; k < r_.equations[g.equation].order; k++) for (const size_t c : g.cells) error[(first_[g.equation] + k) * cells_ + c] = 0;
            const double wrong = errorOf(error, y, one, f0, 0, tolerance);
            s_.steps_++;
            if (wrong <= 1) {
                t = last ? end : t + step;
                y.swap(one);
                f0.swap(f1);
                const double larger = step * std::clamp(0.8 * std::pow(std::max(wrong, 1e-10), -1 / 3.0), 0.3, 5.0);
                h = last ? std::max(h, larger) : larger;
            } else { h = step * (std::isfinite(wrong) ? std::clamp(0.8 * std::pow(wrong, -1 / 3.0), 0.1, 0.8) : 0.1); since = 100; }
            if (h < 1e-13 * all) throw stopped(t, false);
        }
        store(frame, end, y);
    }
}

void Evolution::run() {
    State y(total());
    std::vector<const double*> places = {coordinates_[0].data(), coordinates_[1].data(), coordinates_[2].data()};
    for (size_t i = 0; i < r_.equations.size(); i++) for (int k = 0; k < r_.equations[i].order; k++) {
        const NodePtr& node = r_.equations[i].start.at(k);
        if (node) calculate(*compile(node, {"x", "y", "z"}), places, cells_, y.data() + (first_[i] + k) * cells_);
    }
    for (const double v : y) if (!std::isfinite(v)) throw ExpressionError("The value at the start is not a real number in some place");
    if (r_.mechanics) { motionSteps(y); s_.last_ = y; return; }
    store(0, 0, y);
    State f(total());
    State copy = y;
    slope(0, copy, f);
    for (const double v : f) if (!std::isfinite(v)) throw stopped(0, true);
    bool parabolic = false;
    const double r = radius(0, copy, f, &parabolic);
    if (!parabolic && !wanted_.empty() && std::all_of(wanted_.begin(), wanted_.end(), [](const Wanted& w) { return w.operations.size() == 1 && w.operations[0].second == 1; })) smooth_ = 0.02 * r;
    // Only when the stability would need many more steps than the drawing
    if (parabolic && r * r_.seconds > 6.0 * s_.count) stabilizedSteps(y, r);
    else explicitSteps(y);
    s_.last_ = y;
}

// ------------------------------------------------------------------ Simulation

Simulation::Simulation(SimulationRequest r) : request(std::move(r)) {
    const int d = request.dimensions;
    static const int sizes[] = {1, 201, 81, 33}, frames[] = {4501, 301, 201, 101}, most[] = {1, 2001, 301, 81};
    size = d ? std::clamp(request.points ? request.points : sizes[d], 5, most[d]) : 1;
    for (int i = 0; i < d; i++) cells *= size;
    count = frames[d];
    const bool loop = d && std::any_of(request.equations.begin(), request.equations.end(), [](const auto& e) { return e.sides[0].edge == SimulationRequest::Loop; });
    step = d ? (request.high - request.low) / (loop ? size : size - 1) : 0;
    for (const auto& e : request.equations) for (int k = 0; k < e.order; k++) series.push_back({e.name + std::string(k, '\''), e.id, e.part + k, true});
    for (const auto& m : request.measures) for (size_t k = 0; k < m.parts.size(); k++) series.push_back({m.name, m.id, (int)k, false});
    frames_.resize(count);
    limits_.resize(count);
}

void Simulation::run() {
    try { Evolution(*this).run(); }
    catch (const ExpressionError& e) { error_ = e.what(); }
    finished_.store(true, std::memory_order_release);
}

double Simulation::at(double t, int s, size_t cell) const {
    const int n = ready();
    if (n < 1) return NAN;
    const double x = std::clamp(t / request.seconds * (count - 1), 0.0, (double)n - 1);
    const int k = std::min((int)x, std::max(n - 2, 0));
    const double a = frame(k, s)[cell];
    return n < 2 ? a : a + (frame(k + 1, s)[cell] - a) * (x - k);
}

std::pair<double, double> Simulation::limits(int s) const {
    double low = INFINITY, high = -INFINITY;
    for (int k = 0; k < ready(); k++) { low = std::min(low, (double)limits_[k][s].first); high = std::max(high, (double)limits_[k][s].second); }
    return {low, high};
}

// ------------------------------------------------------------------ Simulator

void Simulator::ask(const std::shared_ptr<const SimulationRequest>& request) {
    if (!request) { clear(); return; }
    // The next one is shown when it has the same part of the time as the last one, or all
    const auto show = [&] { if (next_ && next_ != now_ && (next_->finished() || !now_ || now_->series.size() != next_->series.size() || now_->cells != next_->cells)) now_ = next_; };
    show();
    if (next_ && next_->request.key == request->key) return;
    if (job_ && !job_->done()) {
        if (job_->seconds() < 3 && now_ && now_->series.size() == request->series()) return;      // so it also moves while a slider does
        job_->cancel();
    }
    next_ = std::make_shared<Simulation>(*request);
    job_ = Background::start([s = next_] { s->run(); Background::changed(); });
    show();
}

void Simulator::clear() {
    if (job_) job_->cancel();
    job_ = nullptr;
    next_ = nullptr;
    now_ = nullptr;
}
