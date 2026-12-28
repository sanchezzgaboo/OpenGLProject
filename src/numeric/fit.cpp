// Tables that are pasted, and fits: linear ones with QR, and the others with Levenberg and Marquardt. See fit.h
#include "numeric/fit.h"
#include "base/background.h"
#include "language/tape.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <mutex>
#include <numeric>
#include <random>

// ------------------------------------------------------------------ Text

Table tableFrom(const std::string& text) {
    std::vector<std::string> lines;
    std::string line;
    const bool oneLine = text.find('\n') == std::string::npos && text.find('\t') == std::string::npos && text.find(';') != std::string::npos;       // 1,2;3,4
    for (const char c : text + "\n") {
        if (c == '\n' || (oneLine && c == ';')) { if (line.find_first_not_of(" \t\r") != std::string::npos) lines.push_back(line); line.clear(); }
        else if (c != '\r') line += c;
    }
    if (lines.empty()) throw ExpressionError("There are no numbers");
    // How the columns are divided
    char between = ' ';
    bool comma = false;                                // decimal
    const auto have = [&](char c) { size_t n = 0; for (const std::string& l : lines) n += l.find(c) != std::string::npos; return 2 * n >= lines.size(); };
    if (have('\t')) { between = '\t'; comma = true; }
    else if (have(';')) { between = ';'; comma = true; }
    else if (have(',')) {
        // "1,5 2,3" has decimal commas, and "1, 5" or "1,5" two columns
        bool spaces = true;
        for (const std::string& l : lines) {
            size_t parts = 0;
            bool good = true;
            for (size_t i = 0; i < l.size();) {
                while (i < l.size() && l[i] == ' ') i++;
                size_t e = i, commas = 0;
                while (e < l.size() && l[e] != ' ') commas += l[e++] == ',';
                if (e > i) { parts++; good = good && commas <= 1 && l[i] != ',' && l[e - 1] != ','; }
                i = e;
            }
            spaces = spaces && parts > 1 && good;
        }
        if (spaces) comma = true; else between = ',';
    }
    Table t;
    for (size_t i = 0; i < lines.size(); i++) {
        std::vector<std::string> parts;
        std::string part;
        for (const char c : lines[i] + between) {
            if (c == between) { if (between != ' ' || !part.empty()) parts.push_back(part); part.clear(); } else if (c != ' ' || !part.empty()) part += c;
        }
        while (!parts.empty() && parts.back().empty()) parts.pop_back();
        std::vector<double> row;
        bool words = false;
        for (std::string& p : parts) {
            while (!p.empty() && p.back() == ' ') p.pop_back();
            std::string q = p;
            if (comma) std::replace(q.begin(), q.end(), ',', '.');
            for (size_t k; (k = q.find("\xE2\x88\x92")) != std::string::npos;) q.replace(k, 3, "-");
            char* end = nullptr;
            const double v = std::strtod(q.c_str(), &end);
            if (q.empty() || *end || !std::isfinite(v)) words = true;
            row.push_back(v);
        }
        if (words && t.cells.empty() && t.titles.empty()) { t.titles = parts; continue; }
        const std::string at = "Row " + std::to_string(i + 1);
        if (words) throw ExpressionError(at + " has something that is not a number: " + lines[i].substr(0, 40));
        if (!t.cols) t.cols = (int)row.size();
        if ((int)row.size() != t.cols) throw ExpressionError(at + " has " + std::to_string(row.size()) + (row.size() == 1 ? " number" : " numbers") + ", and the others have " + std::to_string(t.cols));
        t.cells.insert(t.cells.end(), row.begin(), row.end());
    }
    if (t.cells.empty()) throw ExpressionError("There are no numbers");
    if (t.cols > 12) throw ExpressionError("A table can have 12 columns or fewer");
    if (t.rows() > 100000) throw ExpressionError("A table can have 100000 rows or fewer");
    return t;
}
std::string tableText(const Table& t) {
    std::string s;
    char n[40];
    for (size_t i = 0; i < t.cells.size(); i++) {
        for (int d = 6; d <= 17; d++) { std::snprintf(n, sizeof n, "%.*g", d, t.cells[i]); if (std::strtod(n, nullptr) == t.cells[i]) break; }
        s += n;
        if (i + 1 < t.cells.size()) s += (i + 1) % (size_t)t.cols ? ',' : ';';
    }
    return s;
}

namespace {
std::mutex tablesMutex;
std::map<std::string, std::shared_ptr<const Table>> tables;
}
std::string keepTable(const std::string& text) {
    const std::string name = "table " + std::to_string(text.size()) + " " + std::to_string(std::hash<std::string>()(text));
    const std::lock_guard<std::mutex> lock(tablesMutex);
    if (!tables.count(name)) {
        if (tables.size() > 300) tables.clear();       // the ones that are used come back with the next change
        tables[name] = std::make_shared<Table>(tableFrom(text));
    }
    return name;
}
std::shared_ptr<const Table> keptTable(const std::string& name) {
    const std::lock_guard<std::mutex> lock(tablesMutex);
    const auto it = tables.find(name);
    return it == tables.end() ? nullptr : it->second;
}

// ------------------------------------------------------------------ The nearest formula

namespace {

using Matrix = Eigen::MatrixXd;
using Vector = Eigen::VectorXd;

class Fitter {
public:
    Fitter(const NodePtr& f, const std::vector<std::string>& letters, const std::vector<double>& cells, int cols, const Values& known, const Functions& functions)
        : f_(f), letters_(letters), known_(known), functions_(functions), cols_(cols), rows_(cells.size() / (size_t)cols) {
        for (int c = 0; c < cols; c++) { columns_.emplace_back(rows_); for (size_t i = 0; i < rows_; i++) columns_.back()[i] = cells[i * (size_t)cols + (size_t)c]; }
        inputs_ = cols == 2 ? std::vector<std::string>{"x"} : cols == 3 ? std::vector<std::string>{"x", "y"} : std::vector<std::string>{"x", "y", "z"};
        inputs_.insert(inputs_.end(), letters.begin(), letters.end());
        Values k = known;
        for (const std::string& l : letters) k.erase(l);
        known_ = k;
        tape_ = Tape::build(f, k, functions, inputs_);
        if (tape_ && tape_->complex()) tape_ = nullptr;
    }

    Fit solve() {
        const size_t n = letters_.size();
        if (rows_ < n) throw ExpressionError("The table has " + std::to_string(rows_) + " points, and " + std::to_string(n) + " letters need at least the same number");
        // Some of the points are enough for the search
        const size_t most = 250;
        some_.clear();
        for (size_t i = 0; i < std::min(rows_, most); i++) some_.push_back(rows_ <= most ? i : i * (rows_ - 1) / (most - 1));
        all_.resize(rows_);
        std::iota(all_.begin(), all_.end(), 0);
        findLinear();
        Vector best;
        double least = INFINITY;
        const auto offer = [&](const Vector& p, double s) { if (s < least) { least = s; best = p; } };
        if (other_.empty()) { Vector p = Vector::Ones((long)n); double s = 0; if (linear(p, all_, s)) offer(p, s); }
        else {
            std::vector<std::pair<double, Vector>> starts;
            search(starts);
            std::sort(starts.begin(), starts.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
            // The best ones that are not neighbours
            std::vector<Vector> used;
            for (const auto& [s, p] : starts) {
                if (used.size() >= 14) break;
                const bool near = std::any_of(used.begin(), used.end(), [&, q = p](const Vector& u) { return std::all_of(other_.begin(), other_.end(), [&](int i) { return std::fabs(u[i] - q[i]) <= 0.15 * std::fabs(u[i]); }); });
                if (near && used.size() > 2) continue;
                used.push_back(p);
                Vector q = p;
                double s2 = 0;
                if (marquardt(q, some_, s2, 60)) { if (rows_ > most) marquardt(q, all_, s2, 40); offer(q, sumOf(q, all_)); }
            }
        }
        if (!std::isfinite(least)) throw ExpressionError("This formula has no real value at the points of the table");
        double s = 0;
        marquardt(best, all_, s, 300);
        return report(best);
    }

private:
    NodePtr f_;
    std::vector<std::string> letters_, inputs_;
    Values known_;
    const Functions& functions_;
    int cols_;
    size_t rows_;
    std::vector<std::vector<double>> columns_;         // the last one is the value
    std::shared_ptr<const Tape> tape_;
    std::vector<size_t> some_, all_;
    std::vector<int> linear_, other_;                  // places of the letters

    bool values(const Vector& p, const std::vector<size_t>& rows, Vector& out) const {
        out.resize((long)rows.size());
        const size_t places = (size_t)cols_ - 1;
        Background::spend((long)rows.size() * 4);
        if (tape_) {
            std::vector<std::vector<double>> in(inputs_.size(), std::vector<double>(Tape::BLOCK));
            std::vector<const double*> at;
            for (const auto& v : in) at.push_back(v.data());
            for (size_t k = 0; k < letters_.size(); k++) std::fill(in[places + k].begin(), in[places + k].end(), p[(long)k]);
            bool good = true;
            for (size_t i = 0; i < rows.size() && good; i += Tape::BLOCK) {
                const int n = (int)std::min<size_t>(Tape::BLOCK, rows.size() - i);
                for (size_t c = 0; c < places; c++) for (int k = 0; k < n; k++) in[c][(size_t)k] = columns_[c][rows[i + (size_t)k]];
                good = tape_->run(at.data(), n, out.data() + i, nullptr);
            }
            if (good) return out.allFinite();
        }
        Values v = known_;
        for (size_t k = 0; k < letters_.size(); k++) v[letters_[k]] = p[(long)k];
        for (size_t i = 0; i < rows.size(); i++) {
            for (size_t c = 0; c < places; c++) v[inputs_[c]] = columns_[c][rows[i]];
            try { const Value w = compute(f_, v, functions_); if (!std::isfinite(w.re) || std::fabs(w.im) > 1e-12 * (1 + std::fabs(w.re))) return false; out[(long)i] = w.re; } catch (const ExpressionError&) { return false; }
        }
        return true;
    }
    Vector wanted(const std::vector<size_t>& rows) const { Vector y((long)rows.size()); for (size_t i = 0; i < rows.size(); i++) y[(long)i] = columns_.back()[rows[i]]; return y; }
    double sumOf(const Vector& p, const std::vector<size_t>& rows) const { Vector v; return values(p, rows, v) ? (v - wanted(rows)).squaredNorm() : INFINITY; }

    // The letters that only multiply: a change of two of them together is the sum of both changes
    void findLinear() {
        std::mt19937 random(7);
        std::uniform_real_distribution<double> any(0.4, 1.7);
        std::vector<int> can;
        std::vector<size_t> few;
        for (size_t i = 0; i < some_.size(); i += std::max<size_t>(1, some_.size() / 12)) few.push_back(some_[i]);
        const long n = (long)letters_.size();
        const double scale = 1 / std::max(1e-300, extent(0));
        const auto same = [&](std::vector<int> group) {
            int good = 0;
            for (int t = 0; t < 12 && good < 3; t++) {
                Vector p(n);
                const double wide = t % 2 ? 1 : scale;             // e^(-b x) is always 0 with b = 1 when x goes until 760
                for (long i = 0; i < n; i++) p[i] = any(random) * wide * (t % 4 > 1 && t % 3 ? -1 : 1);
                Vector a, b, c, q = p, r = p;
                for (const int i : group) { q[i] = any(random) * wide; r[i] = any(random) * wide; }
                Vector m = p, o = p;
                for (const int i : group) { p[i] = 0; m[i] = q[i] + r[i]; }
                Vector zero;
                if (!values(q, few, a) || !values(r, few, b) || !values(m, few, c) || !values(p, few, zero)) continue;
                const double size = a.cwiseAbs().maxCoeff() + b.cwiseAbs().maxCoeff() + c.cwiseAbs().maxCoeff() + zero.cwiseAbs().maxCoeff();
                if ((a + b - c - zero).cwiseAbs().maxCoeff() > 1e-9 * size) return false;
                good++;
            }
            return good > 0;
        };
        for (int i = 0; i < n; i++) { std::vector<int> g = can; g.push_back(i); if (same(g)) can = g; }
        linear_ = can;
        for (int i = 0; i < n; i++) if (!std::count(can.begin(), can.end(), i)) other_.push_back(i);
    }
    double extent(size_t c) const { const auto [a, b] = std::minmax_element(columns_[c].begin(), columns_[c].end()); return *b - *a > 0 ? *b - *a : std::max(1.0, std::fabs(*a)); }

    // The best values of the letters that only multiply
    bool linear(Vector& p, const std::vector<size_t>& rows, double& rest) const {
        Vector zero, v;
        for (const int i : linear_) p[i] = 0;
        if (!values(p, rows, zero)) return false;
        const Vector y = wanted(rows) - zero;
        if (linear_.empty()) { rest = y.squaredNorm(); return std::isfinite(rest); }
        Matrix A((long)rows.size(), (long)linear_.size());
        for (size_t k = 0; k < linear_.size(); k++) { p[linear_[k]] = 1; if (!values(p, rows, v)) return false; A.col((long)k) = v - zero; p[linear_[k]] = 0; }
        const Vector size = A.colwise().norm().cwiseMax(1e-300);
        const Vector c = (A * size.cwiseInverse().asDiagonal()).colPivHouseholderQr().solve(y);
        for (size_t k = 0; k < linear_.size(); k++) p[linear_[k]] = c[(long)k] / size[(long)k];
        if (!p.allFinite()) return false;
        rest = (y - A * (c.cwiseQuotient(size))).squaredNorm();
        return std::isfinite(rest);
    }

    void search(std::vector<std::pair<double, Vector>>& out) const {
        // Values of the size of the data: places, 1/lengths, exponents and heights
        std::vector<double> tries{0.5, 1, 2, 3, -1, -0.5, -2};
        for (int c = 0; c + 1 < cols_; c++) {
            const auto [low, high] = std::minmax_element(columns_[(size_t)c].begin(), columns_[(size_t)c].end());
            const double L = extent((size_t)c);
            for (int i = 0; i <= 16; i++) tries.push_back(*low + (*high - *low) * i / 16);                   // the middle of a bell
            for (int i = 0; i < 18; i++) for (const int s : {1, -1}) tries.push_back(s * std::pow(10.0, -1.2 + 0.2 * i) / L);
            for (const double k : {0.03, 0.1, 0.25}) tries.push_back(k * L);
        }
        const double tall = extent(columns_.size() - 1);
        for (const double k : {0.1, 0.5, 1.0, 2.0}) { tries.push_back(k * tall); tries.push_back(-k * tall); }
        const size_t m = other_.size();
        const long n = (long)letters_.size();
        const auto test = [&](const std::vector<double>& q) {
            Vector p = Vector::Ones(n);
            for (size_t k = 0; k < m; k++) p[other_[k]] = q[k];
            double s;
            if (linear(p, some_, s)) out.push_back({s, p});
        };
        if (m == 1) {
            for (const double a : tries) test({a});
            const double L = extent(0);
            const size_t waves = std::min<size_t>(rows_, 1000);        // frequencies, until two points in each wave
            for (size_t i = 1; i < 4 * waves && i < 1600; i++) test({0.7853981634 * (double)i / L});
        } else if (m == 2) {
            for (const double a : tries) for (const double b : tries) test({a, b});
            const double L = extent(0);
            for (size_t i = 1; i < 2 * std::min<size_t>(rows_, 300); i++) for (const double b : {0.0, 1.5707963268, 0.5, 1 / L, 3 / L}) { const double w = 1.5707963268 * (double)i / L; test({w, b}); test({b, w}); }
        } else {
            std::mt19937 random(11);
            std::uniform_int_distribution<size_t> any(0, tries.size() - 1);
            std::vector<double> q(m);
            for (int i = 0; i < 9000; i++) { for (double& v : q) v = tries[any(random)]; test(q); }
            for (int i = 0; i < 1500; i++) {           // near the best ones
                std::nth_element(out.begin(), out.begin() + (long)std::min<size_t>(out.size() - 1, 20), out.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
                if (out.empty()) break;
                const Vector base = out[(size_t)i % std::min<size_t>(out.size(), 20)].second;
                std::normal_distribution<double> step(0, 0.4);
                for (size_t k = 0; k < m; k++) q[k] = base[other_[k]] * std::exp(step(random));
                test(q);
            }
        }
    }

    // How each value changes with each letter
    bool slopes(const Vector& p, const std::vector<size_t>& rows, Matrix& J) const {
        J.resize((long)rows.size(), p.size());
        for (long k = 0; k < p.size(); k++) {
            const double h = 6e-6 * std::max(std::fabs(p[k]), 1e-9);
            Vector q = p, a, b, c, d;
            // Two pairs of points, so what is left is of order h^4
            const double h2 = 200 * h;
            q[k] = p[k] + h2; if (!values(q, rows, a)) return false;
            q[k] = p[k] - h2; if (!values(q, rows, b)) return false;
            q[k] = p[k] + h2 / 2; if (!values(q, rows, c)) return false;
            q[k] = p[k] - h2 / 2; if (!values(q, rows, d)) return false;
            J.col(k) = (8 * (c - d) - (a - b)) / (6 * h2);
        }
        return J.allFinite();
    }
    bool marquardt(Vector& p, const std::vector<size_t>& rows, double& rest, int steps) const {
        const Vector y = wanted(rows);
        Vector v;
        if (!values(p, rows, v)) return false;
        Vector r = y - v;
        rest = r.squaredNorm();
        double damping = 1e-3;
        Matrix J;
        int still = 0;
        for (int step = 0; step < steps; step++) {
            if (!slopes(p, rows, J)) return true;
            const Vector size = J.colwise().norm().cwiseMax(1e-300);
            const Matrix S = J * size.cwiseInverse().asDiagonal();
            const Vector g = S.transpose() * r;
            const Matrix H = S.transpose() * S;
            bool better = false;
            for (int k = 0; k < 14 && !better; k++) {
                Matrix M = H;
                M.diagonal().array() += damping;
                const Vector d = M.ldlt().solve(g).cwiseQuotient(size);
                const Vector q = p + d;
                Vector w;
                const double s = d.allFinite() && values(q, rows, w) ? (y - w).squaredNorm() : INFINITY;
                if (s <= rest) {
                    const double change = d.cwiseAbs().cwiseQuotient((p.cwiseAbs().array() + 1e-300).matrix()).maxCoeff();
                    still = rest - s <= 1e-14 * rest && change < 1e-9 ? still + 1 : 0;
                    p = q; r = y - w; rest = s;
                    damping = std::max(damping / 8, 1e-15);
                    better = true;
                } else damping = std::max(damping * 6, 1e-12);
            }
            if (!better || still > 1) break;
            if (damping > 1e12) break;
        }
        return true;
    }
    Fit report(Vector p) const {
        Fit f;
        f.names = letters_;
        f.points = rows_;
        const Vector y = wanted(all_);
        Vector v;
        if (!values(p, all_, v)) throw ExpressionError("This formula has no real value at the points of the table");
        // With exact data what should be 0 is 1e-17, because of the rounding
        const double high = std::max(y.cwiseAbs().maxCoeff(), v.cwiseAbs().maxCoeff());
        for (long k = 0; k < p.size(); k++) if (p[k] != 0) { Vector q = p, w; q[k] = 0; if (values(q, all_, w) && (w - v).cwiseAbs().maxCoeff() < 1e-12 * high) { p = q; v = w; } }
        // With (x^2 - w^2)^2 a negative w gives the same curve: then it is written as positive
        for (long k = 0; k < p.size(); k++) if (p[k] < 0) { Vector q = p, w; q[k] = -p[k]; if (values(q, all_, w) && (w - v).cwiseAbs().maxCoeff() < 1e-12 * high) { p = q; v = w; } }
        f.rest = (y - v).squaredNorm();
        if (f.rest < 1e-24 * high * high * (double)rows_) f.rest = 0;
        const double tall = (y.array() - y.mean()).matrix().squaredNorm();
        f.r2 = tall > 0 ? 1 - f.rest / tall : 1;
        const long n = p.size();
        f.deviation = (long)rows_ > n ? std::sqrt(f.rest / (double)((long)rows_ - n)) : 0;
        Matrix J;
        f.errors.assign((size_t)n, NAN);
        if (slopes(p, all_, J)) {
            const Vector size = J.colwise().norm().cwiseMax(1e-300);
            const Eigen::JacobiSVD<Matrix> svd(J * size.cwiseInverse().asDiagonal(), Eigen::ComputeThinV);
            const Vector s = svd.singularValues();
            if (s[n - 1] < 1e-9 * s[0]) f.note = "Other values of these letters give almost the same curve, so they are not certain. The formula has more letters than the data can find";
            else if ((long)rows_ > n) for (long k = 0; k < n; k++) f.errors[(size_t)k] = f.deviation * svd.matrixV().row(k).transpose().cwiseQuotient(s).norm() / size[k];
        }
        for (long k = 0; k < n; k++) f.values.push_back(p[k]);
        return f;
    }
};

} // namespace

Fit fitOf(const NodePtr& f, const std::vector<std::string>& letters, const std::vector<double>& cells, int cols, const Values& known, const Functions& functions) {
    if (cols < 2 || cols > 4) throw ExpressionError("fit needs a table with 2 columns, x and y, or 3, x, y and z");
    if (letters.empty()) throw ExpressionError("The formula needs letters without a value to find, such as fit(T, a x + b)");
    if (letters.size() > 10) throw ExpressionError("fit can find 10 letters or fewer");
    return Fitter(f, letters, cells, cols, known, functions).solve();
}
