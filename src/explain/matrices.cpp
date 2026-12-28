// det, inv, rref, eigenvalues, singular values, products of vectors...
#include "explain/parts.h"
#include "numeric/matrices.h"

#include <algorithm>

namespace byhand {

static Cells joined(const Cells& a, const Cells& b) {
    Cells m(a.rows, a.cols + b.cols);
    for (int i = 0; i < a.rows; i++) { for (int k = 0; k < a.cols; k++) m.at(i, k) = a.at(i, k); for (int k = 0; k < b.cols; k++) m.at(i, a.cols + k) = b.at(i, k); }
    return m;
}
static Cells identity(int n) { Cells m(n, n); for (int i = 0; i < n; i++) m.at(i, i) = Cell(1.0); return m; }
static Cells part(const Cells& m, int from) { Cells r(m.rows, m.cols - from); for (int i = 0; i < m.rows; i++) for (int k = from; k < m.cols; k++) r.at(i, k - from) = m.at(i, k); return r; }
static void results(Writer& w, const Cells& m) { for (const Cell& c : m.all) w.part.result.push_back(c.v); }

static Cell determinant(const Cells& m) {
    if (m.rows == 1) return m.at(0, 0);
    if (m.rows == 2) return m.at(0, 0) * m.at(1, 1) - m.at(0, 1) * m.at(1, 0);
    Cell s(0.0);
    for (int k = 0; k < m.cols; k++) {
        if (m.at(0, k).zero()) continue;
        Cells small(m.rows - 1, m.cols - 1);
        for (int i = 1; i < m.rows; i++) for (int c = 0, d = 0; c < m.cols; c++) if (c != k) small.at(i - 1, d++) = m.at(i, c);
        const Cell t = m.at(0, k) * determinant(small);
        s = k % 2 ? s - t : s + t;
    }
    return s;
}

static void det(Worked& out, const Cells& m) {
    Writer w(out, "determinant", "The determinant");
    const auto t = [&](int i, int k) { return signedPart(m.at(i, k).text()); };
    if (m.rows == 2) {
        w.say("One diagonal, less the other one.", {"\\det " + m.text() + "=" + t(0, 0) + "\\cdot " + t(1, 1) + "-" + t(0, 1) + "\\cdot " + t(1, 0) + "=" + determinant(m).text()});
    } else if (m.rows == 3) {
        w.say("By the first row: each number, by the determinant of what is not in its row or in its column. The signs alternate.");
        std::string sum;
        for (int k = 0; k < 3; k++) {
            Cells small(2, 2);
            for (int i = 1; i < 3; i++) for (int c = 0, d = 0; c < 3; c++) if (c != k) small.at(i - 1, d++) = m.at(i, c);
            const Cell d = determinant(small);
            w.add("\\det " + small.text() + "=" + d.text());
            sum += (k == 0 ? "" : k == 1 ? "-" : "+") + t(0, k) + "\\cdot " + signedPart(d.text());
        }
        w.say("Join them.", {"\\det A=" + sum + "=" + determinant(m).text()});
    } else {
        Cells a = m;
        int sign = 1;
        std::vector<Cell> pivots;
        w.say("Its size does not change when a multiple of one row is added to another one. So make 0 all what is below the diagonal.", {m.text()});
        for (int k = 0; k < a.cols; k++) {
            int best = -1;
            for (int i = k; i < a.rows; i++) if (!a.at(i, k).zero() && (best < 0 || (a.at(i, k).one() && !a.at(best, k).one()))) best = i;
            if (best < 0) { w.say("The column " + std::to_string(k + 1) + " has no pivot, so the box is flat.", {"\\det A=0"}); w.part.result = {0}; return; }
            std::string changes;
            if (best != k) { for (int c = 0; c < a.cols; c++) std::swap(a.at(best, c), a.at(k, c)); sign = -sign; changes = "R_{" + std::to_string(k + 1) + "}\\to R_{" + std::to_string(best + 1) + "}"; }
            for (int i = k + 1; i < a.rows; i++) {
                if (a.at(i, k).zero()) continue;
                const Cell f = a.at(i, k) / a.at(k, k);
                for (int c = k; c < a.cols; c++) a.at(i, c) = a.at(i, c) - f * a.at(k, c);
                a.at(i, k) = Cell(0.0);
                changes += (changes.empty() ? "" : ",\\ ") + ("R_{" + std::to_string(i + 1) + "}\\to R_{" + std::to_string(i + 1) + "}-") + signedPart(f.text()) + "R_{" + std::to_string(k + 1) + "}";
            }
            pivots.push_back(a.at(k, k));
            if (!changes.empty()) w.say(best != k ? "Column " + std::to_string(k + 1) + ". Two rows were exchanged, and that changes the sign." : "Column " + std::to_string(k + 1) + ".", {changes, a.text()});
        }
        std::string product = sign < 0 ? "-" : "";
        Cell r(sign < 0 ? -1.0 : 1.0);
        for (size_t i = 0; i < pivots.size(); i++) { product += (i ? "\\cdot " : "") + signedPart(pivots[i].text()); r = r * pivots[i]; }
        w.say("Now it is the product of the diagonal.", {"\\det A=" + product + "=" + r.text()});
        w.part.result = {r.v};
        return;
    }
    w.part.result = {determinant(m).v};
}

static void inverse(Worked& out, const Cells& a) {
    Writer w(out, "gauss", "The inverse, with Gauss and Jordan");
    Cells m = joined(a, identity(a.rows));
    w.say("Write the identity at the right of the matrix. The changes that make the left side the identity make the right side the inverse.", {m.text()});
    std::vector<int> pivots;
    eliminate(w, m, a.cols, &pivots);
    if ((int)pivots.size() < a.cols) { w.say("A column has no pivot, so the matrix has no inverse."); return; }
    const Cells r = part(m, a.cols);
    w.say("The right half is the answer.", {"A^{-1}=" + r.text()});
    w.say("A test: both together give the identity.", {a.text() + r.text() + "=" + (a * r).text()});
    results(w, r);
}

// The numbers k with det(A - k I) = 0, with the polynomial
static std::vector<std::complex<double>> characteristic(Writer& w, const Cells& a, const char* name) {
    const Ex k = symbol("k");
    Cells m = a;
    for (int i = 0; i < a.rows; i++) m.at(i, i) = Cell(minus(a.at(i, i).e, k));
    const Ex p = expand(determinant(m).e);
    w.say(std::string("The numbers k that make this determinant 0. It is a polynomial of k."), {std::string("\\det (") + name + "-kI)=\\det " + m.text() + "=" + termText(p) + "=0"});
    std::vector<Ex> c;
    if (!polynomialIn(p, "k", c)) return {};
    return polynomialSteps(w, c, "k", {});
}

static void eigen(Worked& out, const Cells& a, bool vectors) {
    const int n = a.rows;
    const bool exact = std::all_of(a.all.begin(), a.all.end(), [](const Cell& c) { return c.e && c.e->isNumber(); });
    std::vector<std::complex<double>> roots;
    if (exact && n <= 4) {
        Writer w(out, "eigenvalues", "The eigenvalues, by hand");
        roots = characteristic(w, a, "A");
        std::sort(roots.begin(), roots.end(), [](const auto& x, const auto& y) { return std::fabs(x.real() - y.real()) > 1e-9 ? x.real() < y.real() : x.imag() < y.imag(); });
        for (const auto& r : roots) w.part.result.push_back(r.real());
        if (vectors || n <= 3) {
            std::vector<double> done;
            for (const auto& r : roots) {
                const Ex k = std::fabs(r.imag()) < 1e-12 ? exactOf(r.real()) : nullptr;
                if (!k || std::any_of(done.begin(), done.end(), [&](double d) { return std::fabs(d - r.real()) < 1e-9; })) continue;
                done.push_back(r.real());
                Cells m = a;
                for (int i = 0; i < n; i++) m.at(i, i) = m.at(i, i) - Cell(k);
                const std::string start = m.text();
                std::vector<int> pivots;
                { Worked no; Writer quiet(no, "", ""); eliminate(quiet, m, n, &pivots); }
                std::vector<std::string> found;
                for (int free = 0; free < n; free++) {
                    if (std::find(pivots.begin(), pivots.end(), free) != pivots.end()) continue;
                    Cells v(n, 1);
                    v.at(free, 0) = Cell(1.0);
                    for (size_t i = 0; i < pivots.size(); i++) v.at(pivots[i], 0) = Cell(0.0) - m.at((int)i, free);
                    found.push_back(v.text());
                }
                std::string all;
                for (const std::string& f : found) all += (all.empty() ? "" : ",\\ \\ ") + f;
                w.say("For k = " + real(r.real()) + ": the vectors that the matrix less k turns into 0, with Gauss.", {"A-kI=" + start + "\\to " + m.text(), "v=" + all});
            }
            const bool complex = std::any_of(roots.begin(), roots.end(), [](const auto& r) { return std::fabs(r.imag()) > 1e-12; });
            if (done.size() < roots.size()) w.say(complex ? "The complex ones have complex vectors, that are found in the same way." : done.empty() ? "These numbers are not fractions. The vectors are found in the same way, with decimals." : "The others are found in the same way.");
        }
    }
    // The way of a computer
    std::vector<double> m;
    for (const Cell& c : a.all) m.push_back(c.v);
    if (n < 2 || n > 5 || std::any_of(m.begin(), m.end(), [](double v) { return !std::isfinite(v); })) return;
    std::vector<std::vector<double>> diagonals;
    std::vector<double> q1, r1, start = m;
    double below = 0, size = 0;
    for (const double v : m) size = std::max(size, std::fabs(v));
    int turns = 0;
    std::vector<int> shown;
    std::vector<double> rests;
    for (; turns <= 60; turns++) {
        below = 0;
        for (int i = 1; i < n; i++) for (int k = 0; k < i; k++) below = std::max(below, std::fabs(m[(size_t)i * n + k]));
        std::vector<double> d;
        for (int i = 0; i < n; i++) d.push_back(m[(size_t)i * n + i]);
        diagonals.push_back(d); rests.push_back(below);
        if (below < 1e-10 * size) break;
        // Gram and Schmidt, one column after the other
        std::vector<double> q(m.size()), r(m.size());
        for (int k = 0; k < n; k++) {
            std::vector<double> v(n);
            for (int i = 0; i < n; i++) v[i] = m[(size_t)i * n + k];
            for (int again = 0; again < 2; again++) for (int j = 0; j < k; j++) { double s = 0; for (int i = 0; i < n; i++) s += q[(size_t)i * n + j] * v[i]; r[(size_t)j * n + k] += s; for (int i = 0; i < n; i++) v[i] -= s * q[(size_t)i * n + j]; }
            double s = 0;
            for (const double x : v) s += x * x;
            s = std::sqrt(s);
            if (s < 1e-13 * size) return;                  // a matrix without an inverse needs more care
            r[(size_t)k * n + k] = s;
            for (int i = 0; i < n; i++) q[(size_t)i * n + k] = v[i] / s;
        }
        if (turns == 0) { q1 = q; r1 = r; }
        for (int i = 0; i < n; i++) for (int k = 0; k < n; k++) { double s = 0; for (int j = 0; j < n; j++) s += r[(size_t)i * n + j] * q[(size_t)j * n + k]; m[(size_t)i * n + k] = s; }
    }
    if (diagonals.size() < 3) return;
    const auto text = [&](const std::vector<double>& v) { std::string t = "\\begin{bmatrix}"; for (int i = 0; i < n; i++) for (int k = 0; k < n; k++) t += (k ? "&" : i ? "\\\\" : "") + real(std::fabs(v[(size_t)i * n + k]) < 1e-14 * size ? 0 : v[(size_t)i * n + k], 4); return t + "\\end{bmatrix}"; };
    Writer w(out, "eigenvalues", "The eigenvalues, as a computer does it");
    w.say("Write the matrix as Q by R: the columns of Q are at right angles and have length 1, and R only has numbers over its diagonal.", {text(start) + "=" + text(q1) + text(r1)});
    auto& step = w.say("Multiply them in the other order, R by Q, and do it again. The numbers below the diagonal go to 0, and the diagonal goes to the eigenvalues.");
    step.table = {{words("turn")}};
    for (int i = 0; i < n; i++) step.table[0].push_back("a_{" + std::to_string(i + 1) + std::to_string(i + 1) + "}");
    step.table[0].push_back(words("below"));
    for (size_t i = 0; i < diagonals.size(); i++) if (i < 5 || i % 10 == 0 || i + 1 == diagonals.size()) {
        std::vector<std::string> line = {std::to_string(i)};
        for (const double v : diagonals[i]) line.push_back(real(v, 8));
        line.push_back(real(rests[i], 2));
        step.table.push_back(line);
    }
    if (rests.back() >= 1e-10 * size) w.say("After 60 turns a number below the diagonal is still there. That is a pair of complex eigenvalues, or two that are almost equal. The library Eigen moves the matrix in each turn, which needs only a few turns, and it takes the complex ones two by two.");
    else { w.say("The library Eigen first makes most of the matrix 0, and moves it in each turn, so it needs two or three turns for each eigenvalue."); w.part.result = diagonals.back(); std::sort(w.part.result.begin(), w.part.result.end()); }
}

static void singular(Worked& out, const Cells& a, const std::string& what) {
    const bool exact = std::all_of(a.all.begin(), a.all.end(), [](const Cell& c) { return c.e && c.e->isNumber(); });
    const Cells small = a.cols <= a.rows ? transposed(a) * a : a * transposed(a);
    if (!exact || small.rows > 4) return;
    Writer w(out, "svd", "The singular values, by hand");
    w.say(a.cols <= a.rows ? "The transpose by the matrix. It is symmetric, so its eigenvalues are real, and none is less than 0." : "The matrix by its transpose, because it has fewer rows than columns. It is symmetric, so its eigenvalues are real, and none is less than 0.", {std::string(a.cols <= a.rows ? "A^{T}A=" : "A A^{T}=") + small.text()});
    std::vector<std::complex<double>> k = characteristic(w, small, a.cols <= a.rows ? "A^{T}A" : "A A^{T}");
    std::sort(k.begin(), k.end(), [](const auto& x, const auto& y) { return x.real() > y.real(); });
    std::string all;
    for (size_t i = 0; i < k.size(); i++) { const double s = std::sqrt(std::max(k[i].real(), 0.0)); w.part.result.push_back(s); all += (i ? ",\\ \\ " : "") + ("s_{" + std::to_string(i + 1) + "}=\\sqrt{") + shortest(k[i].real()) + "}\\approx " + real(s); }
    w.say("The singular values are the roots of them, from the largest to the smallest.", {all});
    const long rank = std::count_if(w.part.result.begin(), w.part.result.end(), [](double s) { return s > 1e-9; });
    w.say("The matrix takes a circle to an ellipse, and these are its half axes. " + std::to_string(rank) + (rank == 1 ? " of them is" : " of them are") + " not 0, and that is the rank.");
    if (what == "pinv") {
        w.part.result.clear();
        const bool tall = a.cols <= a.rows;
        if (rank == small.rows) {
            Cells m = joined(small, identity(small.rows));
            { Worked no; Writer quiet(no, "", ""); eliminate(quiet, m, small.rows); }
            const Cells r = tall ? part(m, small.rows) * transposed(a) : transposed(a) * part(m, small.rows);
            w.say("None of them is 0, so the pseudoinverse can also be written like this.", {std::string(tall ? "A^{+}=(A^{T}A)^{-1}A^{T}=" : "A^{+}=A^{T}(A A^{T})^{-1}=") + r.text()});
            results(w, r);
        } else w.say("Some are 0. The pseudoinverse divides by the other ones, and leaves these as 0.");
    }
}

static void exponentialOf(Worked& out, const Cells& a) {
    const int n = a.rows;
    double size = 0;
    for (int i = 0; i < n; i++) { double s = 0; for (int k = 0; k < n; k++) s += std::fabs(a.at(i, k).v); size = std::max(size, s); }
    if (!std::isfinite(size) || n > 4) return;
    int s = 0;
    while (std::ldexp(size, -s) > 0.5) s++;
    Writer w(out, "expm", "The exponential, with halves and squares");
    if (s) w.say("The largest sum of a row is " + real(size) + ". Divided " + std::to_string(s) + " times by 2, it is less than one half, and there the series needs few terms.", {"B=\\frac{A}{2^{" + std::to_string(s) + "}}=" + a.text() + "\\cdot \\frac{1}{" + std::to_string(1 << s) + "}"});
    else w.say("Its numbers are small, so the series can be used directly.", {"B=A=" + a.text()});
    using M = std::vector<double>;
    const auto by = [&](const M& x, const M& y) { M r(x.size()); for (int i = 0; i < n; i++) for (int k = 0; k < n; k++) for (int j = 0; j < n; j++) r[(size_t)i * n + k] += x[(size_t)i * n + j] * y[(size_t)j * n + k]; return r; };
    const auto text = [&](const M& v) { std::string t = "\\begin{bmatrix}"; for (int i = 0; i < n; i++) for (int k = 0; k < n; k++) t += (k ? "&" : i ? "\\\\" : "") + real(v[(size_t)i * n + k], 6); return t + "\\end{bmatrix}"; };
    M b, sum(a.all.size()), term(a.all.size());
    for (const Cell& c : a.all) b.push_back(std::ldexp(c.v, -s));
    for (int i = 0; i < n; i++) sum[(size_t)i * n + i] = term[(size_t)i * n + i] = 1;
    int terms = 0;
    for (int k = 1; k < 40; k++) {
        term = by(term, b);
        double most = 0;
        for (double& v : term) { v /= k; most = std::max(most, std::fabs(v)); }
        for (size_t i = 0; i < sum.size(); i++) sum[i] += term[i];
        terms = k;
        if (most < 1e-17) break;
    }
    w.say("Add the series until its terms do not change the digits: " + std::to_string(terms) + " of them.", {"e^{B}=I+B+\\frac{B^{2}}{2}+\\frac{B^{3}}{6}+...=" + text(sum)});
    for (int i = 0; i < s; i++) sum = by(sum, sum);
    if (s) w.say("Square it " + std::to_string(s) + (s == 1 ? " time" : " times") + ", to go back to the first matrix.", {"e^{A}=\\left(e^{B}\\right)^{" + std::to_string(1 << s) + "}=" + text(sum)});
    w.part.result = sum;
    w.part.note = "The library Eigen uses a fraction of polynomials (Pade) in the place of the series. It needs fewer products for the same digits.";
}

bool matrixSteps(Worked& out, const Question& q, const Context& c) {
    const std::string& f = q.what;
    static const char* const known[] = {"det", "inv", "rref", "rank", "eig", "eigenvalues", "eigenvectors", "singular", "pinv", "expm", "solve", "dot", "cross", "norm", "unit", "product", "trace"};
    if (std::none_of(std::begin(known), std::end(known), [&](const char* k) { return f == k; }) || q.grids.empty()) return false;
    for (const Question::Grid& g : q.grids) if (g.cells.size() > 64) return true;
    const Cells a = cellsOf(q.grids[0], c), b = q.grids.size() > 1 ? cellsOf(q.grids[1], c) : Cells();
    if (f == "det") { if (a.rows <= 6 && a.rows == a.cols && a.rows > 1) det(out, a); }
    else if (f == "inv") { if (a.rows <= 5 && a.rows == a.cols && a.rows > 1) inverse(out, a); }
    else if (f == "rref" || f == "rank") {
        Writer w(out, "gauss", f == "rank" ? "The rank, with Gauss and Jordan" : "The matrix, with Gauss and Jordan");
        w.say("The start.", {a.text()});
        Cells m = a;
        std::vector<int> pivots;
        eliminate(w, m, a.cols, &pivots);
        if (f == "rank") { w.say("The number of pivots is the rank: how many rows are really different.", {std::to_string(pivots.size())}); w.part.result = {(double)pivots.size()}; } else results(w, m);
    } else if (f == "solve" && b.rows == a.rows) {
        Writer w(out, "gauss", "The system, with Gauss and Jordan");
        Cells m = joined(a, b);
        w.say("Write b at the right of the matrix.", {m.text()});
        std::vector<int> pivots;
        eliminate(w, m, a.cols, &pivots);
        if ((int)pivots.size() == a.cols && a.rows == a.cols) { const Cells r = part(m, a.cols); w.say("The right side is the answer.", {"x=" + r.text()}); results(w, r); }
        else w.say("The matrix is not square, or it has no inverse. Then the program gives the vector whose error is the least one, with least squares.");
    } else if (f == "eig" || f == "eigenvalues" || f == "eigenvectors") { if (a.rows == a.cols) eigen(out, a, f == "eigenvectors"); }
    else if (f == "singular" || f == "pinv") singular(out, a, f);
    else if (f == "expm") { if (a.rows == a.cols) exponentialOf(out, a); }
    else if (f == "trace") {
        Writer w(out, "products", "The trace");
        std::string t;
        Cell s(0.0);
        for (int i = 0; i < std::min(a.rows, a.cols); i++) { t += (i ? "+" : "") + signedPart(a.at(i, i).text()); s = s + a.at(i, i); }
        w.say("The sum of the diagonal. It is also the sum of the eigenvalues.", {t + "=" + s.text()});
        w.part.result = {s.v};
    } else if (f == "dot" && a.all.size() == b.all.size()) {
        Writer w(out, "products", "The dot product");
        std::string t;
        Cell s(0.0);
        for (size_t i = 0; i < a.all.size(); i++) { t += (i ? "+" : "") + signedPart(a.all[i].text()) + "\\cdot " + signedPart(b.all[i].text()); s = s + a.all[i] * b.all[i]; }
        w.say("Multiply the parts that are in the same place, and add them.", {a.text() + "\\cdot " + b.text() + "=" + t + "=" + s.text()});
        double A = 0, B = 0;
        for (const Cell& x : a.all) A += x.v * x.v;
        for (const Cell& x : b.all) B += x.v * x.v;
        if (A > 0 && B > 0 && std::isfinite(s.v)) w.say(std::fabs(s.v) < 1e-12 ? "It is 0, so they are at right angles." : "Divided by both lengths, it is the cosine of the angle between them.", {"\\cos (\\theta )=\\frac{" + s.text() + "}{" + real(std::sqrt(A)) + "\\cdot " + real(std::sqrt(B)) + "}=" + real(s.v / std::sqrt(A * B)) + ",\\ \\ \\theta =" + real(std::acos(std::clamp(s.v / std::sqrt(A * B), -1.0, 1.0)) * 57.29577951308232, 5) + "^{\\circ }"});
        w.part.result = {s.v};
    } else if (f == "cross" && a.all.size() == 3 && b.all.size() == 3) {
        Writer w(out, "products", "The cross product");
        Cells r(3, 1);
        std::vector<std::string> lines;
        for (int i = 0; i < 3; i++) {
            const int j = (i + 1) % 3, k = (i + 2) % 3;
            r.at(i, 0) = a.all[j] * b.all[k] - a.all[k] * b.all[j];
            lines.push_back(std::string(1, "xyz"[i]) + ":\\ \\ " + signedPart(a.all[j].text()) + "\\cdot " + signedPart(b.all[k].text()) + "-" + signedPart(a.all[k].text()) + "\\cdot " + signedPart(b.all[j].text()) + "=" + r.at(i, 0).text());
        }
        w.say("Each part has the other two coordinates, crossed.", lines);
        w.say("It is at right angles to both, and it is as long as the area between them.", {a.text() + "\\times " + b.text() + "=" + r.text()});
        results(w, r);
    } else if (f == "norm" || f == "unit") {
        Writer w(out, "products", f == "norm" ? "The length" : "The same direction, with length 1");
        std::string t;
        Cell s(0.0);
        for (size_t i = 0; i < a.all.size(); i++) { t += (i ? "+" : "") + signedPart(a.all[i].text()) + "^{2}"; s = s + a.all[i] * a.all[i]; }
        w.say("The theorem of Pythagoras, with all the parts.", {"\\sqrt{" + t + "}=\\sqrt{" + s.text() + "}" + (std::isfinite(s.v) ? "\\approx " + real(std::sqrt(s.v)) : "")});
        if (f == "unit") w.say("Divide the vector by its length.", {"\\frac{1}{\\sqrt{" + s.text() + "}}" + a.text()});
        else w.part.result = {std::sqrt(s.v)};
    } else if (f == "product" && a.cols == b.rows && a.rows * b.cols <= 16) {
        Writer w(out, "products", "The product of the matrices");
        const Cells r = a * b;
        std::vector<std::string> lines;
        for (int i = 0; i < a.rows; i++) for (int k = 0; k < b.cols; k++) {
            std::string t;
            for (int m = 0; m < a.cols; m++) t += (m ? "+" : "") + signedPart(a.at(i, m).text()) + "\\cdot " + signedPart(b.at(m, k).text());
            lines.push_back("c_{" + std::to_string(i + 1) + std::to_string(k + 1) + "}=" + t + "=" + r.at(i, k).text());
        }
        w.say("Each cell is a row of the first one by a column of the second one: the products of the numbers in the same place, added.", lines);
        w.say("", {a.text() + b.text() + "=" + r.text()});
        results(w, r);
    }
    return true;
}

} // namespace byhand
