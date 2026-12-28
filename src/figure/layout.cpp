// From the options and the data of a figure to its drawing on paper. See figure.h
#include "figure/figure.h"
#include "figure/letters.h"

#include <algorithm>
#include <cmath>
#include <glm/gtc/matrix_transform.hpp>

namespace figure {

namespace {

const double CM = 72 / 2.54;
const glm::vec3 INK(0), GRID(0.82f), SMALL_GRID(0.92f);

const std::vector<double> dashOf(int dash, double width) {                  // the same lengths as TikZ
    switch (dash) {
    case 2: return {3, 3};
    case 3: return {width, 2};
    case 4: return {3, 2, width, 2};
    case 5: return {3, 2};
    case 6: return {3, 6};
    default: return {};
    }
}

// The points of a mark. open: the paper is seen inside
void mark(Page& page, int kind, glm::dvec2 at, double size, glm::vec3 color, double opacity, double width, int clip) {
    const auto send = [&](Path p, bool open, bool line) {
        if (!line) { Item& i = page.fill(p, open ? glm::vec3(1) : color); i.opacity = opacity; i.clip = clip; }
        if (line || open) { Item& i = page.stroke(p, color, width); i.opacity = opacity; i.clip = clip; i.round = false; }
    };
    const auto around = [&](int n, double turn, double r) { Path p; for (int k = 0; k < n; k++) { const double a = turn + 6.283185307179586 * k / n; const glm::dvec2 q = at + r * glm::dvec2(std::cos(a), std::sin(a)); k ? p.line(q) : p.move(q); } p.close(); return p; };
    const double r = size;
    switch (kind) {
    case 1: send(circle(at, r), false, false); break;
    case 2: send(circle(at, r), true, false); break;
    case 3: send(box(at - glm::dvec2(0.9 * r), at + glm::dvec2(0.9 * r)), false, false); break;
    case 4: send(around(3, 1.5707963, 1.25 * r), false, false); break;
    case 5: send(around(4, 1.5707963, 1.25 * r), false, false); break;
    default: {
        Path p;
        if (kind == 6 || kind == 8) for (const double s : {1.0, -1.0}) { p.move(at + glm::dvec2(-r, -s * r) * 0.85); p.line(at + glm::dvec2(r, s * r) * 0.85); }
        if (kind == 7 || kind == 8) { p.move(at - glm::dvec2(1.15 * r, 0)); p.line(at + glm::dvec2(1.15 * r, 0)); p.move(at - glm::dvec2(0, 1.15 * r)); p.line(at + glm::dvec2(0, 1.15 * r)); }
        send(p, false, true);
    }
    }
}
Path arrowHead(glm::dvec2 tip, glm::dvec2 along, double size) {
    const glm::dvec2 n(-along.y, along.x);
    Path p;
    p.move(tip); p.line(tip - along * size + n * (0.36 * size)); p.line(tip - along * (0.72 * size)); p.line(tip - along * size - n * (0.36 * size));
    p.close();
    return p;
}

// Between the numbers of a list, for the size of a bar
double closest(const Series& s) {
    std::vector<double> x;
    for (const auto& l : s.lines) for (const glm::dvec2& p : l) x.push_back(p.x);
    std::sort(x.begin(), x.end());
    double least = INFINITY;
    for (size_t i = 1; i < x.size(); i++) if (x[i] > x[i - 1]) least = std::min(least, x[i] - x[i - 1]);
    return std::isfinite(least) ? least : 1;
}

struct Entry { const Series* series; Written name; };
struct Size { double width = 0, height = 0; std::vector<double> columns, rows; };        // of a legend. rows: height of each one

void sample(Page& page, const Series& s, glm::dvec2 at, double wide, double high) {           // of a line, in the legend
    const bool line = (s.plot == 0 || s.plot == 1 || s.plot == 5) && !s.lines.empty();
    if (!s.region.empty() || s.plot == 2 || s.plot == 5) { Item& i = page.fill(box(at + glm::dvec2(0, -0.1 * high), at + glm::dvec2(wide, 0.62 * high)), s.color); i.opacity = s.plot == 2 ? s.opacity : std::max(s.fill, 0.15); }
    if (line) { Path p; p.move(at + glm::dvec2(0, 0.26 * high)); p.line(at + glm::dvec2(wide, 0.26 * high)); Item& i = page.stroke(p, s.color, s.width); i.dash = dashOf(s.dash, s.width); i.round = false; i.opacity = s.opacity; }
    if (s.plot == 3) { Path p; p.move(at + glm::dvec2(wide / 2, -0.1 * high)); p.line(at + glm::dvec2(wide / 2, 0.6 * high)); page.stroke(p, s.color, s.width); mark(page, s.mark ? s.mark : 1, at + glm::dvec2(wide / 2, 0.6 * high), s.size, s.color, s.opacity, 0.7 * s.width, -1); }
    else if (s.mark || s.plot == 4) mark(page, s.mark ? s.mark : 1, at + glm::dvec2(wide / 2, 0.26 * high), s.size, s.color, s.opacity, 0.7 * s.width, -1);
}

// The colors with their numbers, at the right of the drawing
class ColorScale {
public:
    double width = 0;                                                         // of everything
    ColorScale(const Options& o, const Data& d) : o_(o), d_(d), name_(o.bar.label.empty() ? d.bar.title : o.bar.label), width_(used() ? 0.9 * o.letters : 0) { if (used()) measure(100); }
    bool used() const { return d_.bar.used() && o_.showBar; }
    void measure(double tall) {
        Axis a = o_.bar;
        a.log = d_.bar.log;
        ticks_ = ticksOf(a, d_.bar.low, d_.bar.high, tall, 2.3 * o_.letters, d_.constants);
        double numbers = 0;
        for (const Tick& t : ticks_.all) if (!t.text.empty()) numbers = std::max(numbers, write(t.text, o_.letters).width);
        width = width_ + 0.35 * o_.letters + numbers + (name_.empty() ? 0 : 1.5 * o_.letters);
    }
    bool factor() const { return used() && !ticks_.factor.empty(); }        // it is written over the colors
    void draw(Page& page, double x, double low, double high) const {
        const double em = o_.letters, tall = high - low;
        const std::vector<glm::vec3>& colors = d_.bar.colors;
        const int n = 256;
        auto image = std::make_shared<Image>();
        image->width = 1; image->height = n;
        for (int i = 0; i < n; i++) {
            const double q = (1 - (i + 0.5) / n) * (colors.size() - 1);
            const size_t a = std::min((size_t)q, colors.size() - 1), b = std::min(a + 1, colors.size() - 1);
            const glm::vec3 c = glm::mix(colors[a], colors[b], (float)(q - (double)a));
            for (int m = 0; m < 3; m++) image->pixels.push_back((unsigned char)std::lround(std::clamp(c[m], 0.0f, 1.0f) * 255));
            image->pixels.push_back(255);
        }
        Item i; i.type = Item::Picture; i.image = image; i.low = {x, low}; i.high = {x + width_, high};
        page.items.push_back(i);
        page.stroke(box(i.low, i.high), INK, 0.5).round = false;
        for (const Tick& t : ticks_.all) if (!t.text.empty()) {
            const double s = d_.bar.log ? std::log10(t.value / d_.bar.low) / std::log10(d_.bar.high / d_.bar.low) : (t.value - d_.bar.low) / (d_.bar.high - d_.bar.low), y = low + s * tall;
            Path mark; mark.move({x + width_, y}); mark.line({x + width_ - 0.3 * em, y});
            page.stroke(mark, INK, 0.45).round = false;
            page.text(t.text, {x + width_ + 0.35 * em, y}, {0, 0.5}, em, INK);
        }
        if (!ticks_.factor.empty()) page.text(ticks_.factor, {x, high + 0.75 * em}, {0, 0}, 0.9 * em, INK);
        if (!name_.empty()) page.text(name_, {x + width - 0.25 * em, (low + high) / 2}, {0.5, -1}, em, INK).degrees = 90;
    }
private:
    const Options& o_;
    const Data& d_;
    std::string name_;
    double width_;                                                            // of the colors
    Ticks ticks_;
};

// The box around a drawing in space, with its numbers. They are where the program has them, see UI::labels3D
void drawSpace(Page& page, const Options& o, const Data& d, glm::dvec2 low, glm::dvec2 high, bool behind) {
    const auto place = [&](glm::vec3 p) {
        const glm::vec4 c = d.matrix * glm::vec4(d.upright ? glm::vec3(p.x, p.z, -p.y) : p, 1);
        return low + (glm::dvec2(c.x / c.w, c.y / c.w) * 0.5 + 0.5) * (high - low);
    };
    glm::vec3 eye = d.eye;
    if (d.upright) eye = {eye.x, -eye.z, eye.y};
    const glm::vec3 far(eye.x > 0 ? -1.0f : 1.0f, eye.y > 0 ? -1.0f : 1.0f, eye.z > 0 ? -1.0f : 1.0f);       // the corner that is farthest from the eye
    const auto line = [&](glm::vec3 a, glm::vec3 b, glm::vec3 color, double width) { Path p; p.move(place(a)); p.line(place(b)); page.stroke(p, color, width); };
    // Numbers that do not touch, also when the figure is small
    const double side = std::min(glm::distance(place({-1, -far.y, far.z}), place({1, -far.y, far.z})), glm::distance(place({-far.x, -1, far.z}), place({-far.x, 1, far.z})));
    // When an axis goes away from the eye its side can measure 0, and then no step is enough: only the 0 is written
    const double power = std::pow(10.0, std::floor(std::log10(d.range)) - 1);
    double step = 1000 * power;
    for (const double m : {1.0, 2.0, 2.5, 5.0, 10.0, 20.0, 25.0, 50.0, 100.0}) if (m * power / d.range * side / 2 >= 1.2 * o.letters) { step = m * power; break; }
    if (behind) {
        if (!o.box) return;
        if (o.grid) for (int i = -(int)(d.range / step); i * step <= d.range * (1 + 1e-9); i++) {
            const float c = (float)(i * step / d.range);
            line({c, -1, far.z}, {c, 1, far.z}, GRID, 0.35); line({-1, c, far.z}, {1, c, far.z}, GRID, 0.35);
            line({c, far.y, -1}, {c, far.y, 1}, GRID, 0.35); line({-1, far.y, c}, {1, far.y, c}, GRID, 0.35);
            line({far.x, c, -1}, {far.x, c, 1}, GRID, 0.35); line({far.x, -1, c}, {far.x, 1, c}, GRID, 0.35);
        }
        // The edges of the three faces at the back. The other three would be over the drawing
        for (int k = 0; k < 3; k++) for (const float a : {-1.0f, 1.0f}) for (const float b : {-1.0f, 1.0f}) {
            glm::vec3 p(0), q(0);
            const int i = (k + 1) % 3, j = (k + 2) % 3;
            p[k] = -1; q[k] = 1; p[i] = q[i] = a; p[j] = q[j] = b;
            if (a == far[i] || b == far[j]) line(p, q, glm::vec3(0.35f), 0.5);
        }
        return;
    }
    if (!o.numbers) return;
    const float x = -far.x, y = -far.y, z = far.z;
    const float zx = place({x, -y, 0}).x < place({-x, y, 0}).x ? x : -x, zy = zx == x ? -y : y;
    const auto centered = [&](glm::vec3 p, const std::string& s, double size) { page.text(s, place(p), {0.5, 0.5}, size, INK); };
    Axis plain;
    plain.minor = 0;
    char number[40];
    std::snprintf(number, sizeof number, "%.12g", step);
    plain.step = number;
    const double away = 1.15 * o.letters / side;                             // from the edge, of its half
    for (const Tick& t : ticksOf(plain, -d.range, d.range, 100, 1, d.constants).all) {
        const float c = (float)(t.value / d.range);
        if (std::fabs(c) > 0.95f) continue;
        centered({c, (1 + 1.6 * away) * y, z}, t.text, o.letters); centered({(1 + 1.6 * away) * x, d.upright ? -c : c, z}, t.text, o.letters);
        centered({(1 + 1.1 * away) * zx, (1 + 1.1 * away) * zy, c}, t.text, o.letters);
    }
    const std::string unit = d.x.compare(0, 3, "$x$") == 0 ? d.x.substr(3) : "";       // the same one in the three axes: $x$ (cm)
    centered({0, (1 + 4.2 * away) * y, z}, o.x.label.empty() ? "$x$" + unit : o.x.label, o.letters * 1.1);
    centered({(1 + 4.2 * away) * x, 0, z}, o.y[0].label.empty() ? (d.upright ? "$z$" : "$y$") + unit : o.y[0].label, o.letters * 1.1);
    centered({(1 + 0.8 * away) * zx, (1 + 0.8 * away) * zy, 1.0f + 1.6f * (float)away}, o.y[1].label.empty() ? (d.upright ? "$y$" : "$z$") + unit : o.y[1].label, o.letters * 1.1);
}

} // namespace

Drawing layout(const Options& o, const Data& d) {
    Drawing out;
    Page& page = out.page;
    page.width = o.width * CM; page.height = o.height * CM;
    const double em = o.letters, gap = 0.35 * em, edge = 1.5;

    // The lines of each panel, with their colors
    std::vector<Series> series;
    int count = 0, colored = 0;
    for (const Series& s : d.series) {
        series.push_back(s);
        Series& n = series.back();
        n.panel = std::clamp(n.panel, 0, PANELS - 1);
        count = std::max(count, n.panel + 1);
        if (o.colors == Options::Black) {                                    // gray regions, and another kind of line for each one
            n.color = glm::vec3(0);
            if (!n.data && n.dash == 1 && !n.lines.empty() && n.plot == 0) n.dash = 1 + colored++ % 4;
        }
    }
    count = std::max(count, 1);
    std::vector<int> used;                                                   // the panels that have something
    for (int k = 0; k < count; k++) if (count == 1 || std::any_of(series.begin(), series.end(), [&](const Series& s) { return s.panel == k; })) used.push_back(k);
    if (o.grow && !d.space) page.height *= 1 + 0.45 * (used.size() - 1);
    if (o.background) page.fill(box({0, 0}, {page.width, page.height}), glm::vec3(1));

    // Limits
    const auto limits = [&](const Axis& a, double low, double high, double least, double most, double margin) {
        if (std::isnan(low) || std::isnan(high)) {
            if (!(least <= most)) { least = a.log ? 1 : 0; most = a.log ? 10 : 1; }
            if (a.log) { const double r = std::max(std::log10(most / least), 0.01) * margin; low = least / std::pow(10.0, r); high = most * std::pow(10.0, r); }
            else { const double r = most > least ? (most - least) * margin : std::max(std::fabs(most) * 0.1, 0.5); low = least - r; high = most + r; }
        }
        if (const double v = numberOf(a.low, d.constants); std::isfinite(v)) low = v;
        if (const double v = numberOf(a.high, d.constants); std::isfinite(v)) high = v;
        if (a.log) { if (!(high > 0)) high = 10; if (!(low > 0)) low = least > 0 && least < high ? least : high / 1000; }
        if (!(high > low)) high = a.log ? low * 10 : low + 1;
        return glm::dvec2(low, high);
    };
    double leastX = INFINITY, mostX = -INFINITY;
    for (const Series& s : series) for (const auto& l : s.lines) for (const glm::dvec2& p : l) if (std::isfinite(p.x) && (!o.x.log || p.x > 0)) { leastX = std::min(leastX, p.x); mostX = std::max(mostX, p.x); }
    const bool bars = std::any_of(series.begin(), series.end(), [](const Series& s) { return s.plot == 2; });
    glm::dvec2 across = limits(o.x, d.low.x, d.high.x, leastX, mostX, bars ? 0.08 : 0);
    std::vector<glm::dvec2> up;
    for (const int k : used) {
        double least = INFINITY, most = -INFINITY;
        for (const Series& s : series) if (s.panel == k) {
            for (const auto& l : s.lines) for (const glm::dvec2& p : l) if (std::isfinite(p.y) && p.x >= across.x - 1e-9 && p.x <= across.y + 1e-9 && (!o.y[k].log || p.y > 0)) { least = std::min(least, p.y); most = std::max(most, p.y); }
            if ((s.plot == 2 || s.plot == 3 || s.plot == 5) && !o.y[k].log) { least = std::min(least, 0.0); most = std::max(most, 0.0); }
        }
        const bool stacked = count > 1;                                       // the view of the screen is of one graph
        up.push_back(limits(o.y[k], stacked ? NAN : d.low.y, stacked ? NAN : d.high.y, least, most, 0.06));
    }

    // Space for the numbers and the names. The numbers depend on the size of the graph, so it is done twice
    const Written title = o.title.empty() ? Written{} : write(o.title, 1.1 * em);
    const std::string nameX = o.x.label.empty() ? d.x : o.x.label;
    const auto nameY = [&](int k) { return o.y[k].label.empty() ? d.y[k] : o.y[k].label; };
    const bool middle = o.frame == Options::Middle, open = o.frame == Options::Open;
    const double tickLong = o.marks == 1 && !open && !middle ? 0.35 * em : 0;
    if (d.space) {
        const double top = title.width > 0 ? 1.6 * em : 0;
        ColorScale bar(o, d);
        const double tall = 0.75 * (page.height - 2 * edge - top);
        if (bar.used()) bar.measure(tall);
        const glm::dvec2 low(edge, edge), high(page.width - edge - (bar.used() ? bar.width + 0.4 * em : 0), page.height - edge - top);
        if (bar.used()) bar.draw(page, high.x + 0.4 * em, (low.y + high.y - tall) / 2, (low.y + high.y + tall) / 2);
        drawSpace(page, o, d, low, high, true);
        if (d.image) { Item i; i.type = Item::Picture; i.image = d.image; i.low = low; i.high = high; page.items.push_back(i); }
        for (const Data::Track& t : d.tracks) {
            Path path;
            bool pen = false;
            std::vector<glm::dvec2> line;
            const auto flush = [&] { const auto s = simpler(line, 0.02); for (size_t i = 0; i < s.size(); i++) i ? path.line(s[i]) : path.move(s[i]); line.clear(); };
            for (const glm::dvec3& p : t.points) {
                const glm::vec4 c = d.matrix * glm::vec4(glm::vec3(p / d.range), 1);
                pen = c.w > 1e-3f && std::isfinite(c.x + c.y);
                if (pen) line.push_back(low + (glm::dvec2(c.x / c.w, c.y / c.w) * 0.5 + 0.5) * (high - low)); else flush();
            }
            flush();
            page.stroke(path, t.color, t.width);
        }
        drawSpace(page, o, d, low, high, false);
        if (top > 0) page.text(o.title, {page.width / 2, page.height - edge}, {0.5, 1}, 1.1 * em, INK);
        out.panels.push_back({0, low, high, {-1, -1}, {1, 1}, false, false, {}, {}, Options::None});
        return out;
    }

    // What the legend of each panel has
    int legend = o.legend;
    std::vector<std::vector<Entry>> entries(used.size());
    bool anyNamed = false;
    for (size_t k = 0; k < used.size(); k++) for (const Series& s : series) if (s.panel == used[k] && !s.name.empty()) {
        anyNamed |= s.named;
        const auto same = std::find_if(entries[k].begin(), entries[k].end(), [&](const Entry& e) { return e.series->name == s.name; });
        if (same == entries[k].end()) entries[k].push_back({&s, write(s.name, em)});
    }
    if (legend == Options::Automatic) for (auto& e : entries) if (e.size() < 2 && !anyNamed) e.clear();
    if (legend == Options::Automatic) for (const auto& e : entries) if (e.size() > 7) legend = Options::Right;             // it would cover the lines
    if (legend == Options::None) for (auto& e : entries) e.clear();
    const double sampleWide = 1.9 * em, padding = 0.4 * em;
    const auto sizeOf = [&](const std::vector<Entry>& e, int columns) {
        Size s;
        if (e.empty()) return s;
        columns = std::clamp(columns, 1, (int)e.size());
        s.columns.assign((size_t)columns, 0);
        s.rows.assign((e.size() + columns - 1) / columns, 1.25 * em);
        for (size_t i = 0; i < e.size(); i++) {
            s.columns[i % columns] = std::max(s.columns[i % columns], sampleWide + 0.4 * em + e[i].name.width);
            s.rows[i / columns] = std::max(s.rows[i / columns], std::max(e[i].name.ascent, 0.75 * em) + std::max(e[i].name.descent, 0.25 * em) + 0.2 * em);
        }
        for (const double c : s.columns) s.width += c;
        s.width += 2 * padding + (columns - 1) * em;
        s.height = 2 * padding - 0.25 * em;
        for (const double r : s.rows) s.height += r;
        return s;
    };
    const bool outside = legend == Options::Above || legend == Options::Below;
    // All the names together when the legend is above or below
    std::vector<Entry> together;
    if (outside) for (auto& e : entries) { together.insert(together.end(), e.begin(), e.end()); e.clear(); }
    int columns = o.columns;
    if (outside && columns == 1) { columns = (int)together.size(); while (columns > 1 && sizeOf(together, columns).width > page.width - 2 * edge) columns--; }
    const Size all = sizeOf(together, columns);

    glm::dvec2 low(0), high(0);
    std::vector<Panel> panels;
    double numbersWide = 2 * em, right = em, bottomNumbers = em;
    ColorScale bar(o, d);
    for (int turn = 0; turn < 3; turn++) {
        bool names = false;
        for (const int k : used) names |= !nameY(k).empty();
        const bool sideNames = names && !middle;
        double legendRight = 0;
        if (legend == Options::Right) for (const auto& e : entries) legendRight = std::max(legendRight, sizeOf(e, o.columns).width + gap + 0.3 * em);
        const bool factorTop = bar.factor() || (turn && std::any_of(panels.begin(), panels.end(), [](const Panel& p) { return !p.y.factor.empty(); }));
        low.x = edge + (sideNames ? 1.45 * em : 0) + (middle || open ? 0 : numbersWide + gap + tickLong);
        if (open && sideNames) low.x = edge + 1.45 * em;
        if (middle) low.x = edge + 0.5 * numbersWide;
        high.x = page.width - edge - legendRight - (bar.used() ? 0.8 * em + bar.width : right);
        low.y = edge + (outside && legend == Options::Below ? all.height + gap : 0) + (nameX.empty() || middle ? 0 : 1.35 * em) + (middle || open ? 0 : bottomNumbers + gap + tickLong);
        high.y = page.height - edge - (title.width > 0 ? 1.65 * em : 0) - (outside && legend == Options::Above ? all.height + gap : 0) - (factorTop ? (bar.factor() ? 1.7 : 1.25) * em : middle && !names ? 0 : middle ? 1.2 * em : 0.35 * em);
        high = glm::max(high, low + glm::dvec2(10));
        const double between = 0.9 * em, room = high.y - low.y - between * (used.size() - 1);
        double shares = 0;
        for (const int k : used) shares += o.share[k];
        panels.clear();
        double top = high.y;
        for (size_t i = 0; i < used.size(); i++) {
            const int k = used[i];
            Panel p;
            p.index = k;
            p.high = {high.x, top};
            p.low = {low.x, top - room * o.share[k] / shares};
            top = p.low.y - between;
            p.logX = o.x.log; p.logY = o.y[k].log;
            p.from = {across.x, up[i].x}; p.to = {across.y, up[i].y};
            const glm::dvec2 size = p.high - p.low, mean = (p.from + p.to) * 0.5;
            const bool plain = !p.logX && !p.logY && used.size() == 1;
            const auto written = [&](const Axis& a) { return !a.low.empty() || !a.high.empty(); };
            if (plain && o.scale == Options::Screen && d.ratio > 0 && !written(o.y[k])) {
                // The same x, and the part of y that has room
                const double half = 0.5 * (p.to.x - p.from.x) / size.x * d.ratio * size.y;
                p.from.y = mean.y - half; p.to.y = mean.y + half;
            } else if (plain && o.scale == Options::Equal) {
                // The smaller scale stays, and the other side shows more
                const glm::dvec2 unit = (p.to - p.from) / size;
                const double most = std::max(unit.x, unit.y);
                p.from = mean - size * most * 0.5; p.to = mean + size * most * 0.5;
            }
            p.x = ticksOf(o.x, p.from.x, p.to.x, p.high.x - p.low.x, o.x.degrees ? 2.2 * em : std::max(3.6 * em, turn ? 1.9 * right : 0), d.constants);
            p.y = ticksOf(o.y[k], p.from.y, p.to.y, p.high.y - p.low.y, 2.3 * em, d.constants);
            panels.push_back(p);
        }
        numbersWide = 0; right = 0; bottomNumbers = 0;
        double widest = 0;
        for (const Panel& p : panels) {
            for (const Tick& t : p.y.all) if (!t.text.empty()) numbersWide = std::max(numbersWide, write(t.text, em).width);
            for (const Tick& t : p.x.all) if (!t.text.empty()) {
                const Written w = write(t.text, em);
                widest = std::max(widest, w.width);
                const double a = std::fabs(o.x.degrees * 3.14159265 / 180);
                bottomNumbers = std::max(bottomNumbers, (w.ascent + w.descent) * std::cos(a) + w.width * std::sin(a));
                if (!o.x.degrees) right = std::max(right, p.toPage({t.value, p.from.y}).x + w.width / 2 - p.high.x);
            }
        }
        // The largest number needs its own width and some space until the next one
        right = std::max(right, middle ? 0.9 * em : 1.0);
        if (!o.x.degrees && o.x.step.empty() && o.x.ticks.empty()) for (Panel& p : panels) {
            const double each = 1.25 * widest;
            if (each > 3.6 * em) p.x = ticksOf(o.x, p.from.x, p.to.x, p.high.x - p.low.x, each, d.constants);
        }
        if (bar.used()) bar.measure(high.y - low.y);
    }

    const auto line = [&](glm::dvec2 a, glm::dvec2 b, glm::vec3 color, double width) -> Item& { Path p; p.move(a); p.line(b); Item& i = page.stroke(p, color, width); i.round = false; return i; };
    const auto names = [&](const std::vector<Entry>& all, const Size& s, glm::dvec2 from) {
        double y = from.y + s.height - padding;
        for (size_t row = 0; row < s.rows.size(); row++) {
            double x = from.x + padding, up = 0.75 * em, down = 0.25 * em;
            const size_t first = row * s.columns.size(), last = std::min(first + s.columns.size(), all.size());
            for (size_t i = first; i < last; i++) { up = std::max(up, all[i].name.ascent); down = std::max(down, all[i].name.descent); }
            // The space that is left goes above and below
            const double base = y - (s.rows[row] - 0.2 * em - up - down) / 2 - up;
            for (size_t i = first; i < last; i++) {
                sample(page, *all[i].series, {x, base}, sampleWide, em);
                page.text(all[i].series->name, {x + sampleWide + 0.4 * em, base}, {0, -1}, em, INK);
                x += s.columns[i - first] + em;
            }
            y -= s.rows[row];
        }
    };
    for (size_t at = 0; at < panels.size(); at++) {
        Panel& p = panels[at];
        const int k = p.index, clip = (int)page.clips.size();
        const bool last = at + 1 == panels.size();
        page.clips.push_back({p.low, p.high});
        if (d.image && at == 0) { Item i; i.type = Item::Picture; i.image = d.image; i.low = p.toPage(d.imageLow); i.high = p.toPage(d.imageHigh); i.clip = clip; page.items.push_back(i); }
        const auto linesAt = [&](bool major, glm::vec3 color, double width) {
            Path path;
            for (const Tick& t : p.x.all) if (t.text.empty() != major) { const double x = p.toPage({t.value, p.from.y}).x; if (x > p.low.x + 0.5 && x < p.high.x - 0.5) { path.move({x, p.low.y}); path.line({x, p.high.y}); } }
            for (const Tick& t : p.y.all) if (t.text.empty() != major) { const double y = p.toPage({p.from.x, t.value}).y; if (y > p.low.y + 0.5 && y < p.high.y - 0.5) { path.move({p.low.x, y}); path.line({p.high.x, y}); } }
            if (path.empty()) return;
            Item& i = page.stroke(path, d.image ? glm::vec3(1) : color, width);
            i.round = false;
            if (d.image) i.opacity = major ? 0.35 : 0.15;                    // over the colors of a field
        };
        if (o.grid > 1) linesAt(false, SMALL_GRID, 0.3);
        if (o.grid) linesAt(true, GRID, 0.4);

        // The lines
        int groups = 0, group = 0;
        for (const Series& s : series) if (s.panel == k && s.plot == 2) groups++;
        const auto to = [&](glm::dvec2 v) { return p.toPage({p.logX ? std::max(v.x, p.from.x * 1e-9) : v.x, p.logY ? std::max(v.y, p.from.y * 1e-9) : v.y}); };
        const double zero = p.logY ? p.low.y : std::clamp(p.toPage({p.from.x, 0}).y, p.low.y - 50, p.high.y + 50);
        const glm::dvec2 size = p.high - p.low;
        for (const bool regions : {true, false}) for (const Series& s : series) if (s.panel == k) {
            // Far away the numbers would be too large for the file
            const auto near = [&](glm::dvec2 q) { return glm::clamp(q, p.low - 20.0 * size, p.high + 20.0 * size); };
            if (regions) {
                if (!s.region.empty() && s.fill > 0) {
                    Path path;
                    for (const auto& loop : s.region) { std::vector<glm::dvec2> q; for (const glm::dvec2& v : loop) q.push_back(near(to(v))); q = simpler(q, 0.015); for (size_t i = 0; i < q.size(); i++) i ? path.line(q[i]) : path.move(q[i]); path.close(); }
                    Item& i = page.fill(path, s.color); i.opacity = s.fill; i.clip = clip; i.holes = true;
                }
                if (s.plot == 5) for (const auto& l : s.lines) if (l.size() > 1) {
                    Path path;
                    std::vector<glm::dvec2> q;
                    for (const glm::dvec2& v : l) q.push_back(near(to(v)));
                    q = simpler(q, 0.015);
                    path.move({q.front().x, zero}); for (const glm::dvec2& v : q) path.line(v); path.line({q.back().x, zero}); path.close();
                    Item& i = page.fill(path, s.color); i.opacity = s.fill > 0 ? s.fill : 0.25; i.clip = clip;
                }
                continue;
            }
            const auto stroke = [&](const Path& path) { if (path.empty() || s.width <= 0) return; Item& i = page.stroke(path, s.color, s.width); i.dash = dashOf(s.dash, s.width); i.round = s.dash == 1 || s.dash == 0; i.opacity = s.opacity; i.clip = clip; };
            if (s.plot == 2) {                                              // the bars of several lists are side by side
                const double wide = std::min(closest(s) * 0.8 / (p.to.x - p.from.x) * size.x, 0.3 * size.x), one = wide / std::max(groups, 1), from = -wide / 2 + one * group++;
                Path path;
                for (const auto& l : s.lines) for (const glm::dvec2& v : l) { const glm::dvec2 q = near(to(v)); path.add(box({q.x + from, std::min(zero, q.y)}, {q.x + from + one, std::max(zero, q.y)})); }
                Item& i = page.fill(path, s.color); i.opacity = s.opacity * (s.fill > 0 ? std::max(s.fill, 0.4) : 0.75); i.clip = clip;
                Item& b = page.stroke(path, s.color, 0.6 * s.width); b.clip = clip;
            } else if (s.plot == 3) {
                Path path;
                for (const auto& l : s.lines) for (const glm::dvec2& v : l) { const glm::dvec2 q = near(to(v)); path.move({q.x, zero}); path.line(q); }
                stroke(path);
            } else if (s.plot != 4) {
                Path path;
                for (const auto& l : s.lines) {
                    std::vector<glm::dvec2> q;
                    for (size_t i = 0; i < l.size(); i++) { const glm::dvec2 v = near(to(l[i])); if (s.plot == 1 && i) q.push_back({v.x, q.back().y}); q.push_back(v); }
                    if (!s.data) q = simpler(q, 0.015);
                    if (q.size() < 2) continue;
                    double shorter = 0;
                    if (s.ends) { const glm::dvec2 along = q.back() - q[q.size() - 2]; if (const double length = glm::length(along); length > 0.5) { const double h = std::min(3 + 2.2 * s.width, 0.6 * length); Item& i = page.fill(arrowHead(q.back(), along / length, h), s.color); i.opacity = s.opacity; i.clip = clip; shorter = 0.7 * h; q.back() -= along / length * shorter; } }
                    for (size_t i = 0; i < q.size(); i++) i ? path.line(q[i]) : path.move(q[i]);
                }
                stroke(path);
            }
            size_t point = 0;
            if (!s.errors.empty()) {
                Path path;
                for (const auto& l : s.lines) for (const glm::dvec2& v : l) { const double e = point < s.errors.size() ? std::fabs(s.errors[point]) : 0; point++; if (!(e > 0)) continue; const glm::dvec2 a = near(to({v.x, v.y - e})), b = near(to({v.x, v.y + e})), arm(0.22 * em, 0); path.move(a); path.line(b); path.move(a - arm); path.line(a + arm); path.move(b - arm); path.line(b + arm); }
                if (!path.empty()) { Item& i = page.stroke(path, s.color, 0.7 * s.width); i.clip = clip; i.round = false; }
            }
            const int kind = s.mark ? s.mark : s.plot == 3 || s.plot == 4 ? 1 : 0;
            if (!kind) continue;
            const auto put = [&](glm::dvec2 q) { if (q.x > p.low.x - 1 && q.x < p.high.x + 1 && q.y > p.low.y - 1 && q.y < p.high.y + 1) mark(page, kind, q, s.size, s.color, s.opacity, std::max(0.7 * s.width, 0.5), -1); };
            if (s.data || s.plot == 2 || s.plot == 3) { point = 0; for (const auto& l : s.lines) for (const glm::dvec2& v : l) if (point++ % (size_t)std::max(s.each, 1) == 0) put(near(to(v))); }
            else {                                                         // along a curve they are at the same distance on the paper
                double length = 0;
                std::vector<std::vector<glm::dvec2>> paths;
                for (const auto& l : s.lines) {
                    paths.emplace_back();
                    for (const glm::dvec2& v : l) { const glm::dvec2 q = to(v); if (q.y < p.low.y - 1 || q.y > p.high.y + 1) { if (!paths.back().empty()) paths.emplace_back(); continue; } if (!paths.back().empty()) length += glm::distance(q, paths.back().back()); paths.back().push_back(q); }
                }
                const int n = s.each > 1 ? s.each : 10;
                const double each = length / n;
                double left = each / 2;
                for (const auto& l : paths) for (size_t i = 1; i < l.size(); i++) { const double part = glm::distance(l[i], l[i - 1]); double done = 0; while (part - done >= left && each > 0.5) { done += left; put(l[i - 1] + (l[i] - l[i - 1]) * (done / part)); left = each; } left -= part - done; }
            }
        }

        // The axes, their marks and their numbers
        const double thick = 0.6, longer = 0.45 * em, shorter = 0.26 * em;
        const glm::dvec2 origin = glm::clamp(p.toPage({p.logX ? p.from.x : std::clamp(0.0, p.from.x, p.to.x), p.logY ? p.from.y : std::clamp(0.0, p.from.y, p.to.y)}), p.low, p.high);
        if (o.frame == Options::Box) { page.stroke(box(p.low, p.high), INK, thick).round = false; }
        else if (o.frame == Options::Left) { Path path; path.move({p.low.x, p.high.y}); path.line(p.low); path.line({p.high.x, p.low.y}); page.stroke(path, INK, thick).round = false; }
        else if (middle) {
            line({p.low.x, origin.y}, {p.high.x + 0.5 * em, origin.y}, INK, thick); line({origin.x, p.low.y}, {origin.x, p.high.y + 0.5 * em}, INK, thick);
            page.fill(arrowHead({p.high.x + 0.75 * em, origin.y}, {1, 0}, 0.6 * em), INK); page.fill(arrowHead({origin.x, p.high.y + 0.75 * em}, {0, 1}, 0.6 * em), INK);
        }
        if (!open && o.marks != 2) {
            Path path;
            const double turn = o.marks == 1 && !middle ? -1 : 1;
            for (const Tick& t : p.x.all) {
                const double x = p.toPage({t.value, p.from.y}).x, h = t.text.empty() ? shorter : longer;
                if (middle) { if (std::fabs(x - origin.x) > 1) { path.move({x, origin.y - h / 2}); path.line({x, origin.y + h / 2}); } continue; }
                path.move({x, p.low.y}); path.line({x, p.low.y + turn * h});
                if (o.frame == Options::Box && turn > 0) { path.move({x, p.high.y}); path.line({x, p.high.y - h}); }
            }
            for (const Tick& t : p.y.all) {
                const double y = p.toPage({p.from.x, t.value}).y, h = t.text.empty() ? shorter : longer;
                if (middle) { if (std::fabs(y - origin.y) > 1) { path.move({origin.x - h / 2, y}); path.line({origin.x + h / 2, y}); } continue; }
                path.move({p.low.x, y}); path.line({p.low.x + turn * h, y});
                if (o.frame == Options::Box && turn > 0) { path.move({p.high.x, y}); path.line({p.high.x - h, y}); }
            }
            if (!path.empty()) page.stroke(path, INK, 0.45).round = false;
        }
        if (!open) {
            if (last || middle) for (const Tick& t : p.x.all) if (!t.text.empty() && t.text != " ") {
                const double x = p.toPage({t.value, p.from.y}).x;
                if (middle && (std::fabs(x - origin.x) < 0.6 * em || x > p.high.x - 0.2 * em)) continue;
                Item& i = page.text(t.text, {x, (middle ? origin.y : p.low.y) - gap - tickLong}, {o.x.degrees > 0 ? 1.0 : o.x.degrees < 0 ? 0.0 : 0.5, 1}, em, INK);
                i.degrees = o.x.degrees;
            }
            for (const Tick& t : p.y.all) if (!t.text.empty() && t.text != " ") {
                const double y = p.toPage({p.from.x, t.value}).y;
                if (middle && (std::fabs(y - origin.y) < 0.6 * em || y > p.high.y - 0.2 * em)) continue;
                page.text(t.text, {(middle ? origin.x : p.low.x) - gap - tickLong, y}, {1, 0.5}, em, INK).degrees = o.y[k].degrees;
            }
            if (!p.y.factor.empty()) page.text(p.y.factor, {p.low.x, p.high.y + 0.3 * em}, {0, 0}, 0.9 * em, INK);
            if (!p.x.factor.empty() && last) page.text(p.x.factor, {p.high.x, p.low.y - gap - tickLong - bottomNumbers - 0.2 * em}, {1, 1}, 0.9 * em, INK);
        }
        const std::string name = nameY(k);
        if (!name.empty()) {
            if (middle) page.text(name, {origin.x + 0.6 * em, p.high.y + 0.35 * em}, {0, 0}, em, INK);
            else page.text(name, {edge + 0.95 * em, (p.low.y + p.high.y) / 2}, {0.5, -1}, em, INK).degrees = 90;
        }
        if (last && !nameX.empty()) {
            if (middle) page.text(nameX, {p.high.x + 0.7 * em, origin.y + 0.55 * em}, {1, 0}, em, INK);
            else page.text(nameX, {(p.low.x + p.high.x) / 2, p.low.y - tickLong - (open ? 0 : gap + bottomNumbers) - 0.35 * em}, {0.5, 1}, em, INK);
        }

        // Notes
        for (const Note& n : o.notes) if (n.panel == k) {
            const glm::dvec2 v(numberOf(n.x, d.constants), numberOf(n.y, d.constants)), target(numberOf(n.toX, d.constants), numberOf(n.toY, d.constants));
            if (!std::isfinite(v.x) || !std::isfinite(v.y)) continue;
            const glm::dvec2 q = to(v);
            const auto far = [&](glm::dvec2 a) { return glm::any(glm::lessThan(a, p.low - size)) || glm::any(glm::greaterThan(a, p.high + size)); };
            if (far(q)) continue;                                           // it would not be on the page
            static const glm::dvec2 sides[] = {{0, 0.5}, {1, 0.5}, {0.5, 0}, {0.5, 1}, {0, 0}, {1, 0}, {0, 1}, {1, 1}, {0.5, 0.5}};
            const glm::dvec2 side = sides[std::clamp(n.side, 0, 8)];
            if (std::isfinite(target.x) && std::isfinite(target.y) && !far(to(target))) {
                const glm::dvec2 tip = to(target), along = tip - q;
                if (const double length = glm::length(along); length > 3) { line(q, tip - along / length * 3.0, INK, 0.5); page.fill(arrowHead(tip, along / length, 5), INK); }
            }
            page.text(n.text, q + (glm::dvec2(0.5) - side) * (0.6 * em), side, em, INK);
        }

        // The legend, at the corner where it covers less
        Size s = sizeOf(entries[at], o.columns);
        // In a graph that is not tall it is written in a row
        if (legend != Options::Right) for (int c = o.columns + 1; c <= (int)entries[at].size() && s.height > 0.4 * size.y; c++) if (const Size wider = sizeOf(entries[at], c); wider.width < 0.8 * size.x) s = wider; else break;
        p.columns = std::max(1, (int)s.columns.size());
        if (s.width > 0) {
            int place = legend;
            const double away = 0.55 * em + (o.marks == 0 && o.frame == Options::Box ? 0.3 * em : 0);
            const auto corner = [&](int c) { return glm::dvec2(c == Options::TopRight || c == Options::BottomRight ? p.high.x - away - s.width : p.low.x + away, c == Options::TopRight || c == Options::TopLeft ? p.high.y - away - s.height : p.low.y + away); };
            if (place == Options::Automatic) {
                double best = INFINITY;
                for (const int c : {Options::TopRight, Options::TopLeft, Options::BottomRight, Options::BottomLeft}) {
                    const glm::dvec2 a = corner(c) - 2.0, b = a + glm::dvec2(s.width, s.height) + 4.0;
                    double covered = 0;
                    for (const Series& q : series) if (q.panel == k) for (const auto& l : q.lines) for (size_t i = 0; i < l.size(); i++) {
                        const glm::dvec2 v = to(l[i]), u = i ? to(l[i - 1]) : v;
                        const int n = q.data && l.size() < 300 ? 8 : 1;                // also between two points that are far from each other
                        for (int m = 0; m < n; m++) { const glm::dvec2 w = v + (u - v) * ((double)m / n); if (w.x > a.x && w.x < b.x && w.y > a.y && w.y < b.y) covered += glm::distance(u, v) / n + 0.01; }
                    }
                    if (covered < best - 1e-9) { best = covered; place = c; }
                }
            }
            p.legend = place;
            const glm::dvec2 from = place == Options::Right ? glm::dvec2(p.high.x + gap + (bar.used() ? 0.8 * em + bar.width : 0.3 * em), p.high.y - s.height) : corner(place);
            if (place != Options::Right || o.legendFrame) { Item& i = page.fill(box(from, from + glm::dvec2(s.width, s.height)), glm::vec3(1)); i.opacity = place == Options::Right ? 0 : 0.88; if (i.opacity == 0) page.items.pop_back(); }
            if (o.legendFrame) page.stroke(box(from, from + glm::dvec2(s.width, s.height)), glm::vec3(0.45f), 0.4).round = false;
            names(entries[at], s, from);
        }
    }
    if (outside && all.width > 0) {
        for (Panel& p : panels) p.legend = legend;
        const glm::dvec2 from((low.x + high.x - all.width) / 2, legend == Options::Below ? edge : page.height - edge - all.height - (title.width > 0 ? 1.65 * em : 0));
        const double left = std::clamp(from.x, edge, std::max(edge, page.width - edge - all.width));
        if (o.legendFrame) page.stroke(box({left, from.y}, {left + all.width, from.y + all.height}), glm::vec3(0.45f), 0.4).round = false;
        names(together, all, {left, from.y});
    }
    if (bar.used()) bar.draw(page, high.x + 0.8 * em, low.y, high.y);
    if (title.width > 0) page.text(o.title, {(low.x + high.x) / 2, page.height - edge}, {0.5, 1}, 1.1 * em, INK);
    out.panels = panels;
    return out;
}

} // namespace figure
