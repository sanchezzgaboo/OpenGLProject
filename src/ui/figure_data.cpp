// What the figures have to draw: the graph, and each one of the other plots of the program, as numbers and with the names of its axes.
// The curves that are formulas are followed later, in figure/collect.h
#include "ui/ui.h"
#include "ui/tools.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

using figure::Data;
using figure::Series;
static const double PI = 3.14159265358979323846;

// A curve with many points keeps the largest and the smallest one of each small piece
static std::vector<glm::dvec2> joined(const std::vector<double>& x, const std::vector<double>& y) {
    std::vector<glm::dvec2> out;
    const size_t n = std::min(x.size(), y.size()), each = std::max<size_t>(1, n / 6000);
    for (size_t i = 0; i < n; i += each) {
        size_t least = i, most = i;
        for (size_t k = i; k < std::min(i + each, n); k++) { if (y[k] < y[least]) least = k; if (y[k] > y[most]) most = k; }
        out.push_back({x[std::min(least, most)], y[std::min(least, most)]});
        if (least != most) out.push_back({x[std::max(least, most)], y[std::max(least, most)]});
    }
    return out;
}

// With the light theme, because the paper is white
Settings UI::paperSettings() const {
    Settings s = settings;
    if (graph.figure.colors != figure::Options::Theme && theme_.dark) {
        s.theme = 2;
        for (int& c : s.colors) c = -1;
    }
    s.minorGrid = s.majorGrid = s.axes = s.numbers = s.box = s.floorGrid = s.axes3D = false;
    return s;
}

std::vector<UI::FigureSource> UI::figureSources() const {
    std::vector<FigureSource> all;
    if (!graph.motor) all.push_back({"", graph.wave ? "Voltage along the line" : graph.is3D ? "The drawing in space" : "The graph"});
    if (!cuts_.empty() && measures()) all.push_back({"cut", "The values along the cuts"});
    if (const TimeGraph t = timeGraph(); !t.curves.empty()) all.push_back({"time", t.title + " against the time"});
    if (graph.antenna) if (const auto p = antennas_.now(); p && p->sweep.size() > 1) { all.push_back({"impedance", "Impedance of the antenna"}); all.push_back({"swr", "SWR of the antenna"}); }
    if (graph.wave) if (const auto p = lines_.now(); p && p->error.empty()) {
        if (p->times.size() > 1) all.push_back({"ends", "Voltage at both ends"});
        if (p->sweep.size() > 1) { all.push_back({"swr", "SWR at the source"}); all.push_back({"impedance", "Impedance at the source"}); }
        if (!p->seen.empty()) all.push_back({"smith", "Smith chart"});
    }
    if (graph.motor) if (const auto p = motors_.now(); p && p->error.empty()) {
        if (!p->times.empty()) all.push_back({"signals", "Signals of the motor"});
        if (!p->curves.empty()) all.push_back({"curves", p->request.options.look == MotorOptions::Angle ? "Torque against the angle" : p->request.options.look == MotorOptions::Speed ? "Torque against the speed" : "Currents and errors of the steps"});
    }
    return all;
}

// The list of a simulation in time as a system of equations: profile, against the time, or one against another one
void UI::simulationFigure(Data& d, const FigureLine& line) const {
    const auto s = simulator_.now();
    if (!s || s->ready() < 1) return;
    const auto& r = s->request;
    const auto named = [](const std::string& name) { return name.empty() ? std::string() : "$" + MathField(name).latex() + "$"; };
    const int frames = s->ready();
    int axes = 0;
    std::string up;
    if (r.dimensions == 1 || (r.dimensions == 0 && !graph.sim.plane)) {
        size_t c = 0;
        int last = 0;
        for (const Expression& e : graph.expressions) for (const Curve& curve : curvesOf(*s, e)) {
            if (e.id != last) { c = 0; last = e.id; }                        // one line can have several coordinates
            const std::string name = named(e.coordinates.size() > c ? e.coordinates[c] : s->series[curve.series].name);
            c++;
            up = axes++ ? "" : name;
            Series& q = line(std::to_string(e.id) + (c > 1 ? "." + std::to_string(c) : ""), name, curve.color, 0);
            std::vector<double> x, y;
            if (r.dimensions == 1) for (int i = 0; i < s->size; i++) { x.push_back(s->place(i)); y.push_back(s->at(simTime_, curve.series, i)); }
            else for (int k = 0; k < frames; k++) { x.push_back(s->time(k)); y.push_back(s->frame(k, curve.series)[0]); }
            q.lines.push_back(joined(x, y));
        }
        d.x = r.dimensions == 1 ? "$x$" : "$t$"; d.y[0] = up;
        d.low.x = r.dimensions == 1 ? r.low : 0; d.high.x = r.dimensions == 1 ? r.high : s->time(frames - 1);
        d.ratio = 0;
        if (r.dimensions == 0) d.low.y = d.high.y = NAN;
    } else if (r.dimensions == 0) {
        const auto track = [&](const Expression& e, int a, int b) {
            if (graph.is3D) {
                const int c = seriesOf(*s, e, 2);
                Data::Track t{figure::paperColor(colorOf(e, theme_), graph.figure.colors), 0.8 * graph.figure.thick, {}};
                for (int k = 0; k < frames; k++) t.points.push_back({s->frame(k, a)[0], s->frame(k, b)[0], c < 0 ? 0 : s->frame(k, c)[0]});
                d.tracks.push_back(std::move(t));
                return;
            }
            Series& q = line(std::to_string(e.id), e.kind == Kind::Measure ? "" : named(s->series[a].name), colorOf(e, theme_), 0);
            q.lines.emplace_back();
            for (int k = 0; k < frames; k++) q.lines[0].push_back({s->frame(k, a)[0], s->frame(k, b)[0]});
            if (!axes++) { d.x = named(s->series[a].name); d.y[0] = named(s->series[b].name); } else { d.x = "$x$"; d.y[0] = "$y$"; }
        };
        for (const Expression& e : graph.expressions) if (e.visible && e.kind == Kind::Measure && seriesOf(*s, e, 1) >= 0) track(e, seriesOf(*s, e, 0), seriesOf(*s, e, 1));
        if (!axes) if (const auto [a, b] = phase(*s); a >= 0) for (const Expression& e : graph.expressions) if (e.id == s->series[a].id) track(e, a, b);
        if (axes && !graph.sim.rods) d.ratio = 0;
    }
}

// The functions of a particle over their energies, with the potential
void UI::quantumFigure(Data& d, const FigureLine& line) const {
    const auto p = quantum_.now();
    if (!p || !p->error.empty()) return;
    const QuantumOptions &o = graph.quant, &used = p->request.options;
    const std::string length = o.nano ? " (nm)" : " ($a_0$)";
    d.x = "$x$" + length;
    if (o.space == QuantumOptions::Plane) {
        d.y[0] = "$y$" + length;
        line("border", "", theme_.text, 0).lines.push_back({{used.from, used.from}, {used.to, used.from}, {used.to, used.to}, {used.from, used.to}, {used.from, used.from}});
        if (!o.packet || p->film.empty()) return;
        // The wave: the color is its phase, and the opacity its size
        const auto& f = quantumFrame(*p);
        auto image = std::make_shared<figure::Image>();
        image->width = image->height = p->side;
        const float most = (float)std::max(f.high, 1e-30);
        for (int j = p->side; j-- > 0;) for (int i = 0; i < p->side; i++) {
            const size_t k = (size_t)j * p->side + i;
            const float part = std::min(std::abs(f.values[k]) / most, 1.0f), under = 0.55f * p->cover[k], shown = o.show ? std::sqrt(part) * 0.95f : part, all = 1 - (1 - shown) * (1 - under);
            const glm::vec3 c = o.show ? strengthColor(part * part) : phaseColor(std::arg(f.values[k])), mixed = all > 1e-4f ? (c * shown + glm::vec3(0.45f) * under * (1 - shown)) / all : c;
            for (int m = 0; m < 3; m++) image->pixels.push_back((unsigned char)std::lround(std::clamp(mixed[m], 0.0f, 1.0f) * 255));
            image->pixels.push_back((unsigned char)std::lround(std::clamp(all, 0.0f, 1.0f) * 255));
        }
        d.image = image;
        d.imageLow = glm::dvec2(p->from - 0.5 * p->apart); d.imageHigh = glm::dvec2(p->from + (p->side - 0.5) * p->apart);
        Series& screen = line("screen", "", theme_.text, 0);
        screen.lines.push_back({{o.screen, o.from}, {o.screen, o.to}});
        screen.width *= 0.5;
        float high = 0;
        for (const float v : p->film.back()->marks) high = std::max(high, v);
        if (high > 0) {
            Series& marks = line("marks", "Seen by the screen", theme_.palette[1], 0);
            marks.lines.emplace_back();
            for (size_t i = 0; i < f.marks.size(); i++) marks.lines[0].push_back({o.to + (0.02 + 0.15 * f.marks[i] / high) * (o.to - o.from), o.from + (i + 1) * p->step});
        }
        return;
    }
    if (o.space != QuantumOptions::Line || p->states.empty()) return;
    d.y[0] = o.nano ? "Energy (eV)" : "Energy ($E_h$)";
    d.ratio = 0;
    d.low.x = used.from; d.high.x = used.to;
    const double tall = d.high.y - d.low.y;                                   // what is seen on the screen
    const auto line_ = std::find_if(graph.expressions.begin(), graph.expressions.end(), [](const Expression& e) { return e.name == "V"; });
    if (!p->potential.empty() && (line_ == graph.expressions.end() || line_->visible)) {
        Series& v = line("V", "$V(x)$", line_ == graph.expressions.end() ? theme_.text : colorOf(*line_, theme_), 0);
        v.lines.emplace_back();
        for (int i = 0; i < p->size; i++) v.lines[0].push_back({p->from + i * p->step, std::clamp(p->potential[i], d.low.y - 10 * tall, d.high.y + 10 * tall)});
    }
    const auto level = [&](double energy) { Series& q = line("levels", "", theme_.dimText, 0); q.lines.push_back({{used.from, energy}, {used.to, energy}}); q.width *= 0.4; };
    const auto wave = [&](const std::string& key, const std::string& name, glm::vec3 ink, double base, double size, const std::function<double(int)>& value) {
        level(base);
        Series& q = line(key, name, ink, 0);
        q.lines.emplace_back();
        for (int i = 0; i < p->size; i++) q.lines[0].push_back({p->from + i * p->step, base + size * value(i)});
        q.region = q.lines;
        q.region[0].push_back({q.lines[0].back().x, base}); q.region[0].push_back({q.lines[0].front().x, base});
        q.fill = 0.25;
    };
    const std::string shown = o.show ? "|\\psi" : "\\psi", after = o.show ? "|^2" : "";
    if (o.packet && !p->parts.empty()) {
        const auto u = p->packet(quantumTime_);
        const double most = std::pow(2 * PI * used.sigma * used.sigma, -0.25);
        wave("packet", "$" + shown + "(x, t)" + after + "$", theme_.palette[0], p->energy(), (o.show ? 0.17 : 0.25) * tall / (o.show ? most * most : most), [&](int i) { return o.show ? std::norm(u[i]) : u[i].real(); });
        return;
    }
    const auto [chosen, other] = quantumChosen(*p);
    const int count = (int)p->states.size();
    double space = 1e300;
    for (int i = 1; i < count; i++) if (const double e = p->states[i].energy - p->states[i - 1].energy; e > 0.02 * (p->states[count - 1].energy - p->states[0].energy) / count) space = std::min(space, e);
    if (space > 1e299) space = std::max(std::fabs(p->states[0].energy), 1e-9);
    space = std::max(space, (chosen >= 0 ? 0.2 : 0.04) * tall);
    const double hbar = used.action();
    for (int i = 0; i < count; i++) {
        if ((chosen >= 0 && i != chosen) || other >= 0 || p->states[i].energy > d.high.y) { level(p->states[i].energy); continue; }
        const auto& u = p->states[i].values;
        double most = 0;
        for (const double v : u) most = std::max(most, std::fabs(v));
        const double turn = chosen >= 0 && !o.show ? std::cos(p->states[i].energy * quantumTime_ / hbar) : 1;
        wave("state " + std::to_string(i + 1), "$" + shown + "_{" + std::to_string(i + 1) + "}" + after + "$", theme_.palette[i % 6], p->states[i].energy, 0.75 * space / (o.show ? most * most : most), [&](int k) { return o.show ? u[k] * u[k] : u[k] * turn; });
    }
    if (other >= 0) {
        const auto &u = p->states[chosen].values, &w = p->states[other].values;
        double most = 0;
        for (size_t i = 0; i < u.size(); i++) most = std::max(most, std::fabs(u[i]) + std::fabs(w[i]));
        const double one = p->states[chosen].energy * quantumTime_ / hbar, two = p->states[other].energy * quantumTime_ / hbar;
        wave("sum", "$" + shown + "(x, t)" + after + "$", theme_.palette[0], (p->states[chosen].energy + p->states[other].energy) / 2, 0.75 * space / (o.show ? most * most / 2 : most / std::sqrt(2.0)),
             [&](int k) { return o.show ? (u[k] * u[k] + w[k] * w[k]) / 2 + u[k] * w[k] * std::cos(two - one) : (u[k] * std::cos(one) + w[k] * std::cos(two)) / std::sqrt(2.0); });
    }
}

// The circles of the chart, and the way from the load to the source
void UI::smithFigure(Data& d, const LinePicture& p, const FigureLine& line) const {
    using Complex = std::complex<double>;
    const LineOptions& o = p.request.options;
    const auto place = [](Complex g) { return glm::dvec2(g.real(), g.imag()); };
    const glm::vec3 gray(0.62f);
    d.list = false;
    d.low = glm::dvec2(-1.08); d.high = glm::dvec2(1.08);
    d.x = d.y[0] = "";
    Series& grid = line("chart", "", gray, 0);
    grid.width *= 0.35;
    const auto along = [&](const auto& z, double from, double to) {
        grid.lines.emplace_back();
        for (int k = 0; k <= 160; k++) grid.lines.back().push_back(place(reflection(z(std::tan(from + (to - from) * k / 160)), 1)));
    };
    const double most = PI / 2 - 1e-6;
    grid.lines.push_back({{-1, 0}, {1, 0}});
    for (const double v : {0.2, 0.5, 1.0, 2.0, 5.0}) {
        along([&](double s) { return Complex(v, s); }, -most, most);
        for (const double sign : {1.0, -1.0}) along([&](double s) { return Complex(s, sign * v); }, 0, most);
    }
    Series& rim = line("rim", "", glm::vec3(0.1f), 0);
    rim.width *= 0.7;
    rim.lines.emplace_back();
    for (int k = 0; k <= 240; k++) rim.lines[0].push_back({std::cos(2 * PI * k / 240), std::sin(2 * PI * k / 240)});
    if (p.sweep.size() > 1) {
        Series& sweep = line("sweep", "Against the frequency", theme_.dimText, 0);
        sweep.width *= 0.7;
        sweep.lines.emplace_back();
        for (const auto& [f, z] : p.sweep) sweep.lines[0].push_back(place(reflection(z, p.reference)));
    }
    Series& way = line("way", "Along the line", theme_.palette[0], 0);
    way.lines.emplace_back();
    const int n = p.cells, stub = o.stub ? std::clamp((int)std::lround((o.metres - o.from) / p.step), 1, n) : -1;
    for (int k = n; k >= 0; k--) {
        if (k == stub && k < n) { const Complex a = 1.0 / p.seen[k + 1], b = 1.0 / p.seen[k]; for (int i = 1; i < 60; i++) way.lines[0].push_back(place(reflection(1.0 / (a + (b - a) * (i / 60.0)), p.reference))); }
        way.lines[0].push_back(place(reflection(p.seen[k], p.reference)));
    }
    const glm::dvec2 end = way.lines[0].back();
    for (const auto& [name, at, ink] : {std::tuple{"Load", place(reflection(p.load, p.reference)), theme_.palette[2]}, std::tuple{"Source", end, theme_.palette[1]}}) {
        Series& dot = line(name, name, ink, 0);
        dot.lines.push_back({at}); dot.plot = 4; dot.data = true; dot.size = 2.6;
    }
}

Data UI::figureData(const std::string& source) {
    const figure::Options& o = graph.figure;
    Data d;
    d.constants = graph.constants;
    const Theme before = theme_;
    theme_ = currentTheme(paperSettings());                                  // the same functions choose the colors
    // A line that is not of the list
    const auto line = [&](const std::string& key, const std::string& name, glm::vec3 ink, int panel) -> Series& {
        d.series.emplace_back();
        Series& s = d.series.back();
        s.key = key;
        s.color = figure::paperColor(ink, o.colors);
        s.width = o.thick;
        s.panel = panel;
        // The one of an expression has the look that was chosen there
        const std::map<std::string, std::string>* look = nullptr;
        for (const Expression& e : graph.expressions) if (std::to_string(e.id) == key) look = &e.start;
        if (!look) if (const auto it = o.series.find(key); it != o.series.end()) look = &it->second;
        static const std::map<std::string, std::string> none;
        figure::applyLook(s, look ? *look : none, name);
        return s;
    };
    const auto curve = [&](const std::string& key, const std::string& name, glm::vec3 ink, int panel, const std::vector<double>& x, const std::vector<double>& y) { line(key, name, ink, panel).lines.push_back(joined(x, y)); };
    static const char* const units[] = {"m", "cm", "mm"};
    const auto swr = [](std::complex<double> z, double reference) { const double g = std::abs(reflection(z, reference)); return g < 1 - 1e-6 ? (1 + g) / (1 - g) : NAN; };
    const auto sweepOf = [&](const std::vector<std::pair<double, std::complex<double>>>& sweep, double reference, bool ratio) {
        std::vector<double> f, a, b;
        for (const auto& [megahertz, z] : sweep) { f.push_back(megahertz); a.push_back(ratio ? swr(z, reference) : z.real()); b.push_back(z.imag()); }
        d.x = "Frequency (MHz)";
        if (ratio) { curve("SWR", "", theme_.palette[1], 0, f, a); d.y[0] = "SWR"; d.low.y = 1; d.high.y = 6; }
        else { curve("R", "$R$", theme_.palette[2], 0, f, a); curve("X", "$X$", theme_.palette[0], 0, f, b); d.y[0] = "Impedance ($\\Omega$)"; }
    };
    d.list = false;
    if (source == "cut" && measures()) {
        const CutGraph g = cutGraph();
        for (const CutGraph::Line& l : g.lines) {
            curve(std::to_string(l.cut->id), l.cut->text.empty() ? "" : figure::legendName(*l.cut), colorOf(*l.cut, theme_), 0, l.x, l.value);
            if (!l.formula.empty()) { line(std::to_string(l.cut->id) + ".formula", "Formula", theme_.text, 0).lines.push_back(joined(l.x, l.formula)); d.series.back().dash = 2; }
        }
        const std::string name = g.name;                                     // |B| or Bx
        d.y[0] = (name.size() == 2 && name[1] >= 'x' ? "$" + name.substr(0, 1) + "_" + name.substr(1) + "$" : name.size() < 5 ? "$" + name + "$" : name) + " (" + g.unit + ")";
        d.x = (g.axis < 0 ? "Distance" : std::string("$") + "xyz"[g.axis] + "$") + " (" + units[std::clamp(graph.magnetic ? graph.field.unit : graph.mat.unit, 0, 2)] + ")";
    } else if (source == "time") {
        const TimeGraph g = timeGraph();
        for (size_t i = 0; i < g.curves.size(); i++) {
            const TimeGraph::Curve& c = g.curves[i];
            const std::string name = c.name.size() > 1 && std::isdigit((unsigned char)c.name[1]) ? "$" + c.name.substr(0, 1) + "_{" + c.name.substr(1) + "}$" : c.name;
            curve(c.name.empty() ? "curve " + std::to_string(i + 1) : c.name, name, c.ink, 0, c.t, c.v);
        }
        d.x = "Time (s)"; d.y[0] = g.title + " (" + g.unit + ")";
    } else if (graph.antenna && (source == "swr" || source == "impedance")) {
        if (const auto p = antennas_.now()) sweepOf(p->sweep, 50, source == "swr");
    } else if (graph.wave && (source == "swr" || source == "impedance")) {
        if (const auto p = lines_.now()) sweepOf(p->sweep, p->reference, source == "swr");
    } else if (graph.wave && source == "ends") {
        if (const auto p = lines_.now()) { curve("Source", "Source", theme_.palette[1], 0, p->times, p->start); curve("Load", "Load", theme_.palette[2], 0, p->times, p->end); }
        d.x = "Time (ns)"; d.y[0] = "Voltage (V)";
    } else if (graph.wave && source == "smith") {
        if (const auto p = lines_.now(); p && !p->seen.empty()) smithFigure(d, *p, line);
    } else if (graph.motor) {
        if (const auto p = motors_.now(); p && source == "curves") {
            const int look = p->request.options.look;
            const bool shape = look != MotorOptions::Angle && look != MotorOptions::Speed;
            for (size_t i = 0; i < p->curves.size(); i++) {
                const MotorPicture::Curve& c = p->curves[i];
                const bool again = i && p->curves[i - 1].name == c.name;      // the currents of both coils have one name
                Series& s = line(c.name + (again ? " B" : ""), again ? "" : c.name, theme_.palette[c.color], shape && i < p->curves.size() / 3 ? 1 : 0);
                s.lines.push_back(joined(c.x, c.y));
                if (c.dots) { s.plot = 4; s.data = true; }
            }
            d.x = look == MotorOptions::Angle ? "Angle of the shaft (degrees)" : look == MotorOptions::Speed ? "Speed (full steps/s)" : "Electric angle $u$ (degrees)";
            d.y[0] = shape ? "Current (A)" : "Torque (N m)"; d.y[1] = "Error (degrees)";
        } else if (p) {
            using Sample = MotorPicture::Sample;
            const MotorOptions& m = graph.mot;
            const double step = 360.0 / (4 * p->data.teeth), from = motorTo_ > motorFrom_ ? motorFrom_ : 0, to = motorTo_ > motorFrom_ ? motorTo_ : p->seconds;
            const double size = to < 1e-3 ? 1e6 : to < 2 ? 1e3 : 1;
            std::vector<double> t;
            size_t first = 0, last = 0;
            for (size_t k = 0; k < p->times.size(); k++) if (p->times[k] >= from && p->times[k] <= to) { if (t.empty()) first = k; last = k; t.push_back(p->times[k] * size); }
            int panel = 0;
            const auto signal = [&](const std::string& key, const std::string& name, glm::vec3 ink, float Sample::* a, float Sample::* b, double by) {
                std::vector<double> v;
                if (!t.empty()) for (size_t k = first; k <= last; k++) v.push_back((p->samples[k].*a - (b ? p->samples[k].*b : 0)) * by);
                curve(key, name, ink, panel, t, v);
            };
            const glm::vec3 one = theme_.palette[0], two = theme_.palette[2], other = theme_.palette[1], gray(0.55f);
            const auto next = [&](const char* name) { if (panel < figure::PANELS) d.y[panel] = name; panel++; };
            if (m.position) { signal("wanted position", "Wanted", other, &Sample::wanted, nullptr, step); signal("position", "Rotor", one, &Sample::position, nullptr, step); next("Position (degrees)"); }
            if (m.error) { signal("error", "", one, &Sample::position, &Sample::wanted, step); next("Error (degrees)"); }
            if (m.current) {
                signal("wanted A", "Wanted", gray, &Sample::ra, nullptr, 1); signal("wanted B", "", gray, &Sample::rb, nullptr, 1);
                signal("coil A", "Coil A", one, &Sample::ia, nullptr, 1); signal("coil B", "Coil B", two, &Sample::ib, nullptr, 1); next("Current (A)");
            }
            if (m.voltage) { signal("voltage", "", one, &Sample::va, nullptr, 1); next("Voltage (V)"); }
            if (m.torque) { signal("torque", "", one, &Sample::torque, nullptr, 1000); next("Torque (mN m)"); }
            if (m.speeds) { signal("speed", "", one, &Sample::speed, nullptr, 30 / PI); next("Speed (rpm)"); }
            d.x = size == 1e6 ? "Time ($\\mu$s)" : size == 1e3 ? "Time (ms)" : "Time (s)";
        }
    } else {
        // What is on the screen
        const glm::dvec2 half = glm::dvec2(area_.width, area_.height) * 0.5 * view2D.unitsPerPixel;
        d.low = view2D.center - half; d.high = view2D.center + half;
        d.ratio = view2D.unitsPerPixel.y / view2D.unitsPerPixel.x;
        d.x = "$x$"; d.y[0] = "$y$";
        d.list = !graph.simulate && !graph.wave;
        if (graph.materials && !graph.mat.space && graph.mat.stage != MaterialOptions::Build) d.list = !painting_ && !gas_.view;
        if (graph.materials) { const std::string unit = std::string(" (") + units[std::clamp(graph.mat.unit, 0, 2)] + ")"; d.x += unit; d.y[0] += unit; }
        if (graph.magnetic) { const std::string unit = std::string(" (") + units[std::clamp(graph.field.unit, 0, 2)] + ")"; d.x += unit; d.y[0] += unit; }
        if (graph.is3D) {
            d.space = true; d.upright = view3D.upright;
            d.eye = view3D.eye(); d.range = view3D.range;
            if (graph.simulate) simulationFigure(d, line);
        } else if (graph.simulate) simulationFigure(d, line);
        else if (graph.quantum) quantumFigure(d, line);
        else if (graph.wave) {
            if (const auto p = lines_.now(); p && p->error.empty() && !p->volts.empty()) {
                std::vector<double> x, v, i, w, c;
                for (int k = 0; k <= p->cells; k++) { x.push_back(k * p->step); v.push_back(std::abs(p->volts[k])); w.push_back((p->volts[k] * std::polar(1.0, antennaPhase_)).real()); i.push_back(std::abs(p->amperes[k])); }
                curve("largest voltage", "$|V|$", theme_.palette[0], 0, x, v);
                curve("voltage now", "$v$ now", theme_.palette[2], 0, x, w);
                if (graph.tl.current) { curve("largest current", "", theme_.palette[1], 1, x, i); d.y[1] = "$|I|$ (A)"; }
            } else if (p && p->error.empty() && !p->frames.empty()) {
                const size_t frame = std::min((size_t)(std::upper_bound(p->frameTimes.begin(), p->frameTimes.end(), simTime_ * (1 + 1e-9)) - p->frameTimes.begin()), p->frames.size());
                std::vector<double> x;
                for (int k = 0; k <= p->cells; k++) x.push_back(k * p->step);
                const auto &v = p->frames[frame ? frame - 1 : 0], &i = p->currents[frame ? frame - 1 : 0];
                curve("voltage", "", theme_.palette[0], 0, x, {v.begin(), v.end()});
                if (graph.tl.current) { curve("current", "", theme_.palette[1], 1, x, {i.begin(), i.end()}); d.y[1] = "Current (A)"; }
            }
            d.x = "Place (m)"; d.y[0] = "Voltage (V)";
            d.low.y = d.high.y = NAN; d.ratio = 0;
            d.low.x = 0; d.high.x = graph.tl.metres;
        } else if (graph.materials && painting_ && !smoky() && materialNow_) {
            for (const Painting::Border& b : painting_->borders) for (const Expression& e : graph.expressions) if (e.id == materialNow_->request.pieces[b.piece].id && e.style.lines) {
                Series& s = line(std::to_string(e.id), "", glm::vec3(0.1f), 0);
                s.width *= 0.6;
                s.lines.push_back(b.points);
            }
        } else if (smoky() && gas_.view && gas_.shape && graph.mat.stage != MaterialOptions::Build) {
            for (const auto& q : gas_.shape->lines) for (const Expression& e : graph.expressions) if (e.id == q.id && e.visible && q.solid) {
                Series& s = line(std::to_string(e.id), "", colorOf(e, theme_), 0);
                for (size_t i = 0; i + 1 < q.points.size(); i += 2) s.lines.push_back({q.points[i], q.points[i + 1]});
            }
        }
        if (!bars_.empty() && !graph.wave && !graph.motor) d.bar = bars_.front();
    }
    theme_ = before;
    if (d.series.empty() && !d.list && !d.space && !d.image) d.problem = "There is nothing to draw yet";
    return d;
}
