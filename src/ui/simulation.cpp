// The part of the interface that is only for the equations that evolve in time: their options, their values at the start and at the
// ends, the time, and the drawing
#include "ui/ui.h"
#include "ui/tools.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

static const float LABEL = 62;                                       // width of the names at the left of the options

static std::string shortText(double v, int digits = 4) {
    char text[40];
    std::snprintf(text, sizeof text, "%.*g", digits, std::fabs(v) < 1e-13 ? 0.0 : v);
    return text;
}

// A number with few digits, at least v
static double roundUp(double v) {
    const double p = std::pow(10, std::floor(std::log10(v)));
    for (const double k : {1.0, 1.2, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0}) if (v <= k * p * (1 + 1e-9)) return k * p;
    return 10 * p;
}

std::string withUnit(double v, const char* unit, int digits) {
    static const std::pair<double, const char*> sizes[] = {{1e9, "G"}, {1e6, "M"}, {1e3, "k"}, {1, ""}, {1e-3, "m"}, {1e-6, "\xC2\xB5"}, {1e-9, "n"}, {1e-12, "p"}, {1e-15, "f"}, {1e-18, "a"}};
    char text[60];
    const std::string name = *unit ? std::string(" ") : "";
    for (const auto& [size, prefix] : sizes) if (std::fabs(v) >= 0.99995 * size) {
        const double w = v / size;
        std::snprintf(text, sizeof text, "%.*g", std::max(digits, std::fabs(w) >= 99.95 ? 3 : 1), w);
        return text + (*unit ? name + prefix + unit : *prefix ? std::string(" ") + prefix : "");
    }
    return "0" + name + unit;
}

// Blue for negative values, red for positive ones, and gray in the middle
glm::vec3 signedColor(double part) {
    static const glm::vec3 colors[] = {{0.09f, 0.27f, 0.62f}, {0.33f, 0.56f, 0.85f}, {0.74f, 0.75f, 0.76f}, {0.88f, 0.47f, 0.36f}, {0.66f, 0.13f, 0.17f}};
    const double x = std::clamp(std::isfinite(part) ? part : 0.5, 0.0, 1.0) * 4;
    const int i = std::min((int)x, 3);
    return glm::mix(colors[i], colors[i + 1], (float)(x - i));
}

// From a cold blue to a white that burns
static glm::vec3 heatColor(double part) {
    static const glm::vec3 colors[] = {{0.10f, 0.22f, 0.62f}, {0.30f, 0.20f, 0.68f}, {0.55f, 0.16f, 0.62f}, {0.78f, 0.17f, 0.42f}, {0.92f, 0.28f, 0.22f},
                                       {0.98f, 0.47f, 0.12f}, {1.00f, 0.67f, 0.16f}, {1.00f, 0.86f, 0.40f}, {1.00f, 0.98f, 0.86f}};
    const double x = std::clamp(std::isfinite(part) ? part : 0, 0.0, 1.0) * 8;
    const int i = std::min((int)x, 7);
    return glm::mix(colors[i], colors[i + 1], (float)(x - i));
}

// part: from 0 to 1, for the colors that are chosen
glm::vec3 UI::simColor(double part) const { return simSigned_ ? signedColor(part) : graph.sim.colors ? heatColor(part) : strengthColor(part); }

int UI::seriesOf(const Simulation& s, const Expression& e, int part) const {
    for (size_t i = 0; i < s.series.size(); i++) if (s.series[i].id == e.id && s.series[i].part == part) return (int)i;
    return -1;
}

// x_1 as it is read, with its Greek letter
static std::string niceName(const std::string& whole) {
    std::string name = whole.substr(0, whole.find('_'));
    static const std::pair<const char*, const char*> letters[] = {{"theta", "\xCE\xB8"}, {"phi", "\xCF\x86"}, {"alpha", "\xCE\xB1"}, {"beta", "\xCE\xB2"}, {"omega", "\xCF\x89"}, {"rho", "\xCF\x81"}, {"lambda", "\xCE\xBB"}, {"psi", "\xCF\x88"}, {"gamma", "\xCE\xB3"}};
    const std::string low = whole.size() > name.size() ? whole.substr(name.size() + 1) : "";
    for (const auto& [word, letter] : letters) if (name == word) { name = letter; break; }
    return name + low;
}

// What a line draws against the time or the place. The one of L or H has all its coordinates, each one with its color
std::vector<UI::Curve> UI::curvesOf(const Simulation& s, const Expression& e) const {
    std::vector<Curve> all;
    if (!e.visible) return all;
    if (e.coordinates.empty()) { if (const int i = seriesOf(s, e, 0); i >= 0 && !(e.kind == Kind::Measure && seriesOf(s, e, 1) >= 0)) all.push_back({i, colorOf(e, theme_), ""}); return all; }
    for (size_t k = 0; k < e.coordinates.size(); k++) if (const int i = seriesOf(s, e, 2 * (int)k); i >= 0)
        all.push_back({i, k ? theme_.palette[(e.color + k) % std::size(theme_.palette)] : colorOf(e, theme_), e.coordinates.size() > 1 ? niceName(e.coordinates[k]) : ""});
    return all;
}

// Play, back to the start and the time
void UI::timeBar(double total, float width) {
    const float pad = 10 * scale_, gap = 6 * scale_;
    ImGui::SetCursorPosX(pad);
    const float size = ImGui::GetFrameHeight();
    ImDrawList* list = ImGui::GetWindowDrawList();
    const ImU32 ink = color(theme_.text);
    ImVec2 p = ImGui::GetCursorScreenPos();
    const float r = 5 * scale_;
    if (ImGui::Button("##play", {size, size})) simPlaying_ = !simPlaying_;
    tooltip(simPlaying_ ? "Stop" : "Play");
    ImVec2 c = {p.x + size / 2, p.y + size / 2};
    if (simPlaying_) for (const float x : {-0.55f, 0.55f}) list->AddRectFilled({c.x + x * r - 1.4f * scale_, c.y - r}, {c.x + x * r + 1.4f * scale_, c.y + r}, ink);
    else list->AddTriangleFilled({c.x - r * 0.7f, c.y - r}, {c.x - r * 0.7f, c.y + r}, {c.x + r * 1.1f, c.y}, ink);
    ImGui::SameLine(0, 2 * scale_);
    p = ImGui::GetCursorScreenPos();
    if (ImGui::Button("##start", {size, size})) simTime_ = 0;
    tooltip("Back to the start");
    c = {p.x + size / 2, p.y + size / 2};
    list->AddRectFilled({c.x - r, c.y - r}, {c.x - r + 2.2f * scale_, c.y + r}, ink);
    list->AddTriangleFilled({c.x + r, c.y - r}, {c.x + r, c.y + r}, {c.x - r * 0.6f, c.y}, ink);
    ImGui::SameLine(0, gap);
    char now[40], widest[40];
    const int digits = std::clamp(2 - (int)std::floor(std::log10(total / 10)), 0, 8);
    std::snprintf(now, sizeof now, "t = %.*f", digits, simTime_);
    std::snprintf(widest, sizeof widest, "t = %.*f", digits, total);
    if (track("##time", simTime_, 0, total, width - ImGui::GetCursorPosX() - pad, now, ImGui::CalcTextSize(widest).x + 8 * scale_)) simPlaying_ = false;
}

void UI::askEquations(double seconds) {
    // While an equation is being written the last ones stay
    if (graph.request || lastEdit_ < 0 || ImGui::GetTime() - lastEdit_ > 1) simulator_.ask(graph.request);
    const auto s = simulator_.now();
    if (!s) { simProblem_.clear(); return; }
    // With another problem, and not when a slider moves, the time and the view start again
    std::string problem = std::to_string(s->request.dimensions) + graph.sim.low + "|" + graph.sim.high + "|" + graph.sim.time + (graph.sim.plane ? "plane" : "");
    for (const auto& x : s->series) problem += "|" + x.name;
    if (problem != simProblem_) {
        if (!simStill_) { simTime_ = 0; simPlaying_ = true; }
        simProblem_ = problem;
        simHigh_ = 0;
        fitted_ = 0;
    }
    if (fitted_ < (s->finished() ? 2 : 1)) {
        if (!keepView_) fitView(*s);                               // a file can have its own view
        fitted_ = s->finished() ? 2 : 1;
        if (fitted_ == 2) keepView_ = false;
    }
    const double total = s->request.seconds, reached = s->finished() && s->ready() == s->count ? total : s->time(std::max(s->ready() - 1, 0));
    if (simPlaying_) {
        double speed = 0;
        try { if (!graph.sim.rate.empty()) speed = compute(parseStatement(graph.sim.rate, {}, graph.options).lhs, graph.constants, graph.functions).re; } catch (const ExpressionError&) {}
        // As the clock, when it is neither too short nor too long
        if (!(speed > 0)) speed = total < 4 || total > 30 ? total / 10 : 1;
        simTime_ += std::min(seconds, 0.1) * speed;
        if (simTime_ > reached) simTime_ = s->finished() ? 0 : reached;
    }
    simTime_ = std::clamp(simTime_, 0.0, total);

    // The limits of the colors are the ones of the whole time, and they only change when they are not useful
    simSheet_ = nullptr;
    simBlock_ = nullptr;
    if (s->request.dimensions < 2) return;
    int shown = -1;
    for (const Expression& e : graph.expressions) if (e.visible && shown < 0) shown = seriesOf(*s, e, 0);
    if (shown < 0) return;
    simShown_ = shown;
    const auto [low, high] = s->limits(shown);
    const double most = std::max(std::fabs(low), std::fabs(high));
    if (most > 0 && std::isfinite(most) && (s->finished() || simHigh_ == 0) && (most > simHigh_ || most < 0.3 * simHigh_)) simHigh_ = roundUp(most);
    simSigned_ = low < -0.02 * most;
    if (s->request.dimensions == 2 || graph.sim.cut || !graph.sim.volume) makeSheet(*s);
    if (s->request.dimensions == 3 && graph.sim.volume) makeBlock(*s);
}

// The whole solution, for all the time
void UI::fitView(const Simulation& s) {
    const auto& r = s.request;
    double low[3] = {INFINITY, INFINITY, INFINITY}, high[3] = {-INFINITY, -INFINITY, -INFINITY};
    const auto include = [&](int axis, std::pair<double, double> l) { low[axis] = std::min(low[axis], l.first); high[axis] = std::max(high[axis], l.second); };
    bool same = false;
    if (r.dimensions >= 2) { view3D = View3D{}; view3D.range = 1.12 * std::max(std::fabs(r.low), std::fabs(r.high)); return; }
    if (!r.dimensions && graph.sim.plane) {
        for (const auto& m : r.measures) if (m.parts.size() > 1) for (size_t i = 0; i < s.series.size(); i++) if (s.series[i].id == m.id) { include(s.series[i].part, s.limits((int)i)); same = true; }
        if (same && graph.sim.rods) for (int k = 0; k < 2; k++) include(k, {0, 0});
        if (!same) { const auto [a, b] = phase(s); if (a < 0) return; include(0, s.limits(a)); include(1, s.limits(b)); }
    } else {
        include(0, r.dimensions ? std::pair<double, double>{r.low, r.high} : std::pair<double, double>{0, r.seconds});
        for (const Expression& e : graph.expressions) if (e.visible) if (const int i = seriesOf(s, e, 0); i >= 0 && seriesOf(s, e, 1) < 0) include(1, s.limits(i));
        for (const auto& q : r.equations) for (const Expression& e : graph.expressions) if (e.id == q.id && e.visible && q.part % 2 == 0) include(1, s.limits(seriesOf(s, e, q.part)));
    }
    if (graph.is3D) {
        double most = 0;
        for (int k = 0; k < 3; k++) if (std::isfinite(low[k])) most = std::max({most, std::fabs(low[k]), std::fabs(high[k])});
        view3D = View3D{};
        if (most > 0) view3D.range = 1.05 * most;
        return;
    }
    if (!std::isfinite(low[0]) || !std::isfinite(low[1]) || !std::isfinite(high[0]) || !std::isfinite(high[1])) return;
    const double wide = std::max(area_.width, 50), tall = std::max(area_.height, 50);
    for (int k = 0; k < 2; k++) {
        if (k && !same && low[1] > 0 && low[1] < 0.5 * high[1]) low[1] = 0;
        if (!(high[k] - low[k] > 1e-9 * std::max(std::fabs(high[k]), 1e-6))) { low[k] -= 1; high[k] += 1; }
        view2D.center[k] = (low[k] + high[k]) / 2;
        view2D.unitsPerPixel[k] = (high[k] - low[k]) / (0.8 * (k ? tall : wide));
    }
    view2D.center.y += view2D.unitsPerPixel.y * 10 * scale_;                 // the buttons are at the top
    if (same) view2D.unitsPerPixel = glm::dvec2(std::max(view2D.unitsPerPixel.x, view2D.unitsPerPixel.y));
}

// The two series of the plane when no line is a point: two unknowns, or one and its derivative
std::pair<int, int> UI::phase(const Simulation& s) const {
    std::vector<int> all;
    for (const Expression& e : graph.expressions) if (e.visible) if (const int i = seriesOf(s, e, 0); i >= 0 && seriesOf(s, e, 1) < 0) all.push_back(i);
    for (const Expression& e : graph.expressions) if (e.visible && e.coordinates.size() > 1) if (const int a = seriesOf(s, e, 0), b = seriesOf(s, e, 2); a >= 0 && b >= 0) return {a, b};      // its path
    for (const Expression& e : graph.expressions) if (e.visible && e.kind == Kind::Evolution && (e.order > 1 || !e.coordinates.empty())) {
        const int i = seriesOf(s, e, 0);
        if (i >= 0 && (all.size() < 2 || s.request.equations.size() == 1)) return {i, i + 1};
    }
    return all.size() > 1 ? std::pair<int, int>{all[0], all[1]} : std::pair<int, int>{-1, -1};
}

// Colors of the values in two dimensions, with height, or in a plane of the three of them
void UI::makeSheet(const Simulation& s) {
    if (!(simHigh_ > 0) || s.ready() < 1) return;
    const auto& r = s.request;
    const int n = s.size, step = settings.mesh ? 1 : std::max(1, (n - 1 + 119) / 120), count = (n - 1) / step + 1;
    const double at = simTime_ / r.seconds * (s.count - 1);
    const int k = std::clamp((int)at, 0, s.ready() - 1), next = std::min(k + 1, s.ready() - 1);
    const float part = (float)std::clamp(at - k, 0.0, 1.0);
    const float *a = s.frame(k, simShown_), *b = s.frame(next, simShown_);
    auto sheet = std::make_shared<Sheet>();
    sheet->size = count;
    sheet->points.resize((size_t)count * count);
    sheet->colors.resize(sheet->points.size());
    // The height is the value when it fits in the box, and if not the value by a simple number
    simHeight_ = simHigh_ <= view3D.range && simHigh_ >= 0.1 * view3D.range ? 1 : roundUp(0.25 * view3D.range / simHigh_);
    const int normal = graph.sim.slice, u = normal == 0 ? 1 : 0, v = normal == 2 ? 1 : 2;
    const size_t strides[] = {1, (size_t)n, (size_t)n * n};
    const double plane = std::clamp((graph.sim.offset - r.low) / s.step, 0.0, n - 1.0);
    const int layer = std::min((int)plane, n - 2);
    const float between = (float)(plane - layer);
    const auto value = [&](size_t cell) { return a[cell] + (b[cell] - a[cell]) * part; };
    for (int j = 0; j < count; j++) for (int i = 0; i < count; i++) {
        const int x = std::min(i * step, n - 1), y = std::min(j * step, n - 1);
        glm::dvec3 p(0);
        float w;
        if (r.dimensions == 2) {
            w = value((size_t)y * n + x);
            p = {s.place(x), s.place(y), w * simHeight_};
        } else {
            const size_t cell = x * strides[u] + y * strides[v] + layer * strides[normal];
            w = value(cell) * (1 - between) + value(cell + strides[normal]) * between;
            p[u] = s.place(x); p[v] = s.place(y); p[normal] = r.low + plane * s.step;
        }
        const size_t to = (size_t)j * count + i;
        sheet->points[to] = glm::vec3(p / view3D.range);
        sheet->colors[to] = simColor(simSigned_ ? 0.5 + 0.5 * w / simHigh_ : w / simHigh_);
    }
    sheet->light = r.dimensions == 2;
    sheet->mesh = settings.mesh;
    simSheet_ = sheet;
}

// All the space, that can be seen through
void UI::makeBlock(const Simulation& s) {
    if (!(simHigh_ > 0) || s.ready() < 1) return;
    const auto& r = s.request;
    const double at = simTime_ / r.seconds * (s.count - 1);
    const int k = std::clamp((int)at, 0, s.ready() - 1), next = std::min(k + 1, s.ready() - 1);
    const float part = (float)std::clamp(at - k, 0.0, 1.0), scale = (float)(1 / simHigh_);
    const float *a = s.frame(k, simShown_), *b = s.frame(next, simShown_);
    auto block = std::make_shared<Block>();
    block->size = s.size;
    block->low = (float)(r.low / view3D.range); block->high = (float)(r.high / view3D.range);
    block->values.resize(s.cells);
    for (size_t i = 0; i < s.cells; i++) { const float v = (a[i] + (b[i] - a[i]) * part) * scale; block->values[i] = std::isfinite(v) ? v : 0; }
    block->both = simSigned_;
    block->density = (float)(-14 * std::log(1 - 0.97 * graph.sim.opacity));
    for (int i = 0; i < 9; i++) block->colors[i] = simColor(i / 8.0);
    if (graph.sim.cut) { block->normal = graph.sim.slice; block->at = (float)(std::clamp(graph.sim.offset, r.low, r.high) / view3D.range); }
    simBlock_ = block;
}

// ------------------------------------------------------------------ The options

// The parts that need time, or a field in the space
void UI::simulationSwitch(float width) {
    const float pad = 10 * scale_, third = (width - 2 * pad - 4 * scale_) / 3, fourth = (width - 2 * pad - 6 * scale_) / 4;
    ImGui::SetCursorPos({pad, ImGui::GetCursorPosY() + 4 * scale_});
    ImGui::PushID("parts");
    for (const int m : {Equations, Magnetic, Antennas, Motor, Materials, Quantum, Cable}) {
        if (m == Materials) ImGui::SetCursorPosX(pad);
        else if (m != Equations) ImGui::SameLine(0, 2 * scale_);
        const bool selected = mode() == m;
        const ImVec4 accent = vec(theme_.palette[settings.accent], 0.45f);
        if (selected) { ImGui::PushStyleColor(ImGuiCol_Button, accent); ImGui::PushStyleColor(ImGuiCol_ButtonHovered, accent); }
        if (ImGui::Button(m == Motor ? "Motor" : m == Cable ? "Lines" : m == Quantum ? "Quantum" : m == Materials ? "Materials" : m == Antennas ? "Antennas" : m == Magnetic ? "Wires" : "Equations", {m == Equations || m == Magnetic || m == Antennas || m == Motor ? fourth : third, 0})) setMode(m);
        if (selected) ImGui::PopStyleColor(2);
        tooltip(m == Motor ? "A stepper motor, such as the NEMA 17 of a printer, with its drive: currents, torque, movement and lost steps" : m == Cable ? "A transmission line: standing waves, pulses that return, and the chart of Smith" : m == Quantum ? "A particle in a potential V: its energies, its functions, atoms, and packets that go through barriers" : m == Materials ? "The regions are pieces of iron, copper, magnets... Magnetic and electric fields and heat, with finite elements" : m == Antennas ? "The curves are wires that radiate: impedance, gain and waves" : m == Magnetic ? "The curves are wires, and the field around them is drawn" : "Ordinary and partial differential equations that evolve in time");
    }
    ImGui::PopID();
}

void UI::simulationPanel(float width) {
    SimulationOptions& o = graph.sim;
    const auto s = simulator_.now();
    const int dimensions = graph.request ? graph.request->dimensions : s ? s->request.dimensions : -1;
    const float pad = 10 * scale_, gap = 6 * scale_;
    const ImVec4 accent = vec(theme_.palette[settings.accent], 0.45f);
    ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, {8 * scale_, 4 * scale_});
    const auto choice = [&](const char* name, bool selected, const char* help) {
        if (selected) { ImGui::PushStyleColor(ImGuiCol_Button, accent); ImGui::PushStyleColor(ImGuiCol_ButtonHovered, accent); }
        ImGui::PushID(row_);                       // two rows can have the same word
        const bool pressed = ImGui::Button(name);
        ImGui::PopID();
        if (selected) ImGui::PopStyleColor(2);
        tooltip(help);
        if (pressed) changed_ = true;
        return pressed;
    };
    const auto label = [&](const char* text) { if (*text) row_ = text; ImGui::SetCursorPosX(pad); ImGui::AlignTextToFramePadding(); rowName("Equations", text); ImGui::SameLine(pad + LABEL * scale_); };
    const auto word = [&](const char* text) { ImGui::SameLine(0, gap); ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("%s", text); ImGui::SameLine(0, gap); };
    const auto rest = [&](float most) { return std::clamp(width - ImGui::GetCursorPosX() - pad, 30 * scale_, most * scale_); };
    ImGui::SetCursorPosY(ImGui::GetCursorPosY() + 2 * scale_);

    if (dimensions < 0) {
        ImGui::SetCursorPosX(pad);
        ImGui::PushTextWrapPos(width - pad);
        ImGui::TextDisabled("Write an equation with a derivative in time, such as x'' = -4x, u_t = 0.1 u_xx or u_tt = u_xx. Or only the energies of something that moves, as a Lagrangian: L = x'^2/2 - 2x^2. There are more in Examples.");
        ImGui::PopTextWrapPos();
        ImGui::PopStyleVar();
        ImGui::Separator();
        return;
    }
    if (dimensions == 0) {
        label("View");
        if (choice("Against time", !o.plane, "Each value, from the start to the end")) o.plane = false;
        ImGui::SameLine(0, 2 * scale_);
        if (choice("Plane", o.plane, "The points of the list, such as (sin(a), -cos(a)). Without points, one unknown against another one or its derivative")) o.plane = true;
        if (o.plane) { ImGui::SameLine(0, 2 * gap); if (choice("Rods", o.rods, "Joins the origin and the points, as in a pendulum")) o.rods = !o.rods; }
    } else {
        label("Space");
        static const char* const names[] = {"1D", "2D", "3D"};
        for (int i = 1; i <= 3; i++) {
            if (i > 1) ImGui::SameLine(0, 2 * scale_);
            if (choice(names[i - 1], dimensions == i, i == 1 ? "A line, along x" : i == 2 ? "A plane, with x and y" : "A box, with x, y and z")) o.dimensions = i;
        }
        ImGui::SameLine(0, gap);
        const float box = std::clamp((width - ImGui::GetCursorPosX() - pad - 24 * scale_) / 2, 28 * scale_, 60 * scale_);
        textBox(0, "low", o.low, dimensions == 1 ? "0" : "-1", box, "Where the space starts, in each direction");
        word("to");
        textBox(0, "high", o.high, "1", box, "Where the space ends, in each direction");
        label("Points");
        char points[20] = "";
        if (o.points) std::snprintf(points, sizeof points, "%d", o.points);
        std::string text = points;
        const char* const usual[] = {"", "201", "81", "33"};
        if (textBox(0, "points", text, usual[dimensions], 48 * scale_, "Points in each direction. The error is 4 times smaller with twice as many")) o.set("points", text);
        if (dimensions > 1 && !simSigned_) {
            word("Colors");
            if (choice(o.colors ? "Heat" : "Normal", false, "The colors of the values. Click to change them")) o.colors = !o.colors;
        }
        ImGui::SameLine(0, 2 * gap);
        if (choice("Mesh", settings.mesh, "The points where it is calculated, and the lines between them (Ctrl + M)")) { settings.mesh = !settings.mesh; saveSettings_ = true; }
        if (dimensions == 3) {
            label("Show");
            if (choice("Cube", o.volume, "All the space, that can be seen through. The larger values are less transparent")) { o.volume = !o.volume; if (!o.volume) o.cut = true; }
            if (o.volume) {
                ImGui::SameLine(0, gap);
                char percent[20];
                std::snprintf(percent, sizeof percent, "%.0f%%", o.opacity * 100);
                if (track("##opacity", o.opacity, 0.05, 1, width - ImGui::GetCursorPosX() - pad, percent, ImGui::CalcTextSize("100%").x + 8 * scale_)) { o.opacity = std::round(o.opacity * 100) / 100; changed_ = true; }
                tooltip("Opacity of the cube");
            }
            label("");
            if (choice("Plane", o.cut || !o.volume, "A cut with colors. With the cube, what is behind it is not seen")) { o.cut = !o.cut; if (!o.cut) o.volume = true; }
            if (o.cut || !o.volume) {
                ImGui::SameLine(0, gap);
                static const char* const planes[] = {"x", "y", "z"};
                for (int i = 0; i < 3; i++) { if (i) ImGui::SameLine(0, 2 * scale_); if (choice(planes[i], o.slice == i, "The plane with colors has this coordinate constant")) o.slice = i; }
                word("=");
                textBox(0, "at", o.at, "0", rest(60), "Place of the plane. It can be the name of a slider");
            }
        }
    }
    label("Time");
    textBox(0, "time", o.time, "10", 52 * scale_, "Seconds that are calculated");
    word("Speed");
    textBox(0, "rate", o.rate, "auto", rest(52), "Seconds of the equation in each second");

    timeBar(s ? s->request.seconds : o.seconds, width);

    ImGui::SetCursorPosX(pad);
    ImGui::PushTextWrapPos(width - pad);
    if (s && s->finished()) {
        if (!s->error().empty()) { ImGui::PushStyleColor(ImGuiCol_Text, vec(theme_.error)); ImGui::TextUnformatted(s->error().c_str()); ImGui::PopStyleColor(); }
        else if (settings.mesh && s->request.dimensions) ImGui::TextDisabled("%s: %ld steps, %d points", s->method(), s->steps(), (int)s->cells);
        else ImGui::TextDisabled("%s: %ld steps", s->method(), s->steps());
        if (s->request.mechanics) tooltip("The steps come from the same principle as the equations: the sum of L is stationary. So the energy\ndoes not go away little by little, as it does with the usual methods. The steps are shorter where the error needs it");
        else tooltip("The method is chosen by itself. Runge-Kutta-Chebyshev is for heat and other things that fade,\nwhere the usual methods need very small steps. Dormand-Prince is for the others.\nBoth change their steps to keep the error small");
        if (s->error().empty() && s->moved()) ImGui::SetCursorPosX(pad), ImGui::TextDisabled("The start did not respect the restrictions, so it is the nearest place that does");
    } else ImGui::TextDisabled("Calculating...");
    ImGui::PopTextWrapPos();
    ImGui::PopStyleVar();
    ImGui::SetCursorPosY(ImGui::GetCursorPosY() + 2 * scale_);
    ImGui::Separator();
}

// The values of an equation at the start and at the ends
void UI::equationRow(Expression& e, float width) {
    const float gap = 6 * scale_, left = ImGui::GetCursorPosX() + gap;
    const auto s = simulator_.now();
    const int dimensions = graph.request ? graph.request->dimensions : s ? s->request.dimensions : 0;
    ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, {8 * scale_, 4 * scale_});
    const auto text = [&](const std::string& t) { ImGui::AlignTextToFramePadding(); ImGui::TextUnformatted(t.c_str()); };
    struct Start { std::string key, name; int kind; };              // kind: 0 the value, 1 a derivative, 2 a momentum
    std::vector<Start> starts;
    if (e.coordinates.empty()) for (int k = 0; k < e.order; k++) starts.push_back({"start" + std::to_string(k), niceName(e.name) + std::string(k, '\''), k ? 1 : 0});
    else for (size_t k = 0; k < e.coordinates.size(); k++) {
        const bool momentum = e.speeds[k] != derivativeName(e.coordinates[k], "t");
        starts.push_back({e.coordinates[k], niceName(e.coordinates[k]), 0});
        starts.push_back({e.speeds[k], momentum ? niceName(e.speeds[k]) : niceName(e.coordinates[k]) + "'", momentum ? 2 : 1});
    }
    // Two in each line when they fit
    const float each = (e.order == 2 || !e.coordinates.empty()) && !dimensions ? width / 2 : width;
    for (size_t k = 0; k < starts.size(); k++) {
        if (k % 2 && each == width / 2) ImGui::SameLine(left + each); else ImGui::SetCursorPosX(left);
        const float from = ImGui::GetCursorPosX();
        const Start& s0 = starts[k];
        text(s0.name + (dimensions ? " at t=0:" : "(0) ="));
        ImGui::SameLine(0, gap);
        textBox(e.id, s0.key.c_str(), e.start[s0.key], s0.kind ? "0" : dimensions ? "a hill in the middle" : "1", std::max(from + each - 2 * gap - ImGui::GetCursorPosX(), 30 * scale_),
                s0.kind == 2 ? "Its momentum at the start" : s0.kind ? "Its derivative at the start" : dimensions ? "The value at the start. A number, or a formula with the place, such as sin(pi x)" : "The value at the start");
    }
    if (dimensions) for (int k = 0; k < (dimensions == 1 ? 2 : 1); k++) {
        const std::string side = k ? "right" : "left";
        std::string& edge = e.start[side + "edge"];
        // All the equations are joined at the same time
        const bool loop = graph.request && std::any_of(graph.request->equations.begin(), graph.request->equations.end(), [](const auto& q) { return q.sides[0].edge == SimulationRequest::Loop; });
        if (loop && k) continue;
        const int kind = loop ? 2 : edge == "1" ? 1 : 0;
        ImGui::SetCursorPosX(left);
        text(dimensions > 1 || loop ? "Edges" : k ? "Right" : "Left");
        ImGui::SameLine(left + 46 * scale_);
        static const char* const names[] = {"Value", "Slope", "Loop"};
        if (ImGui::Button((std::string(names[kind]) + "##" + side).c_str(), {54 * scale_, 0})) {
            if (loop) for (Expression& x : graph.expressions) { x.start.erase("leftedge"); x.start.erase("rightedge"); }
            else e.start[side + "edge"] = kind ? "2" : "1";
            changed_ = true;
        }
        tooltip(kind == 0 ? "The value there is fixed. Click for its slope" : kind == 1 ? "The slope there is fixed. With 0 nothing goes through, as with an insulator. Click to join the two ends" : "What goes out at one end comes in at the other one. Click for a fixed value");
        if (kind == 2) { ImGui::SameLine(0, 2 * gap); ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("The two ends are joined"); continue; }
        ImGui::SameLine(0, gap);
        textBox(e.id, side.c_str(), e.start[side], kind ? "0 (insulated)" : "0", std::max(left + width - 2 * gap - ImGui::GetCursorPosX(), 30 * scale_), kind ? "Its derivative there. It can change with t" : "Its value there. It can change with t, such as sin(t)");
    }
    ImGui::PopStyleVar();
    ImGui::SetCursorPosX(left);
    simulationRow(e);
}

// What it is worth now
void UI::simulationRow(const Expression& e) {
    const auto s = simulator_.now();
    const int i = s ? seriesOf(*s, e, 0) : -1;
    if (i < 0 || s->ready() < 1) { ImGui::Dummy({1, 1}); return; }
    if (s->request.dimensions) {
        const int k = std::min((int)std::lround(simTime_ / s->request.seconds * (s->count - 1)), s->ready() - 1);
        const float* v = s->frame(k, i);
        const auto [low, high] = std::minmax_element(v, v + s->cells);
        ImGui::TextDisabled("Now from %s to %s", shortText(*low).c_str(), shortText(*high).c_str());
    } else if (seriesOf(*s, e, 1) >= 0 && e.kind == Kind::Measure) {
        if (!graph.sim.plane) ImGui::TextDisabled("Choose Plane to see this point");
        else {
            std::string text = "(";
            for (int part = 0; seriesOf(*s, e, part) >= 0; part++) text += (part ? ", " : "") + shortText(s->at(simTime_, seriesOf(*s, e, part), 0));
            ImGui::TextDisabled("%s)", text.c_str());
        }
    } else if (!e.coordinates.empty()) {
        std::string text;
        for (size_t k = 0; k < e.coordinates.size(); k++) if (const int c = seriesOf(*s, e, 2 * (int)k); c >= 0) text += (k ? ",  " : "Now ") + niceName(e.coordinates[k]) + " = " + shortText(s->at(simTime_, c, 0));
        const float left = ImGui::GetCursorPosX();
        ImGui::PushTextWrapPos(ImGui::GetWindowWidth() - 14 * scale_);
        ImGui::TextDisabled("%s", text.c_str());
        const int now = std::min((int)std::lround(simTime_ / s->request.seconds * (s->count - 1)), s->ready() - 1);
        if (const double first = s->energy(0), energy = s->energy(now); std::isfinite(energy)) {
            text = std::string(s->request.mechanics && s->request.mechanics->hamiltonian ? "H = " : "Energy ") + shortText(energy, 6);
            // Of a system that keeps it, what changes is the error of the calculation
            if (std::find(e.kept.begin(), e.kept.end(), "E") != e.kept.end()) {
                double most = 0, size = std::fabs(first);
                for (int k = 0; k < s->ready(); k += std::max(1, s->ready() / 500)) { most = std::max(most, std::fabs(s->energy(k) - first)); size = std::max(size, std::fabs(s->energy(k))); }
                char error[60];
                std::snprintf(error, sizeof error, ",  with an error of %.1g", most);
                if (size > 0) text += error;
            }
            ImGui::SetCursorPosX(left);
            ImGui::TextDisabled("%s", text.c_str());
            tooltip("The energy of the movement, with the values of the formula. When nothing pushes and there is no friction it should not change,\nso what changes is the error of the calculation");
        }
        ImGui::PopTextWrapPos();
    } else if (const double steps = s->at(simTime_, i, 0), exact = e.kind == Kind::Evolution ? graph.exactAt(e, simTime_) : NAN; std::isfinite(exact)) {
        char off[60];
        std::snprintf(off, sizeof off, "%.1g", std::fabs(exact - steps));
        ImGui::TextDisabled("Now %s,  formula %s", shortText(steps, 5).c_str(), shortText(exact, 5).c_str());
        tooltip((std::string("The first one is calculated with small steps in time, and the second one is the formula above at the same time.\nThey differ in ") + off).c_str());
    } else ImGui::TextDisabled("Now %s", shortText(steps, 5).c_str());
    if (e.restricts) tooltip("The force that keeps the restriction: multiplied by the slope of the restriction it gives the force on each coordinate.\nWhen the restriction is written as a length, such as sqrt(x^2 + y^2) = 1, it is the tension of the rod, in newtons");
    ImGui::Dummy({1, 2 * scale_});
}

// ------------------------------------------------------------------ The drawing

void UI::drawSimulation() {
    const auto s = simulator_.now();
    if (!s || s->ready() < 1) return;
    const auto& r = s->request;
    const Theme& t = theme_;
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    const ImGuiIO& io = ImGui::GetIO();
    const bool inside = !io.WantCaptureMouse && !dragging_ && io.MousePos.x >= area_.x;
    list->PushClipRect({(float)area_.x, (float)area_.y}, {(float)(area_.x + area_.width), bottomEdge()});
    const auto widthOf = [&](const Expression& e) { return (e.lineWidth < 0 ? settings.lineWidth : e.lineWidth) * dpi_; };
    const auto pixel = [&](double x, double y) { const glm::dvec2 p = view2D.toPixel({x, y}, area_); return ImVec2((float)std::clamp(p.x, -2e4, 4e4), (float)std::clamp(p.y, -2e4, 4e4)); };
    // Without the parts that are not finite
    const auto line = [&](const std::vector<ImVec2>& points, ImU32 c, float width, int dash) {
        std::vector<ImVec2> piece;
        const auto flush = [&] { if (piece.size() > 1) styledLine(list, piece, c, width, dash); piece.clear(); };
        for (const ImVec2& p : points) if (std::isfinite(p.x) && std::isfinite(p.y)) piece.push_back(p); else flush();
        flush();
    };
    const auto dot = [&](ImVec2 p, glm::vec3 c, float radius) {
        list->AddCircleFilled(p, radius + 2 * scale_, color(t.background()));
        list->AddCircleFilled(p, radius, color(c));
    };
    const int frames = s->ready(), now = std::clamp((int)(simTime_ / r.seconds * (s->count - 1)), 0, frames - 1);
    glm::dvec2 near(NAN);
    glm::vec3 nearColor(0);
    double distance = 16 * scale_;
    const auto closest = [&](double x, double y, glm::vec3 c) {
        const double d = glm::distance(view2D.toPixel({x, y}, area_), glm::dvec2(io.MousePos.x, io.MousePos.y));
        if (d < distance) { distance = d; near = {x, y}; nearColor = c; }
    };

    if (r.dimensions == 1) {
        for (const double x : {r.low, r.high}) list->AddLine({pixel(x, 0).x, (float)area_.y}, {pixel(x, 0).x, bottomEdge()}, color(t.text, 0.18f), 1.2f * scale_);
        if (settings.mesh) for (int c = 0; c < s->size; c++) { const float x = pixel(s->place(c), 0).x; list->AddLine({x, (float)area_.y}, {x, bottomEdge()}, color(t.text, 0.10f), 1); }
        for (const Expression& e : graph.expressions) for (const Curve& curve : curvesOf(*s, e)) {
            const int i = curve.series;
            std::vector<ImVec2> start, current;
            for (int c = 0; c < s->size; c++) {
                const double x = s->place(c), y = s->at(simTime_, i, c);
                start.push_back(std::isfinite(s->frame(0, i)[c]) ? pixel(x, s->frame(0, i)[c]) : ImVec2(NAN, NAN));
                current.push_back(std::isfinite(y) ? pixel(x, y) : ImVec2(NAN, NAN));
            }
            line(start, color(curve.color, 0.28f * e.opacity), 1.4f * scale_, Style::Solid);
            line(current, color(curve.color, e.opacity), widthOf(e), e.style.dash);
            if (settings.mesh) {
                const float apart = (float)(s->step / view2D.unitsPerPixel.x), radius = std::clamp(0.32f * apart, 1.0f * scale_, 3.2f * scale_) + (apart > 6 * scale_ ? 0.25f * widthOf(e) : 0);
                for (const ImVec2& p : current) if (std::isfinite(p.x + p.y) && p.x > area_.x - 10 && p.x < area_.x + area_.width + 10) list->AddCircleFilled(p, radius, color(glm::mix(curve.color, t.text, 0.65f)), 12);
            }
            if (inside) { const double x = view2D.toGraph({io.MousePos.x, io.MousePos.y}, area_).x; const int c = (int)std::lround((x - r.low) / s->step); if (c >= 0 && c < s->size) closest(s->place(c), s->at(simTime_, i, c), curve.color); }
        }
    } else if (r.dimensions == 0 && !graph.sim.plane) {
        for (const Expression& e : graph.expressions) for (const Curve& curve : curvesOf(*s, e)) {
            const int i = curve.series;
            std::vector<ImVec2> before, after;
            for (int k = 0; k < frames; k++) (k <= now ? before : after).push_back(pixel(s->time(k), s->frame(k, i)[0]));
            const ImVec2 at = pixel(simTime_, s->at(simTime_, i, 0));
            before.push_back(at); after.insert(after.begin(), at);
            line(after, color(curve.color, 0.3f * e.opacity), 0.7f * widthOf(e), Style::Solid);
            line(before, color(curve.color, e.opacity), widthOf(e), e.style.dash);
            dot(at, curve.color, 4.5f * scale_);
            if (!curve.name.empty()) list->AddText({at.x + 9 * scale_, at.y - 1.3f * ImGui::GetTextLineHeight()}, color(curve.color), curve.name.c_str());
            if (inside) { const double x = view2D.toGraph({io.MousePos.x, io.MousePos.y}, area_).x; if (x >= 0 && x <= s->time(frames - 1)) closest(x, s->at(x, i, 0), curve.color); }
        }
    } else if (r.dimensions == 0) {
        const glm::mat4 mvp = view3D.matrix(area_, settings.fieldOfView);
        const auto project = [&](glm::dvec3 p) {
            if (!graph.is3D) return pixel(p.x, p.y);
            const glm::vec4 c = mvp * glm::vec4(glm::vec3(p / view3D.range), 1);
            return c.w < 1e-3f ? ImVec2(NAN, NAN) : ImVec2(area_.x + (c.x / c.w * 0.5f + 0.5f) * area_.width, area_.y + (0.5f - c.y / c.w * 0.5f) * area_.height);
        };
        struct Track { const Expression* e; int part[3]; };
        std::vector<Track> tracks;
        for (const Expression& e : graph.expressions) if (e.visible && e.kind == Kind::Measure && seriesOf(*s, e, 1) >= 0) tracks.push_back({&e, {seriesOf(*s, e, 0), seriesOf(*s, e, 1), seriesOf(*s, e, 2)}});
        if (tracks.empty()) if (const auto [a, b] = phase(*s); a >= 0) for (const Expression& e : graph.expressions) if (e.id == s->series[a].id) tracks.push_back({&e, {a, b, -1}});
        std::vector<ImVec2> joints = {project({0, 0, 0})};
        const auto place = [&](const Track& k, double time) { return glm::dvec3(s->at(time, k.part[0], 0), s->at(time, k.part[1], 0), k.part[2] < 0 ? 0 : s->at(time, k.part[2], 0)); };
        for (const Track& k : tracks) {
            const glm::vec3 c = colorOf(*k.e, t);
            std::vector<ImVec2> before, after;
            for (int f = 0; f < frames; f++) (f <= now ? before : after).push_back(project({s->frame(f, k.part[0])[0], s->frame(f, k.part[1])[0], k.part[2] < 0 ? 0 : s->frame(f, k.part[2])[0]}));
            joints.push_back(project(place(k, simTime_)));
            before.push_back(joints.back());
            // With rods, what is important is where they are now
            if (!graph.sim.rods) line(after, color(c, 0.15f * k.e->opacity), 0.6f * widthOf(*k.e), Style::Solid);
            line(before, color(c, (graph.sim.rods ? 0.35f : 0.9f) * k.e->opacity), (graph.sim.rods ? 0.6f : 0.8f) * widthOf(*k.e), Style::Solid);
        }
        if (graph.sim.rods) {
            styledLine(list, joints, color(t.text, 0.85f), 3 * scale_, Style::Solid);
            dot(joints[0], t.text, 3.5f * scale_);
        }
        for (size_t i = 0; i < tracks.size(); i++) dot(joints[i + 1], colorOf(*tracks[i].e, t), (graph.sim.rods ? 9 : 5) * scale_);
    } else colorBar(*s);
    if (std::isfinite(near.x) && std::isfinite(near.y)) pointLabel(list, near, nearColor, false);
    list->PopClipRect();
}

void UI::colorBar(const Simulation& s) {
    if (!(simHigh_ > 0)) return;
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    const Theme& t = theme_;
    const float margin = 16 * scale_, line = ImGui::GetTextLineHeight(), pad = 8 * scale_, height = 12 * scale_;
    const float width = std::min(220 * scale_, area_.width * 0.5f);
    const ImVec2 a = {area_.x + area_.width - margin - width, bottomEdge() - margin - line - height - 4 * scale_};
    list->AddRectFilled({a.x - pad, a.y - line - 4 * scale_ - pad}, {a.x + width + pad, a.y + height + line + 4 * scale_ + pad}, color(t.panel, 0.85f), 6 * scale_);
    std::string title = s.series[simShown_].name;
    if (title.empty()) title = "Value";
    if (s.request.dimensions == 2 && simHeight_ != 1) title += "   (height: " + shortText(simHeight_) + " " + title + ")";
    list->AddText({a.x, a.y - line - 4 * scale_}, color(t.text), title.c_str());
    for (int i = 0; i < 32; i++) {
        const auto at = [&](int k) { return color(simColor(k / 32.0)); };
        list->AddRectFilledMultiColor({a.x + width * i / 32, a.y}, {a.x + width * (i + 1) / 32, a.y + height}, at(i), at(i + 1), at(i + 1), at(i));
    }
    const std::string low = shortText(simSigned_ ? -simHigh_ : 0), middle = shortText(simSigned_ ? 0 : simHigh_ / 2), high = shortText(simHigh_);
    const float y = a.y + height + 3 * scale_;
    const auto wide = [](const std::string& x) { return ImGui::CalcTextSize(x.c_str()).x; };
    list->AddText({a.x, y}, color(t.text, 0.8f), low.c_str());
    list->AddText({a.x + (width - wide(middle)) / 2, y}, color(t.text, 0.8f), middle.c_str());
    list->AddText({a.x + width - wide(high), y}, color(t.text, 0.8f), high.c_str());
}
