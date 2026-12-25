// The part of the interface that is only for the magnetic field: its options, the currents of the wires and what is measured
#include "ui.h"
#include "ui_tools.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>

// The curves of the list are the wires
static FieldRequest requestOf(const Graph& graph, double range) {
    FieldRequest r;
    r.options = graph.field;
    r.range = range;
    for (const Expression& e : graph.expressions) {
        if (!e.visible || !e.shape || e.shape->flat()) continue;
        if (e.kind == Kind::Point) r.points.push_back({e.id, e.place});
        if (e.kind == Kind::Curve && e.probe) r.probes.push_back({e.id, e.shape, 1});
        if (e.kind == Kind::Curve && !e.probe && std::isfinite(e.amperes)) r.wires.push_back({e.id, e.shape, e.amperes});
    }
    return r;
}

// Moves a copy of the graph to some places of the range of the sliders, a few in each frame, and finds the limits of all of them in
// another thread. Null while it is not ready, or when no slider has moved
const FieldLimits* UI::sweep() {
    const bool pressed = ImGui::IsMouseDown(ImGuiMouseButton_Left);
    std::set<int> moved;
    bool endless = false;                                            // a slider whose limits also move
    for (const Expression& e : graph.expressions) {
        if (e.kind != Kind::Slider) continue;
        const auto before = sweep_.values.find(e.id);
        if (e.playing || (pressed && before != sweep_.values.end() && before->second != e.value.re)) moved.insert(e.id);
        sweep_.values[e.id] = e.value.re;
        endless = endless || (e.animation == Animation::Forever && !e.limited && (e.playing || sweep_.sliders.count(e.id)));
    }
    const auto situation = [&] {
        std::string text = graph.field.text() + std::to_string(view3D.range);
        for (const Expression& e : graph.expressions) {
            if (e.kind == Kind::Slider && sweep_.sliders.count(e.id)) {
                text += "\n" + e.name;
                if (e.animation != Animation::Forever || e.limited) text += " " + std::to_string(e.sliderMin) + " " + std::to_string(e.sliderMax);
            } else text += "\n" + e.text;
            text += (e.visible ? " + " : " - ") + e.current + (e.probe ? " probe" : "");
            for (const auto& [name, limits] : e.domain) text += " " + name + " " + limits.first + " " + limits.second;
        }
        return text;
    };
    if (!std::includes(sweep_.sliders.begin(), sweep_.sliders.end(), moved.begin(), moved.end()) || situation() != sweep_.situation) {
        if (sweep_.job) sweep_.job->cancel();
        std::map<int, double> values = std::move(sweep_.values);
        sweep_ = {};
        sweep_.values = std::move(values);
        sweep_.sliders = std::move(moved);
        sweep_.situation = situation();
        if (!sweep_.sliders.empty() && !endless) {
            sweep_.graph = std::make_shared<Graph>();
            Graph& g = *sweep_.graph;
            g.is3D = g.magnetic = true;
            g.field = graph.field;
            g.options = graph.options;
            g.expressions = graph.expressions;
            for (Expression& e : g.expressions) { e.job = nullptr; e.playing = false; }
            g.lookAt(view3D.range);
        }
    }
    if (endless) return nullptr;
    const int count = 24;
    if (sweep_.graph) {
        for (const auto start = std::chrono::steady_clock::now(); sweep_.next <= count && std::chrono::steady_clock::now() - start < std::chrono::milliseconds(4); sweep_.next++) {
            // Several sliders at the same time go through different places, and the first and the last one are always there
            double part = (double)sweep_.next / count, turn = 1;
            for (Expression& e : sweep_.graph->expressions) if (sweep_.sliders.count(e.id)) {
                const double x = part * turn;
                graph.setSlider(e, e.sliderMin + (e.sliderMax - e.sliderMin) * (turn == 1 ? x : x - std::floor(x)));
                turn = turn == 1 ? 6.854 : turn * 2.618;
            }
            sweep_.graph->analyze();
            sweep_.requests.push_back(requestOf(*sweep_.graph, view3D.range));
        }
        if (sweep_.next <= count) return nullptr;
        sweep_.graph = nullptr;
        sweep_.job = Background::start([requests = std::move(sweep_.requests), out = sweep_.limits = std::make_shared<FieldLimits>()] { *out = limitsOf(requests); Background::changed(); });
    }
    return sweep_.job && sweep_.job->done() && sweep_.limits ? sweep_.limits.get() : nullptr;
}

void UI::askField() {
    const FieldLimits* all = sweep();
    const bool waiting = sweep_.graph || (sweep_.job && !sweep_.job->done()), pressed = ImGui::IsMouseDown(ImGuiMouseButton_Left);
    const bool playing = std::any_of(graph.expressions.begin(), graph.expressions.end(), [](const Expression& e) { return e.playing; });
    FieldRequest r = requestOf(graph, view3D.range);
    r.moving = playing || (pressed && !sweep_.sliders.empty());
    // With other wires, such as the ones of another example, the colors start again
    const auto before = solver_.now();
    solver_.receive();
    solver_.ask(r);
    const auto& now = solver_.now();
    if (before && now != before && std::none_of(now->wires.begin(), now->wires.end(), [&](const auto& w) { return before->wires.count(w.first) > 0; })) scale3D_ = {};
    if (now) easing_ = scale3D_.follow(*now, all, playing || pressed || waiting, ImGui::GetIO().DeltaTime) || waiting;
}

// A box with one line of text, which can be a formula
bool UI::textBox(int id, const char* name, std::string& text, const char* hint, float width, const char* help, bool wrong) {
    Edge& b = edges_[{id, name}];
    if (!b.active) std::snprintf(b.text, sizeof b.text, "%s", text.c_str());
    ImGui::PushID(name);
    ImGui::SetNextItemWidth(width);
    ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, {5 * scale_, 6 * scale_});
    for (const int c : {ImGuiCol_FrameBg, ImGuiCol_FrameBgHovered, ImGuiCol_FrameBgActive}) ImGui::PushStyleColor(c, ImVec4(0, 0, 0, 0));
    ImGui::PushItemFlag(ImGuiItemFlags_NoTabStop, focused_ != 0);              // Tab moves inside of the formula
    const bool edited = ImGui::InputTextWithHint("##box", hint, b.text, sizeof b.text, ImGuiInputTextFlags_AutoSelectAll);
    if (edited) { text = b.text; changed_ = true; }
    ImGui::PopItemFlag();
    ImGui::PopStyleColor(3);
    ImGui::PopStyleVar();
    b.active = ImGui::IsItemActive();
    if (ImGui::IsItemActivated()) focused_ = 0;
    const ImVec2 p = ImGui::GetItemRectMin(), q = ImGui::GetItemRectMax();
    ImGui::GetWindowDrawList()->AddLine({p.x, q.y}, q, wrong ? color(theme_.error) : b.active ? color(theme_.palette[settings.accent]) : color(theme_.text, 0.25f), (b.active ? 2.0f : 1.2f) * scale_);
    tooltip(help);
    ImGui::PopID();
    return edited;
}

void UI::fieldPanel(float width) {
    FieldOptions& o = graph.field;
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
    const auto label = [&](const char* text) { if (*text) row_ = text; ImGui::SetCursorPosX(pad); ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("%s", text); ImGui::SameLine(pad + 62 * scale_); };
    ImGui::SetCursorPosY(ImGui::GetCursorPosY() + 4 * scale_);
    label("Show");
    if (choice("Lines", o.lines, "Lines that follow the field")) o.lines = !o.lines;
    ImGui::SameLine(0, gap);
    if (choice("Arrows", o.arrows, "The direction of the field")) o.arrows = !o.arrows;
    ImGui::SameLine(0, gap);
    if (choice("Strength", o.slice, "A plane with colors")) o.slice = !o.slice;

    label("Plane");
    static const char* const planes[] = {"xy", "xz", "yz"}, * const axes[] = {"z =", "y =", "x ="};
    for (int i = 0; i < 3; i++) {
        if (i) ImGui::SameLine(0, 2 * scale_);
        if (choice(planes[i], o.plane == i, "Where the strength is, and where the lines start")) o.plane = i;
    }
    ImGui::SameLine(0, 2 * gap);
    ImGui::TextDisabled("%s", axes[o.plane]);
    ImGui::SameLine(0, gap);
    textBox(0, "at", o.at, "0", std::clamp(width - ImGui::GetCursorPosX() - pad, 30 * scale_, 90 * scale_), "Place of the plane. It can be the name of a slider");

    label("Lines");
    if (choice(o.space ? "Everywhere" : "From the plane", false, "Where the lines and the arrows start")) o.space = !o.space;
    ImGui::SameLine(0, gap);
    double density = o.density;
    if (track("##density", density, 4, 30, std::clamp(width - ImGui::GetCursorPosX() - pad, 60 * scale_, 170 * scale_), std::to_string(o.density).c_str(), 26 * scale_)) { o.density = (int)std::lround(density); changed_ = true; }
    tooltip("How many lines there are");

    label("1 unit");
    static const char* const units[] = {"m", "cm", "mm"};
    for (int i = 0; i < 3; i++) {
        if (i) ImGui::SameLine(0, 2 * scale_);
        if (choice(units[i], o.unit == i, "Length of 1 in the graph")) o.unit = i;
    }
    ImGui::SameLine(0, 2 * gap);
    ImGui::TextDisabled("Radius");
    ImGui::SameLine(0, gap);
    textBox(0, "radius", o.radius, "0.05", std::clamp(width - ImGui::GetCursorPosX() - pad, 30 * scale_, 70 * scale_), "Radius of the wires, in units of the graph. They are drawn with it, and inside of them the field is weaker");

    label("Made of");
    if (choice(o.metal ? "Aluminium" : "Copper", false, "It decides the resistance of the wires")) o.metal = 1 - o.metal;
    ImGui::SameLine(0, gap);
    textBox(0, "temperature", o.temperature, "20", 36 * scale_, "Temperature of the wires, in degrees Celsius");
    ImGui::SameLine(0, gap);
    ImGui::TextDisabled("\xC2\xB0""C");
    label("R, L at");
    textBox(0, "hertz", o.frequency, "0", 60 * scale_, "It only changes the resistance and the inductance of the wires: with a high frequency the current only uses their skin.\nThe field is the one of the currents that are written, at one moment, and it does not oscillate.\nTo see it move, write a current such as 5cos(a) and play the slider a");
    ImGui::SameLine(0, gap);
    if (o.hertz > 0) ImGui::TextDisabled("Hz, skin of %s", withUnit(1 / std::sqrt(3.14159265358979323846 * o.hertz * 4e-7 * 3.14159265358979323846 * o.conductivity()), "m", 3).c_str());
    else ImGui::TextDisabled("Hz, a constant current");
    tooltip("At this depth the current is already 37 % of the one at the surface. If it is larger than the radius, the frequency changes almost nothing");
    ImGui::PopStyleVar();
    ImGui::SetCursorPosY(ImGui::GetCursorPosY() + 2 * scale_);
    ImGui::Separator();
}

// Wire or probe, and its current
void UI::wireRow(Expression& e, float width) {
    const float gap = 6 * scale_;
    const ImVec2 start = ImGui::GetCursorScreenPos();
    ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, {8 * scale_, 4 * scale_});
    ImGui::SetCursorPosX(ImGui::GetCursorPosX() + gap);
    if (ImGui::Button(e.probe ? "Probe" : "Wire", {58 * scale_, 0})) { e.probe = !e.probe; changed_ = true; }
    tooltip(e.probe ? "It measures the field along it. Click to make it a wire" : "It carries a current. Click to measure the field along it instead");
    if (!e.probe) {
        const bool wrong = !std::isfinite(e.amperes);
        ImGui::SameLine(0, 2 * gap);
        ImGui::AlignTextToFramePadding();
        ImGui::TextUnformatted("I =");
        ImGui::SameLine(0, gap);
        const float after = 110 * scale_;
        textBox(e.id, "current", e.current, "1", std::clamp(width - 130 * scale_ - after, 40 * scale_, 170 * scale_), "Current, in amperes. It can be a formula with sliders, such as 5cos(a)", wrong);
        ImGui::SameLine(0, gap);
        ImGui::TextUnformatted("A");
        ImGui::SameLine(0, 2 * gap);
        if (ImGui::Button("Reverse")) {
            // - is removed when it is already of the whole formula
            std::string s = e.current;
            s.erase(std::remove(s.begin(), s.end(), ' '), s.end());
            if (s.empty()) s = "1";
            const auto whole = [](const std::string& t) {                // -(...)
                if (t.rfind("-(", 0) != 0 || t.back() != ')') return false;
                int depth = 0;
                for (size_t i = 1; i < t.size(); i++) { if (t[i] == '(') depth++; if (t[i] == ')' && --depth == 0) return i + 1 == t.size(); }
                return false;
            };
            const bool sum = s.find_first_of("+-", 1) != std::string::npos;
            if (whole(s)) s = s.substr(2, s.size() - 3);
            else if (s[0] == '-' && !sum) s = s.substr(1);
            else s = sum ? "-(" + s + ")" : "-" + s;
            e.current = s == "1" ? "" : s;
            changed_ = true;
        }
        tooltip("The current goes the other way");
    }
    ImGui::PopStyleVar();
    ImGui::SetCursorScreenPos({start.x, start.y + ImGui::GetFrameHeight() + 4 * scale_});
}

// What the point or the curve measures, and what the user should know about a wire
void UI::measureRow(const Expression& e, float width) {
    const auto picture = solver_.now();
    if (!picture || !e.visible) { ImGui::Dummy({1, 1}); return; }
    ImGui::PushTextWrapPos(ImGui::GetCursorPosX() + width);
    if (const auto p = picture->points.find(e.id); e.kind == Kind::Point && p != picture->points.end()) {
        const glm::dvec3 b = p->second;
        ImGui::Text("|B| = %s", teslas(glm::length(b)).c_str());
        ImGui::SetCursorPosX(ImGui::GetCursorPosX() + 53 * scale_);
        // A rounding error next to a much larger part is not shown
        const auto part = [&](double v) { return teslas(std::fabs(v) < 1e-12 * glm::length(b) ? 0 : v); };
        ImGui::TextDisabled("(%s, %s, %s)", part(b.x).c_str(), part(b.y).c_str(), part(b.z).c_str());
    } else if (const auto w = picture->wires.find(e.id); !e.probe && w != picture->wires.end()) {
        if (!std::isfinite(e.amperes)) { ImGui::PushStyleColor(ImGuiCol_Text, vec(theme_.error)); ImGui::TextUnformatted("The current must be a number, or a formula with sliders"); ImGui::PopStyleColor(); }
        else {
            const float left = ImGui::GetCursorPosX();
            if (const auto v = picture->values.find(e.id); v != picture->values.end() && std::isfinite(v->second.resistance)) {
                const WireValues& c = v->second;
                const std::string per = w->second.endless ? "/m" : "";
                std::string line = "R = " + withUnit(c.resistance, ("ohm" + per).c_str(), 4);
                if (std::isfinite(c.inductance)) line += "   L = " + withUnit(c.inductance, "H", 4);
                if (graph.field.hertz > 0) line += "   at " + withUnit(graph.field.hertz, "Hz", 4);
                ImGui::TextUnformatted(line.c_str());
                const double loss = c.resistance * e.amperes * e.amperes;
                std::string help = "Heat: " + withUnit(loss, ("W" + per).c_str(), 4);
                if (std::isfinite(c.inductance)) help += "\nFlux through it, of all the wires: " + withUnit(c.flux, "Wb", 4) + "\nTime L/R: " + withUnit(c.inductance / c.resistance, "s", 4);
                else help += w->second.endless ? "\nA wire without end has no inductance alone" : "\nOnly a closed wire has an inductance";
                tooltip(help.c_str());
                int shown = 0;
                for (const auto& [id, m] : c.mutual) for (const Expression& other : graph.expressions) {
                    if (other.id != id || shown == 4) continue;
                    shown++;
                    const auto o = picture->values.find(id);
                    ImGui::SetCursorPosX(left);
                    const ImVec2 at = ImGui::GetCursorScreenPos();
                    const float r = 5 * scale_;
                    ImGui::GetWindowDrawList()->AddCircleFilled({at.x + r, at.y + ImGui::GetTextLineHeight() / 2}, r, color(colorOf(other, theme_)));
                    ImGui::SetCursorPosX(left + 3 * r);
                    char k[60] = "";
                    if (o != picture->values.end()) std::snprintf(k, sizeof k, "   k = %.3g", m / std::sqrt(c.inductance * o->second.inductance));
                    ImGui::TextDisabled("M = %s%s", withUnit(m, "H", 4).c_str(), k);
                    tooltip("Mutual inductance with the wire of this color, and their coupling");
                }
                if (!w->second.closed && !w->second.endless) ImGui::SetCursorPosX(left);
            }
            if (!w->second.closed && !w->second.endless) ImGui::TextDisabled("Open wire: only the field of this piece is counted");
        }
    } else if (!e.probe && !std::isfinite(e.amperes)) {
        ImGui::PushStyleColor(ImGuiCol_Text, vec(theme_.error)); ImGui::TextUnformatted("The current must be a number, or a formula with sliders"); ImGui::PopStyleColor();
    } else if (const auto m = picture->probes.find(e.id); e.probe && m != picture->probes.end() && !m->second.strength.empty()) {
        const FieldPicture::Probe& probe = m->second;
        const auto [low, high] = std::minmax_element(probe.strength.begin(), probe.strength.end());
        // The strength from the start of the curve to its end
        const float height = 54 * scale_;
        const ImVec2 a = ImGui::GetCursorScreenPos(), b = {a.x + width, a.y + height};
        ImDrawList* list = ImGui::GetWindowDrawList();
        list->AddRectFilled(a, b, color(theme_.text, 0.05f), 4 * scale_);
        const double top = *high > 0 ? *high * 1.12 : 1;
        const int n = (int)probe.strength.size();
        const auto place = [&](int i) { return ImVec2(a.x + width * i / std::max(n - 1, 1), b.y - (float)(probe.strength[i] / top) * height); };
        std::vector<ImVec2> line;
        for (int i = 0; i < n; i++) line.push_back(place(i));
        list->AddPolyline(line.data(), n, color(colorOf(e, theme_)), 0, 2 * scale_);
        ImGui::InvisibleButton("##along", {width, height});
        int at = -1;
        if (ImGui::IsItemHovered()) {
            at = std::clamp((int)std::lround((ImGui::GetIO().MousePos.x - a.x) / width * (n - 1)), 0, n - 1);
            const ImVec2 p = place(at);
            list->AddLine({p.x, a.y}, {p.x, b.y}, color(theme_.text, 0.3f));
            list->AddCircleFilled(p, 4 * scale_, color(colorOf(e, theme_)));
            ImGui::SetTooltip("|B| = %s", teslas(probe.strength[at]).c_str());
        }
        ImGui::SetCursorScreenPos({a.x, b.y + 4 * scale_});
        ImGui::TextDisabled("|B| from %s to %s", teslas(*low).c_str(), teslas(*high).c_str());
        const double current = probe.circulation / (4e-7 * 3.14159265358979323846);
        if (probe.closed) {
            ImGui::SetCursorScreenPos({a.x, ImGui::GetCursorScreenPos().y});
            char text[40];
            std::snprintf(text, sizeof text, "%.5g", std::fabs(current) < 1e-9 ? 0.0 : current);
            ImGui::TextDisabled("Current through it, by Amp\xC3\xA8re: %s A", text);
            tooltip("The integral of B along the curve, divided by the permeability of the air.\nIt is exact when all the wires are closed or have no end");
        }
    }
    ImGui::PopTextWrapPos();
    ImGui::Dummy({1, 4 * scale_});
}

void UI::fieldLabels() {
    const auto picture = solver_.now();
    if (!picture) return;
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    const Theme& t = theme_;
    const float margin = 16 * scale_, line = ImGui::GetTextLineHeight();
    const float width = std::min(220 * scale_, area_.width * 0.5f), height = 12 * scale_;
    const ImVec2 a = {area_.x + area_.width - margin - width, bottomEdge() - margin - line - height - 4 * scale_};
    const JobPtr job = solver_.job();
    if (scale3D_.high > 0) {
        const float pad = 8 * scale_;
        list->AddRectFilled({a.x - pad, a.y - line - 4 * scale_ - pad}, {a.x + width + pad, a.y + height + line + 4 * scale_ + pad}, color(t.panel, 0.85f), 6 * scale_);
        list->AddText({a.x, a.y - line - 4 * scale_}, color(t.text), job && job->seconds() > 0.4 ? "Calculating..." : "Magnetic field |B|");
        const auto text = [](double b) { return teslas(b, 3); };
        for (int i = 0; i < 32; i++) {
            const ImU32 c = color(strengthColor(i / 32.0)), d = color(strengthColor((i + 1) / 32.0));
            list->AddRectFilledMultiColor({a.x + width * i / 32, a.y}, {a.x + width * (i + 1) / 32, a.y + height}, c, d, d, c);
        }
        const std::string low = text(scale3D_.low), high = text(scale3D_.high), middle = text(std::sqrt(scale3D_.low * scale3D_.high));
        const float y = a.y + height + 3 * scale_;
        const auto wide = [](const std::string& s) { return ImGui::CalcTextSize(s.c_str()).x; };
        list->AddText({a.x, y}, color(t.text, 0.8f), low.c_str());
        if (width > wide(low) + wide(middle) + wide(high) + 40 * scale_) list->AddText({a.x + (width - wide(middle)) / 2, y}, color(t.text, 0.8f), middle.c_str());
        list->AddText({a.x + width - wide(high), y}, color(t.text, 0.8f), high.c_str());
    }
    // The point of the plane under the mouse
    const ImGuiIO& io = ImGui::GetIO();
    const FieldOptions& o = picture->options;
    if (!picture->field || !o.slice || io.WantCaptureMouse || dragging_ || io.MousePos.x < area_.x || picture->range != view3D.range) return;
    const glm::dmat4 inverse = glm::inverse(glm::dmat4(view3D.matrix(area_, settings.fieldOfView)));
    const auto point = [&](double depth) {
        const glm::dvec4 p = inverse * glm::dvec4((io.MousePos.x - area_.x) / area_.width * 2 - 1, 1 - (io.MousePos.y - area_.y) / area_.height * 2, depth, 1);
        return glm::dvec3(p) / p.w * view3D.range;
    };
    const glm::dvec3 from = point(-1), along = point(1) - from;
    const int k = 2 - o.plane;                             // the coordinate that is constant
    if (std::fabs(along[k]) < 1e-12) return;
    const glm::dvec3 p = from + along * ((o.offset - from[k]) / along[k]);
    for (int i = 0; i < 3; i++) if (!(std::fabs(p[i]) <= view3D.range * (1 + 1e-9))) return;
    char place[120];
    std::snprintf(place, sizeof place, "(%.3g, %.3g, %.3g)", p.x, p.y, p.z);
    const std::string first = "|B| = " + teslas(glm::length(picture->field->at(p)));
    const float wide = std::max(ImGui::CalcTextSize(first.c_str()).x, ImGui::CalcTextSize(place).x), pad = 7 * scale_;
    ImVec2 q = {io.MousePos.x + 16 * scale_, io.MousePos.y + 12 * scale_};
    q.x = std::min(q.x, area_.x + area_.width - wide - 2 * pad);
    q.y = std::min(q.y, bottomEdge() - 2 * line - 2 * pad);
    ImDrawList* front = ImGui::GetForegroundDrawList();
    front->AddRectFilled(q, {q.x + wide + 2 * pad, q.y + 2 * line + 2 * pad}, color(t.window, 0.94f), 5 * scale_);
    front->AddText({q.x + pad, q.y + pad}, color(t.text), first.c_str());
    front->AddText({q.x + pad, q.y + pad + line}, color(t.dimText), place);
}
