// The part of the interface that is only for the antennas: their options, the sources, the results, and the drawing of the gain and
// of the field
#include "ui/ui.h"
#include "ui/tools.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

static const double FLOOR = 30;                                      // decibels below the largest gain that are drawn
static const double DEGREES = 57.295779513082320877;

static std::string text(const char* format, double v) { char t[60]; std::snprintf(t, sizeof t, format, v); return t; }

static std::string ohms(std::complex<double> z) {
    if (!std::isfinite(std::abs(z))) return "-";
    const double small = 1e-9 * std::abs(z);
    return text("%.4g", std::fabs(z.real()) < small ? 0 : z.real()) + (z.imag() < 0 ? " - j" : " + j") + text("%.4g", std::fabs(z.imag()) < small ? 0 : std::fabs(z.imag())) + " ohm";
}

void UI::askAntenna(double seconds) {
    AntennaRequest r;
    r.options = graph.ant;
    r.range = view3D.range;
    for (const Expression& e : graph.expressions) {
        if (!e.visible || !e.shape || e.shape->flat()) continue;
        if (e.kind == Kind::Point) r.points.push_back({e.id, e.place});
        if (e.kind == Kind::Curve && std::isfinite(std::abs(e.volts))) r.wires.push_back({e.id, e.shape, !e.probe, e.volts, e.feed});
    }
    const bool fresh = antennas_.receive();
    if (r.wires.empty()) { antennas_.clear(); antennaSheet_ = nullptr; return; }
    antennas_.ask(r);
    const auto p = antennas_.now();
    if (!p || !p->error.empty()) { antennaSheet_ = nullptr; return; }
    const bool wave = graph.ant.field == 2 && p->size;
    if (wave) antennaPhase_ = simStill_ ? simTime_ * 2 * 3.14159265358979 : std::fmod(antennaPhase_ + std::min(seconds, 0.1) * 3.14159265358979, 2 * 3.14159265358979);
    const std::string look = std::to_string(graph.ant.pattern) + std::to_string(graph.ant.decibels) + std::to_string(graph.ant.field) + std::to_string(view3D.range);
    if (fresh || wave || look != antennaLook_ || !antennaSheet_) { antennaLook_ = look; drawAntenna(*p); }
}

// The gain is a surface around the antenna, and the field is a plane
void UI::drawAntenna(const AntennaPicture& p) {
    std::shared_ptr<Sheet> all;
    const Pattern& g = p.pattern;
    const double range = view3D.range;
    if (graph.ant.pattern && g.rows && g.highest > 0) {
        auto s = std::make_shared<Sheet>();
        s->size = g.columns; s->rows = g.rows;
        s->light = true; s->opacity = 0.6f; s->floor = true;
        double room = range;
        for (int i = 0; i < 3; i++) room = std::min(room, range - std::fabs(p.center[i]));
        room = std::max(room, 0.3 * range) * 0.95;
        for (int i = 0; i < g.rows; i++) for (int j = 0; j < g.columns; j++) {
            const double part = g.gain[(size_t)i * g.columns + j] / g.highest, a = 3.14159265358979 * i / (g.rows - 1), b = 2 * 3.14159265358979 * j / (g.columns - 1);
            const double size = graph.ant.decibels ? std::max(1 + 10 * std::log10(std::max(part, 1e-30)) / FLOOR, 0.0) : part;
            s->points.push_back(glm::vec3((p.center + glm::dvec3(std::sin(a) * std::cos(b), std::sin(a) * std::sin(b), std::cos(a)) * (size * room)) / range));
            s->colors.push_back(strengthColor(size));
        }
        all = s;
    }
    if (graph.ant.field && p.size && p.request.range == range) {
        auto s = std::make_shared<Sheet>();
        s->size = p.size;
        FieldOptions plane;
        plane.plane = p.request.options.plane; plane.offset = p.request.options.offset;
        const std::complex<float> turn = std::polar(1.0f, (float)antennaPhase_);
        const float low = std::log10((float)std::max(p.typical, 1e-30)) - 0.75f;
        for (int j = 0; j < p.size; j++) for (int i = 0; i < p.size; i++) {
            const size_t k = (size_t)j * p.size + i;
            const float e = p.strength[k];
            glm::dvec3 q = plane.place(2.0 * i / (p.size - 1) - 1, 2.0 * j / (p.size - 1) - 1);
            q[2 - plane.plane] = plane.offset / range;
            s->points.push_back(std::isfinite(e) ? glm::vec3(q) : glm::vec3(NAN));
            s->colors.push_back(graph.ant.field == 1 ? strengthColor((std::log10(std::max(e, 1e-30f)) - low) / 2) : signedColor(0.5 + 0.5 * (p.wave[k] * turn).real() / (2.5 * p.typical)));
        }
        if (std::fabs(plane.offset) <= range) { s->next = all; all = s; }
    }
    if (!all) { all = std::make_shared<Sheet>(); all->floor = true; }
    antennaSheet_ = all;
}

void UI::antennaPanel(float width) {
    AntennaOptions& o = graph.ant;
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
    const auto label = [&](const char* t) { if (*t) row_ = t; ImGui::SetCursorPosX(pad); ImGui::AlignTextToFramePadding(); rowName("Antennas", t); ImGui::SameLine(pad + 72 * scale_); };
    const auto word = [&](const char* t) { ImGui::SameLine(0, gap); ImGui::TextDisabled("%s", t); ImGui::SameLine(0, gap); };
    const auto rest = [&](float most) { return std::clamp(width - ImGui::GetCursorPosX() - pad, 30 * scale_, most * scale_); };
    ImGui::SetCursorPosY(ImGui::GetCursorPosY() + 4 * scale_);
    label("Frequency");
    textBox(0, "frequency", o.frequency, "30", rest(70), "In MHz. It can be the name of a slider");
    word("MHz");
    ImGui::TextDisabled("wave %s", withUnit(299.792458 / o.megahertz, "m", 3).c_str());
    tooltip("Its length in the vacuum");

    label("1 unit");
    static const char* const units[] = {"m", "cm", "mm"};
    for (int i = 0; i < 3; i++) {
        if (i) ImGui::SameLine(0, 2 * scale_);
        if (choice(units[i], o.unit == i, "How long 1 is in the drawing. A thing of 1 cm and one of 1 m do not have the same field, heat or wind")) o.unit = i;
    }
    ImGui::SameLine(0, gap);
    word("Radius");
    textBox(0, "radius", o.radius, "0.005", rest(70), "Radius of the wires, in units of the graph. It has to be much smaller than the wave");

    label("Made of");
    if (choice(o.copper ? "Copper" : "Perfect metal", false, "Copper loses some of the power as heat")) o.copper = !o.copper;
    ImGui::SameLine(0, gap);
    if (choice("Ground", o.ground, "A perfect ground at z = 0. A wire that touches it is connected to it")) o.ground = !o.ground;

    label("Show");
    if (choice("Gain", o.pattern, "How much is radiated in each direction: farther from the center is more")) o.pattern = !o.pattern;
    ImGui::SameLine(0, 2 * scale_);
    if (o.pattern && choice(o.decibels ? "dB" : "Linear", false, "Scale of the gain. In dB, the center is 30 dB below the largest one")) o.decibels = !o.decibels;
    if (o.pattern) ImGui::SameLine(0, gap);
    if (choice("Field", o.field == 1, "The largest electric field at each place of a plane")) o.field = o.field == 1 ? 0 : 1;
    ImGui::SameLine(0, 2 * scale_);
    if (choice("Wave", o.field == 2, "The electric field while it moves away, very slowly")) o.field = o.field == 2 ? 0 : 2;
    if (o.field) {
        label("Plane");
        static const char* const planes[] = {"xy", "xz", "yz"}, * const axes[] = {"z =", "y =", "x ="};
        for (int i = 0; i < 3; i++) {
            if (i) ImGui::SameLine(0, 2 * scale_);
            if (choice(planes[i], o.plane == i, "The plane where the field is seen has these two axes. Write its place in the third one")) o.plane = i;
        }
        ImGui::SameLine(0, gap);
        word(axes[o.plane]);
        textBox(0, "at", o.at, "0", rest(90), "Place of the plane. It can be the name of a slider");
    }

    // The results
    const auto p = antennas_.now();
    ImGui::SetCursorPos({pad, ImGui::GetCursorPosY() + 2 * scale_});
    ImGui::PushTextWrapPos(width - pad);
    if (p && !p->error.empty()) { ImGui::PushStyleColor(ImGuiCol_Text, vec(theme_.error)); ImGui::TextUnformatted(p->error.c_str()); ImGui::PopStyleColor(); }
    else if (p && !p->feeds.empty()) {
        const auto z = p->feeds[0].impedance();
        const double s = standingWave(z);
        const bool many = p->feeds.size() > 1;
        ImGui::Text("Gain %s dBi", text("%.2f", 10 * std::log10(std::max(p->pattern.highest, 1e-30))).c_str());
        tooltip("In the best direction, compared with an antenna that radiates the same everywhere.\ntheta is the angle from the z axis, and phi the one around it");
        ImGui::SameLine(0, gap);
        ImGui::TextDisabled("at theta %s\xC2\xB0, phi %s\xC2\xB0", text("%.3g", p->pattern.theta * DEGREES).c_str(), text("%.3g", p->pattern.phi * DEGREES).c_str());
        ImGui::SetCursorPosX(pad);
        ImGui::Text("SWR %s", s < 1000 ? text("%.3g", s).c_str() : "> 1000");
        tooltip("Standing wave ratio of the first source with a line of 50 ohm. 1 is perfect, and below 2 is good");
        if (o.copper) { ImGui::SameLine(0, 2 * gap); ImGui::Text("Efficiency %s %%", text("%.4g", 100 * p->efficiency).c_str()); tooltip("Part of the power that is radiated. The rest heats the copper"); }
        if (many) { ImGui::SameLine(0, 2 * gap); ImGui::TextDisabled("(first source)"); }
        if (!p->warning.empty()) { ImGui::SetCursorPosX(pad); ImGui::TextDisabled("%s", p->warning.c_str()); }
        antennaPlot(*p, width);
    } else {
        const bool any = std::any_of(graph.expressions.begin(), graph.expressions.end(), [](const Expression& e) { return e.kind == Kind::Curve && e.visible; });
        ImGui::TextDisabled(any ? "Calculating..." : "Write a curve, such as (0, 0, t)");
    }
    ImGui::PopTextWrapPos();
    ImGui::PopStyleVar();
    ImGui::SetCursorPosY(ImGui::GetCursorPosY() + 2 * scale_);
    ImGui::Separator();
}

// The impedance, or the SWR, against the frequency
void UI::antennaPlot(const AntennaPicture& p, float width) {
    AntennaOptions& o = graph.ant;
    const float pad = 10 * scale_, gap = 6 * scale_, height = 84 * scale_, wide = width - 2 * pad, line = ImGui::GetTextLineHeight();
    ImGui::SetCursorPosX(pad);
    if (ImGui::Button(o.impedance ? "Impedance" : "SWR", {84 * scale_, 0})) { o.impedance = !o.impedance; changed_ = true; }
    tooltip("What the curve below has: click to change it");
    ImGui::SameLine(0, gap);
    ImGui::TextDisabled("from");
    ImGui::SameLine(0, gap);
    textBox(0, "low", o.low, text("%.4g", o.megahertz * 0.5).c_str(), 56 * scale_, "First frequency of the curve, in MHz");
    ImGui::SameLine(0, gap);
    ImGui::TextDisabled("to");
    ImGui::SameLine(0, gap);
    textBox(0, "high", o.high, text("%.4g", o.megahertz * 1.5).c_str(), 56 * scale_, "Last frequency of the curve, in MHz");
    ImGui::SetCursorPosX(pad);
    const ImVec2 a = ImGui::GetCursorScreenPos(), b = {a.x + wide, a.y + height};
    ImDrawList* list = ImGui::GetWindowDrawList();
    list->AddRectFilled(a, b, color(theme_.text, 0.05f), 4 * scale_);
    ImGui::InvisibleButton("##sweep", {wide, height});
    const auto& w = p.sweep;
    if (w.size() < 2) { list->AddText({a.x + pad, a.y + (height - line) / 2}, color(theme_.dimText), p.noSweep ? "Too many pieces for this range" : o.to > o.from ? "Calculating..." : "The last frequency must be larger"); return; }
    const double from = w.front().first, to = w.back().first;
    double low = 1, high = 6;
    if (o.impedance) {
        // Near a resonance of high impedance the curve leaves the plot, so the rest can be read
        std::vector<double> sizes;
        for (const auto& [f, z] : w) for (const double v : {z.real(), z.imag()}) sizes.push_back(std::fabs(v));
        std::sort(sizes.begin(), sizes.end());
        high = std::max(std::min(sizes.back() * 1.1, sizes[sizes.size() * 3 / 5] * 2.5), 1e-9);
        low = -high;
    }
    const auto place = [&](double f, double v) { return ImVec2(a.x + (float)((f - from) / (to - from)) * wide, b.y - (float)((v - low) / (high - low)) * height); };
    list->PushClipRect(a, b, true);
    const auto mark = [&](double v, const char* name) { const float y = place(from, v).y; list->AddLine({a.x, y}, {b.x, y}, color(theme_.text, 0.18f)); list->AddText({a.x + 4 * scale_, y - line}, color(theme_.dimText), name); };
    if (o.impedance) { mark(0, "0"); list->AddText({a.x + 4 * scale_, a.y + 1}, color(theme_.dimText), withUnit(high, "ohm", 2).c_str()); }
    else { mark(2, "2"); mark(4, "4"); }
    if (o.megahertz >= from && o.megahertz <= to) { const float x = place(o.megahertz, 0).x; list->AddLine({x, a.y}, {x, b.y}, color(theme_.palette[settings.accent], 0.7f)); }
    const glm::vec3 colors[] = {theme_.palette[2], theme_.palette[0]};
    for (int k = 0; k < (o.impedance ? 2 : 1); k++) {
        std::vector<ImVec2> points;
        for (const auto& [f, z] : w) { const ImVec2 q = place(f, o.impedance ? k ? z.imag() : z.real() : standingWave(z)); points.push_back({q.x, std::clamp(q.y, a.y - 1000 * scale_, b.y + 1000 * scale_)}); }
        list->AddPolyline(points.data(), (int)points.size(), color(colors[k]), 0, 2 * scale_);
    }
    if (o.impedance) for (int k = 0; k < 2; k++) {
        const char* name = k ? "X" : "R";
        const ImVec2 q = {b.x - (k ? 26 : 56) * scale_, a.y + 3 * scale_};
        list->AddRectFilled({q.x - 10 * scale_, q.y + line * 0.35f}, {q.x - 3 * scale_, q.y + line * 0.35f + 7 * scale_}, color(colors[k]));
        list->AddText(q, color(theme_.text), name);
    }
    if (ImGui::IsItemHovered()) {
        const double f = from + (to - from) * (ImGui::GetIO().MousePos.x - a.x) / wide;
        const auto near = *std::min_element(w.begin(), w.end(), [&](const auto& x, const auto& y) { return std::fabs(x.first - f) < std::fabs(y.first - f); });
        const float x = place(near.first, 0).x;
        list->AddLine({x, a.y}, {x, b.y}, color(theme_.text, 0.35f));
        const double s = standingWave(near.second);
        ImGui::SetTooltip("%.5g MHz\n%s\nSWR %s", near.first, ohms(near.second).c_str(), s < 1000 ? text("%.3g", s).c_str() : "> 1000");
    }
    list->PopClipRect();
}

// Its source, and its results
void UI::antennaRow(Expression& e, float width) {
    const float gap = 6 * scale_;
    const ImVec2 start = ImGui::GetCursorScreenPos();
    const bool wrong = !std::isfinite(std::abs(e.volts));
    ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, {8 * scale_, 4 * scale_});
    ImGui::SetCursorPosX(ImGui::GetCursorPosX() + gap);
    if (ImGui::Button(e.probe ? "No source" : "Source", {78 * scale_, 0})) { e.probe = !e.probe; changed_ = true; }
    tooltip(e.probe ? "Only the other wires give it a current. Click to connect a source to it" : "A source is connected in the middle of a cut of this wire. Click to remove it");
    if (!e.probe) {
        ImGui::SameLine(0, gap);
        ImGui::AlignTextToFramePadding();
        ImGui::TextUnformatted("V =");
        ImGui::SameLine(0, gap);
        textBox(e.id, "current", e.current, "1", std::clamp(width - 210 * scale_, 36 * scale_, 130 * scale_), "Largest voltage. It can be complex, such as j or e^(-j pi/2), for a source that is behind the others", wrong);
        ImGui::SameLine(0, gap);
        ImGui::TextDisabled("at");
        ImGui::SameLine(0, gap);
        textBox(e.id, "feed", e.start["feed"], "auto", 48 * scale_, "Place of the source along the wire, from 0, its start, to 1, its end.\nIf it is empty it is the middle, or the start of a closed wire");
    }
    ImGui::PopStyleVar();
    ImGui::SetCursorScreenPos({start.x, start.y + ImGui::GetFrameHeight() + 4 * scale_});
}

void UI::antennaResults(const Expression& e, float width) {
    const auto p = antennas_.now();
    if (!e.visible) { ImGui::Dummy({1, 1}); return; }
    if (!std::isfinite(std::abs(e.volts))) { ImGui::PushStyleColor(ImGuiCol_Text, vec(theme_.error)); ImGui::TextUnformatted("The voltage must be a number"); ImGui::PopStyleColor(); return; }
    if (!p || !p->error.empty()) { ImGui::Dummy({1, 1}); return; }
    if (const auto q = p->points.find(e.id); e.kind == Kind::Point && q != p->points.end()) {
        ImGui::Text("|E| = %s, |H| = %s", withUnit(q->second.first, "V/m", 4).c_str(), withUnit(q->second.second, "A/m", 4).c_str());
        ImGui::Dummy({1, 4 * scale_});
        return;
    }
    for (const auto& f : p->feeds) if (f.id == e.id && !e.probe) { ImGui::Text("Z = %s", ohms(f.impedance()).c_str()); tooltip("Voltage of the source divided by its current: the impedance that a transmitter sees here"); ImGui::SetCursorScreenPos({ImGui::GetItemRectMin().x, ImGui::GetCursorScreenPos().y}); }
    if (const auto c = p->currents.find(e.id); c != p->currents.end() && c->second.size() > 1) {
        const auto& i = c->second;
        const double high = *std::max_element(i.begin(), i.end());
        const float height = 34 * scale_;
        const ImVec2 a = ImGui::GetCursorScreenPos(), b = {a.x + width, a.y + height};
        ImDrawList* list = ImGui::GetWindowDrawList();
        list->AddRectFilled(a, b, color(theme_.text, 0.05f), 4 * scale_);
        std::vector<ImVec2> line;
        for (size_t k = 0; k < i.size(); k++) line.push_back({a.x + width * k / (i.size() - 1), b.y - (float)(high > 0 ? i[k] / (1.12 * high) : 0) * height});
        list->AddPolyline(line.data(), (int)line.size(), color(colorOf(e, theme_)), 0, 2 * scale_);
        ImGui::InvisibleButton("##along", {width, height});
        if (ImGui::IsItemHovered()) {
            const int k = std::clamp((int)std::lround((ImGui::GetIO().MousePos.x - a.x) / width * (i.size() - 1)), 0, (int)i.size() - 1);
            list->AddCircleFilled(line[k], 4 * scale_, color(colorOf(e, theme_)));
            ImGui::SetTooltip("%s", withUnit(i[k], "A", 4).c_str());
        }
        ImGui::SetCursorScreenPos({a.x, b.y + 2 * scale_});
        ImGui::TextDisabled("Current along it, up to %s", withUnit(high, "A", 3).c_str());
    }
    ImGui::Dummy({1, 4 * scale_});
}

float UI::legend(float bottom, const std::string& title, bool two, const std::string& low, const std::string& middle, const std::string& high, int colors, double from) {
    if (!settings.showLegend) return bottom;
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    const Theme& t = theme_;
    const float margin = 16 * scale_, line = ImGui::GetTextLineHeight(), pad = 8 * scale_, height = 12 * scale_, width = std::min(220 * scale_, area_.width * 0.5f);
    const ImVec2 a = {area_.x + area_.width - margin - width, bottom - line - height - 4 * scale_};
    list->AddRectFilled({a.x - pad, a.y - line - 4 * scale_ - pad}, {a.x + width + pad, a.y + height + line + 4 * scale_ + pad}, color(t.panel, 0.85f), 6 * scale_);
    list->AddText({a.x, a.y - line - 4 * scale_}, color(t.text), title.c_str());
    for (int i = 0; i < 32; i++) {
        const auto at = [&](int k) { return color(colors >= 0 ? gasColor(colors, from + (1 - from) * k / 32.0) : two ? signedColor(k / 32.0) : strengthColor(k / 32.0)); };
        list->AddRectFilledMultiColor({a.x + width * i / 32, a.y}, {a.x + width * (i + 1) / 32, a.y + height}, at(i), at(i + 1), at(i + 1), at(i));
    }
    const float y = a.y + height + 3 * scale_;
    const auto wide = [](const std::string& x) { return ImGui::CalcTextSize(x.c_str()).x; };
    list->AddText({a.x, y}, color(t.text, 0.8f), low.c_str());
    if (width > wide(low) + wide(middle) + wide(high) + 30 * scale_) list->AddText({a.x + (width - wide(middle)) / 2, y}, color(t.text, 0.8f), middle.c_str());
    list->AddText({a.x + width - wide(high), y}, color(t.text, 0.8f), high.c_str());
    return a.y - line - 4 * scale_ - 2 * pad - 6 * scale_;
}

// The colors of what is drawn
void UI::antennaLabels() {
    const auto p = antennas_.now();
    if (!p || !p->error.empty()) return;
    float bottom = bottomEdge() - 16 * scale_;
    const auto bar = [&](const std::string& title, bool two, const std::string& low, const std::string& middle, const std::string& high) { bottom = legend(bottom, title, two, low, middle, high); };
    const auto job = antennas_.job();
    const double best = 10 * std::log10(std::max(p->pattern.highest, 1e-30));
    if (graph.ant.pattern && p->pattern.highest > 0) {
        const bool db = graph.ant.decibels;
        bar(job && p->sweep.empty() && job->seconds() > 0.6 ? "Calculating..." : db ? "Gain, in dBi" : "Gain, not in dB", false, db ? text("%.1f", best - FLOOR) : "0", db ? text("%.1f", best - FLOOR / 2) : text("%.3g", p->pattern.highest / 2), db ? text("%.1f", best) : text("%.3g", p->pattern.highest));
    }
    if (graph.ant.field && p->size) {
        const bool wave = graph.ant.field == 2;
        const double low = p->typical * std::pow(10, -0.75);
        const std::string name = wave ? std::string("Electric field along ") + "xyz"[p->axis] : "Electric field |E|";
        if (wave) bar(name, true, withUnit(-2.5 * p->typical, "V/m", 2), "0", withUnit(2.5 * p->typical, "V/m", 2));
        else bar(name, false, withUnit(low, "V/m", 2), withUnit(low * 10, "V/m", 2), withUnit(low * 100, "V/m", 2));
    }
}
