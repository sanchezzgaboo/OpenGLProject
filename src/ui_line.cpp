// The part of the interface that is only for a transmission line
#include "ui.h"
#include "ui_tools.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

using Complex = std::complex<double>;
static const double PI = 3.14159265358979323846;
static std::string text(const char* format, double v) { char t[60]; std::snprintf(t, sizeof t, format, v); return t; }
static std::string ohms(Complex z) {
    if (!(std::abs(z) < 1e11)) return "open";
    const double small = 1e-6 * std::abs(z);
    return text("%.4g", std::fabs(z.real()) < small ? 0 : z.real()) + (z.imag() < -small ? " - j" : " + j") + text("%.4g", std::fabs(z.imag()) < small ? 0 : std::fabs(z.imag())) + " ohm";
}
static double swrOf(double g) { return g < 1 - 1e-6 ? (1 + g) / (1 - g) : INFINITY; }
static std::string swrText(double s) { return s < 1000 ? text("%.4g", s) : "> 1000"; }

void UI::askLine(double seconds) {
    const bool fresh = lines_.receive();
    const LineRequest r = graph.cable();
    lines_.ask(r);
    const auto p = lines_.now();
    if (!p || !p->error.empty() || p->request.options.evolves != graph.tl.evolves) return;
    const LineOptions& o = p->request.options;
    if (o.evolves && !p->times.empty()) {
        const double total = p->times.back();
        if (fresh && simProblem_ != "line") { simProblem_ = "line"; if (!simStill_) simTime_ = 0; }
        // Two seconds to cross the line
        if (simPlaying_) { simTime_ += std::min(seconds, 0.1) * std::max(o.across() / 2, total / 30); if (simTime_ > total) simTime_ = 0; }
        simTime_ = std::clamp(simTime_, 0.0, total);
    } else if (simPlaying_ || simStill_) antennaPhase_ = simStill_ ? simTime_ * 2 * PI : std::fmod(antennaPhase_ + std::min(seconds, 0.1) * PI, 2 * PI);
    if (fresh || lineHigh_ == 0) {                                   // the largest voltage, for the view
        double high = 1e-12;
        for (const Complex& v : p->volts) high = std::max(high, std::abs(v));
        for (const auto& f : p->frames) for (const float v : f) high = std::max(high, (double)std::fabs(v));
        lineHigh_ = high;
    }
    if (fitMaterials_ && p->request.key() == r.key()) {
        fitMaterials_ = false;
        const double tall = std::max((double)(bottomEdge() - area_.y), 100.0), below = lineStrip(), most = 1.25 * lineHigh_;
        view2D.unitsPerPixel = {1.2 * o.metres / std::max(area_.width, 100), 2 * most / std::max(tall - below, 60.0)};
        view2D.center = {o.metres / 2, -0.5 * below * view2D.unitsPerPixel.y};
    }
}

// Pixels of the bottom that the chart and the graph use
float UI::lineStrip() const {
    const LineOptions& o = graph.tl;
    return !o.evolves && !o.smith && !o.sweep ? 0 : std::min((bottomEdge() - area_.y) * (o.evolves ? 0.34f : 0.46f), (o.evolves ? 200 : 320) * scale_);
}

void UI::linePanel(float width) {
    LineOptions& o = graph.tl;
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
    const auto label = [&](const char* t) { if (*t) row_ = t; ImGui::SetCursorPosX(pad); ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("%s", t); ImGui::SameLine(pad + 72 * scale_); };
    const auto word = [&](const char* t) { ImGui::SameLine(0, gap); ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("%s", t); ImGui::SameLine(0, gap); };
    const auto after = [&](const char* t) { ImGui::SameLine(0, gap); ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("%s", t); };
    const auto rest = [&](float most) { return std::clamp(width - ImGui::GetCursorPosX() - pad, 30 * scale_, most * scale_); };
    ImGui::SetCursorPosY(ImGui::GetCursorPosY() + 4 * scale_);
    label("Look at");
    if (choice("One frequency", !o.evolves, "The standing waves, a long time after the source was connected")) { o.evolves = false; fitMaterials_ = true; }
    ImGui::SameLine(0, 2 * scale_);
    if (choice("In time", o.evolves, "The waves that go and return since the source is connected.\nWrite the source as V(t) = ..., with t in ns. Without it, it is a step")) { o.evolves = true; simPlaying_ = true; simStill_ = false; simProblem_.clear(); fitMaterials_ = true; }
    if (!o.evolves) {
        label("Frequency");
        textBox(0, "frequency", o.frequency, "100", 60 * scale_, "In MHz. It can be the name of a slider");
        after(("MHz, wave of " + withUnit(o.wave(), "m", 3)).c_str());
        tooltip("Its length in this line");
    } else {
        label("Time");
        textBox(0, "span", o.span, text("%.3g", 8 * o.across()).c_str(), 60 * scale_, "Nanoseconds that are calculated");
        after(("ns. To cross it, " + text("%.3g", o.across()) + " ns").c_str());
        const auto p = lines_.now();
        timeBar(p && !p->times.empty() ? p->times.back() : 8 * o.across(), width);
    }
    label("Line");
    textBox(0, "length", o.length, "3", 50 * scale_, "Its length, in metres. The source is at x = 0, and the load at the other end");
    word("m, speed");
    textBox(0, "factor", o.factor, "0.66", 45 * scale_, "Of the waves, where 1 is the one of the light. About 0.66 in a cable with polyethylene, and 0.5 in a circuit board");
    word("loss");
    textBox(0, "loss", o.loss, "0", rest(40), "In dB for each metre");
    label("Source");
    textBox(0, "volts", o.volts, "1", 50 * scale_, o.evolves ? "Its voltage without a load. It multiplies V(t)" : "Its largest voltage, without a load");
    word("V with");
    textBox(0, "source", o.source, "50", 50 * scale_, "Its resistance, in ohms. It is also the center of the chart, and the impedance of the line if there is no Z(x)");
    after("ohm");
    label("Load");
    static const char* const loads[] = {"R L C", "Open", "Short"}, * const about[] = {"A resistance, and also a coil and a capacitor", "Nothing at the end", "Both wires are joined at the end"};
    for (int i = 0; i < 3; i++) { if (i) ImGui::SameLine(0, 2 * scale_); if (choice(loads[i], o.load == i, about[i])) o.load = i; }
    if (!o.load) {
        ImGui::SameLine(0, gap);
        if (choice(o.parallel ? "Parallel" : "Series", false, "How R, L and C are joined. Click to change it")) o.parallel = !o.parallel;
        label("");
        textBox(0, "ohms", o.ohms, "100", 45 * scale_, "R of the load");
        word("ohm");
        textBox(0, "henries", o.henries, "none", 45 * scale_, "L of the load, in nH");
        word("nH");
        textBox(0, "farads", o.farads, "none", rest(45), "C of the load, in pF");
        after("pF");
    }
    label("Stub");
    if (choice(!o.stub ? "None" : o.open ? "Open" : "Short", o.stub, "Another piece of line that starts in this one, with its end open or in short circuit. It is used to join two impedances without losses. Click to change it")) { if (!o.stub) { o.stub = true; o.open = false; } else if (!o.open) o.open = true; else o.stub = o.open = false; }
    if (o.stub) {
        word("at");
        textBox(0, "place", o.place, text("%.3g", o.from).c_str(), 50 * scale_, "Metres from the load");
        word("m,");
        textBox(0, "piece", o.piece, text("%.3g", o.size).c_str(), 50 * scale_, "Its length, in metres");
        after("m long");
        label("");
        textBox(0, "own", o.own, text("%.3g", o.stubOhms).c_str(), 50 * scale_, "Characteristic impedance of the stub, in ohms");
        after("ohm");
    }
    label("Show");
    if (choice("Current", o.current, "The current too, by the resistance of the source, so both have volts")) o.current = !o.current;
    if (!o.evolves) {
        ImGui::SameLine(0, 2 * scale_);
        if (choice("Chart", o.smith, "The chart of Smith: each point is an impedance, and at the center it is the one of the source, so nothing returns")) { o.smith = !o.smith; fitMaterials_ = true; }
        ImGui::SameLine(0, 2 * scale_);
        if (choice("Sweep", o.sweep, "How well it is joined at each frequency")) { o.sweep = !o.sweep; fitMaterials_ = true; }
        if (o.sweep) {
            word("from");
            textBox(0, "low", o.low, text("%.4g", o.first).c_str(), 45 * scale_, "In MHz");
            word("to");
            textBox(0, "high", o.high, text("%.4g", o.last).c_str(), rest(45), "In MHz");
        }
    }

    const auto p = lines_.now();
    ImGui::SetCursorPos({pad, ImGui::GetCursorPosY() + 2 * scale_});
    ImGui::PushTextWrapPos(width - pad);
    const std::string error = !graph.lineError().empty() ? graph.lineError() : p ? p->error : "";
    const auto result = [&](const std::string& name, const char* help) { ImGui::SetCursorPosX(pad); ImGui::TextUnformatted(name.c_str()); tooltip(help); };
    if (!error.empty()) { ImGui::PushStyleColor(ImGuiCol_Text, vec(theme_.error)); ImGui::TextUnformatted(error.c_str()); ImGui::PopStyleColor(); }
    else if (p && !p->volts.empty() && !o.evolves) {
        const double g = std::abs(reflection(p->input, p->reference)), best = o.inside > 0 ? o.amplitude * o.amplitude / (8 * o.inside) : 0;
        result("The source sees " + ohms(p->input), "Impedance of all the line with its load");
        result("SWR " + swrText(swrOf(g)) + " there,  " + swrText(p->swr) + " at the load", "Standing wave ratio: the largest voltage divided by the smallest one. 1 is perfect. The first one is with the resistance of the source, and the second one with the last piece of the line");
        result("Returns " + text("%.3g", 100 * g * g) + " %" + (g > 1e-6 ? " (" + text("%.3g", 20 * std::log10(g)) + " dB)" : ""), "Part of the power that comes back to the source");
        result("Load " + withUnit(p->arrives, "W", 4) + (best > 0 ? ", " + text("%.4g", 100 * p->arrives / best) + " % of the possible one" : ""), "Mean power that arrives to the load. The possible one is what the source can give to a load with its own resistance");
    } else if (p && !p->end.empty() && o.evolves) {
        const size_t k = std::min((size_t)std::lround(simTime_ / p->times.back() * (p->times.size() - 1)), p->times.size() - 1);
        result("Source end " + withUnit(p->start[k], "V", 4) + ",  load " + withUnit(p->end[k], "V", 4), "At this moment");
    } else ImGui::TextDisabled("Calculating...");
    if (!error.empty() ? false : !graph.functions.count("Z")) { ImGui::SetCursorPosX(pad); ImGui::TextDisabled("Its impedance can change: Z(x) = ..."); tooltip("In ohms, with x in metres from the source. For example Z(x) = {x < 1: 50, 75} has two pieces"); }
    ImGui::PopTextWrapPos();
    ImGui::PopStyleVar();
    ImGui::SetCursorPosY(ImGui::GetCursorPosY() + 2 * scale_);
    ImGui::Separator();
}

void UI::drawLine() {
    const auto p = lines_.now();
    if (!p || !p->error.empty() || p->request.options.evolves != graph.tl.evolves || (p->volts.empty() && p->frames.empty())) return;
    const LineOptions& o = p->request.options;
    const Theme& t = theme_;
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    const ImGuiIO& io = ImGui::GetIO();
    const float line = ImGui::GetTextLineHeight(), pad = 8 * scale_, margin = 16 * scale_;
    list->PushClipRect({(float)area_.x, (float)area_.y}, {(float)(area_.x + area_.width), bottomEdge()}, true);
    const auto pixel = [&](double x, double y) { const glm::dvec2 q = view2D.toPixel({x, y}, area_); return ImVec2((float)std::clamp(q.x, -2e4, 4e4), (float)std::clamp(q.y, -2e4, 4e4)); };
    const glm::vec3 one = t.palette[0], two = t.palette[1];
    const float thick = settings.lineWidth * dpi_;
    const int n = p->cells;
    const auto curve = [&](const auto& value, glm::vec3 c, float opacity, float width) {
        std::vector<ImVec2> points;
        for (int k = 0; k <= n; k += 2) points.push_back(pixel(k * p->step, value(k)));
        list->AddPolyline(points.data(), (int)points.size(), color(c, opacity), 0, width);
    };
    // The ends, the stub, and the places where the impedance changes at once
    const auto mark = [&](double x, const std::string& name, float opacity) {
        const ImVec2 q = pixel(x, 0);
        list->AddLine({q.x, (float)area_.y}, {q.x, bottomEdge()}, color(t.text, opacity), 1.2f * scale_);
        if (!name.empty()) list->AddText({q.x + 5 * scale_, area_.y + 6 * scale_}, color(t.dimText), name.c_str());
    };
    mark(0, "Source", 0.3f); mark(o.metres, "", 0.3f);
    if (const ImVec2 q = pixel(o.metres, 0); !o.stub || q.x - pixel(o.metres - o.from, 0).x > ImGui::CalcTextSize("Load").x + 8 * scale_) list->AddText({q.x - 5 * scale_ - ImGui::CalcTextSize("Load").x, area_.y + 6 * scale_}, color(t.dimText), "Load");
    if (o.stub) {
        const char* const name = o.open ? "Open stub" : "Stub";
        const float x = pixel(o.metres - o.from, 0).x, wide = ImGui::CalcTextSize(name).x + 5 * scale_;
        mark(o.metres - o.from, "", 0.3f);
        // At the left when the name of the load is near
        list->AddText({x + 1.5f * wide + ImGui::CalcTextSize("Load").x > pixel(o.metres, 0).x ? x - wide : x + 5 * scale_, area_.y + 6 * scale_}, color(t.dimText), name);
    }
    float named = -1e9f;
    for (int k = 0; k <= n; k++) if (k == 0 || (k < n && std::fabs(p->ohms[k] / p->ohms[k - 1] - 1) > 0.02)) {
        const float x = pixel(k * p->step, 0).x;
        if (k) mark(k * p->step, "", 0.12f);
        if (x - named > 60 * scale_) { list->AddText({x + 5 * scale_, area_.y + 8 * scale_ + line}, color(t.dimText), (text("%.4g", p->ohms[k]) + " ohm").c_str()); named = x; }
    }
    std::vector<std::string> under;
    const double x = view2D.toGraph({io.MousePos.x, io.MousePos.y}, area_).x;
    const bool inside = !io.WantCaptureMouse && !dragging_ && io.MousePos.x > area_.x && io.MousePos.y < bottomEdge() - lineStrip() && x >= 0 && x <= o.metres;
    const int here = std::clamp((int)std::lround(x / p->step), 0, n);
    if (!o.evolves) {
        const Complex turn = std::polar(1.0, antennaPhase_);
        for (int kind = o.current ? 1 : 0; kind >= 0; kind--) {
            const auto& all = kind ? p->amperes : p->volts;
            const double by = kind ? p->reference : 1;
            const glm::vec3 c = kind ? two : one;
            for (const double sign : {1.0, -1.0}) curve([&](int k) { return sign * by * std::abs(all[k]); }, c, 0.45f, 1.2f * scale_);
            curve([&](int k) { return by * (all[k] * turn).real(); }, c, 1, thick);
        }
        if (inside) under = {"|V| = " + withUnit(std::abs(p->volts[here]), "V", 4), "|I| = " + withUnit(std::abs(p->amperes[here]), "A", 4), "Towards the load: " + ohms(p->seen[here])};
    } else {
        const size_t frame = std::min((size_t)(std::upper_bound(p->frameTimes.begin(), p->frameTimes.end(), simTime_ * (1 + 1e-9)) - p->frameTimes.begin()), p->frames.size());
        const auto& v = p->frames[frame ? frame - 1 : 0];
        const auto& i = p->currents[frame ? frame - 1 : 0];
        if (o.current) curve([&](int k) { return p->reference * i[k]; }, two, 0.9f, thick * 0.8f);
        curve([&](int k) { return v[k]; }, one, 1, thick);
        if (inside) under = {"V = " + withUnit(v[here], "V", 4), "I = " + withUnit(i[here], "A", 4)};
    }
    if (o.current) {
        float at = area_.x + margin;
        for (const auto& [name, c] : {std::pair<const char*, glm::vec3>{"Voltage", one}, {"Current by the resistance of the source", two}}) { list->AddText({at, area_.y + 14 * scale_ + 2 * line}, color(c), name); at += ImGui::CalcTextSize(name).x + 16 * scale_; }
    }

    // Below: the graph at the left and the chart at the right
    const float strip = lineStrip(), high = strip - margin - 4 * scale_;
    const bool smith = !o.evolves && graph.tl.smith && high > 100 * scale_ && area_.width > 300 * scale_;
    const ImVec2 corner = {(float)(area_.x + area_.width) - margin - high, bottomEdge() - margin - high + 4 * scale_};
    const auto label = [&](ImVec2 q, const std::string& s, glm::vec3 c, float opacity = 1) { list->AddText(q, color(c, opacity), s.c_str()); };
    if (smith) {
        const ImVec2 c = {corner.x + high / 2, corner.y + high / 2};
        const float r = high / 2 - pad;
        list->AddRectFilled(corner, {corner.x + high, corner.y + high}, color(t.panel, 0.94f), 6 * scale_);
        const auto place = [&](Complex g) { return ImVec2(c.x + (float)g.real() * r, c.y - (float)g.imag() * r); };
        const auto along = [&](const auto& z, double from, double to) {            // of the impedances of a circle
            std::vector<ImVec2> points;
            for (int k = 0; k <= 80; k++) { const double a = from + (to - from) * k / 80; points.push_back(place(reflection(z(std::tan(a)), 1))); }
            list->AddPolyline(points.data(), (int)points.size(), color(t.text, 0.16f), 0, scale_);
        };
        list->AddCircle(c, r, color(t.text, 0.5f), 96, 1.2f * scale_);
        list->AddLine(place(-1), place(1), color(t.text, 0.16f), scale_);
        const double most = PI / 2 - 1e-6;
        for (const double v : {0.2, 0.5, 1.0, 2.0, 5.0}) {
            along([&](double s) { return Complex(v, s); }, -most, most);
            for (const double sign : {1.0, -1.0}) along([&](double s) { return Complex(s, sign * v); }, 0, most);
            const ImVec2 q = place(reflection(v, 1));
            if (r > 90 * scale_) label({q.x + 2 * scale_, q.y - line}, text("%.3g", v * p->reference), t.dimText, 0.8f);
        }
        std::vector<ImVec2> points;
        for (const auto& [f, z] : p->sweep) points.push_back(place(reflection(z, p->reference)));
        if (graph.tl.sweep) list->AddPolyline(points.data(), (int)points.size(), color(t.text, 0.55f), 0, 1.2f * scale_);
        points.clear();
        const int stub = o.stub ? std::clamp((int)std::lround((o.metres - o.from) / p->step), 1, n) : -1;
        for (int k = n; k >= 0; k--) {
            // The stub adds a susceptance, which is another circle
            if (k == stub && k < n) { const Complex a = 1.0 / p->seen[k + 1], b = 1.0 / p->seen[k]; for (int i = 1; i < 60; i++) points.push_back(place(reflection(1.0 / (a + (b - a) * (i / 60.0)), p->reference))); }
            points.push_back(place(reflection(p->seen[k], p->reference)));
        }
        list->AddPolyline(points.data(), (int)points.size(), color(one), 0, 2 * scale_);
        const auto dot = [&](ImVec2 q, glm::vec3 ink, const char* name) { list->AddCircleFilled(q, 5 * scale_, color(t.panel)); list->AddCircleFilled(q, 3.6f * scale_, color(ink)); label({q.x + 6 * scale_, q.y - line * 0.5f}, name, t.text); };
        dot(place(reflection(p->load, p->reference)), t.palette[2], "Load");
        dot(points.back(), t.palette[1], "Source");
        if (inside) list->AddCircle(place(reflection(p->seen[here], p->reference)), 6 * scale_, color(t.text), 0, 1.5f * scale_);
        const Complex g((io.MousePos.x - c.x) / r, (c.y - io.MousePos.y) / r);
        if (!io.WantCaptureMouse && std::abs(g) < 1) under = {ohms(p->reference * (1.0 + g) / (1.0 - g)), "SWR " + swrText(swrOf(std::abs(g)))};
    }
    const float right = smith ? corner.x - pad : (float)(area_.x + area_.width) - margin;
    const ImVec2 a = {area_.x + margin, corner.y}, b = {std::min(right, a.x + 620 * scale_), a.y + high};
    if (strip > 0 && (o.evolves || graph.tl.sweep) && b.x - a.x > 150 * scale_ && high > 60 * scale_) {
        list->AddRectFilled(a, b, color(t.panel, 0.94f), 6 * scale_);
        const ImVec2 c = {a.x + 48 * scale_, a.y + pad + line + 6 * scale_}, d = {b.x - pad, b.y - pad - line};
        std::vector<double> xs;
        double low = 1, top = 5;
        if (o.evolves) {
            xs = p->times; low = 0; top = 0;
            for (const auto* v : {&p->start, &p->end}) for (const double y : *v) { low = std::min(low, y); top = std::max(top, y); }
            if (low > -1e-6 * top) low = 0;
            if (!(top > low)) top = low + 1;
        } else for (const auto& q : p->sweep) xs.push_back(q.first);
        if (xs.size() > 1) {
            const auto px = [&](double v) { return c.x + (float)((v - xs.front()) / (xs.back() - xs.front())) * (d.x - c.x); };
            const auto py = [&](double v) { return d.y - (float)((v - low) / (top - low)) * (d.y - c.y); };
            const auto level = [&](double v, const std::string& name) { list->AddLine({c.x, py(v)}, {d.x, py(v)}, color(t.text, 0.16f), scale_); label({c.x - 6 * scale_ - ImGui::CalcTextSize(name.c_str()).x, py(v) - line / 2}, name, t.dimText); };
            const auto plot = [&](const auto& value, glm::vec3 ink) {
                std::vector<ImVec2> points;
                const size_t each = std::max<size_t>(1, xs.size() / 1500);
                for (size_t k = 0; k < xs.size(); k += each) points.push_back({px(xs[k]), py(value(k))});
                list->AddPolyline(points.data(), (int)points.size(), color(ink), 0, 1.8f * scale_);
            };
            label({a.x + pad, a.y + pad * 0.6f}, o.evolves ? "Voltage at both ends" : "SWR at the source", t.text);
            const std::string from = o.evolves ? "0" : text("%.4g", xs.front()), to = text("%.4g", xs.back()) + (o.evolves ? " ns" : " MHz");
            label({c.x, d.y + 3 * scale_}, from, t.dimText); label({d.x - ImGui::CalcTextSize(to.c_str()).x, d.y + 3 * scale_}, to, t.dimText);
            if (o.evolves) {
                level(low, text("%.3g", low)); level(top, text("%.3g", top)); if (low < 0 && top > 0) list->AddLine({c.x, py(0)}, {d.x, py(0)}, color(t.text, 0.16f), scale_);
                plot([&](size_t k) { return p->start[k]; }, t.palette[1]); plot([&](size_t k) { return p->end[k]; }, t.palette[2]);
                const float wide = ImGui::CalcTextSize("Load").x, more = ImGui::CalcTextSize("Source").x;
                label({d.x - wide, a.y + pad * 0.6f}, "Load", t.palette[2]); label({d.x - wide - more - 12 * scale_, a.y + pad * 0.6f}, "Source", t.palette[1]);
                list->AddLine({px(simTime_), c.y}, {px(simTime_), d.y}, color(t.text, 0.45f), scale_);
            } else {
                for (const int v : {1, 2, 3, 5}) level(v, std::to_string(v));
                list->PushClipRect({c.x, c.y - 2 * scale_}, {d.x, d.y + 2 * scale_}, true);
                plot([&](size_t k) { return std::min(swrOf(std::abs(reflection(p->sweep[k].second, p->reference))), 50.0); }, t.palette[1]);
                if (o.megahertz >= xs.front() && o.megahertz <= xs.back()) list->AddLine({px(o.megahertz), c.y}, {px(o.megahertz), d.y}, color(t.text, 0.45f), scale_);
                list->PopClipRect();
                if (!io.WantCaptureMouse && io.MousePos.x > c.x && io.MousePos.x < d.x && io.MousePos.y > c.y && io.MousePos.y < d.y) {
                    const auto& q = p->sweep[std::min((size_t)((io.MousePos.x - c.x) / (d.x - c.x) * (xs.size() - 1) + 0.5f), xs.size() - 1)];
                    under = {text("%.5g MHz", q.first), ohms(q.second), "SWR " + swrText(swrOf(std::abs(reflection(q.second, p->reference))))};
                }
            }
        }
    }
    list->PopClipRect();
    if (under.empty()) return;
    if (inside && io.MousePos.y < bottomEdge() - strip) under.push_back("x = " + text("%.4g", here * p->step) + " m");
    float wide = 0;
    for (const auto& s : under) wide = std::max(wide, ImGui::CalcTextSize(s.c_str()).x);
    ImVec2 q = {std::min(io.MousePos.x + 16 * scale_, area_.x + area_.width - wide - 2 * pad), io.MousePos.y + 12 * scale_};
    q.y = std::min(q.y, bottomEdge() - under.size() * line - 2 * pad);
    ImDrawList* front = ImGui::GetForegroundDrawList();
    front->AddRectFilled(q, {q.x + wide + 2 * pad, q.y + under.size() * line + 2 * pad}, color(t.window, 0.94f), 5 * scale_);
    for (size_t k = 0; k < under.size(); k++) front->AddText({q.x + pad, q.y + pad + k * line}, color(t.text), under[k].c_str());
}
