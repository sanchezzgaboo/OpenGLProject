// The circuit of a transformer or of an inductor: its drawing, its values and the text for SPICE. See design.h
#include "ui/ui.h"
#include "ui/tools.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

static const double PI = 3.14159265358979323846;
template <class... A> static std::string words(const char* format, A... a) { char t[300]; std::snprintf(t, sizeof t, format, a...); return t; }

void UI::askDesign() {
    const MaterialRequest r = graph.pieces();
    if (r.parts.empty()) { designs_.clear(); return; }
    designs_.ask(r);
    designs_.receive();
}

namespace {
// Lines of a circuit, in the unit of the window
struct Pen {
    ImDrawList* list;
    ImU32 ink, words;
    float k;                                     // size of everything
    void wire(std::vector<ImVec2> p) const { list->AddPolyline(p.data(), (int)p.size(), ink, 0, 1.5f * k); }
    void dot(ImVec2 p) const { list->AddCircleFilled(p, 2.6f * k, ink); }
    // Between two places, along x or along y
    template <class F> void along(ImVec2 a, ImVec2 b, float size, const F& body) const {
        const float l = std::hypot(b.x - a.x, b.y - a.y), u = (b.x - a.x) / l, v = (b.y - a.y) / l, start = (l - size) / 2;
        const auto at = [&](float s, float side) { return ImVec2(a.x + u * s + v * side, a.y + v * s - u * side); };
        if (start > 0) { wire({a, at(start, 0)}); wire({at(start + size, 0), b}); }
        body([&](float s, float side) { return at(start + s, side); });
    }
    void resistor(ImVec2 a, ImVec2 b) const {
        const float size = 34 * k;
        along(a, b, size, [&](const auto& at) { std::vector<ImVec2> p = {at(0, 0)}; for (int i = 0; i < 6; i++) p.push_back(at(size * (i + 0.5f) / 6, (i % 2 ? -5 : 5) * k)); p.push_back(at(size, 0)); wire(p); });
    }
    void inductor(ImVec2 a, ImVec2 b, float size = 40) const {
        size *= k;
        along(a, b, size, [&](const auto& at) { std::vector<ImVec2> p; for (int i = 0; i <= 64; i++) { const float t = i / 64.0f, w = std::fmod(t * 4, 1.0f); p.push_back(at(size * t, (i == 64 ? 0 : 7 * k * std::sqrt(std::max(0.0f, 1 - (2 * w - 1) * (2 * w - 1)))))); } wire(p); });
    }
    void source(ImVec2 a, ImVec2 b) const {
        const float size = 28 * k;
        along(a, b, size, [&](const auto& at) { const ImVec2 c = at(size / 2, 0); list->AddCircle(c, size / 2, ink, 0, 1.5f * k); std::vector<ImVec2> p; for (int i = 0; i <= 24; i++) p.push_back({c.x + (i / 12.0f - 1) * 8 * k, c.y - 5 * k * (float)std::sin(i / 12.0 * PI)}); wire(p); });
    }
    void text(ImVec2 p, const std::string& s, float side) const { const ImVec2 z = ImGui::CalcTextSize(s.c_str()); list->AddText({p.x - z.x * side, p.y}, words, s.c_str()); }       // side: 0 starts here, 0.5 centered, 1 ends here
};
}

// One line for each result, in the panel
void UI::designPanel(float width) {
    const float pad = 10 * scale_;
    const auto p = designs_.now();
    ImGui::SetCursorPos({pad, ImGui::GetCursorPosY() + 2 * scale_});
    ImGui::PushTextWrapPos(width - pad);
    const auto result = [&](const std::string& t, const char* help) { ImGui::SetCursorPosX(pad); ImGui::TextUnformatted(t.c_str()); tooltip(help); };
    if (!p || !p->design) { ImGui::TextDisabled(graph.pieces().parts.empty() ? "Add a core and one or two coils" : "Calculating..."); ImGui::PopTextWrapPos(); return; }
    const Design& d = *p->design;
    if (!d.error.empty()) { ImGui::PushStyleColor(ImGuiCol_Text, vec(theme_.error)); ImGui::TextUnformatted(d.error.c_str()); ImGui::PopStyleColor(); ImGui::PopTextWrapPos(); return; }
    if (d.transformer) {
        result(words("Turns %g : %g,  k = %.5g", d.coil[0].turns, d.coil[1].turns, d.joined), "The ideal transformer of the circuit has this ratio. k is 1 when all the flux goes through both coils");
        result("Leakage " + withUnit(d.leakage(), "H", 4), "Seen from the first coil when the second one is a short circuit");
        const double ohms = d.coil[0].ohms + d.ratio * d.ratio * d.coil[1].ohms;
        result("Resistance " + withUnit(ohms, "ohm", 4), "Of both coils, seen from the first one");
    }
    for (const Design::Coil& c : d.coil) if (c.direct > 0) {
        const std::string name = d.transformer ? c.number == d.coil[0].number ? "R1" : "R2" : "R";
        result(name + " = " + withUnit(c.direct, "ohm", 4) + (d.hertz > 0 ? words(" x %.3g", c.ohms / c.direct) : ""), "With a constant current, and how many times larger it is at this frequency, because the current does not use all the metal of the wires");
        if (const double j = std::abs(c.amperes) / std::sqrt(d.hertz > 0 ? 2.0 : 1.0) / c.area * 1e-6; c.area > 0 && j > 0) result(words("     %.3g A/mm\xC2\xB2", j), "Effective current in each square millimetre of its metal. Usual: 2 to 6 without a fan");
    }
    for (int k = 0; k < (d.transformer ? 2 : 1); k++) if (d.coil[k].farads > 0) result((d.transformer ? words("Layers of coil %d ", k + 1) : std::string("Between its layers ")) + withUnit(d.coil[k].farads, "F", 3), "The capacitance between its ends, of the electric field between one layer and the next one. The layers go and come back. When a transistor turns on, it has to charge it");
    if (d.between > 0) result("Between the coils " + withUnit(d.between, "F", 3), "The noise of the converter goes through it to the other side. More insulation between the coils makes it smaller, and the leakage larger");
    if (const double f = d.resonance(); f > 0) result("Resonates at " + withUnit(f, "Hz", 3) + (d.transformer ? " without load" : ""), "Over this frequency it is a capacitor and not a coil. Use it well under it. The capacitance to the core is not here, so the real one is a little lower");
    if (d.on > 0) result("Square voltage" + (d.on < 0.999 ? words(", on for %.3g %% of the time", 100 * d.on) : ""), "The field is a triangle, and the core loses what the improved formula of Steinmetz (iGSE) says. The voltages and currents of the circuit are the ones of a sine with the same heat: 1.41 times the effective ones");
    if (d.field > 0 && d.limit > 0) result("Field in the leg " + withUnit(d.field, "T", 3) + words(",  %.0f %% of its limit", 100 * d.field / d.limit), "The largest one of each turn. With more turns or a larger core it is smaller. The iron begins to saturate before 80 %");
    if (!d.warning.empty()) { ImGui::SetCursorPosX(pad); ImGui::TextDisabled("%s", d.warning.c_str()); }
    ImGui::SetCursorPosX(pad);
    if (!d.finished) ImGui::TextDisabled("Calculating...");
    else if (std::isfinite(d.change)) { ImGui::TextDisabled("%s changed %.2g %% with more bricks", d.transformer ? "The leakage" : "The inductance", 100 * d.change); tooltip("It says how much more of them would change the result"); }
    ImGui::PopTextWrapPos();
}

void UI::designWindow() {
    const auto p = designs_.now();
    if (graph.mat.stage != MaterialOptions::Circuit || !settings.showCircuit || !p || !p->design || !p->design->error.empty()) return;
    const Design& d = *p->design;
    const Theme& t = theme_;
    const float margin = 16 * scale_, pad = 12 * scale_, line = ImGui::GetTextLineHeight();
    const float high = d.transformer ? 330 * scale_ : 270 * scale_;
    if (!beginFloating("###circuit", d.transformer ? "Circuit of the transformer" : "Circuit of the inductor", settings.showCircuit, {area_.x + margin, bottomEdge() - margin}, {std::min(760 * scale_, area_.width - 2 * margin), std::min(high, bottomEdge() - area_.y - 2 * margin)})) { ImGui::End(); return; }
    const ImVec2 a = ImGui::GetCursorScreenPos(), room = ImGui::GetContentRegionAvail();
    if (room.x < 420 * scale_ || room.y < 150 * scale_) { ImGui::SetCursorPos({pad, ImGui::GetCursorPosY() + pad}); ImGui::TextDisabled("Make this window larger"); ImGui::End(); return; }
    ImDrawList* list = ImGui::GetWindowDrawList();
    const Pen pen{list, color(t.text), color(t.text), scale_};
    const ImU32 dim = color(t.dimText);
    const auto ohm = [](double v) { return withUnit(v, "ohm", 4); };
    const auto henry = [](double v) { return withUnit(v, "H", 4); };
    const float button = ImGui::GetFrameHeight(), y0 = a.y + pad + 2.4f * line;
    if (d.transformer) {
        const float below = 3 * line + 3 * pad, y1 = std::max(a.y + room.y - below - line, y0 + 70 * scale_), left = a.x + pad + 20 * scale_, right = a.x + room.x - pad - 20 * scale_, w = right - left;
        const auto x = [&](float part) { return left + part * w; };
        const float s = x(0), n = x(0.40f), q = x(0.51f), c1 = x(0.60f), c2 = x(0.645f), e = x(1);
        pen.source({s, y0}, {s, y1});
        pen.resistor({s, y0}, {x(0.19f), y0}); pen.inductor({x(0.19f), y0}, {n, y0});
        if (d.coreOhms > 0) { pen.resistor({n, y0}, {n, y1}); pen.dot({n, y0}); pen.dot({n, y1}); }
        pen.wire({{n, y0}, {c1, y0}}); pen.inductor({q, y0}, {q, y1}); pen.dot({q, y0}); pen.dot({q, y1});
        const float coil = std::min((y1 - y0) / scale_, 64.0f);
        pen.inductor({c1, y1}, {c1, y0}, coil); pen.inductor({c2, y0}, {c2, y1}, coil);
        for (const float side : {-1.5f, 1.5f}) list->AddLine({(c1 + c2) / 2 + side * scale_, (y0 + y1) / 2 - coil * 0.55f * scale_}, {(c1 + c2) / 2 + side * scale_, (y0 + y1) / 2 + coil * 0.55f * scale_}, pen.ink, 1.5f * scale_);
        pen.wire({{s, y1}, {c1, y1}});
        pen.inductor({c2, y0}, {x(0.80f), y0}); pen.resistor({x(0.80f), y0}, {e, y0});
        if (d.load > 0) pen.resistor({e, y0}, {e, y1}); else for (const float y : {y0, y1}) list->AddCircle({e, y}, 3.5f * scale_, pen.ink, 0, 1.5f * scale_);
        pen.wire({{c2, y1}, {d.load > 0 ? e : e - 4 * scale_, y1}});
        const auto over = [&](float at, const char* name, const std::string& value) { list->AddText({at - ImGui::CalcTextSize(name).x / 2, y0 - 2.4f * line}, dim, name); pen.text({at, y0 - 1.5f * line}, value, 0.5f); };
        over((s + x(0.19f)) / 2, "R1", ohm(d.coil[0].ohms)); over((x(0.19f) + n) / 2, "Leakage 1", henry(d.leak1));
        over((c2 + x(0.80f)) / 2, "Leakage 2", henry(d.leak2)); over((x(0.80f) + e) / 2, "R2", ohm(d.coil[1].ohms));
        const float middle = (y0 + y1) / 2 - line;
        if (d.coreOhms > 0) { list->AddText({n - 10 * scale_ - ImGui::CalcTextSize("Core").x, middle}, dim, "Core"); pen.text({n - 10 * scale_, middle + line}, ohm(d.coreOhms), 1); }
        pen.text({q, y1 + 0.3f * line}, "Lm = " + henry(d.main), 0.5f);
        pen.text({(c1 + c2) / 2 + 30 * scale_, middle + 0.5f * line}, words("%g : 1", std::round(d.ratio * 1e4) / 1e4), 0);
        pen.text({s + 18 * scale_, middle}, withUnit(d.volts, "V", 4), 0);
        pen.text({s + 18 * scale_, middle + line}, withUnit(std::abs(d.coil[0].amperes), "A", 3), 0);
        if (d.load > 0) { pen.text({e - 12 * scale_, middle}, withUnit(d.loaded, "V", 4), 1); pen.text({e - 12 * scale_, middle + line}, withUnit(std::abs(d.coil[1].amperes), "A", 3), 1); }
        // What happens with the voltage
        float y = a.y + room.y - below + 0.8f * pad;
        const auto row = [&](const std::string& s1) { list->AddText({a.x + pad, y}, color(t.text), s1.c_str()); y += 1.25f * line; };
        row("V2 without load " + withUnit(d.open, "V", 4) + (d.load > 0 ? ",  with it " + withUnit(d.loaded, "V", 4) + words(":  regulation %.3g %%", 100 * (d.open / d.loaded - 1)) : "") + words(".  By the turns " ) + withUnit(d.volts / d.ratio, "V", 4));
        row("Losses:  core " + withUnit(d.coreWatts, "W", 3) + ",  wire 1 " + withUnit(d.coil[0].watts, "W", 3) + ",  wire 2 " + withUnit(d.coil[1].watts, "W", 3));
        if (d.load > 0) row(withUnit(d.given, "W", 4) + " of " + withUnit(d.taken, "W", 4) + words(" arrive to the load:  efficiency %.4g %%", 100 * d.given / d.taken));
        else row("Write R in the second coil to connect a load");
    } else {
        const bool curve = d.curve.size() > 2;
        const float wide = curve ? 0.46f * room.x : 0.7f * room.x, x0 = a.x + pad + 8 * scale_, x1 = a.x + wide - pad, xm = x0 + 0.36f * (x1 - x0), y = y0 + 26 * scale_, y2 = y + 50 * scale_;
        for (const float at : {x0, x1}) list->AddCircle({at, y}, 3.5f * scale_, pen.ink, 0, 1.5f * scale_);
        const auto over = [&](float at, float up, const char* name, const std::string& value) { list->AddText({at - ImGui::CalcTextSize(name).x / 2, up - 2.4f * line}, dim, name); pen.text({at, up - 1.5f * line}, value, 0.5f); };
        pen.resistor({x0 + 4 * scale_, y}, {xm, y}); over((x0 + xm) / 2, y - 4 * scale_, "R", ohm(d.coil[0].ohms));
        pen.inductor({xm, y}, {x1 - 4 * scale_, y}); over((xm + x1) / 2, y - 4 * scale_, "L", henry(d.coil[0].inductance));
        if (d.coreOhms > 0) {
            const float in = xm + 8 * scale_, out = x1 - 12 * scale_;
            pen.wire({{in, y}, {in, y2}}); pen.wire({{out, y}, {out, y2}}); pen.resistor({in, y2}, {out, y2}); pen.dot({in, y}); pen.dot({out, y});
            pen.text({(in + out) / 2, (y + y2 - line) / 2}, "Core " + ohm(d.coreOhms), 0.5f);
        }
        float at = a.y + room.y - 4 * line - pad;
        const auto row = [&](const std::string& s) { list->AddText({a.x + pad, at}, color(t.text), s.c_str()); at += 1.25f * line; };
        row(words("%g turns", d.coil[0].turns) + ",  " + withUnit(1e9 * d.coil[0].inductance / (d.coil[0].turns * d.coil[0].turns), "nH", 4) + " for each turn squared");
        if (d.current > 0) row("Losses:  wire " + withUnit(d.coil[0].watts, "W", 3) + (d.coreWatts > 0 ? ",  core " + withUnit(d.coreWatts, "W", 3) : ""));
        if (d.saturates > 0) row("Loses 10 % at " + withUnit(d.saturates, "A", 3) + (d.current > 0 ? words(",  %.2g times its current", d.saturates / d.current) : ""));
        if (curve) {                             // the inductance that is left with each current
            const float gx = a.x + wide + pad + 52 * scale_, gy = a.y + pad + 1.6f * line, bx = a.x + room.x - pad, by = a.y + room.y - pad - 1.4f * line - button;
            double most = d.curve.back().x, top = 1.1 * d.curve.front().y;
            if (d.current > 0) most = std::max(most, std::min(1.1 * d.current, 2 * most));
            const auto px = [&](double v) { return gx + (float)(v / most) * (bx - gx); };
            const auto py = [&](double v) { return by - (float)(v / top) * (by - gy); };
            list->AddText({gx, a.y + pad}, dim, "L over a DC current");
            list->AddLine({gx, by}, {bx, by}, color(t.text, 0.3f), scale_); list->AddLine({gx, gy}, {gx, by}, color(t.text, 0.3f), scale_);
            pen.text({gx - 6 * scale_, py(d.curve.front().y) - line / 2}, withUnit(d.curve.front().y, "H", 3), 1);
            pen.text({gx, by + 3 * scale_}, "0", 0); pen.text({bx, by + 3 * scale_}, withUnit(most, "A", 3), 1);
            const glm::vec3 ink = t.palette[settings.accent];
            std::vector<ImVec2> points;
            for (const auto& q : d.curve) points.push_back({px(q.x), py(q.y)});
            list->AddPolyline(points.data(), (int)points.size(), color(ink), 0, 2 * scale_);
            if (d.saturates > 0) { const ImVec2 k = {px(d.saturates), py(0.9 * d.curve.front().y)}; list->AddLine({k.x, by}, k, color(ink, 0.6f), scale_); list->AddCircleFilled(k, 4 * scale_, color(ink)); }
            if (d.current > 0 && d.current <= most) { const float k = px(d.current); list->AddLine({k, gy}, {k, by}, color(t.text, 0.5f), scale_); list->AddText({k + 4 * scale_, by - 1.2f * line}, dim, "I"); }
        } else if (!d.finished) list->AddText({a.x + wide + pad, a.y + pad}, dim, "Calculating when it saturates...");
    }
    const std::string copy = "Copy for SPICE";
    ImGui::SetCursorScreenPos({a.x + room.x - pad - ImGui::CalcTextSize(copy.c_str()).x - 16 * scale_, a.y + room.y - pad * 0.6f - button});
    ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, {8 * scale_, 4 * scale_});
    if (ImGui::Button(copy.c_str())) ImGui::SetClipboardText(d.spice().c_str());
    tooltip("A subcircuit with these values, to paste in LTspice, ngspice or another simulator");
    ImGui::PopStyleVar();
    ImGui::End();
}
