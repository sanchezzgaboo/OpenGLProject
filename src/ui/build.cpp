// The part of the interface where cores, coils and magnets are built with their sizes, and what is only for them in 3D
#include "ui/ui.h"
#include "ui/tools.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>

static const double PI = 3.14159265358979323846;
static std::string written(double v) { char t[40]; std::snprintf(t, sizeof t, "%.4g", std::fabs(v) < 1e-12 ? 0.0 : v); return t; }
static bool blank(const std::string& s) { return s.find_first_not_of(' ') == std::string::npos; }
static bool isNumber(const std::string& s) { char* end = nullptr; std::strtod(s.c_str(), &end); return end != s.c_str() && std::string(end).find_first_not_of(' ') == std::string::npos; }

static std::string nameOf(const Expression& e) {
    if (!blank(e.text)) return e.text;
    const BuildPart& p = *e.part;
    const bool magnet = findMaterial(p.material).material.remanence != glm::dvec2(0);
    return p.kind == BuildPart::Core ? "Core" : p.kind == BuildPart::Coil ? "Coil" : p.kind == BuildPart::Sink ? "Heat sink" : p.kind == BuildPart::Room ? "Room" : magnet ? "Magnet" : p.kind == BuildPart::Cylinder ? (p.hole > 0 ? "Ring" : "Cylinder") : "Block";
}

// A thousandth of a cubic metre is not a cubic millimetre: from there, litres
static std::string volume(double v) { return std::fabs(v) >= 0.5 ? withUnit(v, "m\xC2\xB3", 3) : withUnit(v * 1000, "L", 3); }
static std::string celsius(double v) { char t[40]; std::snprintf(t, sizeof t, "%.4g \xC2\xB0""C", v); return t; }

// ------------------------------------------------------------------ The list

bool UI::writable(const Expression& e, const char* name) const {
    const auto it = e.start.find(name);
    if (it == e.start.end() || blank(it->second) || isNumber(it->second)) return true;
    return std::any_of(graph.expressions.begin(), graph.expressions.end(), [&](const Expression& s) { return s.kind == Kind::Slider && s.name == it->second; });
}

void UI::write(Expression& e, const char* name, double v) {
    std::string& text = e.start[name];
    if (blank(text) || isNumber(text)) text = written(v);
    else for (Expression& s : graph.expressions) if (s.kind == Kind::Slider && s.name == text) { s.playing = false; graph.setSlider(s, v); }
    changed_ = true;
}

// Adds a part, or a whole device
void UI::build(const std::string& what) {
    const bool first = std::none_of(graph.expressions.begin(), graph.expressions.end(), [](const Expression& e) { return e.visible && e.piece; });
    if (graph.expressions.size() == 1 && graph.expressions[0].blank()) graph.expressions.clear();
    const auto add = [&](const char* part, const char* name, std::map<std::string, std::string> sizes) { return graph.addPart(part, name, sizes); };
    MaterialOptions& o = graph.mat;
    int last = 0;
    if (what == "core") last = add("core", "", {});
    else if (what == "block") last = add("block", "", {});
    else if (what == "cylinder") last = add("cylinder", "", {});
    else if (what == "magnet") last = add("block", "", {{"of", "neodymium"}, {"w", "2"}, {"h", "1"}});
    else if (what == "coil") {
        graph.analyze();
        last = add("coil", "", {{"around", "round"}, {"turns", "100"}});
        Expression& coil = graph.expressions[last];
        coil.current = "1";
        graph.fitCoil(coil);
    } else if (what == "transformer") {
        add("core", "Core", {{"shape", "window"}, {"w", "6"}, {"h", "6"}, {"leg", "1.2"}, {"depth", "2"}});
        add("coil", "Primary", {{"w", "1.35"}, {"depth", "2.15"}, {"thick", "0.7"}, {"length", "3.2"}, {"x", "-2.4"}, {"winding", "1"}, {"turns", "200"}, {"feed", "17"}});
        last = add("coil", "Secondary", {{"w", "1.35"}, {"depth", "2.15"}, {"thick", "0.7"}, {"length", "3.2"}, {"x", "2.4"}, {"winding", "2"}, {"turns", "100"}, {"ohms", "8"}});
        o.frequency = "60";
    } else if (what == "inductor") {
        add("core", "Core", {{"shape", "e"}, {"of", "ferrite"}, {"w", "6"}, {"h", "5"}, {"leg", "1.6"}, {"depth", "1.6"}, {"gap", "0.1"}});
        last = add("coil", "Coil", {{"w", "1.8"}, {"depth", "1.8"}, {"thick", "0.8"}, {"length", "3"}, {"turns", "60"}});
        graph.expressions[last].current = "2";
    } else if (what == "mains") {
        add("core", "Core", {{"shape", "e"}, {"of", "sheets"}, {"w", "9.6"}, {"h", "8"}, {"leg", "3.2"}, {"depth", "3.2"}});
        add("coil", "Primary", {{"w", "3.5"}, {"depth", "3.5"}, {"length", "4.4"}, {"winding", "1"}, {"turns", "360"}, {"feed", "170"}, {"wire", "AWG 21"}});
        last = add("coil", "Secondary", {{"over", "0.05"}, {"length", "4.4"}, {"winding", "2"}, {"turns", "76"}, {"ohms", "8"}, {"wire", "AWG 15"}});
        o.frequency = "60";
    } else if (what == "choke") {
        add("core", "Core", {{"shape", "e"}, {"of", "ferrite"}, {"w", "4.215"}, {"h", "4.2"}, {"leg", "1.195"}, {"depth", "1.495"}, {"gap", "0.1"}});
        last = add("coil", "Coil", {{"w", "1.4"}, {"depth", "1.7"}, {"length", "2.6"}, {"turns", "30"}, {"wire", "AWG 17"}});
        graph.expressions[last].current = "5";
    } else if (what == "solenoid") {
        add("cylinder", "Plunger", {{"of", "steel"}, {"radius", "0.6"}, {"length", "3"}, {"y", "1.6"}});
        last = add("coil", "Solenoid", {{"around", "round"}, {"hole", "0.75"}, {"thick", "0.7"}, {"length", "3"}, {"turns", "300"}});
        graph.expressions[last].current = "3";
    } else if (what == "toroid") {
        add("cylinder", "Ring", {{"of", "ferrite"}, {"axis", "z"}, {"hole", "2"}, {"radius", "3"}, {"length", "1"}});
        last = add("coil", "Winding", {{"around", "ring"}, {"axis", "z"}, {"hole", "2"}, {"radius", "3"}, {"length", "1"}, {"thick", "0.3"}, {"turns", "40"}});
        graph.expressions[last].current = "1";
    }
    else if (what == "sink") last = add("sink", "", {});
    else if (what == "room") last = add("room", "", {});
    else if (what == "fan") last = add("cylinder", "Fan", {{"of", "plastic"}, {"axis", "x"}, {"radius", "3.5"}, {"hole", "1.2"}, {"length", "1"}, {"speed", "2"}});
    else if (what == "cooler") {
        add("sink", "Heat sink", {{"w", "8"}, {"h", "4"}, {"depth", "8"}, {"leg", "0.5"}, {"fins", "14"}, {"thick", "0.1"}, {"axis", "x"}});
        add("block", "Chip", {{"of", "silicon"}, {"w", "3"}, {"h", "0.2"}, {"depth", "3"}, {"y", "-2.1"}, {"watts", "65"}});
        last = add("cylinder", "Fan", {{"of", "plastic"}, {"axis", "x"}, {"radius", "3.8"}, {"hole", "1.2"}, {"length", "1.5"}, {"x", "-5.5"}, {"y", "0.5"}, {"speed", "2"}});
    } else if (what == "house") {
        o.unit = 0;
        add("room", "House", {{"w", "9"}, {"h", "2.8"}, {"depth", "7"}, {"thick", "0.15"}});
        add("block", "Inner wall", {{"of", "brick"}, {"w", "0.1"}, {"h", "2.5"}, {"depth", "6.7"}, {"x", "0.5"}});
        add("block", "Door", {{"of", "air"}, {"w", "0.3"}, {"h", "2"}, {"depth", "0.9"}, {"x", "0.5"}, {"y", "-0.25"}, {"z", "1.5"}});
        add("block", "Window", {{"of", "air"}, {"w", "0.4"}, {"h", "1.2"}, {"depth", "1.5"}, {"x", "-4.4"}, {"y", "0.2"}, {"z", "-1"}});
        last = add("block", "Other window", {{"of", "air"}, {"w", "0.4"}, {"h", "1.2"}, {"depth", "1.5"}, {"x", "4.4"}, {"y", "0.2"}, {"z", "-1"}});
        o.arrives = "2";
    } else if (what == "dart") {
        add("cylinder", "Point", {{"of", "steel"}, {"axis", "x"}, {"radius", "0.12"}, {"length", "3"}, {"x", "-6.5"}});
        add("cylinder", "Barrel", {{"of", "tungsten"}, {"axis", "x"}, {"radius", "0.33"}, {"length", "5"}, {"x", "-2.5"}});
        add("cylinder", "Shaft", {{"of", "plastic"}, {"axis", "x"}, {"radius", "0.25"}, {"length", "4"}, {"x", "2"}});
        add("block", "Flights", {{"of", "plastic"}, {"w", "4"}, {"h", "4"}, {"depth", "0.05"}, {"x", "6"}});
        last = add("block", "Other flights", {{"of", "plastic"}, {"w", "4"}, {"h", "0.05"}, {"depth", "4"}, {"x", "6"}});
        o.arrives = "17"; o.direction = "8";
    }
    const bool airy = what == "fan" || what == "cooler" || what == "house" || what == "dart";
    if (airy && first) { o.study = FemProblem::Air; o.space = graph.is3D = true; o.look.slice = true; o.stage = MaterialOptions::Build; o.evolves = o.round = false; fitMaterials_ = true; }
    else if (first) { o.stage = MaterialOptions::Build; o.study = FemProblem::Magnetic; o.evolves = false; o.round = false; fitMaterials_ = true; }
    activeId_ = graph.expressions[last].id;
    focused_ = 0;
    changed_ = true;
}

// Its shape and its sizes. What it is made of and its current are in materialRow
void UI::partRow(Expression& e, float width) {
    const float gap = 6 * scale_, left = ImGui::GetCursorPosX() + gap, right = left + width - gap;
    ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, {8 * scale_, 4 * scale_});
    bool fresh = true;
    const auto place = [&](float all) {
        if (fresh) { ImGui::SetCursorPosX(left); fresh = false; return; }
        ImGui::SameLine(0, 1.6f * gap);
        if (ImGui::GetCursorPosX() + all > right) { ImGui::NewLine(); ImGui::SetCursorPosX(left); }
    };
    const auto pick = [&](const char* name, std::vector<std::pair<const char*, const char*>> all, int now, const char* help) {
        const float wide = ImGui::CalcTextSize(all[now].second).x + 16 * scale_;
        place(wide);
        if (ImGui::Button((std::string(all[now].second) + "##" + name).c_str())) ImGui::OpenPopup(name);
        tooltip(help);
        if (ImGui::BeginPopup(name)) {
            for (int i = 0; i < (int)all.size(); i++) if (ImGui::MenuItem(all[i].second, nullptr, i == now)) { e.start[name] = all[i].first; changed_ = true; }
            ImGui::EndPopup();
        }
    };
    // The kinds are also read here, because a part that cannot be built does not have "part"
    BuildPart p;
    const auto word = [&](const char* name) { const auto it = e.start.find(name); return it == e.start.end() ? std::string() : it->second; };
    p.kind = word("part") == "core" ? BuildPart::Core : word("part") == "cylinder" ? BuildPart::Cylinder : word("part") == "coil" ? BuildPart::Coil : word("part") == "sink" ? BuildPart::Sink : word("part") == "room" ? BuildPart::Room : BuildPart::Block;
    p.shape = word("shape") == "e" ? BuildPart::E : word("shape") == "u" ? BuildPart::U : word("shape") == "pot" ? BuildPart::Pot : BuildPart::Window;
    p.around = word("around") == "round" ? BuildPart::Round : word("around") == "ring" ? BuildPart::Ring : BuildPart::Square;
    p.axis = word("axis") == "x" ? 0 : word("axis") == "z" ? 2 : 1;
    if (p.kind == BuildPart::Core) pick("shape", {{"window", "One window"}, {"e", "Two windows (E)"}, {"u", "Open (U)"}, {"pot", "Pot"}}, p.shape, "Shape of the core. The pot is round, around the axis y");
    if (p.kind == BuildPart::Coil) pick("around", {{"square", "Square"}, {"round", "Round"}, {"ring", "On a ring"}}, p.around, "What the wire goes around");
    p.axis = word("axis") == "x" ? 0 : word("axis") == "z" ? 2 : 1;
    if (p.kind == BuildPart::Sink) pick("axis", {{"x", "Fins along x"}, {"z", "Fins along z"}}, p.axis == 0 ? 0 : 1, "The air has to go along them");
    if (p.kind == BuildPart::Coil || p.kind == BuildPart::Cylinder) pick("axis", {{"x", "Axis x"}, {"y", "Axis y"}, {"z", "Axis z"}}, p.axis, "Direction of its axis");
    if (p.kind == BuildPart::Coil) {
        place(80 * scale_);
        if (ImGui::Button("Fit to core")) { const std::string message = graph.fitCoil(e); fitNote_ = {e.id, message}; changed_ = true; }
        tooltip("Its place and its sizes, to go around the first free leg of a core, or around a ring or a cylinder");
    }
    if (p.kind == BuildPart::Core && p.shape != BuildPart::U) {
        place(60 * scale_);
        if (ImGui::Button("Size...")) ImGui::OpenPopup("sizes");
        tooltip("The sizes of some cores that can be bought");
        if (ImGui::BeginPopup("sizes")) {
            const double unit = graph.mat.unit == 0 ? 1000 : graph.mat.unit == 1 ? 10 : 1;      // mm
            const auto size = [&](const std::string& name, const char* of, double w, double h, double leg, double depth) {
                if (!ImGui::MenuItem(name.c_str())) return;
                e.start["shape"] = "e"; e.start["of"] = of;
                e.start["w"] = written(w / unit); e.start["h"] = written(h / unit); e.start["leg"] = written(leg / unit); e.start["depth"] = written(depth / unit);
                changed_ = true;
            };
            ImGui::TextDisabled("Two halves of ferrite");
            size("E 25/13/7", "ferrite", 25.05, 25.1, 7.25, 7.25); size("E 42/21/15", "ferrite", 42.15, 42, 11.95, 14.95); size("E 65/32/27", "ferrite", 65.15, 65, 19.65, 27);
            ImGui::TextDisabled("Sheets, as deep as their leg");
            for (const int w : {48, 60, 66, 75, 84, 96, 120}) size("EI " + std::to_string(w), "sheets", w, 2.5 * w / 3, w / 3.0, w / 3.0);
            ImGui::EndPopup();
        }
    }
    const bool gauge = p.kind == BuildPart::Coil && !blank(word("wire")), over = gauge && p.around != BuildPart::Ring && !blank(word("over"));
    bool places = false;
    for (const Dimension& d : dimensionsOf(p)) {
        const bool position = !d.name[1];
        // What the gauge and the coil of below decide
        if (gauge && !std::strcmp(d.name, "thick")) continue;
        if (over && (!std::strcmp(d.name, "w") || !std::strcmp(d.name, "hole") || (!std::strcmp(d.name, "depth")))) continue;
        if (position && !places && p.kind == BuildPart::Coil) {
            const auto field = [&](const char* name, const char* label, const char* hint, float box, const char* help) {
                place(ImGui::CalcTextSize(label).x + (box + 6) * scale_);
                ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("%s", label); ImGui::SameLine(0, 0.6f * gap);
                textBox(e.id, name, e.start[name], hint, box * scale_, help);
            };
            ImGui::SetCursorPosX(left); fresh = true;
            field("wire", "Gauge", "none", 62, "The wire, as AWG 24, or the diameter of its metal in mm. For a sheet of metal as tall as the coil, foil and its thickness in mm: foil 0.2. Then the thickness of the coil is calculated from its layers, with their enamel, and its resistance has the space between the turns, and what they lose when the current alternates");
            if (gauge && !(e.part && e.part->wire.wide > 0)) field("strands", "strands", "1", 36, "Litz wire: thin insulated strands that are twisted together, each one with this gauge");
            if (gauge && p.around != BuildPart::Ring) field("over", "over the last coil by", "no", 36, "To put it around the coil before it in the list: thickness of the insulation between them. Its hole is then calculated");
            if (gauge && e.part && e.part->layers.count) {
                const Layers& l = e.part->layers;
                char t[200]; std::snprintf(t, sizeof t, "%d layer%s of %d turns, %s thick, %.0f %% metal", l.count, l.count == 1 ? "" : "s", l.count == 1 ? (int)std::lround(e.part->turns) : l.each, withUnit(l.thick, "m", 3).c_str(), 100 * e.part->fill(graph.mat.unit == 0 ? 1 : graph.mat.unit == 1 ? 0.01 : 0.001));
                ImGui::SetCursorPosX(left); ImGui::TextDisabled("%s", t);
                tooltip("How the wire is placed. A part of the space is always enamel and air");
            }
        }
        if (position && !places) { places = true; ImGui::SetCursorPosX(left); fresh = true; }
        else if (!position && d.name == dimensionsOf(p)[0].name) fresh = true;
        const float box = 42 * scale_;
        place(ImGui::CalcTextSize(d.label).x + box + gap);
        ImGui::AlignTextToFramePadding();
        if (position && d.name[0] == 'x') { ImGui::TextDisabled("Center"); ImGui::SameLine(0, gap); }
        ImGui::TextDisabled("%s", d.label);
        ImGui::SameLine(0, 0.6f * gap);
        std::string& text = e.start[d.name];
        textBox(e.id, d.name, text, d.usual, box, d.help, !blank(text) && !isNumber(text) && e.part == nullptr);
    }
    if (fitNote_.first == e.id && !fitNote_.second.empty()) { ImGui::SetCursorPosX(left); ImGui::PushTextWrapPos(right); ImGui::TextDisabled("%s", fitNote_.second.c_str()); ImGui::PopTextWrapPos(); }
    ImGui::PopStyleVar();
}

// ------------------------------------------------------------------ The drawing in 2D

void UI::fitParts() {
    glm::dvec3 low(1e300), high(-1e300);
    for (const Expression& e : graph.expressions) if (e.part && e.visible) { glm::dvec3 a, b; e.part->bounds(a, b); low = glm::min(low, a); high = glm::max(high, b); }
    if (!(low.x < high.x)) return;
    fitMaterials_ = false;
    if (graph.is3D) {
        const glm::dvec3 far = glm::max(glm::abs(low), glm::abs(high)) + (graph.mat.study == FemProblem::Wave ? 0.27 * 299792458.0 / graph.mat.hertz / (graph.mat.unit == 0 ? 1 : graph.mat.unit == 1 ? 0.01 : 0.001) : 0.0);
        view3D.range = niceStep(1.2 * std::max({far.x, far.y, far.z}) / 10) * 10;
        for (const double k : {1.0, 1.2, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0}) if (const double v = k * std::pow(10, std::floor(std::log10(1.2 * std::max({far.x, far.y, far.z})))); v >= 1.2 * std::max({far.x, far.y, far.z}) * 0.999) { view3D.range = v; break; }
        return;
    }
    const glm::dvec2 size = glm::dvec2(high - low) * 1.35;
    view2D.center = glm::dvec2(low + high) / 2.0;
    view2D.unitsPerPixel = glm::dvec2(std::max(size.x / std::max(area_.width, 200), size.y / std::max(area_.height - 40, 200)));
}

// The sections of the parts. In the step of building they are solid, and later only what helps to recognize them is over the colors
void UI::drawBuild() {
    const Theme& t = theme_;
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    const int stage = graph.mat.stage;
    list->PushClipRect({(float)area_.x, (float)area_.y}, {(float)(area_.x + area_.width), bottomEdge()});
    const auto pixel = [&](const glm::dvec2& p) { const glm::dvec2 q = glm::clamp(view2D.toPixel(p, area_), -1e5, 1e5); return ImVec2((float)q.x, (float)q.y); };
    if (stage != MaterialOptions::Field) if (const auto p = materialNow_; p && p->solution && p->error.empty()) {
        // Each triangle with the color of its material
        const Mesh& m = *p->solution->mesh;
        const ImDrawListFlags flags = list->Flags;
        list->Flags &= ~ImDrawListFlags_AntiAliasedFill;
        std::vector<ImU32> inks;
        for (const MaterialPiece& q : p->request.pieces) inks.push_back(color(materialColor(q.material), q.material == "air" ? 0.0f : stage == MaterialOptions::Elements ? 0.55f : 1.0f));
        for (const auto& r : m.triangles) if (r.region >= 0 && (inks[r.region] >> 24)) list->AddTriangleFilled(pixel(m.points[r.v[0]]), pixel(m.points[r.v[1]]), pixel(m.points[r.v[2]]), inks[r.region]);
        list->Flags = flags;
        for (const Mesh::Border& b : m.borders) list->AddLine(pixel(m.points[b.side.a]), pixel(m.points[b.side.b]), color(t.text, 0.7f), 1.5f * scale_);
    }
    const bool solid = stage == MaterialOptions::Build;
    const double unit = view2D.unitsPerPixel.x;
    for (const bool core : {true, false}) for (const Expression& e : graph.expressions) {
        if (!e.part || !e.visible || (e.part->kind == BuildPart::Core) != core) continue;
        const NamedMaterial& m = findMaterial(e.part->material);
        const glm::vec3 body = materialColor(e.part->material);
        const ImU32 edge = color(glm::mix(body, t.dark ? glm::vec3(1) : glm::vec3(0), 0.45f)), empty = color(t.background());
        const bool chosen = activeId_ == e.id;
        for (const Section& s : e.sections) {
            const ImVec2 a = pixel(s.center + glm::dvec2(-s.half.x, s.half.y)), b = pixel(s.center + glm::dvec2(s.half.x, -s.half.y)), c = pixel(s.center);
            const float r0 = (float)(s.inner / unit), r1 = (float)(s.outer / unit), slot = (float)(s.slot / unit);
            if (solid) {
                const ImU32 fill = s.role == Section::Air ? empty : color(body);
                if (!s.ring) { list->AddRectFilled(a, b, fill); if (!(s.role == Section::Air)) list->AddRect(a, b, edge, 0, 0, 1.5f * scale_); else list->AddRect(a, b, edge, 0, 0, 1.2f * scale_); }
                else if (s.slot > 0) list->AddRectFilled({c.x + r0 - 1, c.y - slot / 2}, {c.x + r1 + 2, c.y + slot / 2}, empty);
                else {
                    if (r0 > 0.5f) { list->PathArcTo(c, (r0 + r1) / 2, 0, (float)(2 * PI), 90); list->PathStroke(fill, 0, r1 - r0); list->AddCircle(c, r0, edge, 90, 1.5f * scale_); }
                    else list->AddCircleFilled(c, r1, fill, 90);
                    list->AddCircle(c, r1, edge, 90, 1.5f * scale_);
                }
                if (s.role == Section::Body && !s.ring && m.sheets && s.half.x / unit < 4000) {       // the sheets
                    list->PushClipRect(a, b, true);
                    for (float x = a.x + 7 * scale_; x < b.x; x += 7 * scale_) list->AddLine({x, a.y}, {x, b.y}, color(glm::vec3(0), 0.10f), scale_);
                    list->PopClipRect();
                }
            }
            if (s.role == Section::Forward || s.role == Section::Back) {
                // Its turns: a dot when the current comes, and a cross when it goes away. Negative currents change them
                const double amount = e.piece ? [&] { const auto w = e.piece->amounts.find("current"); return w == e.piece->amounts.end() ? 1.0 : w->second; }() : 1.0;
                const bool round = graph.mat.round && !graph.is3D, comes = (s.role == Section::Forward) == (amount >= 0) != round;
                const ImU32 ink = solid ? color(glm::vec3(0.16f, 0.08f, 0.03f), 0.9f) : color(glm::vec3(1), 0.75f), back = solid ? color(glm::mix(body, glm::vec3(1), 0.35f)) : color(glm::vec3(0), 0.35f);
                const auto wire = [&](ImVec2 p, float r) {
                    list->AddCircleFilled(p, r, back); list->AddCircle(p, r, ink, 0, std::max(1.0f, 0.12f * r));
                    if (comes) list->AddCircleFilled(p, 0.28f * r, ink);
                    else { const float k = 0.5f * r; list->AddLine({p.x - k, p.y - k}, {p.x + k, p.y + k}, ink, std::max(1.0f, 0.14f * r)); list->AddLine({p.x - k, p.y + k}, {p.x + k, p.y - k}, ink, std::max(1.0f, 0.14f * r)); }
                };
                const int turns = std::clamp((int)std::lround(e.part->turns), 1, 400);
                if (s.ring) {
                    const float middle = (r0 + r1) / 2, r = std::min((r1 - r0) * 0.42f, 9 * scale_);
                    const int n = std::min(turns, std::max(1, (int)(2 * PI * middle / (2.6f * r))));
                    if (r > 1.5f) for (int k = 0; k < n; k++) { const double w = 2 * PI * k / n; wire({c.x + middle * (float)std::cos(w), c.y - middle * (float)std::sin(w)}, r); }
                } else if (b.x - a.x > 5 && b.y - a.y > 5) {
                    float cell = std::max(std::sqrt((b.x - a.x) * (b.y - a.y) / turns), 15 * scale_);
                    cell = std::min({cell, b.x - a.x, b.y - a.y});
                    int nx = std::max(1, (int)((b.x - a.x) / cell)), ny = std::max(1, (int)((b.y - a.y) / cell));
                    if (const Layers& l = e.part->layers; l.count) {        // the real ones, when there is space for them
                        const bool up = e.part->axis == 1;
                        const int each = std::min(l.each, turns);
                        if ((up ? b.x - a.x : b.y - a.y) / l.count > 5 * scale_ && (up ? b.y - a.y : b.x - a.x) / each > 5 * scale_) { nx = up ? l.count : each; ny = up ? each : l.count; cell = std::min((b.x - a.x) / nx, (b.y - a.y) / ny); }
                    }
                    if (nx * ny < 3000) for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
                        const ImVec2 p = {a.x + (b.x - a.x) * (i + 0.5f) / nx, a.y + (b.y - a.y) * (j + 0.5f) / ny};
                        if (p.x > area_.x - cell && p.x < area_.x + area_.width + cell && p.y > area_.y - cell && p.y < bottomEdge() + cell) wire(p, 0.4f * cell);
                    }
                }
            }
            if (s.role == Section::Body && m.material.remanence != glm::dvec2(0) && e.piece) {          // north and south
                const auto it = e.piece->amounts.find("angle");
                const double w = (it != e.piece->amounts.end() && std::isfinite(it->second) ? it->second : std::isfinite(m.angle) ? m.angle : 90) * PI / 180;
                const glm::dvec2 d(std::cos(w), std::sin(w)), half = s.ring ? glm::dvec2(s.outer) : s.half;
                const double reach = 0.68 * std::min(half.x / std::max(std::fabs(d.x), 1e-9), half.y / std::max(std::fabs(d.y), 1e-9));
                const ImVec2 n = pixel(s.center + d * reach), q = pixel(s.center - d * reach);
                const ImU32 red = color(glm::vec3(0.80f, 0.16f, 0.16f)), blue = color(glm::vec3(0.13f, 0.32f, 0.72f));
                const auto pole = [&](ImVec2 p, const char* name, ImU32 ink) { const ImVec2 z = ImGui::CalcTextSize(name); list->AddCircleFilled(p, 9 * scale_, ink); list->AddText({p.x - z.x / 2, p.y - z.y / 2}, IM_COL32_WHITE, name); };
                if (std::hypot(n.x - q.x, n.y - q.y) > 22 * scale_) { list->AddLine(q, n, color(t.text, 0.6f), 1.5f * scale_); pole(q, "S", blue); pole(n, "N", red); }
            }
            if (chosen && solid && s.role != Section::Air) {
                const ImU32 ink = color(t.palette[settings.accent]);
                if (s.ring) { list->AddCircle(c, r1 + 2 * scale_, ink, 90, 2 * scale_); } else list->AddRect({a.x - 2 * scale_, a.y - 2 * scale_}, {b.x + 2 * scale_, b.y + 2 * scale_}, ink, 0, 0, 2 * scale_);
            }
        }
        if (solid && !e.sections.empty()) {                                                    // its name, over its upper side
            const Section& s = e.sections[0];
            const std::string name = nameOf(e);
            const ImVec2 size = ImGui::CalcTextSize(name.c_str()), top = pixel(s.center + glm::dvec2(0, s.ring ? s.outer : s.half.y));
            const bool within = core || s.ring;
            const ImVec2 p = {top.x - size.x / 2, within ? top.y + 6 * scale_ : top.y - size.y - 6 * scale_};
            list->AddRectFilled({p.x - 4 * scale_, p.y - 2 * scale_}, {p.x + size.x + 4 * scale_, p.y + size.y + 2 * scale_}, color(t.panel, 0.85f), 4 * scale_);
            list->AddText(p, color(t.text), name.c_str());
        }
    }
    if (solid) for (const Handle& h : handlesNow_) {
        const ImVec2 p = pixel(h.place);
        list->AddCircleFilled(p, 6 * scale_, color(t.background()));
        if (h.moves) list->AddCircleFilled(p, 4.6f * scale_, color(t.palette[settings.accent])); else list->AddCircle(p, 4.4f * scale_, color(t.palette[settings.accent]), 0, 1.5f * scale_);
    }
    list->PopClipRect();
}

// The points of the drawing that change a size. The ones of a part are only there while it is chosen
std::vector<UI::Handle> UI::handlesOf(const Expression& e) {
    std::vector<Handle> all;
    const auto put = [&](glm::dvec2 place, std::vector<const char*> names, std::function<void(Expression&, glm::dvec2)> apply) {
        Handle h{e.id, place, std::move(apply), true};
        for (const char* n : names) h.moves = h.moves && writable(e, n);
        all.push_back(std::move(h));
    };
    if (e.isCut() && e.cut && e.visible) {
        put(glm::dvec2(e.cut->from), {"ax", "ay"}, [this](Expression& x, glm::dvec2 p) { write(x, "ax", p.x); write(x, "ay", p.y); });
        put(glm::dvec2(e.cut->to), {"bx", "by"}, [this](Expression& x, glm::dvec2 p) { write(x, "bx", p.x); write(x, "by", p.y); });
        return all;
    }
    if (!e.part || !e.visible || e.sections.empty()) return all;
    const BuildPart b = *e.part;
    const glm::dvec2 c(b.at);
    // distance from the center, and what it means
    const auto size = [&](int axis, double now, const char* name, std::function<double(double)> meaning) {
        glm::dvec2 at = c;
        at[axis] += now;
        put(at, {name}, [this, axis, c, name, meaning](Expression& x, glm::dvec2 p) { const double v = meaning(std::fabs(p[axis] - c[axis])); if (v > 0) write(x, name, v); });
    };
    const auto twice = [](double v) { return 2 * v; };
    const auto same = [](double v) { return v; };
    if (b.kind == BuildPart::Core || b.kind == BuildPart::Block || b.kind == BuildPart::Sink || b.kind == BuildPart::Room) {
        size(0, b.width / 2, "w", twice); size(1, b.height / 2, "h", twice);
        if (b.kind == BuildPart::Core) {
            const bool two = b.shape == BuildPart::E || b.shape == BuildPart::Pot;
            const double low = c.y - b.height * 0.25;
            const double at = two ? c.x + b.leg / 2 : c.x - b.width / 2 + b.leg;
            put({at, low}, {"leg"}, [this, two, c, b](Expression& x, glm::dvec2 p) { const double v = two ? 2 * (p.x - c.x) : p.x - c.x + b.width / 2; if (v > 0 && 2 * v < (two ? 2 : 1) * b.width) write(x, "leg", v); });
            if (b.gap > 0) put({two ? c.x : c.x + (b.width - b.leg) / 2, c.y + b.gap / 2}, {"gap"}, [this, c](Expression& x, glm::dvec2 p) { write(x, "gap", 2 * std::max(p.y - c.y, 0.0)); });
        }
    } else if (b.kind == BuildPart::Cylinder) {
        if (b.axis == 2) { size(0, b.radius, "radius", same); if (b.hole > 0) size(1, b.hole, "hole", same); }
        else { size(1 - b.axis, b.radius, "radius", same); size(b.axis, b.length / 2, "length", twice); if (b.hole > 0) { glm::dvec2 at = c; at[1 - b.axis] -= b.hole; put(at, {"hole"}, [this, c, b](Expression& x, glm::dvec2 p) { write(x, "hole", std::fabs(p[1 - b.axis] - c[1 - b.axis])); }); } }
    } else if (b.around == BuildPart::Ring) { size(0, b.radius, "radius", same); size(1, b.hole, "hole", same); }
    else if (b.axis != 2) {
        const int across = 1 - b.axis;
        const bool round = b.around == BuildPart::Round;
        const double inner = round ? b.hole : b.width / 2;
        glm::dvec2 corner = c;
        corner[across] += inner + b.thick / 2; corner[b.axis] += b.length / 2;
        put(corner, {"length"}, [this, c, b](Expression& x, glm::dvec2 p) { write(x, "length", 2 * std::fabs(p[b.axis] - c[b.axis])); });
        size(across, inner + b.thick, "thick", [inner](double v) { return v - inner; });
        glm::dvec2 in = c;
        in[across] += inner;
        put(in, {round ? "hole" : "w"}, [this, c, across, round](Expression& x, glm::dvec2 p) { const double v = std::fabs(p[across] - c[across]); if (v > 0) write(x, round ? "hole" : "w", round ? v : 2 * v); });
    }
    return all;
}

// Moves the ends of the cuts and the parts with the mouse. True when it uses the mouse
bool UI::moveParts() {
    handlesNow_.clear();
    const bool building = graph.materials && !graph.mat.space && graph.mat.stage == MaterialOptions::Build;
    if (graph.is3D || !(graph.materials || graph.magnetic) || drawingCut_) { grabbedHandle_ = -1; movingPart_ = 0; return drawingCut_ != 0; }
    for (const Expression& e : graph.expressions) if (e.isCut() || (building && e.part && e.id == activeId_)) for (Handle& h : handlesOf(e)) handlesNow_.push_back(std::move(h));
    const ImGuiIO& io = ImGui::GetIO();
    const bool inside = !io.WantCaptureMouse && io.MousePos.x >= area_.x, down = ImGui::IsMouseDown(ImGuiMouseButton_Left);
    const glm::dvec2 mouse(io.MousePos.x, io.MousePos.y);
    const double step = niceStep(view2D.unitsPerPixel.x * 5 * scale_);
    const auto snapped = [&](glm::dvec2 p) { return glm::round(p / step) * step; };
    const auto expression = [&](int id) -> Expression* { for (Expression& e : graph.expressions) if (e.id == id) return &e; return nullptr; };
    if (!down) { grabbedHandle_ = -1; movingPart_ = 0; }
    if (grabbedHandle_ >= 0) {
        if (grabbedHandle_ < (int)handlesNow_.size()) if (Expression* e = expression(handlesNow_[grabbedHandle_].id)) {
            const Handle h = handlesNow_[grabbedHandle_];
            if ((io.MouseDelta.x != 0 || io.MouseDelta.y != 0) && h.moves) h.apply(*e, snapped(view2D.toGraph(mouse, area_)));
        }
        return true;
    }
    if (movingPart_) {
        const glm::dvec2 to = snapped(partStart_ + view2D.toGraph(mouse, area_) - grabbedAt_), by = to - partStart_ - partMoved_;
        if (by != glm::dvec2(0)) {
            partMoved_ += by;
            for (const int id : movingWith_) if (Expression* e = expression(id); e && e->part) {
                if (writable(*e, "x")) write(*e, "x", e->part->at.x + by.x);
                if (writable(*e, "y")) write(*e, "y", e->part->at.y + by.y);
            }
        }
        return true;
    }
    if (!inside) return false;
    // The nearest handle, and if not the part that is over the others
    int best = -1;
    double distance = 11 * scale_;
    for (int i = 0; i < (int)handlesNow_.size(); i++) if (const double d = glm::distance(view2D.toPixel(handlesNow_[i].place, area_), mouse); d < distance) { distance = d; best = i; }
    if (best >= 0) {
        ImGui::SetMouseCursor(handlesNow_[best].moves ? ImGuiMouseCursor_ResizeAll : ImGuiMouseCursor_NotAllowed);
        if (ImGui::IsMouseClicked(ImGuiMouseButton_Left)) { grabbedHandle_ = best; return true; }
        return false;
    }
    if (!building) return false;
    const glm::dvec2 p = view2D.toGraph(mouse, area_);
    const Expression* over = nullptr;
    for (const bool core : {true, false}) for (const Expression& e : graph.expressions) if (e.part && e.visible && (e.part->kind == BuildPart::Core) == core) {
        bool in = false;
        for (const Section& s : e.sections) {
            const glm::dvec2 q = p - s.center;
            const bool here = s.ring ? s.slot > 0 ? q.x > 0 && std::fabs(q.y) < s.slot / 2 && glm::length(q) < s.outer : glm::length(q) >= s.inner && glm::length(q) <= s.outer : std::fabs(q.x) <= s.half.x && std::fabs(q.y) <= s.half.y;
            if (here) in = s.role != Section::Air;
        }
        if (in) over = &e;
    }
    if (over) ImGui::SetMouseCursor(ImGuiMouseCursor_Hand);
    if (over && ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
        activeId_ = movingPart_ = over->id;
        focused_ = 0;
        partStart_ = glm::dvec2(over->part->at); partMoved_ = {0, 0}; grabbedAt_ = p;
        movingWith_ = {over->id};
        glm::dvec3 low, high;
        over->part->bounds(low, high);
        if (over->part->kind != BuildPart::Coil) for (const Expression& e : graph.expressions)          // the coils that are on it go with it
            if (e.part && e.part->kind == BuildPart::Coil && glm::all(glm::greaterThanEqual(e.part->at, low)) && glm::all(glm::lessThanEqual(e.part->at, high))) movingWith_.push_back(e.id);
        return true;
    }
    return false;
}

// ------------------------------------------------------------------ In 3D

std::string SolidLook::key() const { char t[140]; std::snprintf(t, sizeof t, "%ld %.17g %.17g %d%d%d %.4f %d ", serial, range, options.offset, options.slice, options.lines, options.arrows, turn, (int)quantity); return t + options.text(); }
static void lookAtSolid(const SolidLook& r, const std::function<void(SolidShown)>& send) { send({pictureOf(r.solution, r.options, r.range, r.turn, r.quantity)}); }
SolidLooks makeSolidLooks() { return SolidLooks(lookAtSolid); }

// The bricks of the calculation, with the color of their material
static void bricks(Model& model, const SolidSolution& s) {
    const int nx = s.size[0] - 1, ny = s.size[1] - 1, nz = s.size[2] - 1;
    const auto part = [&](int i, int j, int k) { return i < 0 || j < 0 || k < 0 || i >= nx || j >= ny || k >= nz ? -1 : (int)s.part[((size_t)k * ny + j) * nx + i]; };
    for (int k = 0; k < nz; k++) for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
        const int own = part(i, j, k);
        if (own < 0) continue;
        const glm::vec3 ink = materialColor(s.request.parts[own].material);
        for (int d = 0; d < 3; d++) for (const int side : {0, 1}) {
            int q[] = {i, j, k};
            q[d] += side ? 1 : -1;
            if (part(q[0], q[1], q[2]) == own) continue;
            const int c[] = {i, j, k}, u = (d + 1) % 3, v = (d + 2) % 3;
            glm::vec3 corner[4], normal(0);
            normal[d] = side ? 1.0f : -1.0f;
            for (int m = 0; m < 4; m++) {
                corner[m][d] = (float)s.lines[d][c[d] + side];
                corner[m][u] = (float)s.lines[u][c[u] + (m == 1 || m == 2)];
                corner[m][v] = (float)s.lines[v][c[v] + (m >= 2)];
            }
            const unsigned int first = (unsigned int)model.vertices.size();
            for (const glm::vec3& p : corner) { model.vertices.push_back({p, normal, ink}); model.owner.push_back(own); }
            for (const unsigned int m : {0u, 1u, 2u, 0u, 2u, 3u}) model.indices.push_back(first + m);
            for (int m = 0; m < 4; m++) { model.edges.push_back(corner[m]); model.edges.push_back(corner[(m + 1) % 4]); }
        }
    }
}

SolidSolution::Quantity UI::solidQuantity() const {
    const auto now = solidNow_;
    if (!now || !now->solution || now->solution->wave) return SolidSolution::Field;
    const SolidSolution& s = *now->solution;
    if (s.air) return graph.mat.show == 1 ? SolidSolution::Heat : graph.mat.show == 2 ? SolidSolution::Pressure : graph.mat.show == 3 && s.oldest > 0 ? SolidSolution::Age : SolidSolution::Field;
    return s.request.options.study == FemProblem::Heat ? SolidSolution::Heat : graph.mat.show == 1 && s.dense > 0 ? SolidSolution::Current : SolidSolution::Field;
}

void UI::askSolids() {
    const MaterialOptions& o = graph.mat;
    const MaterialRequest r = graph.pieces();
    if (r.parts.empty()) { solids_.clear(); solidNow_ = nullptr; looks_.clear(); model_ = nullptr; modelLook_.clear(); solidScale_ = {}; solidSerial_ = 0; return; }
    if (fitMaterials_) fitParts();
    const bool build = o.stage == MaterialOptions::Build || o.stage == MaterialOptions::Circuit, field = o.stage == MaterialOptions::Field;
    if (!build) solids_.ask(r);
    if (o.stage == MaterialOptions::Circuit) askDesign();
    static long count = 0;
    const bool fresh = solids_.receive();
    if (fresh) solidSerial_ = ++count;
    if (fresh || !solids_.now() || !solids_.now()->movie) solidNow_ = solids_.now();
    if (const auto all = solids_.now(); all && all->movie && !all->movie->frames.empty() && !build) {
        const SolidMovie& m = *all->movie;
        if (const std::string key = "3D" + r.key(); key != materialMovie_) { materialMovie_ = key; solidScale_ = {}; if (!simStill_) simTime_ = 0; }
        if (simPlaying_) {
            simTime_ += std::min((double)ImGui::GetIO().DeltaTime, 0.1) * m.seconds / 8;
            if (simTime_ > m.frames.back()->time) simTime_ = m.finished ? 0 : m.frames.back()->time;
        }
        simTime_ = std::clamp(simTime_, 0.0, m.seconds);
        if (const int k = m.nearest(simTime_); k != materialFrame_ || fresh) {
            materialFrame_ = k;
            auto moment = std::make_shared<SolidPicture>(*all);
            moment->solution = m.at(k);
            solidNow_ = moment;
            if (!fresh) solidSerial_ = ++count;
        }
    }
    const auto now = build ? nullptr : solidNow_;
    const bool ready = now && now->solution && now->error.empty();
    const SolidSolution::Quantity what = solidQuantity();
    if (ready) {
        solidScale_.linear = true;
        // The air has the colors of its film, so both can be compared
        solidScale_.colors = !now->solution->air ? -1 : what == SolidSolution::Heat ? (int)GasView::Heat : what == SolidSolution::Pressure ? (int)GasView::Pressure : what == SolidSolution::Field ? (int)GasView::Speed : -1;
        if (what == SolidSolution::Heat || what == SolidSolution::Pressure) {
            const SolidMovie* all = now->movie.get();            // the limits of all the time
            double low = all ? all->least(what) : now->solution->least(what), high = std::max(all ? all->most(what) : now->solution->most(what), low + (what == SolidSolution::Heat ? 0.1 : 1e-9));
            if (solidScale_.colors >= 0) {                       // black is the air that arrives
                const double middle = what == SolidSolution::Heat ? now->solution->problem.air : 0, most = o.top > middle ? o.top - middle : niceAbove(std::max(high - middle, middle - low));
                low = middle - most; high = middle + most;
            } else if (o.top > low) high = o.top;
            const double away = std::max(std::fabs(low - solidScale_.low), std::fabs(high - solidScale_.high));
            if (away > ((all && all->finished) || o.top > 0 ? 1e-9 : 0.03) * (high - low)) { solidScale_.low = low; solidScale_.high = high; }
        } else {
            const double high = o.top > 0 ? o.top : niceAbove(now->movie ? now->movie->most(what) : now->solution->most(what));
            solidScale_.low = 0;
            if (o.top > 0 || high > solidScale_.high || high < 0.55 * solidScale_.high) solidScale_.high = high;
        }
        const bool moves = o.moving && what != SolidSolution::Heat && (now->solution->wave || now->solution->alternating());
        if (moves) antennaPhase_ = simStill_ ? simTime_ * 2 * PI : std::fmod(antennaPhase_ + std::min((double)ImGui::GetIO().DeltaTime, 0.1) * PI, 2 * PI);
        if (field) { looks_.ask({now->solution, o.look, view3D.range, solidSerial_, moves ? antennaPhase_ : NAN, what}); looks_.receive(); }
    }
    // The parts
    char look[200];
    std::snprintf(look, sizeof look, "%d %d %d %d %d %.17g %ld %.17g %.17g ", (int)what, o.stage, o.painted, o.open, o.look.plane, o.look.offset, ready ? solidSerial_ : 0L, solidScale_.low, solidScale_.high);
    std::string key = look + r.key();
    if (model_ && key == modelLook_) return;
    modelLook_ = std::move(key);
    const auto model = std::make_shared<Model>();
    if (o.stage == MaterialOptions::Elements && ready) bricks(*model, *now->solution);
    else {
        double extent = 0;
        for (const BuildPart& p : r.parts) { glm::dvec3 a, b; p.bounds(a, b); extent = std::max({extent, b.x - a.x, b.y - a.y, b.z - a.z}); }
        const double size = extent / 40;
        for (size_t i = 0; i < r.parts.size(); i++) {
            const NamedMaterial& m = findMaterial(r.parts[i].material);
            glm::dvec3 north(0);
            if (m.material.remanence != glm::dvec2(0)) {
                const auto it = r.pieces[i].amounts.find("angle");
                const double w = (it != r.pieces[i].amounts.end() && std::isfinite(it->second) ? it->second : std::isfinite(m.angle) ? m.angle : 90) * PI / 180;
                north = {std::cos(w), std::sin(w), 0};
            }
            const size_t before = model->indices.size();
            addPart(*model, r.parts[i], (int)i, size, north);
            if (r.parts[i].material == "air") model->indices.resize(before);         // only its edges
        }
        if (field && o.painted && ready && !now->solution->wave) {
            // Of what there is just under each face. The wires stay as copper, but not their temperature. A round part is made of bricks,
            // so at some places its first one is deeper
            const SolidSolution& s = *now->solution;
            const auto air = [&](Model::Vertex& v, int owner) {     // under the face for the temperature, and over it for the pressure
                if (what == SolidSolution::Field) return;
                for (const float away : {0.02f, 0.1f, 0.3f, 0.8f}) {
                    const glm::dvec3 p(v.place + v.normal * (float)(away * size * (what == SolidSolution::Heat ? -1 : 1)));
                    if (what == SolidSolution::Heat ? s.partAt(p) != owner : s.partAt(p) >= 0) continue;
                    if (const double value = s.value(what, p); std::isfinite(value)) { v.color = scaleColor(solidScale_, solidScale_.part(value)); return; }
                }
            };
            parallelFor(((int)model->vertices.size() + 1023) / 1024, [&](int block) {
                for (size_t i = (size_t)block * 1024; i < std::min(model->vertices.size(), (size_t)(block + 1) * 1024); i++) {
                    Model::Vertex& v = model->vertices[i];
                    if (s.air) { air(v, model->owner[i]); continue; }
                    if (r.parts[model->owner[i]].kind == BuildPart::Coil && what != SolidSolution::Heat) continue;
                    for (const float deep : {0.35f, 0.8f, 1.6f}) {
                        const double value = s.value(what, glm::dvec3(v.place - v.normal * (float)(deep * size)));
                        if (std::isfinite(value)) { v.color = scaleColor(solidScale_, solidScale_.part(value)); break; }
                    }
                }
            });
        }
    }
    if (o.open && !build) { model->clip = glm::vec4(0); model->clip[2 - o.look.plane] = 1; model->clip.w = (float)o.look.offset; }
    model_ = model;
}

// The parts in the middle of the smoke. The ones of air are only their edges
void UI::gasModel() {
    const MaterialRequest r = graph.pieces();
    if (!graph.mat.space || std::none_of(r.parts.begin(), r.parts.end(), [](const BuildPart& p) { return p.id != 0; })) { model_ = nullptr; modelLook_.clear(); return; }
    const MaterialOptions& o = graph.mat;
    const bool cut = !o.look.volume && o.open && o.stage != MaterialOptions::Build;
    std::string key = "smoke " + std::to_string(o.stage) + (cut ? "cut " + std::to_string(o.look.plane) + ' ' + std::to_string(o.look.offset) : "") + r.key();
    if (model_ && key == modelLook_) return;
    modelLook_ = std::move(key);
    const auto model = std::make_shared<Model>();
    double extent = 0;
    for (const BuildPart& p : r.parts) if (p.id) { glm::dvec3 a, b; p.bounds(a, b); extent = std::max({extent, b.x - a.x, b.y - a.y, b.z - a.z}); }
    for (size_t i = 0; i < r.parts.size(); i++) if (r.parts[i].id) {
        const size_t before = model->indices.size();
        addPart(*model, r.parts[i], (int)i, extent / 40, glm::dvec3(0));
        if (r.parts[i].material == "air") model->indices.resize(before);
    }
    if (cut) { model->clip = glm::vec4(0); model->clip[2 - o.look.plane] = 1; model->clip.w = (float)o.look.offset; }
    model_ = model;
}

// The whole field as a cloud of colors
void UI::makeCloud() {
    const auto p = fieldPicture();
    const FieldScale& scale = fieldScale();
    if (!p || !p->cloud || !p->options.volume || !(graph.magnetic ? graph.field : graph.mat.look).volume || scale.high <= 0) { fieldBlock_ = nullptr; cloudShown_ = nullptr; return; }
    const FieldOptions& o = graph.magnetic ? graph.field : graph.mat.look;
    const std::array<double, 7> look = {scale.low, scale.high, o.opacity, (double)o.slice, (double)o.plane, o.offset, view3D.range};
    if (cloudShown_ == p->cloud && look == cloudLook_ && fieldBlock_) return;
    cloudShown_ = p->cloud; cloudLook_ = look;
    const auto b = std::make_shared<Block>();
    b->size = p->depth;
    b->high = (float)std::min(p->range / view3D.range, 1.0); b->low = -b->high;
    b->grid = false;
    b->haze = 0;
    b->density = (float)(-14 * std::log(1 - 0.97 * std::clamp(o.opacity, 0.0, 1.0)));
    for (int i = 0; i < 9; i++) b->colors[i] = scaleColor(scale, i / 8.0);
    b->both = scale.colors >= 0 && gasSigned(scale.colors);
    if (o.slice) { b->normal = 2 - o.plane; b->at = (float)(o.offset / view3D.range); }
    b->values.resize(p->cloud->size());
    const double low = p->linear ? scale.low : std::log10(scale.low), high = p->linear ? scale.high : std::log10(scale.high);
    for (size_t i = 0; i < b->values.size(); i++) b->values[i] = (float)std::clamp(((*p->cloud)[i] - low) / (high - low), 0.0, 1.0);
    fieldBlock_ = b;
}

// What is seen of the field in the space: for the wires, and for the parts in 3D
void UI::lookRows(FieldOptions& o, float width, float after) {
    const float pad = 10 * scale_, gap = 6 * scale_, small = 2 * scale_;
    const ImVec4 accent = vec(theme_.palette[settings.accent], 0.45f);
    const auto choice = [&](const char* name, bool selected, const char* help) {
        if (selected) { ImGui::PushStyleColor(ImGuiCol_Button, accent); ImGui::PushStyleColor(ImGuiCol_ButtonHovered, accent); }
        ImGui::PushID(row_);
        const bool pressed = ImGui::Button(name);
        ImGui::PopID();
        if (selected) ImGui::PopStyleColor(2);
        tooltip(help);
        if (pressed) changed_ = true;
        return pressed;
    };
    const auto label = [&](const char* text) { if (*text) row_ = text; ImGui::SetCursorPosX(pad); ImGui::AlignTextToFramePadding(); rowName(graph.magnetic ? "Wires" : "Materials", text); ImGui::SameLine(pad + after); };
    const bool heat = !graph.magnetic && graph.mat.study == FemProblem::Heat, air = !graph.magnetic && graph.mat.study == FemProblem::Air, currents = !graph.magnetic && solidQuantity() == SolidSolution::Current;
    label("Show");
    if (!heat) {
        if (choice("Lines", o.lines, air ? "The way that the air follows" : currents ? "Lines that follow the currents" : "Lines that follow the field")) o.lines = !o.lines;
        ImGui::SameLine(0, gap);
        if (choice("Arrows", o.arrows, currents ? "The direction of the currents" : "The direction of the field")) o.arrows = !o.arrows;
        ImGui::SameLine(0, gap);
    }
    if (choice(heat || air ? "Plane of colors" : "Strength", o.slice, "A plane with colors")) o.slice = !o.slice;
    label("Space");
    if (choice("Whole field", o.volume, "The colors in all the space, that can be seen through. The strongest places hide more. With the plane, only what is in front of it")) o.volume = !o.volume;
    if (o.volume) {
        ImGui::SameLine(0, gap);
        char text[20];
        std::snprintf(text, sizeof text, "%.0f %%", 100 * o.opacity);
        if (track("##opacity", o.opacity, 0.05, 1, std::clamp(width - ImGui::GetCursorPosX() - pad, 60 * scale_, 150 * scale_), text, 42 * scale_)) { o.opacity = std::round(o.opacity * 100) / 100; changed_ = true; }
        tooltip("How much the colors hide what is behind them");
    }

    label("Plane");
    static const char* const planes[] = {"xy", "xz", "yz"}, * const axes[] = {"z =", "y =", "x ="};
    for (int i = 0; i < 3; i++) {
        if (i) ImGui::SameLine(0, small);
        if (choice(planes[i], o.plane == i, "The plane with the colors has these two axes. The lines of the field also start there")) o.plane = i;
    }
    ImGui::SameLine(0, 2 * gap);
    ImGui::TextDisabled("%s", axes[o.plane]);
    ImGui::SameLine(0, gap);
    textBox(0, "at", o.at, "0", std::clamp(width - ImGui::GetCursorPosX() - pad, 30 * scale_, 90 * scale_), "Place of the plane. It can be the name of a slider");

    if (heat) return;
    label("Lines");
    if (choice(o.space ? "Everywhere" : "From the plane", false, "Where the lines and the arrows start")) o.space = !o.space;
    ImGui::SameLine(0, gap);
    double density = o.density;
    if (track("##density", density, 4, 30, std::clamp(width - ImGui::GetCursorPosX() - pad, 60 * scale_, 170 * scale_), std::to_string(o.density).c_str(), 26 * scale_)) { o.density = (int)std::lround(density); changed_ = true; }
    tooltip("How many lines there are");
}

void UI::solidPanel(float width) {
    if (graph.mat.stage == MaterialOptions::Circuit) { designPanel(width); return; }
    const float pad = 10 * scale_;
    const auto p = solidNow_;
    ImGui::SetCursorPos({pad, ImGui::GetCursorPosY() + 2 * scale_});
    ImGui::PushTextWrapPos(width - pad);
    if (p && !p->error.empty()) { ImGui::PushStyleColor(ImGuiCol_Text, vec(theme_.error)); ImGui::TextUnformatted(p->error.c_str()); ImGui::PopStyleColor(); }
    else if (p && p->solution && model_) {
        const SolidSolution& s = *p->solution;
        const auto result = [&](const std::string& name, const char* help) { ImGui::SetCursorPosX(pad); ImGui::TextUnformatted(name.c_str()); tooltip(help); };
        if (graph.mat.stage == MaterialOptions::Field && s.wave) {
            const double c = s.problem.arrives;
            result((c != 0 ? "Scattered " : "Radiates ") + withUnit(s.radiated, "W", 4), "Power that goes away from the parts, in all the directions");
            char t[80];
            if (c != 0) {
                result("As a shadow of " + withUnit(s.shadow, "m\xC2\xB2", 4), "Area of the arriving wave that has the power that is scattered");
                result("Radar cross section " + withUnit(s.radar, "m\xC2\xB2", 4), "Of the wave that returns to where it came from. It is the size that a radar sees");
                if (s.absorbed > 0.002 * s.radiated) result("Absorbed " + withUnit(s.absorbed, "W", 4), "It becomes heat inside of the parts");
            } else if (s.directivity > 0) {
                std::snprintf(t, sizeof t, "Directivity %.3g (%.3g dBi) towards (%.2g, %.2g, %.2g)", s.directivity, 10 * std::log10(s.directivity), s.best.x + 0.0, s.best.y + 0.0, s.best.z + 0.0);
                result(t, "How much stronger it is in its best direction than if it were the same in all of them");
            }
        } else if (graph.mat.stage == MaterialOptions::Field && s.air) airResults(width);
        else if (graph.mat.stage == MaterialOptions::Field && s.request.options.study == FemProblem::Heat) {
            result("Hottest place " + celsius(s.hottest), p->movie ? "At this moment" : "When the temperature does not change any more");
            result("Heat " + withUnit(s.watts, "W", 4), "Of the currents, the core, and what is written in each part");
            if (s.induced > 0) result("Of induced currents " + withUnit(s.induced, "W", 4), "The part that appears in the solid metals");
            if (std::fabs(s.cooled - s.watts) > 1e-3 * std::max(std::fabs(s.watts), std::fabs(s.cooled))) result("The air takes " + withUnit(s.cooled, "W", 4), p->movie ? "The rest changes the temperature of the parts, or goes to the ones with a fixed temperature" : "The rest goes to the parts with a fixed temperature, or comes from them");
        } else if (graph.mat.stage == MaterialOptions::Field) {
            result((s.alternating() ? "Largest energy " : "Energy ") + withUnit(s.energy, "J", 4), "Of all the field, in the parts and in the air");
            const size_t n = s.coils.size();
            double gives = 0, load = 0;
            for (size_t i = 0; i < n; i++) {
                const SolidSolution::Coil& c = s.coils[i];
                if (s.inductance.size() == n * n) for (size_t k = 0; k < i; k++) if (const double both = s.inductance[i * n + i] * s.inductance[k * n + k]; both > 0) {
                    char t[40]; std::snprintf(t, sizeof t, "%.4g", s.inductance[i * n + k] / std::sqrt(both));
                    result("Coupling of coils " + std::to_string(k + 1) + " and " + std::to_string(i + 1) + ": " + t, "1 when all the flux goes through both");
                }
                gives += std::max(c.gives, 0.0); if (c.gives <= 0) load += c.load;
            }
            if (gives > 0 && load > 0) { char t[20]; std::snprintf(t, sizeof t, "%.4g", 100 * load / (gives + s.core)); result("Efficiency " + std::string(t) + " %,  " + withUnit(load, "W", 4) + " of " + withUnit(gives + s.core, "W", 4), "Power of the loads, of the one that the sources give"); }
            if (const double w = s.lost - s.induced; w > 1e-9 * s.lost) result("Heat of the wires " + withUnit(w, "W", 4), "With their resistance");
            if (s.induced > 0) result("Heat of induced currents " + withUnit(s.induced, "W", 4), "In all the solid metals. It comes from the coils");
            if (p->movie) for (size_t i = 0; i < n && i < p->movie->amperes.size(); i++) {
                const auto& v = p->movie->amperes[i];
                size_t most = 0;
                for (size_t k = 0; k < v.size(); k++) if (std::fabs(v[k]) > std::fabs(v[most])) most = k;
                if (v[most] != 0) result("Largest I" + std::to_string(i + 1) + " = " + withUnit(v[most], "A", 4) + " at " + withUnit(p->movie->times[most], "s", 3), "Of all the time that is calculated");
            }
            if (s.core > 0) result("Core " + withUnit(s.core, "W", 4), "Of the sheets and the ferrites: an estimate for a sine");
        }
        if (!s.warning.empty()) { ImGui::SetCursorPosX(pad); ImGui::TextDisabled("%s", s.warning.c_str()); }
        ImGui::SetCursorPosX(pad);
        std::string more = s.finished ? "" : "...";
        if (p->movie) more = ", " + std::to_string((int)p->movie->times.size() - 1) + " of " + std::to_string(p->movie->steps) + " steps";
        else if (s.finished && std::isfinite(s.change)) { char t[60]; std::snprintf(t, sizeof t, s.wave ? ", the power changed %.2g %% with them" : s.air ? ", the result changed %.2g %% with them" : s.request.options.study == FemProblem::Heat ? ", the rise changed %.2g %% with them" : ", the energy changed %.2g %% with them", 100 * s.change); more = t; }
        ImGui::TextDisabled("%d %s%s", (s.size[0] - 1) * (s.size[1] - 1) * (s.size[2] - 1), s.wave ? "cubes" : "bricks", more.c_str());
        tooltip("They are smaller near the parts. The change is from a calculation with fewer bricks, and it says how much more of them would change");
    } else if (graph.mat.stage != MaterialOptions::Build) ImGui::TextDisabled(model_ ? "Calculating..." : "Only parts count here: add one in the step 1. Shapes that are written, such as x^2 + y^2 < 1, are only in 2D and in the films of Smoke");
    ImGui::PopTextWrapPos();
}

// What the air does to all the parts together
std::string lasting(double seconds) { return seconds >= 172800 ? withUnit(seconds / 86400, "days", 3) : seconds < 90 ? withUnit(seconds, "s", 3) : seconds < 5400 ? withUnit(seconds / 60, "min", 3) : withUnit(seconds / 3600, "h", 3); }

void UI::airResults(float width) {
    const SolidSolution& s = *solidNow_->solution;
    const float pad = 10 * scale_;
    (void)width;
    const auto result = [&](const std::string& name, const char* help) { ImGui::SetCursorPosX(pad); ImGui::TextUnformatted(name.c_str()); tooltip(help); };
    char t[160];
    result("Fastest air " + withUnit(s.highest, "m/s", 3), "In all the space that is calculated");
    double hot = -1e300;
    for (size_t i = 0; i < s.parts.size(); i++) if (s.parts[i].volume > 0 && !(s.parts[i].room > 0)) hot = std::max(hot, s.parts[i].hottest);
    if (s.hottest - s.coldest > 1e-6) {
        if (hot > -1e300) result("Hottest part " + celsius(hot), solidNow_->movie ? "At this moment" : "When the temperature does not change any more");
        if (s.watts != 0) result("Heat " + withUnit(s.watts, "W", 4), "Of the currents, and what is written in each part");
        if (s.sun > 0) result("From the sun " + withUnit(s.sun, "W", 4), "What all the surfaces take. The rest is given back to the outside");
        if (std::fabs(s.radiates) > 1e-3 * (std::fabs(s.watts) + s.sun)) result("Radiated " + withUnit(s.radiates, "W", 3), "The part of the heat that leaves as light that is not seen, and not with the air");
        if (s.watts > 0 && hot > s.problem.air && !solidNow_->movie) { std::snprintf(t, sizeof t, "Thermal resistance %.3g \xC2\xB0""C/W", (hot - s.problem.air) / s.watts); result(t, "How much hotter than the air the hottest part is, for each watt. The lower, the better it cools"); }
    }
    const double push = glm::length(s.force);
    if (!(s.problem.arrives != 0) || !(push > 0)) return;
    const glm::dvec3 wind(std::cos(s.problem.angle), std::sin(s.problem.angle), 0);
    const double drag = glm::dot(s.force, wind);
    const glm::dvec3 across = s.force - drag * wind;
    std::snprintf(t, sizeof t, "Drag %s,  lift %s", withUnit(drag, "N", 3).c_str(), withUnit(glm::length(across), "N", 3).c_str());
    result(t, "The force of the air on all the parts: along the wind, and across it");
    if (!(s.mass > 0)) return;
    const glm::dvec3 size = s.partsHigh - s.partsLow;
    const int longest = size.x >= size.y && size.x >= size.z ? 0 : size.y >= size.z ? 1 : 2;
    glm::dvec3 axis(0);
    axis[longest] = wind[longest] < 0 ? -1 : 1;                                          // towards its tail
    const glm::dvec3 arm = glm::cross(axis, s.force), turn = s.torque - glm::cross(s.balance * s.problem.unit, s.force);
    std::snprintf(t, sizeof t, "Mass %s", withUnit(1000 * s.mass, "g", 3).c_str());
    result(t, "From the volume and the material of each part");
    if (glm::length(arm) < 0.03 * push || std::fabs(wind[longest]) < 0.5) return;
    const double behind = glm::dot(arm, turn) / glm::dot(arm, arm);
    result("Center of pressure " + withUnit(std::fabs(behind), "m", 3) + (behind > 0 ? " behind the one of mass" : " in front of the one of mass"), "Where the force of the air pushes, along its longest side. The body turns around its center of mass");
    result(std::fabs(behind) < 0.02 * size[longest] * s.problem.unit ? "Neutral: the air almost does not turn it" : behind > 0 ? "Stable: the air points it to the wind" : "Not stable: the air makes it tumble", "Behind the center of mass the force turns its tail away from the wind, as in a weather vane. In front of it, it turns its nose away");
}

void UI::solidResults(const Expression& e, float width) {
    if (smoky()) { gasResults(e, width); return; }
    const auto p = solidNow_;
    if (!e.visible || !p || !p->solution || !p->error.empty() || graph.mat.stage != MaterialOptions::Field) { ImGui::Dummy({1, 1}); return; }
    const SolidSolution& s = *p->solution;
    const float left = ImGui::GetCursorPosX();
    const auto result = [&](const std::string& name, const char* help) { ImGui::SetCursorPosX(left); ImGui::PushTextWrapPos(left + width); ImGui::TextUnformatted(name.c_str()); ImGui::PopTextWrapPos(); tooltip(help); };
    const auto parts = [&](const glm::dvec3& v, const char* unit, double least) { std::string t = "("; for (int k = 0; k < 3; k++) t += (k ? ", " : "") + withUnit(std::fabs(v[k]) < least ? 0 : v[k], unit, 3); return t + ")"; };
    if (e.kind == Kind::Point) {
        const glm::dvec3 b = s.wave ? s.sizes(e.place) : s.at(e.place);
        if (s.wave) { result("|E| = " + withUnit(s.strength(e.place), "V/m", 4), "The largest one of each turn"); result(parts(b, "V/m", 0), "Its parts along x, y and z"); ImGui::Dummy({1, 4 * scale_}); return; }
        if (s.air) {
            const double t = s.value(SolidSolution::Heat, e.place), p = s.value(SolidSolution::Pressure, e.place);
            if (s.partAt(e.place) < 0) { result("v = " + withUnit(glm::length(b), "m/s", 3), ""); result(parts(b, "m/s", 1e-3 * glm::length(b)), "Its parts along x, y and z"); }
            if (std::isfinite(t)) result("T = " + celsius(t) + (std::isfinite(p) ? ",  p = " + withUnit(p, "Pa", 3) : ""), "Temperature, and pressure without the one of the weight of the air");
            ImGui::Dummy({1, 4 * scale_});
            return;
        }
        if (s.request.options.study == FemProblem::Heat) {
            const double t = s.value(SolidSolution::Heat, e.place);
            result(std::isnan(t) ? "In the air" : "T = " + celsius(t), "");
            ImGui::Dummy({1, 4 * scale_});
            return;
        }
        if (const double j = s.value(SolidSolution::Current, e.place); std::isfinite(j)) result("|J| = " + withUnit(j, "A/m\xC2\xB2", 4), p->movie ? "Density of the induced current" : "Density of the induced current. The largest one of each turn");
        result("|B| = " + withUnit(s.strength(e.place), "T", 4), "");
        if (!s.alternating()) result(parts(b, "T", 1e-3 * glm::length(b)), "Its parts along x, y and z");
        ImGui::Dummy({1, 4 * scale_});
        return;
    }
    size_t i = 0;
    while (i < s.request.parts.size() && s.request.parts[i].id != e.id) i++;
    if (i == s.request.parts.size()) { ImGui::Dummy({1, 1}); return; }
    if (s.wave) {
        if (const std::complex<double> z = s.impedance[i]; z != 0.0) {
            char t[80]; std::snprintf(t, sizeof t, "Z = %.4g %s j%.4g ohm", z.real(), z.imag() < 0 ? "-" : "+", std::fabs(z.imag()));
            result(t, "Voltage at the ends of this source, divided by its current. Its real part is the power that it sends");
        }
        ImGui::Dummy({1, 4 * scale_});
        return;
    }
    const SolidSolution::Part& q = s.parts[i];
    if (s.air) {
        char t[120];
        if (q.room > 0) {
            std::snprintf(t, sizeof t, ",  from %.4g to %.4g", q.coldest, q.hottest);
            result("Air at " + celsius(q.indoors) + t, "Mean temperature of the air inside, and its limits");
            std::snprintf(t, sizeof t, "Changes %.3g times each hour,  mean speed %.2g m/s", q.breathes / q.room * 3600, q.breeze);
            result(t, "How many times all its air is replaced by the one that enters. For a bedroom, 4 to 10 is fresh, and less than 0.5 is stale");
            result("Enters " + volume(q.breathes) + "/s in " + volume(q.room), "Through all its openings");
            if (q.age >= 1e6) result("Its air is never replaced", "It has no openings, or nothing enters through them");
            else if (q.age > 0) {
                result("Age of its air " + lasting(q.age), ("Mean time since the air of each place entered. With all the air well mixed it would be " + lasting(q.room / q.breathes) + ". If it is less, the clean air pushes the old one out, or some also mixes through the openings. If it is much more, a part of what enters leaves without cleaning the rest").c_str());
            }
        } else if (q.volume > 0) {
            if (s.hottest - s.coldest > 1e-6) {
                std::snprintf(t, sizeof t, ",  from %.4g to %.4g", q.coldest, q.hottest);
                result(celsius(q.warm) + t, "Mean temperature, and the limits");
                if (std::fabs(q.gives) > 1e-9) result("The air takes " + withUnit(q.gives, "W", 3), "From its faces. The rest goes to the parts that touch it, or is radiated");
                if (q.sun > 1e-9) result("The sun gives it " + withUnit(q.sun, "W", 3), "With its shadows, what comes through the glass, and the light that the other parts give back");
                if (std::fabs(q.radiates) > 1e-9) result((q.radiates > 0 ? "Radiates " : "Receives ") + withUnit(std::fabs(q.radiates), "W", 3), "Heat that goes from its surface to the others and to the outside without the air. It depends on its emissivity");
            }
            if (const double size = glm::length(q.force); size > 1e-4 * glm::length(s.force)) result("Force " + withUnit(size, "N", 3) + "  " + parts(q.force, "N", 0.01 * size), "Of the pressure and the friction of the air, along x, y and z");
        }
        if (q.blows != 0) result("Blows " + volume(q.blows) + "/s" + " at " + withUnit(q.pressure, "Pa", 3), "The air that crosses it, and the static pressure that it has to make");
        ImGui::Dummy({1, 4 * scale_});
        return;
    }
    if (s.request.options.study == FemProblem::Heat) {
        char t[80]; std::snprintf(t, sizeof t, ",  from %.4g to %.4g", q.coldest, q.hottest);
        result(celsius(q.warm) + t, "Mean temperature, and the limits");
        if (const double w = q.lost + q.core; w > 0) result("Losses " + withUnit(w, "W", 4), q.solid ? "Of the currents that are induced in it" : "Of its current, or of its sheets");
        ImGui::Dummy({1, 4 * scale_});
        return;
    }
    for (size_t k = 0; k < s.coils.size(); k++) {
        const SolidSolution::Coil& c = s.coils[k];
        if (std::find(c.parts.begin(), c.parts.end(), (int)i) == c.parts.end()) continue;
        const auto show = [&](std::complex<double> v, const char* unit) {
            if (!s.alternating()) return withUnit(v.real(), unit, 4);
            char t[30]; std::snprintf(t, sizeof t, " at %.3g\xC2\xB0", std::arg(v) * 180 / PI);
            return withUnit(std::abs(v), unit, 4) + t;
        };
        result("Coil " + std::to_string(k + 1) + ":  I = " + show(c.amperes, "A") + (s.alternating() || p->movie ? ",  V = " + show(c.volts, "V") : ""), "Current of each turn, and the voltage at its ends");
        const size_t n = s.coils.size();
        std::string more = "R = " + withUnit(c.resistance, "ohm", 4);
        if (s.inductance.size() == n * n) more = "L = " + withUnit(s.inductance[k * n + k], "H", 4) + ",  " + more;
        else if (std::abs(c.amperes) > 0) more = "L = " + withUnit(std::abs(c.linkage) / std::abs(c.amperes), "H", 4) + ",  " + more;
        result(more, "Its inductance with this iron, and the resistance of its wire. Without a gauge the wire has no space between the turns");
        if (c.near > 0) result("Heat between its turns " + withUnit(c.near, "W", 4), "Of the currents that the field of all the turns makes inside of each wire, more than the ones of R");
        if (c.load > 0) result("Load " + withUnit(c.load, "W", 4), "Power of its resistance R");
    }
    const double size = glm::length(q.force), least = 3e-4 * s.highest * s.highest / (8e-7 * PI) * std::pow(std::max(q.volume, 0.0), 2 / 3.0);
    if (size > least) result("Force " + withUnit(size, "N", 3) + "  " + parts(q.force, "N", 0.01 * size), q.alone ? "Of the field on it, along x, y and z" : "It touches another one, so this force has an error");
    if (q.solid && q.dense > 0) result("Heat " + withUnit(q.lost, "W", 4) + ",  up to " + withUnit(q.dense, "A/m\xC2\xB2", 3), "Of the currents that are induced in it, and their largest density");
    if (q.body) {
        result("|B| mean " + withUnit(q.mean, "T", 3) + ",  largest " + withUnit(q.highest, "T", 3), "The largest one is usually at a corner");
        if (q.core > 0) result("Core " + withUnit(q.core, "W", 4), "Hysteresis and small currents inside of each sheet or grain, for a sine");
    }
    ImGui::Dummy({1, 4 * scale_});
}

// The colors, and the field under the mouse
void UI::solidLabels() {
    designWindow();
    const auto p = solidNow_;
    if (graph.mat.stage != MaterialOptions::Field || !p || !p->solution || !p->error.empty()) return;
    const JobPtr job = solids_.job();
    const SolidSolution& s = *p->solution;
    const SolidSolution::Quantity what = solidQuantity();
    const char* name = what == SolidSolution::Age ? "Age" : what == SolidSolution::Pressure ? "p" : s.air && what == SolidSolution::Field ? "v" : s.wave ? "|E|" : what == SolidSolution::Heat ? "T" : what == SolidSolution::Current ? "|J|" : "|B|";
    const auto written = [&](double v, int digits) { return what == SolidSolution::Age ? lasting(v) : what == SolidSolution::Heat ? celsius(v) : withUnit(v, what == SolidSolution::Pressure ? "Pa" : s.air ? "m/s" : s.wave ? "V/m" : what == SolidSolution::Current ? "A/m\xC2\xB2" : "T", digits); };
    const std::string title = what == SolidSolution::Age ? "Age of the air" : what == SolidSolution::Pressure ? "Pressure of the air" : s.air && what == SolidSolution::Field ? "Speed of the air" : s.wave ? "Electric field |E|" : what == SolidSolution::Heat ? "Temperature" : what == SolidSolution::Current ? "Induced currents |J|" : "Magnetic field |B|";
    materialGraph();
    // Without anything colder than the air outside, half of the colors would never be seen
    const double middle = (solidScale_.low + solidScale_.high) / 2, least = p->movie ? p->movie->least(what) : s.least(what), from = solidScale_.colors == GasView::Heat && least > middle - 0.04 * (solidScale_.high - middle) ? middle : solidScale_.low;
    const char* const unit = what == SolidSolution::Age ? "s" : what == SolidSolution::Heat ? "\xC2\xB0""C" : what == SolidSolution::Pressure ? "Pa" : s.air ? "m/s" : s.wave ? "V/m" : what == SolidSolution::Current ? "A/m\xC2\xB2" : "T";
    legend(bottomEdge() - 16 * scale_, {title, unit, from, solidScale_.high, [&](double v) { return written(v, 3); }, [colors = solidScale_.colors, start = from == middle ? 0.5 : 0.0](double part) { return colors < 0 ? strengthColor(part) : gasColor(colors, start + (1 - start) * part); }},
           job && job->seconds() > 0.5);
    const ImGuiIO& io = ImGui::GetIO();
    glm::dvec3 place;
    if (!graph.mat.look.slice || io.WantCaptureMouse || dragging_ || drawingCut_ || io.MousePos.x < area_.x || !onPlane(graph.mat.look, place)) return;
    const int part = p->solution->partAt(place);
    char where[160];
    std::snprintf(where, sizeof where, "(%.3g, %.3g, %.3g)%s%s", place.x, place.y, place.z, part < 0 ? "" : "  ", part < 0 ? "" : findMaterial(p->solution->request.parts[part].material).name);
    const double value = s.value(what, place);
    if (s.air && std::isnan(value)) return;
    mouseLabel({std::isnan(value) ? "In the air" : name + (" = " + written(value, 4)), where});
}

// Some lines next to the mouse. The last one is less important
void UI::mouseLabel(const std::vector<std::string>& texts) {
    const ImVec2 mouse = ImGui::GetIO().MousePos;
    float wide = 0;
    for (const auto& x : texts) wide = std::max(wide, ImGui::CalcTextSize(x.c_str()).x);
    const float pad = 7 * scale_, line = ImGui::GetTextLineHeight(), high = texts.size() * line + 2 * pad;
    ImVec2 q = {std::min(mouse.x + 16 * scale_, area_.x + area_.width - wide - 2 * pad), std::min(mouse.y + 12 * scale_, bottomEdge() - high)};
    ImDrawList* front = ImGui::GetForegroundDrawList();
    front->AddRectFilled(q, {q.x + wide + 2 * pad, q.y + high}, color(theme_.window, 0.94f), 5 * scale_);
    for (size_t i = 0; i < texts.size(); i++) front->AddText({q.x + pad, q.y + pad + i * line}, color(i + 1 < texts.size() ? theme_.text : theme_.dimText), texts[i].c_str());
}
