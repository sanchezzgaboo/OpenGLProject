// The part of the interface that is only for the straight cuts: lines that measure the field, and the graph of what they find
#include "ui/ui.h"
#include "ui/tools.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

static const char* const ENDS[] = {"ax", "ay", "az", "bx", "by", "bz"};
static constexpr int SAMPLES = 601;

static std::string written(double v) { char t[40]; std::snprintf(t, sizeof t, "%.5g", std::fabs(v) < 1e-12 ? 0.0 : v); return t; }

bool UI::measures() const {
    if (graph.magnetic) { const auto p = solver_.now(); return p && p->field && p->high > 0; }
    if (!graph.materials || graph.mat.stage != MaterialOptions::Field) return false;
    if (graph.mat.space) return solidNow_ && solidNow_->solution && solidNow_->error.empty();
    return materialNow_ && materialNow_->solution && materialNow_->error.empty() && materialNow_->request.options.study == graph.mat.study;
}

// What the graph has: its names, and its unit. The first one is the strength
std::vector<const char*> UI::cutNames(const char*& unit) const {
    unit = "T";
    if (graph.mat.space && graph.mat.study == FemProblem::Wave) { unit = "V/m"; return {"|E|", "Ex", "Ey", "Ez"}; }
    if (graph.mat.space && !graph.magnetic) {
        const SolidSolution::Quantity what = solidQuantity();
        if (what == SolidSolution::Heat) { unit = "\xC2\xB0""C"; return {"T"}; }
        if (what == SolidSolution::Age) { unit = "s"; return {"age"}; }
        if (what == SolidSolution::Pressure) { unit = "Pa"; return {"p"}; }
        if (graph.mat.study == FemProblem::Air) { unit = "m/s"; return {"v", "vx", "vy", "vz"}; }
        if (what == SolidSolution::Current) { unit = "A/m\xC2\xB2"; return {"|J|", "Jx", "Jy", "Jz"}; }
    }
    if (graph.magnetic || graph.mat.space) return {"|B|", "Bx", "By", "Bz"};
    switch (graph.mat.study) {
    case FemProblem::Electric: unit = "V/m"; return {"|E|", "Ex", "Ey", "V"};
    case FemProblem::Heat: unit = "\xC2\xB0""C"; return {"T"};
    case FemProblem::Solid: unit = "Pa"; return {"Stress", "x", "y", "xy"};
    case FemProblem::Wave: unit = "V/m"; return {graph.mat.flat ? "377 |H|" : "|E|"};
    }
    return {"|B|", "Bx", "By"};
}

std::vector<double> UI::measure(const std::vector<glm::dvec3>& places, int part) const {
    std::vector<double> out(places.size(), NAN);
    const auto of = [&](const glm::dvec3& b) { return part ? b[part - 1] : glm::length(b); };
    if (graph.magnetic) {
        const std::vector<glm::dvec3> b = solver_.now()->field->at(places);
        for (size_t i = 0; i < b.size(); i++) out[i] = of(b[i]);
        return out;
    }
    if (graph.mat.space) {
        const SolidSolution& s = *solidNow_->solution;
        const SolidSolution::Quantity what = solidQuantity();
        if (what == SolidSolution::Heat || what == SolidSolution::Pressure || what == SolidSolution::Age) part = 0;
        if (what != SolidSolution::Field) { for (size_t i = 0; i < places.size(); i++) { out[i] = s.value(what, places[i]); if (part && std::isfinite(out[i])) out[i] = s.current(places[i], s.densest)[part - 1]; } return out; }
        for (size_t i = 0; i < places.size(); i++) out[i] = part ? (s.wave ? s.sizes(places[i]) : s.at(places[i]))[part - 1] : s.strength(places[i]);
        return out;
    }
    const FemSolution& s = *materialNow_->solution;
    const int kind = s.problem.kind;
    for (size_t i = 0; i < places.size(); i++) {
        const bool mirror = s.problem.axial && places[i].x < 0;
        const glm::dvec2 p(std::fabs(places[i].x) * (s.problem.axial || places[i].x > 0 ? 1 : -1), places[i].y);
        std::complex<double> v;
        FemSolution::Field g{0, 0};
        int region = -1;
        if (!s.at(p, v, g, region)) { if (kind == FemProblem::Heat || kind == FemProblem::Solid) continue; s.outside(p, v, g); }
        if (kind == FemProblem::Solid) { const BendSolution::Stress t{g.x.real(), g.x.imag(), g.y.real(), g.y.imag()}; if (region >= 0 && t.mises() > 0) out[i] = part == 1 ? t.x : part == 2 ? t.y : part == 3 ? t.xy : t.mises(); }
        else if (kind == FemProblem::Heat) { if (region >= 0) out[i] = v.real(); }
        else if (kind == FemProblem::Wave) out[i] = std::abs(v);
        else if (kind == FemProblem::Electric && part == 3) out[i] = v.real();
        else if (part) { const std::complex<double> c = part == 1 ? g.x : g.y; out[i] = (s.problem.frequency > 0 ? std::abs(c) : c.real()) * (mirror && part == 1 && s.problem.frequency == 0 ? -1 : 1); }
        else out[i] = s.problem.frequency > 0 ? std::sqrt((std::norm(g.x) + std::norm(g.y) + std::abs(g.x * g.x + g.y * g.y)) / 2) : std::hypot(g.x.real(), g.y.real());
    }
    return out;
}

glm::dvec2 UI::projected(const glm::dvec3& p) const {
    if (!graph.is3D) return view2D.toPixel(glm::dvec2(p), area_);
    const glm::vec4 c = view3D.matrix(area_, settings.fieldOfView) * glm::vec4(glm::vec3(p / view3D.range), 1);
    return {area_.x + (c.x / c.w * 0.5f + 0.5f) * area_.width, area_.y + (0.5f - c.y / c.w * 0.5f) * area_.height};
}

// The place of the plane of the colors that is under the mouse
bool UI::onPlane(const FieldOptions& o, glm::dvec3& place) const {
    const ImGuiIO& io = ImGui::GetIO();
    const glm::dmat4 inverse = glm::inverse(glm::dmat4(view3D.matrix(area_, settings.fieldOfView)));
    const auto point = [&](double depth) {
        const glm::dvec4 p = inverse * glm::dvec4((io.MousePos.x - area_.x) / area_.width * 2 - 1, 1 - (io.MousePos.y - area_.y) / area_.height * 2, depth, 1);
        return glm::dvec3(p) / p.w * view3D.range;
    };
    const glm::dvec3 from = point(-1), along = point(1) - from;
    const int k = 2 - o.plane;                             // the coordinate that is constant
    if (std::fabs(along[k]) < 1e-12) return false;
    place = from + along * ((o.offset - from[k]) / along[k]);
    place[k] = o.offset;
    for (int i = 0; i < 3; i++) if (!(std::fabs(place[i]) <= view3D.range * (1 + 1e-9))) return false;
    return true;
}

// The buttons that add them, and what the graph has
void UI::cutPanel(float width) {
    const float pad = 10 * scale_, gap = 6 * scale_, small = 2 * scale_;
    const ImVec4 accent = vec(theme_.palette[settings.accent], 0.45f);
    const auto choice = [&](const char* name, bool selected, const char* help) {
        if (selected) { ImGui::PushStyleColor(ImGuiCol_Button, accent); ImGui::PushStyleColor(ImGuiCol_ButtonHovered, accent); }
        ImGui::PushID("cuts");
        const bool pressed = ImGui::Button(name);
        ImGui::PopID();
        if (selected) ImGui::PopStyleColor(2);
        tooltip(help);
        if (pressed) changed_ = true;
        return pressed;
    };
    const auto label = [&](const char* t) { ImGui::SetCursorPosX(pad); ImGui::AlignTextToFramePadding(); rowName(graph.magnetic ? "Wires" : "Materials", t); ImGui::SameLine(pad + (graph.magnetic ? 62 : 72) * scale_); };
    label("Cut");
    const bool round = graph.materials && !graph.mat.space && graph.mat.round;
    for (int k = 0; k < (graph.is3D ? 3 : 2); k++) {
        static const char* const names[] = {"+ x", "+ y", "+ z"}, * const help[] = {"A straight cut along the axis x, with a graph of the field through it", "The same along the axis y", "The same along the axis z"};
        if (k) ImGui::SameLine(0, small);
        if (choice(names[k], false, help[k])) {
            // A round number that is almost all the view
            const double reach = graph.is3D ? view3D.range : (k ? area_.height : area_.width) * 0.5 * view2D.unitsPerPixel[k], step = std::pow(10.0, std::floor(std::log10(reach)) - 1);
            glm::dvec3 a(0), b(0);
            b[k] = std::floor(reach * (graph.is3D ? 1.0 : 0.9) / step + 1e-9) * step;
            a[k] = round && k == 0 ? 0 : -b[k];
            settings.showCuts = true;
            graph.addCut(a, b);
        }
    }
    ImGui::SameLine(0, small);
    if (choice("Draw", drawingCut_ != 0, graph.is3D ? "Drag on the plane of the colors, from the start of the cut to its end" : "Drag on the graph, from the start of the cut to its end")) {
        drawingCut_ = drawingCut_ ? 0 : 1;
        if (graph.magnetic) graph.field.slice = true;
        if (graph.materials) graph.mat.look.slice = true;
    }
    if (std::any_of(graph.expressions.begin(), graph.expressions.end(), [](const Expression& e) { return e.isCut(); })) {
        const char* unit;
        const std::vector<const char*> names = cutNames(unit);
        ImGui::SameLine(0, 2 * gap);
        float all = ImGui::CalcTextSize("Log").x + 16 * scale_ + gap;
        for (const char* n : names) all += ImGui::CalcTextSize(n).x + 16 * scale_ + small;
        if (ImGui::GetCursorPosX() + all > width - pad) { ImGui::NewLine(); label(""); }
        if (names.size() > 1) for (int i = 0; i < (int)names.size(); i++) { if (choice(names[i], graph.cutPart == i, i ? "Only this part in the graph" : "The strength in the graph")) graph.cutPart = i; ImGui::SameLine(0, small); }
        ImGui::SetCursorPosX(ImGui::GetCursorPosX() + gap - small);
        if (choice("Log", graph.cutLog, "Each mark of the graph is ten times the one of below")) graph.cutLog = !graph.cutLog;
    }
}

// Its two ends. The formula is written in its line
void UI::cutRow(Expression& e, float width) {
    const float gap = 4 * scale_, left = ImGui::GetCursorPosX() + 9 * scale_;
    const int count = graph.is3D ? 3 : 2;
    const float words = ImGui::CalcTextSize("From").x + 2 * gap, box = std::clamp((width - words - 12 * scale_) / count - gap, 34 * scale_, 80 * scale_);
    for (int end = 0; end < 2; end++) {
        ImGui::SetCursorPosX(left);
        ImGui::AlignTextToFramePadding();
        ImGui::TextDisabled(end ? "To" : "From");
        for (int k = 0; k < count; k++) {
            k ? ImGui::SameLine(0, gap) : ImGui::SameLine(left + words);
            static const char* const help[] = {"Its x, in units of the graph. It can be the name of a slider", "Its y", "Its z"};
            textBox(e.id, ENDS[end * 3 + k], e.start[ENDS[end * 3 + k]], "0", box, help[k]);
        }
    }
    const auto it = cuts_.find(e.id);
    ImGui::SetCursorPosX(left);
    ImGui::PushTextWrapPos(left + width - 12 * scale_);
    if (e.cut && e.visible && it != cuts_.end() && !it->second.value.empty() && measures()) {
        const char* unit;
        cutNames(unit);
        double low = 1e300, high = -1e300, most = 0, away = 0;
        const CutCurve& c = it->second;
        for (size_t i = 0; i < c.value.size(); i++) if (std::isfinite(c.value[i])) {
            low = std::min(low, c.value[i]); high = std::max(high, c.value[i]); most = std::max(most, std::fabs(c.value[i]));
        }
        // A formula has no end at a thin wire, and there is nothing to compare inside of it
        for (size_t i = 0; i < c.formula.size(); i++) if (std::isfinite(c.value[i]) && std::fabs(c.formula[i]) <= 1.001 * most) away = std::max(away, std::fabs(c.formula[i] - c.value[i]));
        if (high >= low) ImGui::Text("From %s to %s", withUnit(low, unit, 4).c_str(), withUnit(high, unit, 4).c_str());
        if (!c.formula.empty() && most > 0) {
            ImGui::SetCursorPosX(left);
            ImGui::Text("Largest difference %.3g %%", 100 * away / most);
            tooltip("Between the calculated curve and the formula, as a part of the largest value of the curve.\nWhere the formula is larger than all of the curve, as inside of a wire, it is not counted");
        }
    }
    if (e.text.empty()) { ImGui::SetCursorPosX(left); ImGui::TextDisabled("Write a formula to compare with, of x, y, z or s"); tooltip("In the unit of the graph of below, such as teslas. x, y and z are in units of the drawing, and s is the distance from the start.\nmu_0 is already known. The formula is the dashed line of the graph"); }
    ImGui::PopTextWrapPos();
    ImGui::Dummy({1, 4 * scale_});
}

// The cuts over the drawing, and their graph
// Along one of the axes the graph has the coordinate, and if not (-1) the distance from the start
static int axisOf(const std::vector<const Expression*>& cuts) {
    int axis = -1;
    for (int k = 0; k < 3; k++) if (std::all_of(cuts.begin(), cuts.end(), [&](const Expression* e) { const glm::dvec3 d = e->cut->to - e->cut->from; return std::fabs(d[(k + 1) % 3]) + std::fabs(d[(k + 2) % 3]) < 1e-9 * std::fabs(d[k]); })) axis = k;
    return axis;
}
static double acrossOf(const Expression* e, int axis, double s) { return axis < 0 ? s * glm::distance(e->cut->from, e->cut->to) : glm::mix(e->cut->from[axis], e->cut->to[axis], s); }

UI::CutGraph UI::cutGraph() const {
    CutGraph out;
    std::vector<const Expression*> cuts;
    for (const Expression& e : graph.expressions) if (e.cut && e.visible && cuts_.count(e.id)) cuts.push_back(&e);
    if (cuts.empty()) return out;
    const char* unit;
    const std::vector<const char*> names = cutNames(unit);
    out.name = names[std::clamp(graph.cutPart, 0, (int)names.size() - 1)]; out.unit = unit;
    out.axis = axisOf(cuts);
    for (const Expression* e : cuts) {
        const CutCurve& c = cuts_.at(e->id);
        CutGraph::Line l{e, {}, c.value, c.formula};
        for (int i = 0; i < SAMPLES; i++) l.x.push_back(acrossOf(e, out.axis, (double)i / (SAMPLES - 1)));
        if (graph.cutLog) for (auto* v : {&l.value, &l.formula}) for (double& q : *v) q = std::fabs(q);
        out.lines.push_back(std::move(l));
    }
    return out;
}

void UI::drawCuts() {
    ImDrawList* scene = ImGui::GetBackgroundDrawList();
    const Theme& t = theme_;
    const ImGuiIO& io = ImGui::GetIO();
    const auto pixel = [&](const glm::dvec3& p) { const glm::dvec2 q = glm::clamp(projected(p), -1e5, 1e5); return ImVec2((float)q.x, (float)q.y); };
    // One that is being drawn with the mouse
    if (drawingCut_) {
        const bool inside = !io.WantCaptureMouse && io.MousePos.x >= area_.x;
        glm::dvec3 p(0);
        bool found = true;
        if (graph.is3D) found = onPlane(graph.magnetic ? graph.field : graph.mat.look, p);
        else p = glm::dvec3(view2D.toGraph({io.MousePos.x, io.MousePos.y}, area_), 0);
        const double step = niceStep((graph.is3D ? 2 * view3D.range / std::max(std::min(area_.width, area_.height), 100) : view2D.unitsPerPixel.x) * 5 * scale_);
        for (int k = 0; k < 3; k++) if (!(graph.is3D && k == 2 - (graph.magnetic ? graph.field : graph.mat.look).plane)) p[k] = std::round(p[k] / step) * step;
        if (inside) ImGui::SetMouseCursor(ImGuiMouseCursor_Hand);
        if (drawingCut_ == 1 && inside && found && ImGui::IsMouseClicked(ImGuiMouseButton_Left)) { drawingCut_ = 2; cutStart_ = cutEnd_ = p; }
        else if (drawingCut_ == 2) {
            if (found) cutEnd_ = p;
            scene->AddLine(pixel(cutStart_), pixel(cutEnd_), color(t.text), 2 * scale_);
            if (!ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
                drawingCut_ = 0;
                if (glm::distance(cutStart_, cutEnd_) > 1.5 * step) { graph.addCut(cutStart_, cutEnd_); settings.showCuts = changed_ = true; }
            }
        }
        if (ImGui::IsKeyPressed(ImGuiKey_Escape)) drawingCut_ = 0;
    }

    std::vector<const Expression*> cuts;
    for (const Expression& e : graph.expressions) if (e.cut && e.visible) cuts.push_back(&e);
    for (auto it = cuts_.begin(); it != cuts_.end();) it = std::none_of(cuts.begin(), cuts.end(), [&](const Expression* e) { return e->id == it->first; }) ? cuts_.erase(it) : std::next(it);
    if (cuts.empty()) { cutHover_ = NAN; return; }

    // The lines of the drawing
    scene->PushClipRect({(float)area_.x, (float)area_.y}, {(float)(area_.x + area_.width), bottomEdge()});
    for (const Expression* e : cuts) {
        const ImVec2 a = pixel(e->cut->from), b = pixel(e->cut->to);
        const float thick = (e->lineWidth < 0 ? settings.lineWidth : e->lineWidth) * dpi_ * 0.8f;
        const ImU32 ink = color(colorOf(*e, t), e->opacity);
        scene->AddLine(a, b, color(t.background(), 0.7f), thick + 2.5f * scale_);
        styledLine(scene, {a, b}, ink, thick, dashOf(*e));
        for (const ImVec2& p : {a, b}) { scene->AddCircleFilled(p, 5 * scale_, color(t.background())); scene->AddCircleFilled(p, 3.6f * scale_, ink); }
    }
    scene->PopClipRect();
    if (!measures()) return;

    // The values, only when something changed
    const char* unit;
    const std::vector<const char*> names = cutNames(unit);
    const int part = std::clamp(graph.cutPart, 0, (int)names.size() - 1);
    const void* source = graph.magnetic ? (const void*)solver_.now().get() : graph.mat.space ? (const void*)solidNow_.get() : (const void*)materialNow_.get();
    for (const Expression* e : cuts) {
        CutCurve& c = cuts_[e->id];
        const Expression::Line& l = *e->cut;
        const std::string look = std::to_string(part) + (graph.materials && graph.mat.space ? "q" + std::to_string((int)solidQuantity()) : "") + ' ' + std::to_string((size_t)source) + ' ' + std::to_string(materialFrame_) + ' ' + l.content;
        if (c.look == look && c.from == l.from && c.to == l.to && !c.value.empty()) continue;
        c.look = look; c.from = l.from; c.to = l.to;
        std::vector<glm::dvec3> places(SAMPLES);
        std::vector<double> axes[4];
        const double length = glm::distance(l.from, l.to);
        for (int i = 0; i < SAMPLES; i++) {
            const double s = (double)i / (SAMPLES - 1);
            places[i] = l.from + (l.to - l.from) * s;
            for (int k = 0; k < 3; k++) axes[k].push_back(places[i][k]);
            axes[3].push_back(s * length);
        }
        c.value = measure(places, part);
        c.formula.clear();
        if (l.formula) {
            c.formula.assign(SAMPLES, NAN);
            std::vector<double> im(SAMPLES);
            for (int i = 0; i < SAMPLES; i += Tape::BLOCK) {
                const double* in[] = {&axes[0][i], &axes[1][i], &axes[2][i], &axes[3][i]};
                const int n = std::min(Tape::BLOCK, SAMPLES - i);
                if (!l.formula->run(in, n, &c.formula[i], &im[i])) for (int k = 0; k < n; k++) {       // one place at a time, where it has a value
                    const double* one[] = {in[0] + k, in[1] + k, in[2] + k, in[3] + k};
                    if (!l.formula->run(one, 1, &c.formula[i + k], &im[i + k])) c.formula[i + k] = NAN;
                }
            }
        }
    }

    const int axis = axisOf(cuts);
    const auto across = [&](const Expression* e, double s) { return acrossOf(e, axis, s); };
    double x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300, least = 1e300;
    for (const Expression* e : cuts) {
        for (const double s : {0.0, 1.0}) { x0 = std::min(x0, across(e, s)); x1 = std::max(x1, across(e, s)); }
        const CutCurve& c = cuts_[e->id];
        for (const double v : c.value) if (std::isfinite(v)) { y0 = std::min(y0, v); y1 = std::max(y1, v); if (v != 0) least = std::min(least, std::fabs(v)); }
    }
    if (!(y1 >= y0) || !(x1 > x0)) return;
    const bool log = graph.cutLog;
    if (log) { y1 = std::max(std::fabs(y0), std::fabs(y1)); y0 = std::max(least, y1 * 1e-6); if (!(y1 > 0)) return; y1 = std::pow(10, std::ceil(std::log10(y1) - 1e-6)); y0 = std::pow(10, std::floor(std::log10(y0) + 1e-6)); }
    else {
        if (graph.materials && graph.mat.study == FemProblem::Heat) { const double m = std::max(0.06 * (y1 - y0), 1e-3); y0 -= m; y1 += m; }
        else { y0 = std::min(y0, 0.0); y1 = std::max(y1, 0.0); const double m = 0.06 * (y1 - y0); if (y0 < 0) y0 -= m; if (y1 > 0) y1 += m; }
        if (!(y1 > y0)) y1 = y0 + 1;
    }

    const float margin = 16 * scale_, pad = 8 * scale_, line = ImGui::GetTextLineHeight(), strip = 7 * scale_;
    if (!settings.showCuts) return;
    static const char* const directions[] = {"x", "y", "z"};
    const std::string title = std::string(names[part]) + (axis < 0 ? " along the cut" : std::string(" along ") + directions[axis]);
    const bool movie = graph.materials && (graph.mat.space ? solidNow_ && solidNow_->movie : materialNow_ && materialNow_->movie) && graph.mat.plot && settings.showTime;
    const float below = movie ? timeHeight() + 10 * scale_ : 0;
    if (!beginFloating("###cut", title, settings.showCuts, {area_.x + margin, bottomEdge() - margin - below}, {std::min(560 * scale_, std::max(area_.width - 290 * scale_, 200 * scale_)), std::clamp((bottomEdge() - area_.y) * 0.45f, 110 * scale_, 270 * scale_)})) { ImGui::End(); return; }
    const ImVec2 a = ImGui::GetCursorScreenPos(), room = ImGui::GetContentRegionAvail(), b = {a.x + room.x, a.y + room.y};
    if (room.x < 160 * scale_ || room.y < 80 * scale_) { ImGui::End(); return; }
    ImDrawList* list = ImGui::GetWindowDrawList();
    static const char* const letters[] = {"x", "y", "z"};
    static const char* const lengths[] = {"m", "cm", "mm"};
    const std::string end = lengths[graph.magnetic ? graph.field.unit : graph.mat.unit];
    const bool formulas = std::any_of(cuts.begin(), cuts.end(), [&](const Expression* e) { return !cuts_[e->id].formula.empty(); });
    if (formulas) {                                          // solid and dashed
        const float w = 22 * scale_, y = a.y + pad * 0.7f + line / 2;
        float x = b.x - pad - ImGui::CalcTextSize("formula").x;
        list->AddText({x, a.y + pad * 0.7f}, color(t.dimText), "formula");
        styledLine(list, {{x - w - 5 * scale_, y}, {x - 5 * scale_, y}}, color(t.text), 1.6f * scale_, Style::Dashed);
        x -= w + 20 * scale_ + ImGui::CalcTextSize("calculated").x;
        list->AddText({x, a.y + pad * 0.7f}, color(t.dimText), "calculated");
        list->AddLine({x - w - 5 * scale_, y}, {x - 5 * scale_, y}, color(t.text), 2 * scale_);
    }

    const double range = log ? std::log10(y1 / y0) : y1 - y0;
    const float strips = cuts.size() <= 3 ? cuts.size() * (strip + 2 * scale_) + 3 * scale_ : 0;
    ImVec2 c = {a.x, a.y + pad + (formulas ? line : 0) + 7 * scale_}, d = {b.x - 1.6f * pad, b.y - pad - line - strips - 3 * scale_};
    std::vector<std::pair<double, std::string>> marks;
    if (log) { const int each = std::max(1, (int)std::ceil(range / std::max(2.0f, (d.y - c.y) / (26 * scale_)))); for (int k = 0; k <= std::lround(range); k += each) { const double v = y0 * std::pow(10, k); marks.push_back({v, withUnit(v, unit, 3)}); } }
    else {
        const double step = niceStep((y1 - y0) / std::max(2.0f, (d.y - c.y) / (30 * scale_)));
        const double most = std::max(std::fabs(y0), std::fabs(y1));
        for (double k = std::ceil(y0 / step - 1e-9); k * step <= y1 * (1 + 1e-12); k++) {
            const double v = k * step;
            // All of them with the prefix of the largest one
            const double size = most <= 0 || *unit == '\xC2' ? 1 : std::pow(1000.0, std::floor(std::log10(most * 1.0001) / 3));
            std::string name = withUnit(size, unit, 1);
            name = name.substr(std::min(name.size(), name.find(' ') + 1));
            marks.push_back({v, written(std::fabs(v) < 1e-9 * step ? 0 : v / size) + ' ' + name});
        }
    }
    float wide = 0;
    for (const auto& [v, s] : marks) wide = std::max(wide, ImGui::CalcTextSize(s.c_str()).x);
    c.x = a.x + 1.6f * pad + wide;
    const auto px = [&](double x) { return c.x + (float)((x - x0) / (x1 - x0)) * (d.x - c.x); };
    const auto py = [&](double v) { return d.y - (float)std::clamp(log ? std::log10(std::max(std::fabs(v), y0 * 1e-3) / y0) / range : (v - y0) / range, -0.02, 1.02) * (d.y - c.y); };
    for (const auto& [v, s] : marks) {
        list->AddLine({c.x, py(v)}, {d.x, py(v)}, color(t.text, v == 0 && !log ? 0.35f : 0.1f), scale_);
        list->AddText({c.x - 0.6f * pad - ImGui::CalcTextSize(s.c_str()).x, py(v) - line / 2}, color(t.dimText), s.c_str());
    }
    const double stepX = niceStep((x1 - x0) / std::max(2.0f, (d.x - c.x) / (62 * scale_)));
    const float foot = d.y + strips + 3 * scale_;
    const float endWide = ImGui::CalcTextSize(end.c_str()).x;
    for (double k = std::ceil(x0 / stepX - 1e-9); k * stepX <= x1 + 1e-9 * stepX; k++) {
        const float x = px(k * stepX);
        list->AddLine({x, c.y}, {x, d.y}, color(t.text, 0.1f), scale_);
        const std::string s = written(std::fabs(k * stepX) < 1e-9 * stepX ? 0 : k * stepX);
        const float w = ImGui::CalcTextSize(s.c_str()).x;
        if (x + w / 2 < d.x - endWide - 4 * scale_) list->AddText({x - w / 2, foot}, color(t.dimText), s.c_str());
    }
    list->AddText({d.x - endWide, foot}, color(t.dimText), end.c_str());

    // The place under the mouse
    ImGui::SetCursorScreenPos({c.x, c.y});
    ImGui::InvisibleButton("##hover", {d.x - c.x, d.y + strips - c.y});
    const bool hovered = ImGui::IsItemHovered();
    const double at = hovered ? x0 + (io.MousePos.x - c.x) / (d.x - c.x) * (x1 - x0) : NAN;
    list->PushClipRect({c.x, c.y - 2 * scale_}, {d.x, d.y + 2 * scale_}, true);
    for (const Expression* e : cuts) {
        const CutCurve& curve = cuts_[e->id];
        const ImU32 ink = color(colorOf(*e, t));
        const auto draw = [&](const std::vector<double>& v, int dash) {
            std::vector<ImVec2> points;
            const auto flush = [&] { if (points.size() > 1) dash == Style::Solid ? list->AddPolyline(points.data(), (int)points.size(), ink, 0, 2 * scale_) : styledLine(list, points, color(glm::mix(colorOf(*e, t), t.text, 0.55f)), 1.6f * scale_, dash); points.clear(); };
            for (int i = 0; i < SAMPLES; i++) if (std::isfinite(v[i])) points.push_back({px(across(e, (double)i / (SAMPLES - 1))), py(v[i])}); else flush();
            flush();
        };
        draw(curve.value, Style::Solid);
        if (!curve.formula.empty()) draw(curve.formula, Style::Dashed);
    }
    list->PopClipRect();
    // The colors that each cut goes through
    if (strips > 0) for (size_t k = 0; k < cuts.size(); k++) {
        const CutCurve& curve = cuts_[cuts[k]->id];
        const float y = d.y + 3 * scale_ + k * (strip + 2 * scale_);
        for (int i = 0; i + 1 < SAMPLES; i += 2) {
            const double v = curve.value[i];
            if (!std::isfinite(v)) continue;
            double p;
            if (graph.magnetic) p = scale3D_.part(std::fabs(v));
            else if (graph.mat.space) p = solidScale_.part(solidScale_.colors < 0 ? std::fabs(v) : v);
            else if (painting_ && graph.mat.show == 0 && painting_->high > painting_->low && !painting_->both) p = ((part ? std::fabs(v) : v) - painting_->low) / (painting_->high - painting_->low);
            else p = log ? std::log10(std::max(std::fabs(v), y0) / y0) / range : (std::fabs(v)) / std::max(std::fabs(y0), std::fabs(y1));
            const float left = px(across(cuts[k], (double)i / (SAMPLES - 1))), right = px(across(cuts[k], std::min(1.0, (i + 2.0) / (SAMPLES - 1))));
            list->AddRectFilled({std::min(left, right), y}, {std::max(left, right) + 0.5f, y + strip}, color(!graph.magnetic && graph.mat.space ? scaleColor(solidScale_, p) : strengthColor(std::clamp(p, 0.0, 1.0))));
        }
        if (cuts.size() > 1) list->AddCircleFilled({d.x + 7 * scale_, y + strip / 2}, 3 * scale_, color(colorOf(*cuts[k], t)));
    }
    cutHover_ = at;
    if (hovered) {
        list->AddLine({io.MousePos.x, c.y}, {io.MousePos.x, d.y}, color(t.text, 0.4f), scale_);
        ImGui::BeginTooltip();
        ImGui::TextDisabled("%s = %s %s", axis < 0 ? "s" : letters[axis], written(at).c_str(), end.c_str());
        for (const Expression* e : cuts) {
            const double from = across(e, 0), s = (at - from) / (across(e, 1) - from);
            if (!(s >= 0 && s <= 1)) continue;
            const int i = (int)std::lround(s * (SAMPLES - 1));
            const CutCurve& curve = cuts_[e->id];
            if (!std::isfinite(curve.value[i])) continue;
            const ImVec2 p = {px(across(e, (double)i / (SAMPLES - 1))), py(curve.value[i])}, q = pixel(e->cut->from + (e->cut->to - e->cut->from) * s);
            list->AddCircleFilled(p, 5 * scale_, color(t.panel)); list->AddCircleFilled(p, 3.6f * scale_, color(colorOf(*e, t)));
            scene->AddCircleFilled(q, 7 * scale_, color(t.background())); scene->AddCircleFilled(q, 5 * scale_, color(colorOf(*e, t)));
            const ImVec2 m = ImGui::GetCursorScreenPos();
            ImGui::GetWindowDrawList()->AddCircleFilled({m.x + 4 * scale_, m.y + line / 2}, 4 * scale_, color(colorOf(*e, t)));
            ImGui::SetCursorPosX(ImGui::GetCursorPosX() + 14 * scale_);
            std::string text = std::string(names[part]) + " = " + withUnit(curve.value[i], unit, 4);
            if (!curve.formula.empty() && std::isfinite(curve.formula[i])) text += "   formula " + withUnit(curve.formula[i], unit, 4);
            ImGui::TextUnformatted(text.c_str());
        }
        ImGui::EndTooltip();
    }
    ImGui::End();
}
