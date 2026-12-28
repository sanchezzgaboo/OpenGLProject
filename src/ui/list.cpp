// The list of expressions: each line, its slider, its result and the menu of its style
#include "ui/ui.h"
#include "ui/tools.h"

#include "imgui_internal.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

void styledLine(ImDrawList* list, const std::vector<ImVec2>& points, ImU32 color, float width, int dash) {
    if (dash != Style::Dashed && dash != Style::Dotted) {
        // Dear ImGui extends a sharp corner until both sides meet, so a triangle wave would look taller. Two softer turns do not
        std::vector<ImVec2> soft;
        soft.reserve(points.size() + 16);
        for (size_t i = 0; i < points.size(); i++) {
            const glm::vec2 p(points[i].x, points[i].y);
            if (i > 0 && i + 1 < points.size()) {
                const glm::vec2 a = p - glm::vec2(points[i - 1].x, points[i - 1].y), b = glm::vec2(points[i + 1].x, points[i + 1].y) - p;
                const float la = glm::length(a), lb = glm::length(b);
                if (la > 0.01f && lb > 0.01f && glm::dot(a, b) < 0) {
                    glm::vec2 m = a / la + b / lb;
                    const float lm = glm::length(m);
                    m = lm > 1e-3f ? m / lm : glm::vec2(-a.y, a.x) / la;
                    soft.push_back({p.x - 0.2f * m.x, p.y - 0.2f * m.y}); soft.push_back({p.x + 0.2f * m.x, p.y + 0.2f * m.y});
                    continue;
                }
            }
            soft.push_back(points[i]);
        }
        list->AddPolyline(soft.data(), (int)soft.size(), color, 0, width);
        return;
    }
    const bool dots = dash == Style::Dotted;
    const float period = width * (dots ? 2.2f : 5.0f), full = width * (dots ? 0 : 3.0f);
    float before = 0;                                    // length of the line until here
    for (size_t i = 1; i < points.size(); i++) {
        const ImVec2 a = points[i - 1], b = points[i];
        const float length = std::hypot(b.x - a.x, b.y - a.y);
        if (length <= 0 || length > 1e5f) continue;
        const auto at = [&](float s) { const float t = std::clamp((s - before) / length, 0.0f, 1.0f); return ImVec2(a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t); };
        for (float s = std::ceil((before - full) / period) * period; s < before + length; s += period) {
            if (dots) { if (s >= before) list->AddCircleFilled(at(s), width / 2, color); }
            else if (s + full > before) list->AddLine(at(std::max(s, before)), at(std::min(s + full, before + length)), color, width);
        }
        before += length;
    }
}

// x_12 needs braces to keep the subscript together
static std::string latexName(const std::string& name) {
    const size_t mark = name.find('_');
    return mark == std::string::npos ? name : name.substr(0, mark) + "_{" + name.substr(mark + 1) + "}";
}

void UI::rows() {
    ImDrawList* list = ImGui::GetWindowDrawList();
    const ImVec2 mouse = ImGui::GetIO().MousePos;
    const float width = ImGui::GetContentRegionAvail().x, top = ImGui::GetCursorScreenPos().y;
    std::vector<float> middle(graph.expressions.size() + 1);
    const int dragging = dragId_;                        // it can also start in one of the lines below
    int dragged = -1;
    for (int i = 0; i < (int)graph.expressions.size(); i++) {
        const ImVec2 start = ImGui::GetCursorScreenPos();
        const int id = graph.expressions[i].id;
        if (id == dragId_) {                             // only its place. It is drawn at the end, over the others
            dragged = i;
            const float height = fields_[id].height;
            list->AddRectFilled(start, {start.x + width, start.y + height}, color(theme_.text, 0.05f));
            ImGui::Dummy({1, height});
            ImGui::SetCursorScreenPos({start.x, start.y + height});
            continue;
        }
        if (!row(i, width)) {
            graph.expressions.erase(graph.expressions.begin() + i);
            if (graph.expressions.empty()) graph.add("");
            const int next = std::max(i - 1, 0);
            activeId_ = focusId_ = caretId_ = graph.expressions[next].id;
            changed_ = true;
            break;
        }
        fields_[id].height = ImGui::GetCursorScreenPos().y - start.y;
        middle[i] = start.y + fields_[id].height / 2;
    }
    if (dragged < 0) { if (dragging) dragId_ = 0; return; }
    const ImVec2 end = ImGui::GetCursorScreenPos();
    const float height = fields_[dragId_].height, y = std::clamp(mouse.y - grab_, top - 8 * scale_, end.y - height + 8 * scale_);
    for (int i = 4; i > 0; i--) list->AddRectFilled({end.x, y - i * 2 * scale_}, {end.x + width, y + height + i * 2 * scale_}, IM_COL32(0, 0, 0, 16), 6 * scale_);
    list->AddRectFilled({end.x, y}, {end.x + width, y + height}, color(theme_.window));
    ImGui::SetCursorScreenPos({end.x, y});
    row(dragged, width);
    ImGui::SetCursorScreenPos(end);
    ImGui::Dummy({0, 0});
    ImGui::SetCursorScreenPos(end);
    // The other lines leave their place when the edge of this one passes over their middle
    int to = dragged;
    while (to > 0 && y < middle[to - 1]) to--;
    if (to == dragged) while (to + 1 < (int)graph.expressions.size() && y + height > middle[to + 1]) to++;
    if (to != dragged) { graph.move(dragged, to); changed_ = true; }
    const float edge = 36 * scale_, low = ImGui::GetWindowPos().y, high = low + ImGui::GetWindowHeight(), speed = 700 * scale_ * ImGui::GetIO().DeltaTime;
    if (mouse.y < low + edge) ImGui::SetScrollY(ImGui::GetScrollY() - speed);
    if (mouse.y > high - edge) ImGui::SetScrollY(ImGui::GetScrollY() + speed);
    pressing_ = true;
    if (!ImGui::IsMouseDown(ImGuiMouseButton_Left)) { dragId_ = 0; saveRequest_ = true; }
}

// The left side of a line. True after a click. A drag moves the line, and holding it opens its style
bool UI::handle(const Expression& e, float width, float height, float top, bool styled) {
    const bool clicked = ImGui::InvisibleButton("##handle", {width, height});
    if (ImGui::IsItemHovered() || dragId_ == e.id) ImGui::SetMouseCursor(dragId_ == e.id ? ImGuiMouseCursor_ResizeAll : ImGuiMouseCursor_Hand);
    if (ImGui::IsItemActivated()) { held_ = false; grab_ = ImGui::GetIO().MousePos.y - top; }
    if (ImGui::IsItemActive() && !held_ && !dragId_) {
        pressing_ = true;
        if (ImGui::IsMouseDragging(ImGuiMouseButton_Left, 5 * scale_)) dragId_ = e.id;
        else if (styled && ImGui::GetIO().MouseDownDuration[0] > 0.35f) { held_ = true; ImGui::OpenPopup("style"); }
    }
    if (styled && ImGui::IsItemClicked(ImGuiMouseButton_Right)) ImGui::OpenPopup("style");
    return clicked && !held_ && !dragId_;
}

// Circle with one color, or with some of a color that changes
static void disc(ImDrawList* list, ImVec2 c, float r, glm::vec3 tint, const std::vector<glm::vec3>& shades, float alpha) {
    if (shades.empty()) { list->AddCircleFilled(c, r, color(tint, alpha)); return; }
    const int n = (int)shades.size();
    for (int i = 0; i < n; i++) {
        list->PushClipRect({std::floor(c.x - r + 2 * r * i / n), c.y - r - 1}, {std::floor(c.x - r + 2 * r * (i + 1) / n) + (i == n - 1), c.y + r + 1}, true);
        list->AddCircleFilled(c, r, color(shades[i], alpha));
        list->PopClipRect();
    }
}

static void swatch(ImDrawList* list, ImVec2 a, ImVec2 b, glm::vec3 tint, const std::vector<glm::vec3>& shades, float rounding) {
    if (shades.empty()) { list->AddRectFilled(a, b, color(tint), rounding); return; }
    const int n = (int)shades.size();
    for (int i = 0; i < n; i++)
        list->AddRectFilled({a.x + (b.x - a.x) * i / n, a.y}, {a.x + (b.x - a.x) * (i + 1) / n, b.y}, color(shades[i]), rounding,
                            i == 0 ? ImDrawFlags_RoundCornersLeft : i == n - 1 ? ImDrawFlags_RoundCornersRight : ImDrawFlags_RoundCornersNone);
}

// White, or black over a very light color
static ImU32 inkOver(glm::vec3 c) { return glm::dot(c, glm::vec3(0.3f, 0.59f, 0.11f)) > 0.82f ? IM_COL32(20, 22, 26, 255) : IM_COL32_WHITE; }

// What the expression draws, with its color and its kind of line
void UI::icon(ImDrawList* list, const Expression& e, float x, float y) {
    const ImVec2 c = {x, y};
    const float r = 11 * scale_, thick = 1.9f * scale_;
    const glm::vec3 tint = colorOf(e, theme_);
    if (!e.visible) { list->AddCircle(c, r - scale_, color(tint, 0.7f), 0, 1.8f * scale_); return; }
    const ImU32 ink = inkOver(tint);
    if (e.inequality) {
        const float a = -0.7854f, s = 0.7071f * r;
        disc(list, c, r, tint, e.shades, 0.45f);
        if (e.style.fill && e.shades.empty()) { list->PathArcTo(c, r, a, a + 3.14159f, 24); list->PathFillConvex(color(tint)); }
        if (e.style.lines) styledLine(list, {{c.x - s, c.y + s}, {c.x + s, c.y - s}}, ink, thick, dashOf(e));
        return;
    }
    disc(list, c, r, tint, e.shades, 1);
    if (!e.style.lines) return;
    if (e.kind == Kind::Stem) {
        const float heights[] = {0.35f, 0.75f, 0.5f};
        for (int i = 0; i < 3; i++) {
            const ImVec2 foot = {c.x + (i - 1) * 0.42f * r, c.y + 0.45f * r}, tip = {foot.x, foot.y - heights[i] * 1.2f * r};
            list->AddLine(foot, tip, ink, 1.4f * scale_);
            list->AddCircleFilled(tip, 1.9f * scale_, ink);
        }
        return;
    }
    if (e.kind == Kind::Cut) {
        const ImVec2 a = {c.x - 0.52f * r, c.y + 0.3f * r}, b = {c.x + 0.52f * r, c.y - 0.3f * r};
        list->AddLine(a, b, ink, thick);
        for (const ImVec2& p : {a, b}) list->AddCircleFilled(p, 0.2f * r, ink);
        return;
    }
    if (e.kind == Kind::Part) {
        const std::string part = e.start.at("part");
        const float k = 0.48f * r;
        if (part == "coil") for (const float x : {-1.0f, 0.0f, 1.0f}) list->AddEllipse({c.x + x * 0.62f * k, c.y}, {0.42f * k, 0.95f * k}, ink, 0.25f, 0, 1.4f * scale_);
        else if (part == "core") list->AddRect({c.x - k, c.y - k}, {c.x + k, c.y + k}, ink, 0, 0, 3.2f * scale_);
        else if (part == "cylinder") list->AddCircle(c, 0.9f * k, ink, 0, 2.4f * scale_);
        else list->AddRectFilled({c.x - k, c.y - 0.7f * k}, {c.x + k, c.y + 0.7f * k}, ink);
        return;
    }
    if (e.kind == Kind::Point || e.kind == Kind::Extremes || e.kind == Kind::Answers) { list->AddCircleFilled(c, 0.34f * r, ink); return; }
    if (e.kind == Kind::Field) {
        const ImVec2 a = {c.x - 0.5f * r, c.y + 0.5f * r}, b = {c.x + 0.5f * r, c.y - 0.5f * r};
        list->AddLine(a, b, ink, thick);
        list->AddTriangleFilled({b.x + 0.1f * r, b.y - 0.1f * r}, {b.x - 0.5f * r, b.y + 0.02f * r}, {b.x - 0.02f * r, b.y + 0.5f * r}, ink);
        return;
    }
    std::vector<ImVec2> wave;
    for (int i = 0; i <= 24; i++) { const float t = i / 12.0f - 1; wave.push_back({c.x + 0.66f * r * t, c.y - 0.36f * r * std::sin(3.14159f * t)}); }
    styledLine(list, wave, ink, thick, dashOf(e));
}

bool UI::toggle(const char* id, bool& value) {
    const float height = 20 * scale_, width = 38 * scale_;
    const ImVec2 p = ImGui::GetCursorScreenPos();
    const bool changed = ImGui::InvisibleButton(id, {width, height});
    if (changed) value = !value;
    ImDrawList* list = ImGui::GetWindowDrawList();
    list->AddRectFilled(p, {p.x + width, p.y + height}, value ? color(theme_.palette[settings.accent]) : color(theme_.dimText, ImGui::IsItemHovered() ? 0.6f : 0.4f), height / 2);
    list->AddCircleFilled({p.x + (value ? width - height / 2 : height / 2), p.y + height / 2}, height / 2 - 3 * scale_, IM_COL32_WHITE);
    return changed;
}

// A thin line with a ball. The text, if any, goes at its right side, in the space "room"
bool UI::track(const char* id, double& value, double low, double high, float width, const char* text, float room) {
    const ImVec2 p = ImGui::GetCursorScreenPos();
    const float height = ImGui::GetFrameHeight(), end = 8 * scale_, length = std::max(width - room - 2 * end, 1.0f), y = p.y + height / 2, radius = 6 * scale_;
    const auto place = [&](double v) { return p.x + end + length * (float)std::clamp((v - low) / (high - low), 0.0, 1.0); };
    ImGui::InvisibleButton(id, {width, height});
    const bool active = ImGui::IsItemActive(), hovered = ImGui::IsItemHovered();
    const float mouse = ImGui::GetIO().MousePos.x;
    if (ImGui::IsItemActivated()) grab_ = std::fabs(mouse - place(value)) <= radius + 2 * scale_ ? mouse - place(value) : 0;
    const double before = value;
    // Without a movement the value stays, although it is not a whole number of pixels
    if (active && (ImGui::GetIO().MouseDelta.x != 0 || (ImGui::IsItemActivated() && grab_ == 0 && mouse != place(value))))
        value = low + (high - low) * std::clamp((double)(mouse - grab_ - p.x - end) / length, 0.0, 1.0);
    if (value != before) ImGui::MarkItemEdited(ImGui::GetItemID());
    ImDrawList* list = ImGui::GetWindowDrawList();
    const glm::vec3 accent = theme_.palette[settings.accent];
    const float half = std::max(0.75f * scale_, 0.5f);
    list->AddRectFilled({p.x + end, y - half}, {p.x + end + length, y + half}, color(theme_.text, hovered || active ? 0.5f : 0.35f));
    if (low < 0 && high > 0) list->AddLine({place(0), y - 4 * scale_}, {place(0), y + 4 * scale_}, color(theme_.text, 0.35f), 2 * half);
    list->AddCircleFilled({place(value), y}, radius + (active ? 1.5f : hovered ? 1 : 0) * scale_, color(accent));
    if (text) list->AddText({p.x + width - room + 6 * scale_, y - ImGui::GetFontSize() / 2}, color(theme_.text), text);
    return value != before;
}

static const char* const ANIMATIONS[] = {"Back and forth", "Again from the start", "Only once", "Without an end"};

static void animationIcon(ImDrawList* list, Animation mode, ImVec2 c, float r, ImU32 ink, float thick) {
    const auto arrow = [&](float x0, float x1, float y) {
        const float side = x1 > x0 ? 1.0f : -1.0f, head = 0.42f * r;
        list->AddLine({x0, y}, {x1, y}, ink, thick);
        const ImVec2 tip[] = {{x1 - side * head, y - head}, {x1, y}, {x1 - side * head, y + head}};
        list->AddPolyline(tip, 3, ink, 0, thick);
    };
    switch (mode) {
    case Animation::Bounce: arrow(c.x - r, c.x + r, c.y - 0.45f * r); arrow(c.x + r, c.x - r, c.y + 0.45f * r); break;
    case Animation::Repeat: {
        const float a = 5.4f, k = 0.8f * r;
        list->PathArcTo(c, k, 0.3f, a, 24); list->PathStroke(ink, 0, thick);
        const ImVec2 e = {c.x + k * std::cos(a), c.y + k * std::sin(a)};
        const ImVec2 tip[] = {{e.x - 0.62f * r, e.y + 0.02f * r}, {e.x + 0.06f * r, e.y + 0.06f * r}, {e.x + 0.1f * r, e.y - 0.62f * r}};
        list->AddPolyline(tip, 3, ink, 0, thick);
        break;
    }
    case Animation::Once: arrow(c.x - r, c.x + 0.55f * r, c.y); list->AddLine({c.x + 0.95f * r, c.y - 0.6f * r}, {c.x + 0.95f * r, c.y + 0.6f * r}, ink, thick); break;
    case Animation::Forever: arrow(c.x - r, c.x + 0.45f * r, c.y); arrow(c.x + 0.45f * r, c.x + r, c.y); break;
    }
}

void UI::animationMenu(Expression& e) {
    if (!ImGui::BeginPopup("animation")) return;
    const Theme& t = theme_;
    ImDrawList* list = ImGui::GetWindowDrawList();
    const ImVec2 size = {46 * scale_, 36 * scale_};
    ImGui::TextUnformatted("Movement");
    for (int i = 0; i < 4; i++) {
        if (i) ImGui::SameLine(0, 5 * scale_);
        ImGui::PushID(i);
        const bool selected = (int)e.animation == i;
        const ImVec2 p = ImGui::GetCursorScreenPos();
        if (selected) ImGui::PushStyleColor(ImGuiCol_Button, vec(t.palette[settings.accent], 0.35f));
        if (ImGui::Button("##mode", size)) { e.animation = (Animation)i; saveRequest_ = true; if (e.playing) graph.play(e, true); }
        if (selected) ImGui::PopStyleColor();
        tooltip(ANIMATIONS[i]);
        animationIcon(list, (Animation)i, {p.x + size.x / 2, p.y + size.y / 2}, 9 * scale_, color(selected ? t.title : t.text), 1.7f * scale_);
        ImGui::PopID();
    }
    static const double speeds[] = {0.05, 0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 5, 10, 20};
    const int last = (int)std::size(speeds) - 1;
    int now = 0;
    for (int i = 0; i <= last; i++) if (std::fabs(speeds[i] - e.speed) < std::fabs(speeds[now] - e.speed)) now = i;
    ImGui::AlignTextToFramePadding();
    ImGui::TextUnformatted("Speed");
    ImGui::SameLine(0, 24 * scale_);
    if (ImGui::Button("-", {30 * scale_, 0}) && now > 0) { e.speed = speeds[now - 1]; saveRequest_ = true; }
    tooltip("Slower");
    const float x = ImGui::GetItemRectMax().x, box = 58 * scale_;
    char text[32];
    std::snprintf(text, sizeof text, "%gx", e.speed);
    ImGui::SameLine(0, 0);
    ImGui::SetCursorScreenPos({x + (box - ImGui::CalcTextSize(text).x) / 2, ImGui::GetCursorScreenPos().y});
    ImGui::TextUnformatted(text);
    ImGui::SameLine(0, 0);
    ImGui::SetCursorScreenPos({x + box, ImGui::GetCursorScreenPos().y});
    if (ImGui::Button("+", {30 * scale_, 0}) && now < last) { e.speed = speeds[now + 1]; saveRequest_ = true; }
    tooltip("Faster");
    if (ImGui::IsKeyPressed(ImGuiKey_Escape)) ImGui::CloseCurrentPopup();
    ImGui::EndPopup();
}

void UI::styleMenu(Expression& e, float y) {
    ImGui::SetNextWindowPos({area_.x + 8 * scale_, y}, ImGuiCond_Appearing);
    if (!ImGui::BeginPopup("style")) return;
    if (ImGui::IsWindowAppearing()) picking_ = false;
    const Theme& t = theme_;
    const glm::vec3 accent = t.palette[settings.accent];
    ImDrawList* list = ImGui::GetWindowDrawList();
    const bool solid = e.kind == Kind::Surface || e.kind == Kind::Implicit3D || e.kind == Kind::Patch;
    const float full = 262 * scale_, box = 62 * scale_, label = 62 * scale_, gap = 6 * scale_;
    Style& s = e.style;
    const auto title = [&](const char* name, const char* id, bool& on) {
        ImGui::AlignTextToFramePadding();
        ImGui::TextUnformatted(name);
        ImGui::SameLine(ImGui::GetCursorStartPos().x + full - 38 * scale_);
        ImGui::SetCursorPosY(ImGui::GetCursorPosY() + (ImGui::GetFrameHeight() - 20 * scale_) / 2);
        if (toggle(id, on)) changed_ = true;
    };
    // The number can also be the name of a slider
    const auto amount = [&](const char* name, std::string& text, double value, double high, const char* help) {
        ImGui::PushID(name);
        ImGui::AlignTextToFramePadding();
        ImGui::TextDisabled("%s", name);
        ImGui::SameLine(ImGui::GetCursorStartPos().x + label, 0);
        const auto write = [&](double v) { char number[32]; std::snprintf(number, sizeof number, "%.3g", v); return std::string(number); };
        if (track("##track", value, 0, high, full - label - box - gap)) { text = write(std::round(value / high * 100) * high / 100); changed_ = true; }
        ImGui::SameLine(0, gap);
        ImGui::SetNextItemWidth(box);
        char buffer[64];
        std::snprintf(buffer, sizeof buffer, "%s", text.c_str());
        if (ImGui::InputTextWithHint("##text", write(value).c_str(), buffer, sizeof buffer)) { text = buffer; changed_ = true; }
        tooltip(help);
        ImGui::PopID();
    };
    title(solid ? "Surface" : "Lines", "##lines", s.lines);
    if (solid) tooltip("Lines on the surface");
    if (s.lines || solid) amount("Opacity", s.opacity, e.opacity, 1, "From 0 to 1. It can be the name of a slider");
    if (s.lines && !solid) {
        amount("Width", s.width, e.lineWidth < 0 ? settings.lineWidth : e.lineWidth, 10, "In pixels. It can be the name of a slider");
        const float width = (full - 2 * gap) / 3, height = 34 * scale_;
        const char* const names[] = {"", "Solid", "Dashed", "Dotted"};
        for (int i = Style::Solid; i <= Style::Dotted; i++) {
            if (i > Style::Solid) ImGui::SameLine(0, gap);
            ImGui::PushID(i);
            const bool selected = dashOf(e) == i;
            const ImVec2 p = ImGui::GetCursorScreenPos();
            if (selected) ImGui::PushStyleColor(ImGuiCol_Button, vec(accent, 0.35f));
            // The one that it had without a choice stays automatic, and changes when < changes to <=
            if (ImGui::Button("##dash", {width, height})) { s.dash = i == (e.strict ? Style::Dashed : Style::Solid) ? Style::Automatic : i; saveRequest_ = true; }
            if (selected) ImGui::PopStyleColor();
            tooltip(names[i]);
            const float inset = 14 * scale_, middle = p.y + height / 2;
            styledLine(list, {{p.x + inset, middle}, {p.x + width - inset, middle}}, color(selected ? t.title : t.text), 2.8f * scale_, i);
            ImGui::PopID();
        }
    }
    if (e.inequality && !solid) {
        ImGui::Separator();
        title("Fill", "##fill", s.fill);
        if (s.fill) amount("Opacity", s.fillOpacity, e.fillOpacity < 0 ? settings.regionOpacity : e.fillOpacity, 1, "From 0 to 1. It can be the name of a slider");
    }
    ImGui::Separator();

    const int columns = 8;
    const float size = (full - (columns - 1) * gap) / columns, rounding = 5 * scale_;
    int count = 0;
    const auto tile = [&](glm::vec3 tint, const std::vector<glm::vec3>& shades, bool selected, const char* sign) {
        if (count % columns) ImGui::SameLine(0, gap);
        ImGui::PushID(count++);
        const ImVec2 a = ImGui::GetCursorScreenPos(), b = {a.x + size, a.y + size};
        const bool clicked = ImGui::InvisibleButton("##tile", {size, size});
        if (ImGui::IsItemHovered()) { list->AddRect({a.x - 2 * scale_, a.y - 2 * scale_}, {b.x + 2 * scale_, b.y + 2 * scale_}, color(t.text, 0.6f), rounding + 2 * scale_, 0, 1.5f * scale_); ImGui::SetMouseCursor(ImGuiMouseCursor_Hand); }
        swatch(list, a, b, tint, shades, rounding);
        const float mark = 0.52f * size;
        if (selected) ImGui::RenderCheckMark(list, {a.x + (size - mark) / 2, a.y + (size - mark) / 2}, inkOver(tint), mark);
        else if (sign) { const ImVec2 w = ImGui::CalcTextSize(sign); list->AddText({a.x + (size - w.x) / 2, a.y + (size - w.y) / 2}, color(t.text), sign); }
        ImGui::PopID();
        return clicked;
    };
    const bool named = !s.colorName.empty(), custom = !named && s.custom >= 0;
    for (int i = 0; i < PALETTE_SIZE; i++)
        if (tile(t.palette[i], {}, !named && !custom && e.color == i, nullptr)) { e.color = i; s.custom = -1; s.colorName.clear(); picking_ = false; changed_ = true; }
    if (tile(s.custom >= 0 ? fromHex(s.custom) : t.fieldHovered, {}, custom, s.custom >= 0 ? nullptr : "+")) {
        picking_ = !picking_ || !custom;
        if (s.custom < 0) s.custom = toHex(colorOf(e, t));
        s.colorName.clear();
        changed_ = true;
    }
    tooltip("Any other color");
    if (picking_) {
        glm::vec3 c = fromHex(std::max(s.custom, 0));
        ImGui::SetNextItemWidth(full);
        if (ImGui::ColorPicker3("##picker", &c.x, ImGuiColorEditFlags_NoSidePreview | ImGuiColorEditFlags_NoSmallPreview | ImGuiColorEditFlags_NoLabel | ImGuiColorEditFlags_DisplayRGB | ImGuiColorEditFlags_DisplayHex)) {
            s.custom = toHex(glm::clamp(c, 0.0f, 1.0f)); s.colorName.clear(); changed_ = true;
        }
    }
    // The colors that are written in the list
    count = 100 - 100 % columns + (100 % columns ? columns : 0);
    bool any = false;
    for (const Expression& c : graph.expressions) {
        if (c.kind != Kind::Color || !c.tint) continue;
        any = true;
        if (tile(*c.tint, c.shades, s.colorName == c.name, nullptr)) { s.colorName = c.name; picking_ = false; changed_ = true; }
        tooltip(c.name.c_str());
    }
    if (!any) {
        ImGui::PushFont(nullptr, ImGui::GetStyle().FontSizeBase * 0.86f);
        ImGui::TextDisabled("Write C = rgb(86, 101, 179) in the list\nto add your own colors here");
        ImGui::PopFont();
    }
    ImGui::Separator();
    if (ImGui::Button("How it is calculated", {full, 0})) { explainLine(e.id); ImGui::CloseCurrentPopup(); }
    tooltip("Its steps with your numbers, or the method that the program uses for it (Ctrl + H for the line that you are writing)");
    if (ImGui::IsKeyPressed(ImGuiKey_Escape)) ImGui::CloseCurrentPopup();
    ImGui::EndPopup();
}

// The formula of the integrals and derivatives of the line
// which: 0 for the formula, 1 for the numbers
void UI::solutionRow(const Expression& e, const std::string& latex, const char* sign, int which, float width) {
    std::vector<Solution>& all = fields_[e.id].solutions;
    if ((int)all.size() <= which) all.resize(which + 1);
    Solution& f = all[which];
    if (f.text != latex) { f.text = latex; f.solution.set(sign + latex); }
    MathView view = mathView();
    view.limits = false;                       // there is nothing to fill in an answer
    float size = formulaSize() * 0.92f;
    view.layout(f.solution, size);
    if (which == 0 && f.solution.root().width > 4 * width) return;     // only its start would be seen, such as the bar of an absolute value
    // A long one is smaller, until it is difficult to read
    if (const float w = f.solution.root().width; w > width) { size *= std::max(width / w, 0.72f); view.layout(f.solution, size); }
    const MathBlock& b = f.solution.root();
    const ImVec2 p = ImGui::GetCursorScreenPos();
    const float gap = 3 * scale_, height = b.ascent + b.descent + 2 * gap;
    ImGui::PushID(which);
    if (ImGui::InvisibleButton("##solution", {width, height})) ImGui::SetClipboardText(latex.c_str());
    ImDrawList* list = ImGui::GetWindowDrawList();
    if (ImGui::IsItemHovered()) list->AddRectFilled(p, {p.x + width, p.y + height}, color(theme_.text, 0.06f), 4 * scale_);
    list->PushClipRect(p, {p.x + width, p.y + height}, true);
    view.draw(list, f.solution, {p.x, p.y + gap + b.ascent}, 0.85f);
    list->PopClipRect();
    if (ImGui::IsItemHovered(ImGuiHoveredFlags_ForTooltip) && ImGui::BeginTooltip()) {
        if (b.width > width) {
            const ImVec2 q = ImGui::GetCursorScreenPos();
            view.draw(ImGui::GetWindowDrawList(), f.solution, {q.x, q.y + b.ascent});
            ImGui::Dummy({b.width, b.ascent + b.descent});
        }
        ImGui::TextDisabled("Click to copy it as LaTeX");
        ImGui::EndTooltip();
    }
    ImGui::PopID();
}

std::string UI::suggestion(const Expression& e, int index) const {
    if (index != 0 || graph.expressions.size() != 1 || !e.blank()) return "";
    return graph.motor ? "A(u) = \\cos(u)" : graph.wave ? (graph.tl.evolves ? "V(t) = \\left\\{t<2:1,0\\right\\}" : "Z(x) = 50") : graph.quantum ? (graph.quant.space == QuantumOptions::Atom ? "V(r) = -\\frac{1}{r}" : graph.quant.space == QuantumOptions::Plane ? "V(x, y) = \\frac{x^2+y^2}{2}" : "V(x) = \\frac{x^2}{2}") : graph.materials ? "1<x<3\\left\\{0<y<2\\right\\}" : graph.simulate ? "u_t = 0.1u_{xx}" : graph.antenna ? "(0, 0, t)" : graph.magnetic ? "(cos(t), sin(t), 0)" : graph.is3D ? "z = sin(x) + cos(y)" : "y = x^2";
}

bool UI::row(int index, float width) {
    Expression& e = graph.expressions[index];
    const Theme& t = theme_;
    ImDrawList* list = ImGui::GetWindowDrawList();
    bool keep = true;
    ImGui::PushID(e.id);
    const ImVec2 start = ImGui::GetCursorScreenPos();
    const float side = 44 * scale_, close = 32 * scale_;
    // The row is as high as its formula
    MathView view = mathView();
    view.limits = focused_ == e.id;
    // The name of a part is only a text
    const bool part = e.isPart() || e.isTable();
    static Field none;
    Field& f = part ? none : field(e);
    if (part && focusId_ == e.id) { activeId_ = e.id; focusId_ = 0; }
    view.layout(f.math, formulaSize());
    const float up = f.math.root().ascent + 13 * scale_, down = f.math.root().descent + 11 * scale_, line = up + down;
    const float baseline = std::round(start.y + up), middle = baseline - 5 * scale_;
    const bool draws = e.drawn();

    // The left side: what it draws, or the button of its slider
    bool toggled = false;
    const JobPtr job = jobOf(e);
    if (job && job->seconds() > 0.1) {
        toggled = handle(e, side, line, start.y, draws) && draws;
        const float progress = job->progress();
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_ForTooltip)) {
            if (progress > 0) ImGui::SetTooltip("Calculating: %d%%", std::min((int)(progress * 100), 99));
            else ImGui::SetTooltip("Calculating");
        }
        const ImVec2 c = {start.x + side / 2, middle};
        const float turn = (float)std::fmod(ImGui::GetTime() * 5.5, 6.283185), radius = 9 * scale_;
        list->AddCircle(c, radius, color(t.text, 0.15f), 0, 2.5f * scale_);
        list->PathArcTo(c, radius, turn, turn + 1.7f, 16);
        list->PathStroke(color(colorOf(e, t)), 0, 2.5f * scale_);
    } else if (draws) {
        toggled = handle(e, side, line, start.y, true);
        if (!dragId_) tooltip("Click: show or hide\nHold, or right click: color and style\nDrag: move the line");
        icon(list, e, start.x + side / 2, middle);
    } else if (e.kind == Kind::Slider) {
        if (handle(e, side, line, start.y, false)) graph.play(e, !e.playing);
        if (!dragId_) tooltip(e.playing ? "Stop" : "Move it automatically");
        const ImVec2 c = {start.x + side / 2, middle};
        const float r = 4.6f * scale_;
        const ImU32 ink = color(e.playing || ImGui::IsItemHovered() ? t.palette[settings.accent] : t.text, e.playing || ImGui::IsItemHovered() ? 1.0f : 0.75f);
        list->AddCircle(c, 11 * scale_, ink, 0, 1.6f * scale_);
        if (e.playing) for (const float x : {-0.62f, 0.62f}) list->AddRectFilled({c.x + x * r - 1.3f * scale_, c.y - r}, {c.x + x * r + 1.3f * scale_, c.y + r}, ink);
        else list->AddTriangleFilled({c.x - r * 0.7f, c.y - r}, {c.x - r * 0.7f, c.y + r}, {c.x + r * 1.1f, c.y}, ink);
    } else {
        handle(e, side, line, start.y, false);
        if (e.kind == Kind::Color && e.tint) {
            const float half = 11 * scale_;
            swatch(list, {start.x + side / 2 - half, middle - half}, {start.x + side / 2 + half, middle + half}, *e.tint, e.shades, 5 * scale_);
            if (!dragId_) tooltip("Hold the icon of another line, or right click it, to use this color");
        } else {
            const std::string number = std::to_string(index + 1);
            const ImVec2 size = ImGui::CalcTextSize(number.c_str());
            list->AddText({start.x + (side - size.x) / 2, middle - size.y / 2}, color(t.text, 0.45f), number.c_str());
        }
    }
    if (toggled) { e.visible = !e.visible; changed_ = true; }
    styleMenu(e, start.y);

    // Formula
    const ImVec2 origin = {start.x + side + 6 * scale_, baseline};
    const float visible = width - side - close - 12 * scale_;
    ImGui::SetCursorScreenPos({start.x + side, start.y});
    if (part) {
        static const std::map<std::string, const char*> usual = {{"core", "Core"}, {"coil", "Coil"}, {"cylinder", "Cylinder"}, {"block", "Block"}, {"sink", "Heat sink"}, {"room", "Room"}};
        const auto name = usual.find(e.start["part"]);
        ImGui::SetCursorScreenPos({start.x + side, middle - ImGui::GetFrameHeight() / 2 - scale_});
        const float room = width - side - close;
        textBox(e.id, "name", e.text, e.isTable() ? "T" : name == usual.end() ? "Part" : name->second, room - 8 * scale_, e.isTable() ? "The letter of this table, such as T, for fit(T, a x + b)" : "Its name. It is only for you");
        if (ImGui::IsWindowHovered() && ImGui::IsMouseClicked(ImGuiMouseButton_Left) && ImGui::GetIO().MousePos.y >= start.y && ImGui::GetIO().MousePos.y < start.y + line) activeId_ = e.id;
        ImGui::SetCursorScreenPos({start.x + side, start.y});
        ImGui::Dummy({1, line});
    } else ImGui::InvisibleButton("##formula", {width - side - close, line});
    const bool hovered = !part && ImGui::IsItemHovered();
    if (hovered) ImGui::SetMouseCursor(ImGuiMouseCursor_TextInput);
    if (ImGui::IsMouseClicked(ImGuiMouseButton_Left) && !hovered && focused_ == e.id) focused_ = 0;
    // The key that moved here from another row must not be read again in this one
    if (!focused_ && !focusId_ && !ImGui::GetIO().WantTextInput && !suggestion(e, index).empty() && ImGui::IsKeyPressed(ImGuiKey_Tab, false)) focused_ = activeId_ = e.id;
    const bool reads = focused_ == e.id;
    if (focusId_ == e.id) { focused_ = activeId_ = e.id; focusId_ = 0; caretTime_ = ImGui::GetTime(); ImGui::ClearActiveID(); ImGui::SetScrollHereY(0.5f); }
    if (caretId_ == e.id) { f.math.end(); caretId_ = 0; }
    if (!part && ImGui::IsItemActive()) {
        const ImVec2 mouse = ImGui::GetIO().MousePos;
        const MathCursor c = MathView::hit(f.math, {mouse.x - origin.x + f.scroll, mouse.y - origin.y});
        if (ImGui::IsItemActivated()) { focused_ = activeId_ = e.id; f.math.setCursor(c, ImGui::GetIO().KeyShift); caretTime_ = ImGui::GetTime(); }
        else if (ImGui::IsMouseDragging(ImGuiMouseButton_Left, 3)) f.math.setCursor(c, true);
        if (ImGui::IsMouseDoubleClicked(ImGuiMouseButton_Left)) f.math.selectAll();
    }
    const bool active = focused_ == e.id;
    Key action = Key::None;
    if (active && reads && !ImGui::GetIO().WantTextInput) {
        const std::string example = f.math.empty() ? suggestion(e, index) : "";
        // The cells of a spreadsheet become a table
        if (f.math.empty() && ImGui::GetIO().KeyCtrl && ImGui::IsKeyPressed(ImGuiKey_V, false)) if (const char* text = ImGui::GetClipboardText(); text && tableIn(text)) {
            const std::string data = text;
            const int at = graph.addTable("", index);
            graph.expressions[at].start["data"] = data;
            graph.expressions.erase(graph.expressions.begin() + at + 1);
            focused_ = 0; activeId_ = graph.expressions[at].id;
            changed_ = true;
            ImGui::PopID();
            return true;
        }
        if (!example.empty() && ImGui::IsKeyPressed(ImGuiKey_Tab, false)) { f.math.insert(example); f.math.end(); caretTime_ = ImGui::GetTime(); }
        else action = keyboard(f.math);
        const std::string text = f.math.latex();
        if (action == Key::None && text != f.text && text != MathField(f.text).latex()) {
            f.text = e.text = text;
            e.playing = false;
            changed_ = true;
            lastEdit_ = ImGui::GetTime();
        }
        view.layout(f.math, formulaSize());
    }
    // Long formulas move so the cursor is always visible
    const float total = f.math.root().width;
    if (active) {
        const float x = MathView::cursorX(f.math.cursor()), margin = 12 * scale_;
        if (x - f.scroll > visible - margin) f.scroll = x - visible + margin;
        if (x - f.scroll < margin) f.scroll = x - margin;
    } else f.scroll = 0;
    f.scroll = std::clamp(f.scroll, 0.0f, std::max(total - visible + 12 * scale_, 0.0f));
    const ImVec2 position = {origin.x - f.scroll, origin.y};
    list->PushClipRect({start.x + side, start.y}, {start.x + width - close, start.y + line}, true);
    view.drawSelection(list, f.math, position, active ? ImGui::GetColorU32(ImGuiCol_TextSelectedBg) : 0);
    view.draw(list, f.math, position);
    if (const std::string example = f.math.empty() ? suggestion(e, index) : ""; !example.empty()) {
        MathField gray(example);
        view.layout(gray, formulaSize());
        view.draw(list, gray, {position.x + 4 * scale_, position.y}, 0.35f);
        // The key that writes it
        const ImVec2 word = ImGui::CalcTextSize("Tab"), at = {position.x + gray.root().width + 18 * scale_, position.y - word.y * 0.8f};
        list->AddRect({at.x - 5 * scale_, at.y - 1 * scale_}, {at.x + word.x + 5 * scale_, at.y + word.y + 2 * scale_}, color(theme_.dimText, 0.5f), 4 * scale_);
        list->AddText(at, color(theme_.dimText), "Tab");
    }
    if (active && std::fmod(ImGui::GetTime() - caretTime_, 1.0) < 0.6)
        view.drawCursor(list, f.math, position, ImGui::GetColorU32(ImGuiCol_InputTextCursor), std::max(1.5f * scale_, 1.0f));
    list->PopClipRect();
    // The whole formula, when it does not fit
    if (hovered && !active && total > visible && ImGui::IsItemHovered(ImGuiHoveredFlags_ForTooltip) && ImGui::BeginTooltip()) {
        const MathBlock& b = f.math.root();
        const ImVec2 p = ImGui::GetCursorScreenPos();
        view.draw(ImGui::GetWindowDrawList(), f.math, {p.x, p.y + b.ascent});
        ImGui::Dummy({b.width, b.ascent + b.descent});
        ImGui::EndTooltip();
    }
    if (action == Key::Enter) {
        const int next = graph.add("", index + 1);   // e is not valid after this line
        activeId_ = focusId_ = graph.expressions[next].id;
        changed_ = true;
        ImGui::PopID();
        return true;
    }
    if (action == Key::Delete && graph.expressions.size() > 1) keep = false;
    if (action == Key::Up || action == Key::Down) {
        const int next = index + (action == Key::Down ? 1 : -1);
        if (next >= 0 && next < (int)graph.expressions.size()) activeId_ = focusId_ = caretId_ = graph.expressions[next].id;
    }

    // Delete
    ImGui::SetCursorScreenPos({start.x + width - close, start.y});
    if (ImGui::InvisibleButton("##delete", {close - 4 * scale_, line})) keep = false;
    const float cross = ImGui::IsItemHovered() ? 1.0f : 0.4f, arm = 4.5f * scale_;
    const ImVec2 c = {start.x + width - close / 2 - 2 * scale_, middle};
    list->AddLine({c.x - arm, c.y - arm}, {c.x + arm, c.y + arm}, color(t.text, cross), 1.5f * scale_);
    list->AddLine({c.x - arm, c.y + arm}, {c.x + arm, c.y - arm}, color(t.text, cross), 1.5f * scale_);
    tooltip("Delete");

    // Second line: slider, result or error. At its right, the button of its steps, beside the first answer
    const bool explains = canExplain(e) && (!e.solution.empty() || !e.found.empty() || !e.extremes.empty() || e.result || e.unsolved);
    const float how = explains ? 48 * scale_ : 0;
    bool offered = false;
    const auto offer = [&](float y) {
        if (!explains || offered) return;
        offered = true;
        const ImVec2 back = ImGui::GetCursorScreenPos();
        ImGui::SetCursorScreenPos({start.x + width - how - 14 * scale_, y});
        ImGui::PushFont(nullptr, ImGui::GetStyle().FontSizeBase * 0.82f);
        ImGui::PushStyleColor(ImGuiCol_Button, {0, 0, 0, 0});
        ImGui::PushStyleColor(ImGuiCol_Text, vec(t.dimText));
        ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, {5 * scale_, 2 * scale_});
        ImGui::PushStyleVar(ImGuiStyleVar_FrameBorderSize, 1);
        if (ImGui::Button("Steps##how", {how, 0})) explainLine(e.id);
        ImGui::PopStyleVar(2);
        ImGui::PopStyleColor(2);
        ImGui::PopFont();
        tooltip("How this was found, step by step and with your numbers. Also the method in general, who invented it, and where it is written");
        ImGui::SetCursorScreenPos(back);
    };
    ImGui::SetCursorScreenPos({start.x + side, start.y + line});
    // The values of a vector or a matrix are only useful when they do not repeat what is written
    std::string shown = e.solution, values = e.kind == Kind::Matrix || e.kind == Kind::Point ? e.numbers : "";
    if (values == shown || (e.kind == Kind::Matrix && !e.result && MathField(e.text).latex().find(values) != std::string::npos)) values.clear();
    const bool solved = !shown.empty() && !(e.kind == Kind::Constant && !e.value.complex && e.solution == number(e.value));
    if (solved) {
        ImGui::SetCursorPosX(ImGui::GetCursorPosX() + 6 * scale_);
        const float y = ImGui::GetCursorScreenPos().y;
        solutionRow(e, shown, "=", 0, width - side - 20 * scale_ - how);
        offer(y);
        ImGui::SetCursorPosX(side);
        if (e.kind != Kind::Constant && e.kind != Kind::Error) ImGui::Dummy({1, 4 * scale_});
    }
    if (!values.empty()) {
        ImGui::SetCursorPosX(side + 6 * scale_);
        const float y = ImGui::GetCursorScreenPos().y;
        solutionRow(e, values, solved ? "\\approx " : "=", 1, width - side - 20 * scale_ - how);
        offer(y);
        ImGui::SetCursorPosX(side);
        ImGui::Dummy({1, 4 * scale_});
    }
    if (e.kind == Kind::Extremes) for (size_t i = 0; i < e.extremes.size(); i++) {
        const Expression::Found& x = e.extremes[i];
        ImGui::SetCursorPosX(side + 9 * scale_);
        const ImVec2 p = ImGui::GetCursorScreenPos();
        const bool local = std::any_of(e.extremes.begin(), e.extremes.end(), [](const auto& f) { return f.local; });
        const float text = (local ? 134 : 100) * scale_, r = 4.5f * scale_;
        ImGui::SetCursorPosX(side + text);
        solutionRow(e, x.text, "", 2 + 2 * (int)i, width - side - text - 20 * scale_ - how);
        offer(p.y);
        const ImVec2 c = {p.x + r, (ImGui::GetItemRectMin().y + ImGui::GetItemRectMax().y) / 2};
        const ImU32 ink = color(colorOf(e, t));
        if (x.type == Extreme::Maximum) list->AddTriangleFilled({c.x, c.y - r}, {c.x + r, c.y + r}, {c.x - r, c.y + r}, ink);
        else if (x.type == Extreme::Minimum) list->AddTriangleFilled({c.x, c.y + r}, {c.x - r, c.y - r}, {c.x + r, c.y - r}, ink);
        else list->AddCircleFilled(c, 0.7f * r, ink);
        list->AddText({p.x + 14 * scale_, c.y - ImGui::GetTextLineHeight() / 2}, color(t.dimText), x.name().c_str());
        if (!x.multipliers.empty()) { ImGui::SetCursorPosX(side + text); solutionRow(e, x.multipliers, "", 3 + 2 * (int)i, width - side - text - 20 * scale_); }
        ImGui::SetCursorPosX(side);
        ImGui::Dummy({1, 3 * scale_});
    }
    for (size_t i = 0; i < e.found.size(); i++) {
        const Row& r = e.found[i];
        ImGui::SetCursorPosX(side + 9 * scale_);
        const float wide = ImGui::CalcTextSize(r.label.c_str()).x, room = width - side - 24 * scale_ - how;
        offer(ImGui::GetCursorScreenPos().y);
        const bool above = r.latex.empty() || wide > 0.4f * room;
        if (!r.label.empty() && above) {
            ImGui::PushTextWrapPos(ImGui::GetCursorPosX() + room);
            ImGui::TextDisabled("%s", r.label.c_str());
            ImGui::PopTextWrapPos();
            if (!r.help.empty()) tooltip(r.help.c_str());
        }
        if (!r.latex.empty()) {
            const ImVec2 p = ImGui::GetCursorScreenPos();
            const float left = r.label.empty() || above ? side + 9 * scale_ : side + 9 * scale_ + wide + 10 * scale_;
            ImGui::SetCursorPosX(left);
            solutionRow(e, r.latex, "", 200 + (int)i, width - left - 20 * scale_ - how);
            if (!r.help.empty()) tooltip(r.help.c_str());
            if (!r.label.empty() && !above) list->AddText({p.x, (ImGui::GetItemRectMin().y + ImGui::GetItemRectMax().y - ImGui::GetTextLineHeight()) / 2}, color(t.dimText), r.label.c_str());
        }
        ImGui::SetCursorPosX(side);
        ImGui::Dummy({1, 3 * scale_});
    }
    if (!e.laws.empty()) {
        const auto small = [&](const char* text, const char* help) { ImGui::SetCursorPosX(side + 9 * scale_); ImGui::TextDisabled("%s", text); tooltip(help); };
        small("Its equations", "They come from the line above, with the equations of Euler and Lagrange, or the ones of Hamilton. Nothing else has to be written.\nThe letter \xCE\xBB is the force that a restriction needs");
        for (size_t i = 0; i < e.laws.size(); i++) if (!e.laws[i].empty()) { ImGui::SetCursorPosX(side + 9 * scale_); solutionRow(e, e.laws[i], "", 100 + (int)i, width - side - 24 * scale_); }
        const bool energy = std::find(e.kept.begin(), e.kept.end(), "E") != e.kept.end();
        if (e.kept.size() > (energy ? 1u : 0u)) {
            small(energy ? "Do not change: the energy, and" : "Does not change", "Something that is not in the formula, such as the place along x or the angle, has a momentum that is always the same (theorem of Noether)");
            for (size_t i = 0; i < e.kept.size(); i++) if (e.kept[i] != "E") { ImGui::SetCursorPosX(side + 9 * scale_); solutionRow(e, e.kept[i], "", 140 + (int)i, width - side - 24 * scale_); }
        } else if (energy) small("The energy does not change", "Nothing in the formula depends on the time, there is no friction, and nothing pushes from outside");
        ImGui::SetCursorPosX(side);
        ImGui::Dummy({1, 3 * scale_});
    }
    if (e.kind == Kind::Slider) {
        sliderRow(e, side, width - side - 12 * scale_);
    } else if (e.kind == Kind::Constant && !e.quantity) {
        offer(ImGui::GetCursorScreenPos().y);
        ImGui::SetCursorPosX(ImGui::GetCursorPosX() + 9 * scale_);
        ImGui::TextDisabled(solved && (e.value.complex || std::atof(number(e.value).c_str()) != e.value.re) ? "\xE2\x89\x88 %s" : "= %s", number(e.value).c_str());
        if (e.value.complex && settings.polar) {
            double angle = std::atan2(e.value.im, e.value.re);
            if (settings.math.degrees) angle = glm::degrees(angle);
            ImGui::SetCursorPosX(side + 9 * scale_);
            ImGui::TextDisabled("magnitude %s   argument %s%s", number(std::hypot(e.value.re, e.value.im)).c_str(), number(angle).c_str(),
                                settings.math.degrees ? "\xC2\xB0" : " rad");
        }
        ImGui::Dummy({1, 4 * scale_});
    } else if (e.kind == Kind::Error) {
        if (!e.missing.empty()) {
            const std::vector<std::string> missing = e.missing;
            ImGui::SetCursorPosX(ImGui::GetCursorPosX() + 9 * scale_);
            ImGui::AlignTextToFramePadding();
            ImGui::TextDisabled("Add slider:");
            for (const std::string& name : missing) {
                ImGui::SameLine();
                const std::string latex = latexName(name);
                if (mathButton(latex.c_str(), 0)) {
                    const int position = index + 1;
                    graph.add(latex + " = 1", position);
                    changed_ = true;
                    ImGui::PopID();
                    return true;
                }
            }
        } else if ((!active && e.domain.empty()) || ImGui::GetTime() - lastEdit_ > 0.8) {   // not while a formula is being written
            ImGui::PushStyleColor(ImGuiCol_Text, vec(t.error));
            ImGui::PushTextWrapPos(ImGui::GetCursorPosX() + width - side - 12 * scale_);
            ImGui::TextUnformatted(e.error.c_str());
            ImGui::PopTextWrapPos();
            ImGui::PopStyleColor();
        }
        ImGui::Dummy({1, 4 * scale_});
    }
    if (e.shape && e.kind != Kind::Field) for (int i = 0; i < (int)e.shape->parameters.size(); i++) { ImGui::SetCursorPosX(side); domainRow(e, i, width - side - 12 * scale_); }
    if (e.kind == Kind::Crossing || (e.wall && e.kind == Kind::Implicit3D)) {
        ImGui::SetCursorPosX(side + 9 * scale_);
        if (ImGui::Button(e.wall ? "Surface" : "Line")) { e.wall = !e.wall; changed_ = true; }
        tooltip(e.wall ? "All the points where both sides are equal, for any z.\nClick to see only the line where the two surfaces cross" : "The line where the two surfaces cross.\nClick to see all the points where both sides are equal, for any z");
        ImGui::SameLine(0, 6 * scale_);
        ImGui::AlignTextToFramePadding();
        ImGui::TextDisabled(e.wall ? "for any z" : "where both surfaces cross");
        ImGui::Dummy({1, 4 * scale_});
    }
    if (graph.magnetic && (e.kind == Kind::Curve || e.kind == Kind::Point) && e.shape && !e.shape->flat()) {
        if (e.kind == Kind::Curve) { ImGui::SetCursorPosX(side); wireRow(e, width - side - 12 * scale_); }
        ImGui::SetCursorPosX(side + 9 * scale_);
        measureRow(e, width - side - 24 * scale_);
    }
    if (graph.antenna && (e.kind == Kind::Curve || e.kind == Kind::Point) && e.shape && !e.shape->flat()) {
        if (e.kind == Kind::Curve) { ImGui::SetCursorPosX(side); antennaRow(e, width - side - 12 * scale_); }
        ImGui::SetCursorPosX(side + 9 * scale_);
        antennaResults(e, width - side - 24 * scale_);
    }
    if (e.isCut() && (graph.magnetic || graph.materials)) { ImGui::SetCursorPosX(side); cutRow(e, width - side - 12 * scale_); }
    if (e.solid) { ImGui::SetCursorPosX(side); openRow(e, width - side - 12 * scale_); }
    if (e.isTable()) { ImGui::SetCursorPosX(side); tableRow(e, index, width - side - 12 * scale_); }
    if (graph.materials && e.isPart()) { ImGui::SetCursorPosX(side); partRow(e, width - side - 12 * scale_); }
    if (graph.materials && graph.mat.space && (e.part || (e.kind == Kind::Point && e.shape && !e.shape->flat()))) {
        if (e.piece) { ImGui::SetCursorPosX(side); materialRow(e, width - side - 12 * scale_); }
        ImGui::SetCursorPosX(side + 9 * scale_);
        solidResults(e, width - side - 24 * scale_);
    } else if (graph.materials && (e.piece || (e.kind == Kind::Point && e.shape && e.shape->flat()))) {
        if (e.piece) { ImGui::SetCursorPosX(side); materialRow(e, width - side - 12 * scale_); }
        ImGui::SetCursorPosX(side + 9 * scale_);
        materialResults(e, width - side - 24 * scale_);
    }
    if (graph.simulate && (e.order || e.kind == Kind::Measure)) {
        ImGui::SetCursorPosX(side);
        if (e.order) equationRow(e, width - side - 12 * scale_);
        else { ImGui::SetCursorPosX(side + 9 * scale_); simulationRow(e); }
    }
    if (e.unsolved && (e.kind != Kind::Error || !e.missing.empty())) {
        offer(ImGui::GetCursorScreenPos().y);
        ImGui::SetCursorPosX(side + 9 * scale_);
        ImGui::TextDisabled(e.kind == Kind::Error ? "No formula was found" : "No formula was found. It is calculated with numbers");
        ImGui::Dummy({1, 4 * scale_});
    }
    if (!e.note.empty()) {
        ImGui::SetCursorPosX(side + 9 * scale_);
        ImGui::PushTextWrapPos(ImGui::GetCursorPosX() + width - side - 24 * scale_);
        const bool wrong = part && !e.part;                 // a size that is not possible
        if (wrong) ImGui::PushStyleColor(ImGuiCol_TextDisabled, vec(theme_.error));
        ImGui::TextDisabled("%s", e.note.c_str());
        if (wrong) ImGui::PopStyleColor();
        ImGui::PopTextWrapPos();
        ImGui::Dummy({1, 4 * scale_});
    }
    const float bottom = std::ceil(std::max(ImGui::GetCursorScreenPos().y, start.y + line));     // whole pixels, as Dear ImGui expects
    if (activeId_ == e.id) list->AddRectFilled(start, {start.x + 3 * scale_, bottom}, color(t.palette[0]));
    list->AddLine({start.x, bottom}, {start.x + width, bottom}, color(t.border, 0.6f));
    ImGui::SetCursorScreenPos({start.x, bottom + 1});
    ImGui::Dummy({0, 0});
    ImGui::SetCursorScreenPos({start.x, bottom + 1});
    ImGui::PopID();
    return keep;
}

// min <= a <= max, and the step. They can be written as 2pi, or with the names of other lines
void UI::limitsRow(Expression& e, float width) {
    const MathView view = mathView();
    MathField name("\\le " + latexName(e.name) + "\\le ");
    view.layout(name, formulaSize() * 0.9f);
    const float nameWidth = name.root().width, space = 6 * scale_, step = ImGui::CalcTextSize("Step:").x;
    const float box = std::clamp((width - nameWidth - step - 7 * space) / 3, 30 * scale_, 92 * scale_);
    bool enter = false, active = false;
    ImDrawList* list = ImGui::GetWindowDrawList();
    const ImVec2 start = ImGui::GetCursorScreenPos();
    auto input = [&](const char* id, int i, const char* hint) {
        ImGui::SetNextItemWidth(box);
        if (i == limitsFocus_) ImGui::SetKeyboardFocusHere();
        ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, {5 * scale_, 6 * scale_});
        for (const int c : {ImGuiCol_FrameBg, ImGuiCol_FrameBgHovered, ImGuiCol_FrameBgActive}) ImGui::PushStyleColor(c, ImVec4(0, 0, 0, 0));
        enter |= ImGui::InputTextWithHint(id, hint, limits_[i], sizeof limits_[i], ImGuiInputTextFlags_EnterReturnsTrue | ImGuiInputTextFlags_AutoSelectAll);
        ImGui::PopStyleColor(3);
        ImGui::PopStyleVar();
        const bool writing = ImGui::IsItemActive();
        const ImVec2 a = ImGui::GetItemRectMin(), b = ImGui::GetItemRectMax();
        list->AddLine({a.x, b.y}, b, limitsWrong_ ? color(theme_.error) : writing ? color(theme_.palette[settings.accent]) : color(theme_.text, 0.35f), (writing ? 2.0f : 1.2f) * scale_);
        active |= writing || ImGui::IsItemActivated();
    };
    ImGui::SetCursorPosX(ImGui::GetCursorPosX() + space);
    input("##min", 0, "");
    ImGui::SameLine(0, space);
    const ImVec2 p = ImGui::GetCursorScreenPos();
    view.draw(list, name, {p.x, p.y + (ImGui::GetFrameHeight() + name.root().ascent - name.root().descent) / 2});
    ImGui::Dummy({nameWidth, 1});
    ImGui::SameLine(0, space); input("##max", 1, "");
    ImGui::SameLine(0, 2 * space); ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("Step:");
    ImGui::SameLine(0, space); input("##step", 2, "auto");
    tooltip("Distance between two values. Empty: as small as needed");
    ImGui::SetCursorScreenPos({start.x, start.y + ImGui::GetFrameHeight() + 8 * scale_});
    if (limitsFocus_ >= 0) { limitsFocus_ = -1; return; }
    if (ImGui::IsKeyPressed(ImGuiKey_Escape)) { limitsId_ = 0; return; }
    if (!enter && (active || !(ImGui::IsMouseClicked(ImGuiMouseButton_Left) || focused_))) return;
    if (graph.setLimits(e, limits_[0], limits_[1], limits_[2])) {
        limitsId_ = 0;
        if (e.value.re < e.sliderMin || e.value.re > e.sliderMax) graph.setSlider(e, e.value.re);
        changed_ = true;
    } else limitsWrong_ = true;
}

// 0 <= t <= 1, of a curve or a surface with parameters. The automatic limits are written in gray
void UI::domainRow(Expression& e, int parameter, float width) {
    const Shape::Parameter& p = e.shape->parameters[parameter];
    const std::string id = p.name;
    MathField name("\\le " + latexName(id) + "\\le ");
    const MathView view = mathView();
    view.layout(name, formulaSize() * 0.9f);
    const float nameWidth = name.root().width, space = 6 * scale_, box = std::clamp((width - nameWidth - 5 * space) / 2, 30 * scale_, 110 * scale_);
    Domain& d = domains_[{e.id, id}];
    const auto written = e.domain.find(id);
    const auto hint = [&](double v, Shape::Parameter::Edge edge) -> std::string {
        if (edge != Shape::Parameter::Number) return edge == Shape::Parameter::Reach ? "edge" : "-edge";
        // Parts of pi, as they are usually written
        const double parts = v / 3.14159265358979323846 * 12;
        if (v != 0 && std::fabs(parts - std::round(parts)) < 1e-9 * std::fabs(parts) && std::fabs(parts) < 12000) {
            long a = std::lround(parts), b = 12;
            for (long k = 12; k > 1; k--) while (a % k == 0 && b % k == 0) { a /= k; b /= k; }
            return (a == 1 ? "" : a == -1 ? "-" : std::to_string(a)) + "\xCF\x80" + (b == 1 ? "" : "/" + std::to_string(b));
        }
        char text[40];
        std::snprintf(text, sizeof text, "%.6g", v);
        return text;
    };
    ImDrawList* list = ImGui::GetWindowDrawList();
    ImGui::PushID(id.c_str());
    const ImVec2 start = ImGui::GetCursorScreenPos();
    const auto input = [&](int i) {
        const std::string text = written == e.domain.end() ? "" : i ? written->second.second : written->second.first;
        if (!d.active[i]) std::snprintf(d.text[i], sizeof d.text[i], "%s", text.c_str());
        ImGui::PushID(i);
        ImGui::SetNextItemWidth(box);
        ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, {5 * scale_, 6 * scale_});
        for (const int c : {ImGuiCol_FrameBg, ImGuiCol_FrameBgHovered, ImGuiCol_FrameBgActive}) ImGui::PushStyleColor(c, ImVec4(0, 0, 0, 0));
        ImGui::PushItemFlag(ImGuiItemFlags_NoTabStop, focused_ != 0);          // Tab moves inside of the formula
        if (ImGui::InputTextWithHint("##limit", hint(i ? p.high : p.low, i ? p.highEdge : p.lowEdge).c_str(), d.text[i], sizeof d.text[i], ImGuiInputTextFlags_AutoSelectAll)) {
            auto& limits = e.domain[id];
            (i ? limits.second : limits.first) = d.text[i];
            if (limits.first.empty() && limits.second.empty()) e.domain.erase(id);
            changed_ = true;
            lastEdit_ = ImGui::GetTime();
        }
        ImGui::PopItemFlag();
        ImGui::PopStyleColor(3);
        ImGui::PopStyleVar();
        d.active[i] = ImGui::IsItemActive();
        if (ImGui::IsItemActivated()) focused_ = 0;
        const ImVec2 a = ImGui::GetItemRectMin(), b = ImGui::GetItemRectMax();
        list->AddLine({a.x, b.y}, b, d.active[i] ? color(theme_.palette[settings.accent]) : color(theme_.text, 0.25f), (d.active[i] ? 2.0f : 1.2f) * scale_);
        tooltip(i ? "Largest value. It can be a formula, such as 2pi. Empty: automatic" : "Smallest value. It can be a formula, such as -pi/2. Empty: automatic");
        ImGui::PopID();
    };
    ImGui::SetCursorPosX(ImGui::GetCursorPosX() + space);
    input(0);
    ImGui::SameLine(0, space);
    const ImVec2 q = ImGui::GetCursorScreenPos();
    view.draw(list, name, {q.x, q.y + (ImGui::GetFrameHeight() + name.root().ascent - name.root().descent) / 2});
    ImGui::Dummy({nameWidth, 1});
    ImGui::SameLine(0, space);
    input(1);
    ImGui::PopID();
    ImGui::SetCursorScreenPos({start.x, start.y + ImGui::GetFrameHeight() + 8 * scale_});
}

// Limits, thin bar with a circle, and below the button to play the kind of movement
void UI::sliderRow(Expression& e, float side, float width) {
    const Theme& t = theme_;
    const float height = ImGui::GetFrameHeight();
    const ImVec2 start = ImGui::GetCursorScreenPos();
    ImGui::SetCursorScreenPos({start.x - side, start.y});
    if (ImGui::InvisibleButton("##animation", {side, height})) ImGui::OpenPopup("animation");
    const bool over = ImGui::IsItemHovered();
    if (over) ImGui::SetMouseCursor(ImGuiMouseCursor_Hand);
    tooltip("How it moves, and its speed");
    animationIcon(ImGui::GetWindowDrawList(), e.animation, {start.x - side / 2, start.y + height / 2 - 2 * scale_}, 6.5f * scale_, color(over ? t.palette[settings.accent] : t.text, over ? 1.0f : 0.55f), 1.4f * scale_);
    animationMenu(e);
    ImGui::SetCursorScreenPos(start);
    if (limitsId_ == e.id) { limitsRow(e, width); return; }

    char low[40], high[40];
    std::snprintf(low, sizeof low, "%.4g", e.sliderMin); std::snprintf(high, sizeof high, "%.4g", e.sliderMax);
    const auto box = [&](const char* text) { return ImGui::CalcTextSize(text).x + 12 * scale_; };
    auto limit = [&](const char* id, int i, const char* text, const char* help) {
        const ImVec2 p = ImGui::GetCursorScreenPos();
        if (ImGui::InvisibleButton(id, {box(text), height})) {
            limitsId_ = e.id;
            limitsFocus_ = i;
            limitsWrong_ = false;
            focused_ = 0;
            std::snprintf(limits_[0], sizeof limits_[0], "%.10g", e.sliderMin);
            std::snprintf(limits_[1], sizeof limits_[1], "%.10g", e.sliderMax);
            std::snprintf(limits_[2], sizeof limits_[2], e.step > 0 ? "%.10g" : "", e.step);
        }
        const bool hovered = ImGui::IsItemHovered();
        if (hovered) ImGui::SetMouseCursor(ImGuiMouseCursor_Hand);
        ImGui::GetWindowDrawList()->AddText({p.x + 6 * scale_, p.y + (height - ImGui::GetFontSize()) / 2}, color(hovered ? t.title : t.dimText), text);
        tooltip(help);
    };
    limit("##low", 0, low, "Smallest value. Click to change the limits");
    ImGui::SameLine(0, 0);
    double value = e.value.re;
    if (track("##value", value, e.sliderMin, e.sliderMax, width - box(low) - box(high))) {
        e.playing = false;
        graph.setSlider(e, value);
        changed_ = true;
    }
    ImGui::SameLine(0, 0);
    limit("##high", 1, high, "Largest value. Click to change the limits");
    ImGui::SetCursorScreenPos({start.x, start.y + height + 5 * scale_});
}
