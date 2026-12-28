// The line of a table of data, and how a solid region is cut open
#include "ui/ui.h"
#include "numeric/fit.h"
#include "ui/tools.h"

#include "imgui_internal.h"

#include <algorithm>
#include <cmath>
#include <cstring>

namespace {

// 1,2;3,4 as rows with columns, and back
std::string asRows(const std::string& data) { std::string s = data; std::replace(s.begin(), s.end(), ',', '\t'); std::replace(s.begin(), s.end(), ';', '\n'); return s; }
std::string asData(const std::string& rows) {
    try { return tableText(tableFrom(rows)); }
    catch (const ExpressionError&) {                    // it is kept as it was written, and the line says what is wrong
        std::string s;
        for (const char c : rows) if (c != '\r') s += c == '\n' ? ';' : c == '\t' ? ',' : c;
        while (!s.empty() && s.back() == ';') s.pop_back();
        return s;
    }
}
int grow(ImGuiInputTextCallbackData* d) {
    if (d->EventFlag == ImGuiInputTextFlags_CallbackResize) { std::string& s = *(std::string*)d->UserData; s.resize((size_t)d->BufTextLen); d->Buf = s.data(); }
    return 0;
}

} // namespace

bool UI::tableIn(const std::string& text) {
    if (text.find_first_of("\t\n;") == std::string::npos || text.find('=') != std::string::npos || text.find('\\') != std::string::npos) return false;
    try { const Table t = tableFrom(text); return t.rows() > 1 && t.rows() * (size_t)t.cols > 3; } catch (const ExpressionError&) { return false; }
}

void UI::tableRow(Expression& e, int index, float width) {
    const float left = ImGui::GetCursorPosX() + 9 * scale_, wide = width - 18 * scale_;
    TableText& t = tables_[e.id];
    std::string& data = e.start["data"];
    if (!t.active && t.data != data) { t.data = data; t.text = asRows(data); }
    ImGui::SetCursorPosX(left);
    const size_t rows = (size_t)std::count(t.text.begin(), t.text.end(), '\n') + 1;
    const float line = ImGui::GetTextLineHeight(), height = line * (float)std::clamp<size_t>(rows + 1, 3, 8) + 8 * scale_;
    ImGui::PushStyleVar(ImGuiStyleVar_FrameRounding, 4 * scale_);
    const bool edited = ImGui::InputTextMultiline("##data", t.text.data(), t.text.size() + 1, {wide, height}, ImGuiInputTextFlags_CallbackResize | ImGuiInputTextFlags_AllowTabInput, grow, &t.text);
    ImGui::PopStyleVar();
    t.active = ImGui::IsItemActive();
    if (ImGui::IsItemActivated()) { focused_ = 0; activeId_ = e.id; }
    if (!t.active) tooltip("One row for each point, with the columns x, y (and z in 3D).\nPaste here the cells of a spreadsheet or the text of a file .csv. 1,5 is also 1.5 when the columns have tabs or ;");
    if (edited) { t.data = data = asData(t.text); changed_ = true; lastEdit_ = ImGui::GetTime(); }

    ImGui::SetCursorPosX(left);
    if (ImGui::Button("Paste")) if (const char* text = ImGui::GetClipboardText()) { data = asData(text); t.active = false; changed_ = true; }
    tooltip("The numbers of the clipboard take the place of these ones");
    ImGui::SameLine(0, 6 * scale_);
    ImGui::BeginDisabled(!e.error.empty() || e.name.empty());
    if (ImGui::Button("Find a curve")) ImGui::OpenPopup("fits");
    ImGui::EndDisabled();
    tooltip("Adds a line with a formula and finds the numbers that make it pass nearest to the points");
    if (ImGui::BeginPopup("fits")) {
        // Letters that nobody uses, because a letter with a value is not searched
        std::vector<std::string> free;
        for (const char* c : {"a", "b", "c", "d", "k", "p", "q", "A", "B", "C", "K", "P"}) if (!graph.constants.count(c) && std::none_of(graph.expressions.begin(), graph.expressions.end(), [&](const Expression& o) { return o.name == c; })) free.push_back(c);
        while (free.size() < 4) free.push_back("a_" + std::to_string(free.size()));
        struct Way { const char *name, *formula, *help; };
        static const Way plane[] = {
            {"A line", "%1 x + %2", "Things that grow the same in each step"}, {"A parabola", "%1 x^2 + %2 x + %3", "A fall, or the power of a resistor against its voltage"}, {"Polynomial of degree 3", "%1 x^3 + %2 x^2 + %3 x + %4", ""},
            {"Exponential", "%1 e^(-%2 x) + %3", "A capacitor that charges, something that cools"}, {"Power", "%1 x^%2", "A scaling law: the exponent is also found"}, {"Logarithm", "%1 ln(x) + %2", ""},
            {"Wave", "%1 sin(%2 x + %3) + %4", "Its height, 2 pi times its frequency, its phase and its middle"}, {"Wave that dies away", "%1 e^(-%2 x) sin(%3 x + %4)", "A spring with friction, or a circuit RLC"},
            {"Bell", "%1 e^(-(x - %2)^2/(2 %3^2))", "Of Gauss: its height, its middle and its width"}, {"Resonance", "%1/sqrt((x^2 - %2^2)^2 + (%3 x)^2)", "The answer of a circuit or a structure against the frequency"}, {"Growth with a limit", "%1/(1 + e^(%2 - %3 x))", "The logistic curve"}};
        static const Way space[] = {{"A plane", "%1 x + %2 y + %3", ""}, {"A bowl", "%1 x^2 + %2 y^2 + %3", ""}, {"A surface of degree 2", "%1 x^2 + %2 y^2 + %3 x y + %4", ""}};
        const bool three = graph.is3D && !e.places.empty() && std::any_of(e.places.begin(), e.places.end(), [](const glm::dvec3& p) { return p.z != 0; });
        const auto show = [&](const Way& w) {
            std::string f;                              // %1 is the first letter
            for (const char* c = w.formula; *c; c++) if (*c == '%') f += free[(size_t)(*++c - '1')]; else f += *c;
            if (ImGui::MenuItem(w.name)) {
                const std::string name = MathField(e.text).latex();
                graph.add("\\operatorname{fit}\\left(" + name + "," + MathField(f).latex() + "\\right)", index + 1);
                changed_ = true;
            }
            ImGui::SetItemTooltip("y = %s%s%s", f.c_str(), *w.help ? "\n" : "", w.help);
        };
        if (three) for (const Way& w : space) show(w); else for (const Way& w : plane) show(w);
        ImGui::Separator();
        ImGui::TextDisabled("Any other formula with letters can be written in the line");
        ImGui::EndPopup();
    }
    ImGui::SameLine(0, 10 * scale_);
    ImGui::AlignTextToFramePadding();
    if (e.error.empty()) ImGui::TextDisabled("%zu points", e.places.size());
    ImGui::Dummy({1, 4 * scale_});
}

// The half that is nearer to the eye is taken away, so the inside is seen
void UI::openRow(Expression& e, float width) {
    const float left = ImGui::GetCursorPosX() + 9 * scale_;
    ImGui::SetCursorPosX(left);
    ImGui::AlignTextToFramePadding();
    ImGui::TextDisabled("Cut open");
    tooltip("Takes away the half that is nearer to you, so the inside of the solid is seen");
    std::string& open = e.start["open"];
    for (const char* axis : {"", "x", "y", "z"}) {
        ImGui::SameLine(0, (*axis ? 4 : 8) * scale_);
        const bool on = open == axis;
        if (on) ImGui::PushStyleColor(ImGuiCol_Button, ImGui::GetStyleColorVec4(ImGuiCol_ButtonActive));
        if (ImGui::Button(*axis ? axis : "No", {ImGui::GetFrameHeight() * (*axis ? 1.0f : 1.3f), 0})) { open = axis; changed_ = true; }
        if (on) ImGui::PopStyleColor();
        if (*axis) ImGui::SetItemTooltip("With a plane where %s is constant", axis); else ImGui::SetItemTooltip("All of it is drawn");
    }
    if (!open.empty()) {
        ImGui::SetCursorPosX(left);
        double at = std::isfinite(e.openAt) ? e.openAt : 0;
        const float box = 64 * scale_;
        if (track("openat", at, -graph3DRange(), graph3DRange(), width - box - 24 * scale_)) { char t[32]; std::snprintf(t, sizeof t, "%.3g", at); e.start["openat"] = t; changed_ = true; }
        tooltip("The place of the plane");
        ImGui::SameLine(0, 4 * scale_);
        textBox(e.id, "openat", e.start["openat"], "0", box, "The place of the plane. It can be the name of a slider", !std::isfinite(e.openAt));
    }
    ImGui::Dummy({1, 4 * scale_});
}
