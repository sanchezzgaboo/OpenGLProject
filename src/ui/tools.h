#ifndef UI_TOOLS_H
#define UI_TOOLS_H

// What the files of the interface share: colors, tooltips and texts

#include "imgui.h"

#include <glm/glm.hpp>
#include <string>
#include <vector>

inline ImVec4 vec(glm::vec3 c, float alpha = 1) { return {c.r, c.g, c.b, alpha}; }
inline ImU32 color(glm::vec3 c, float alpha = 1) { return ImGui::GetColorU32(vec(c, alpha)); }
// In several lines when it is long. Also over a button that cannot be used, to know why
inline void tooltip(const char* text) {
    if (!*text || !ImGui::IsItemHovered(ImGuiHoveredFlags_ForTooltip | ImGuiHoveredFlags_AllowWhenDisabled)) return;
    ImGui::BeginTooltip();
    ImGui::PushTextWrapPos(ImGui::GetFontSize() * 25);
    ImGui::TextUnformatted(text);
    ImGui::PopTextWrapPos();
    ImGui::EndTooltip();
}
// The name of a row of the options, in gray. With the mouse over it, what it is for: see help.h. In windows.cpp
void rowName(const char* panel, const char* name);

// Blue for negative values, red for positive ones, and gray in the middle. In simulation.cpp
glm::vec3 signedColor(double part);
// Of a wave, by its angle in radians. In quantum.cpp
glm::vec3 phaseColor(double angle);
// Such as 12.6 mV, with a prefix for its size
std::string withUnit(double v, const char* unit, int digits);

// Solid, dashed or dotted, see Style::Dash. In list.cpp
void styledLine(ImDrawList* list, const std::vector<ImVec2>& points, ImU32 color, float width, int dash);

#endif // UI_TOOLS_H
