#ifndef UI_TOOLS_H
#define UI_TOOLS_H

#include "imgui.h"

#include <glm/glm.hpp>
#include <string>
#include <vector>

inline ImVec4 vec(glm::vec3 c, float alpha = 1) { return {c.r, c.g, c.b, alpha}; }
inline ImU32 color(glm::vec3 c, float alpha = 1) { return ImGui::GetColorU32(vec(c, alpha)); }
inline void tooltip(const char* text) { if (ImGui::IsItemHovered(ImGuiHoveredFlags_ForTooltip)) ImGui::SetTooltip("%s", text); }

// Blue for negative values, red for positive ones, and gray in the middle. In ui_simulation.cpp
glm::vec3 signedColor(double part);
// Such as 12.6 mV, with a prefix for its size
std::string withUnit(double v, const char* unit, int digits);

// Solid, dashed or dotted, see Style::Dash. In ui_list.cpp
void styledLine(ImDrawList* list, const std::vector<ImVec2>& points, ImU32 color, float width, int dash);

#endif // UI_TOOLS_H
