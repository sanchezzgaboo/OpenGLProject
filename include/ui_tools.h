#ifndef UI_TOOLS_H
#define UI_TOOLS_H

#include "imgui.h"

#include <glm/glm.hpp>
#include <vector>

inline ImVec4 vec(glm::vec3 c, float alpha = 1) { return {c.r, c.g, c.b, alpha}; }
inline ImU32 color(glm::vec3 c, float alpha = 1) { return ImGui::GetColorU32(vec(c, alpha)); }
inline void tooltip(const char* text) { if (ImGui::IsItemHovered(ImGuiHoveredFlags_ForTooltip)) ImGui::SetTooltip("%s", text); }

// Solid, dashed or dotted, see Style::Dash. In ui_list.cpp
void styledLine(ImDrawList* list, const std::vector<ImVec2>& points, ImU32 color, float width, int dash);

#endif // UI_TOOLS_H
