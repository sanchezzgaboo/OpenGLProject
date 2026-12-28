// The windows of the interface: they can be moved, joined in tabs, resized and closed. The graph fills the space that they leave
#include "ui/ui.h"
#include "document/help.h"
#include "ui/tools.h"

#include <imgui_internal.h>

#include <algorithm>
#include <cmath>

static const char* const LIST = "Expressions", * const OPTIONS = "Simulation";

// The space of the windows, and in its center the one of the graph
void UI::space() {
    const ImGuiViewport* screen = ImGui::GetMainViewport();
    const ImGuiID id = ImGui::GetID("space");
    if (!ImGui::DockBuilderGetNode(id) || layoutAsked_) {
        // The simulation over the list, both at the left side
        layoutAsked_ = false;
        ImGui::DockBuilderRemoveNode(id);
        ImGui::DockBuilderAddNode(id, ImGuiDockNodeFlags_DockSpace);
        ImGui::DockBuilderSetNodeSize(id, screen->WorkSize);
        ImGuiID left, center, up, down;
        ImGui::DockBuilderSplitNode(id, ImGuiDir_Left, std::min(settings.panelWidth * scale_ / std::max(screen->WorkSize.x, 1.0f), 0.6f), &left, &center);
        ImGui::DockBuilderSplitNode(left, ImGuiDir_Up, 0.5f, &up, &down);
        ImGui::DockBuilderDockWindow(OPTIONS, up);
        ImGui::DockBuilderDockWindow(LIST, down);
        for (auto& [name, f] : floating_) { f = {true, false, {NAN, NAN}, {}}; ImGui::ClearWindowSettings(name.c_str()); }     // to their corners
        ImGui::DockBuilderFinish(id);
        fitOptions_ = 0;
    }
    ImGui::DockSpaceOverViewport(id, screen, ImGuiDockNodeFlags_PassthruCentralNode | ImGuiDockNodeFlags_NoDockingOverCentralNode | (ImGuiDockNodeFlags)ImGuiDockNodeFlags_NoCloseButton);
    if (const ImGuiDockNode* node = ImGui::DockBuilderGetCentralNode(id); node && node->Size.x > 0)
        area_ = {(int)node->Pos.x, (int)node->Pos.y, std::max((int)std::ceil(node->Size.x), 1), std::max((int)std::ceil(node->Size.y), 1)};
}

void UI::restoreLayout() {
    layoutAsked_ = true;
    settings.showList = settings.showOptions = settings.showCuts = settings.showTime = settings.showCircuit = settings.showLegend = settings.showButtons = settings.showNotes = settings.fitOptions = true;
    saveSettings_ = true;
}

void UI::optionsWindow() {
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, {0, 0});
    ImGui::SetNextWindowSize({settings.panelWidth * scale_, 420 * scale_}, ImGuiCond_FirstUseEver);
    const bool seen = ImGui::Begin(OPTIONS, &settings.showOptions, ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoFocusOnAppearing);
    ImGui::PopStyleVar();
    if (!settings.showOptions) saveSettings_ = true;
    if (seen) {
        const float width = std::max(ImGui::GetContentRegionAvail().x, 200 * scale_);
        simulationSwitch(width);
        if (graph.motor) motorPanel(width);
        else if (graph.wave) linePanel(width);
        else if (graph.quantum) quantumPanel(width);
        else if (graph.materials) materialsPanel(width);
        else if (graph.antenna) antennaPanel(width);
        else if (graph.simulate) simulationPanel(width);
        else fieldPanel(width);
        // Over the list it has the height of its options, until the border between both is dragged
        const float content = ImGui::GetCursorPosY() + ImGui::GetScrollY();
        ImGuiDockNode* node = ImGui::GetWindowDockNode();
        ImGuiDockNode* both = node ? node->ParentNode : nullptr;
        if (settings.fitOptions && both && both->SplitAxis == ImGuiAxis_Y && both->ChildNodes[1]->IsVisible && both->ChildNodes[0] == node) {
            if (fitOptions_ > 0 && ImGui::IsMouseDown(ImGuiMouseButton_Left) && std::fabs(node->Size.y - fitOptions_) > 2 && std::fabs(both->Size.y - fitTotal_) < 1) { settings.fitOptions = false; saveSettings_ = true; }
            else {
                fitTotal_ = both->Size.y;
                const float most = std::max(fitTotal_ * 0.62f, 100 * scale_);
                fitOptions_ = std::floor(std::min(content + ImGui::GetFrameHeight() + 4 * scale_, most));
                ImGui::DockBuilderSetNodeSize(node->ID, {node->Size.x, fitOptions_});
                ImGui::DockBuilderSetNodeSize(both->ChildNodes[1]->ID, {node->Size.x, std::max(fitTotal_ - fitOptions_, 1.0f)});
            }
        } else fitOptions_ = 0;
    }
    ImGui::End();
}

void UI::listWindow() {
    pressing_ = false;
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, {0, 0});
    ImGui::SetNextWindowSize({settings.panelWidth * scale_, 420 * scale_}, ImGuiCond_FirstUseEver);
    const bool seen = ImGui::Begin(LIST, &settings.showList, ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoScrollbar | ImGuiWindowFlags_NoScrollWithMouse);
    ImGui::PopStyleVar();
    if (!settings.showList) saveSettings_ = true;
    if (seen) panel(std::max(ImGui::GetWindowWidth(), 200 * scale_));
    ImGui::End();
}

// A small window over the graph, such as the ones of the curves. It is at a corner until it is moved, and then it stays where it is
// name: with ### before it, so the title can change
bool UI::beginFloating(const char* name, const std::string& title, bool& open, ImVec2 corner, ImVec2 size) {
    Floating& f = floating_[name];
    const std::string full = title + name;
    const ImGuiWindow* window = ImGui::FindWindowByName(name);
    if (!f.known) { f.known = true; f.moved = ImGui::FindWindowSettingsByID(ImHashStr(name)) != nullptr; }
    else if (window && !f.moved && !std::isnan(f.at.x)) f.moved = window->DockId != 0 || std::fabs(window->Pos.x - f.at.x) + std::fabs(window->Pos.y - f.at.y) > 1 || std::fabs(window->SizeFull.x - f.size.x) + std::fabs(window->SizeFull.y - f.size.y) > 1;
    ImGuiWindowFlags flags = ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_NoScrollbar | ImGuiWindowFlags_NoScrollWithMouse | ImGuiWindowFlags_NoNav;
    if (!f.moved) {
        f.size = {std::floor(size.x), std::floor(size.y)};
        f.at = {std::floor(corner.x), std::floor(corner.y - size.y)};
        ImGui::SetNextWindowPos(f.at);
        ImGui::SetNextWindowSize(f.size);
        flags |= ImGuiWindowFlags_NoSavedSettings;
    }
    ImGui::SetNextWindowSizeConstraints({200 * scale_, 110 * scale_}, {1e5f, 1e5f});
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, {0, 0});
    const bool seen = ImGui::Begin(full.c_str(), &open, flags);
    ImGui::PopStyleVar();
    if (!open) saveSettings_ = true;
    return seen;
}

// What the colors mean, in the lower right corner of the graph. Returns where another one can be, above it
float UI::legend(float bottom, const ColorScale& s, bool busy) {
    figure::ColorBar bar{s.title + (s.unit.empty() ? "" : " (" + s.unit + ")"), s.low, s.high, {}, s.log};
    for (int i = 0; i <= 64; i++) bar.colors.push_back(s.ink(i / 64.0));
    bars_.push_back(std::move(bar));                                  // for the figures
    if (!settings.showLegend) return bottom;
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    const Theme& t = theme_;
    const float margin = 16 * scale_, line = ImGui::GetTextLineHeight(), pad = 8 * scale_, height = 12 * scale_, width = std::min(220 * scale_, area_.width * 0.5f);
    const ImVec2 a = {area_.x + area_.width - margin - width, bottom - line - height - 4 * scale_};
    list->AddRectFilled({a.x - pad, a.y - line - 4 * scale_ - pad}, {a.x + width + pad, a.y + height + line + 4 * scale_ + pad}, color(t.panel, 0.85f), 6 * scale_);
    list->AddText({a.x, a.y - line - 4 * scale_}, color(t.text), busy ? "Calculating..." : s.title.c_str());
    for (int i = 0; i < 32; i++) {
        const auto at = [&](int k) { return color(s.ink(k / 32.0)); };
        list->AddRectFilledMultiColor({a.x + width * i / 32, a.y}, {a.x + width * (i + 1) / 32, a.y + height}, at(i), at(i + 1), at(i + 1), at(i));
    }
    const std::string low = s.written(s.low), high = s.written(s.high), middle = s.written(s.log ? std::sqrt(s.low * s.high) : (s.low + s.high) / 2);
    const float y = a.y + height + 3 * scale_;
    const auto wide = [](const std::string& x) { return ImGui::CalcTextSize(x.c_str()).x; };
    list->AddText({a.x, y}, color(t.text, 0.8f), low.c_str());
    if (width > wide(low) + wide(middle) + wide(high) + 30 * scale_) list->AddText({a.x + (width - wide(middle)) / 2, y}, color(t.text, 0.8f), middle.c_str());
    list->AddText({a.x + width - wide(high), y}, color(t.text, 0.8f), high.c_str());
    return a.y - line - 4 * scale_ - 2 * pad - 6 * scale_;
}

void rowName(const char* panel, const char* name) {
    const char* const help = rowHelp(panel, name);
    const ImVec2 p = ImGui::GetCursorScreenPos();
    const float y = p.y + ImGui::GetCurrentWindow()->DC.CurrLineTextBaseOffset;
    ImGui::TextDisabled("%s", name);
    if (!*help || !ImGui::IsItemHovered()) return;
    ImGui::GetWindowDrawList()->AddText({p.x, y}, ImGui::GetColorU32(ImGuiCol_Text), name);        // it can be asked
    tooltip(help);
}

void UI::section(const char* name, const char* help, float width) {
    const float pad = 10 * scale_;
    ImGui::SetCursorPos({pad, ImGui::GetCursorPosY() + 5 * scale_});
    const ImVec2 p = ImGui::GetCursorScreenPos();
    ImGui::PushStyleColor(ImGuiCol_Text, vec(theme_.palette[settings.accent]));
    ImGui::TextUnformatted(name);
    ImGui::PopStyleColor();
    tooltip(help);
    const float x = p.x + ImGui::CalcTextSize(name).x + 8 * scale_, y = p.y + ImGui::GetTextLineHeight() / 2;
    ImGui::GetWindowDrawList()->AddLine({x, y}, {std::max(x, p.x + width - 2 * pad), y}, color(theme_.border));
    ImGui::SetCursorPosY(ImGui::GetCursorPosY() + 2 * scale_);
}
