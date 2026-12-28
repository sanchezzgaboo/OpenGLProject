// The Settings window: pages on the left and a tile for each setting. Changes are
// applied at once, so the graph behind the window shows them.
#include "ui/ui.h"

#include "imgui.h"

#include <algorithm>
#include <functional>

namespace {

ImVec4 vec(glm::vec3 c, float alpha = 1) { return {c.r, c.g, c.b, alpha}; }
ImU32 pack(glm::vec3 c, float alpha = 1) { return ImGui::GetColorU32(vec(c, alpha)); }

const char* const PAGES[] = {"Themes", "Colors", "Interface", "2D graph", "3D graph", "Numbers", "Sliders", "Mouse", "Program"};

// Draws tiles from left to right, in as many columns as fit
class Tiles {
public:
    Tiles(const Theme& theme, float scale) : theme_(theme), scale_(scale) {
        const float available = ImGui::GetContentRegionAvail().x;
        gap_ = 10 * scale;
        columns_ = std::max(1, (int)((available + gap_) / (270 * scale)));
        width_ = (available - gap_ * (columns_ - 1)) / columns_;
    }

    void tile(const char* title, const char* description, const std::function<void()>& control, float height = 118) {
        if (count_++ % columns_) ImGui::SameLine(0, gap_);
        ImGui::PushStyleColor(ImGuiCol_ChildBg, vec(theme_.window));
        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, {12 * scale_, 10 * scale_});
        ImGui::BeginChild(title, {width_, height * scale_}, ImGuiChildFlags_Borders, ImGuiWindowFlags_NoScrollbar | ImGuiWindowFlags_NoScrollWithMouse);
        ImGui::PopStyleVar();
        ImGui::PopStyleColor();
        ImGui::PushStyleColor(ImGuiCol_Text, vec(theme_.title));
        ImGui::TextUnformatted(title);
        ImGui::PopStyleColor();
        ImGui::PushStyleColor(ImGuiCol_Text, vec(theme_.dimText));
        ImGui::PushFont(nullptr, ImGui::GetStyle().FontSizeBase * 0.86f);
        ImGui::TextWrapped("%s", description);
        ImGui::PopFont();
        ImGui::PopStyleColor();
        ImGui::SetCursorPosY(height * scale_ - ImGui::GetFrameHeight() - 10 * scale_);
        ImGui::SetNextItemWidth(-1);
        control();
        ImGui::EndChild();
    }

    float width() const { return width_; }

private:
    const Theme& theme_;
    float scale_, gap_ = 0, width_ = 0;
    int columns_ = 1, count_ = 0;
};

} // namespace

void UI::settingsWindow() {
    const ImVec2 screen = ImGui::GetIO().DisplaySize;
    const Theme t = theme_;
    const glm::vec3 accent = t.palette[settings.accent];
    ImGui::SetNextWindowSize({std::min(800 * scale_, screen.x - 20), std::min(560 * scale_, screen.y - 20)}, ImGuiCond_Appearing);
    ImGui::SetNextWindowPos({screen.x / 2, screen.y / 2}, ImGuiCond_Appearing, {0.5f, 0.5f});
    ImGui::SetNextWindowSizeConstraints({420 * scale_, 260 * scale_}, screen);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 1);
    const bool visible = ImGui::Begin("Settings", &settingsOpen, ImGuiWindowFlags_NoCollapse);
    ImGui::PopStyleVar();
    if (!visible) { ImGui::End(); return; }
    if (ImGui::IsWindowFocused(ImGuiFocusedFlags_RootAndChildWindows) && !ImGui::IsAnyItemActive() && ImGui::IsKeyPressed(ImGuiKey_Escape))
        settingsOpen = false;

    bool changed = false;
    // Controls
    auto toggle = [&](const char* id, bool& value) {
        changed |= UI::toggle(id, value);
        ImGui::SameLine();
        ImGui::TextDisabled(value ? "On" : "Off");
    };
    auto choose = [&](const char* id, int& value, std::initializer_list<const char*> names) {
        ImGui::PushID(id);
        const float gap = 3 * scale_, width = (ImGui::GetContentRegionAvail().x - gap * (names.size() - 1)) / names.size();
        int i = 0;
        for (const char* name : names) {
            if (i) ImGui::SameLine(0, gap);
            const bool selected = value == i;
            if (selected) {
                ImGui::PushStyleColor(ImGuiCol_Button, vec(accent));
                ImGui::PushStyleColor(ImGuiCol_ButtonHovered, vec(accent));
                ImGui::PushStyleColor(ImGuiCol_Text, t.dark ? vec(t.border) : ImVec4(1, 1, 1, 1));
            }
            ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, {2 * scale_, 6 * scale_});
            if (ImGui::Button(name, {width, 0})) { value = i; changed = true; }
            ImGui::PopStyleVar();
            if (selected) ImGui::PopStyleColor(3);
            i++;
        }
        ImGui::PopID();
    };
    auto bar = [&](const char* id, float& value, float low, float high, const char* format) {
        char text[40], widest[40];
        std::snprintf(text, sizeof text, format, value);
        std::snprintf(widest, sizeof widest, format, high);
        double v = value;
        const bool moved = track(id, v, low, high, ImGui::GetContentRegionAvail().x, text, ImGui::CalcTextSize(widest).x + 8 * scale_);
        if (!moved) return false;
        value = (float)v;
        return true;
    };
    // logarithmic: for values of very different sizes
    auto whole = [&](const char* id, int& value, int low, int high, const char* format = "%d", bool logarithmic = false) {
        char text[40], widest[40];
        std::snprintf(text, sizeof text, format, value);
        std::snprintf(widest, sizeof widest, format, high);
        double v = logarithmic ? std::log(value) : value;
        if (track(id, v, logarithmic ? std::log(low) : low, logarithmic ? std::log(high) : high, ImGui::GetContentRegionAvail().x, text, ImGui::CalcTextSize(widest).x + 8 * scale_)) {
            value = std::clamp((int)std::lround(logarithmic ? std::exp(v) : v), low, high);
            changed = true;
        }
    };

    auto slider = [&](const char* id, float& value, float low, float high, const char* format) { if (bar(id, value, low, high, format)) changed = true; };

    // Pages
    ImGui::BeginChild("pages", {150 * scale_, 0});
    for (int i = 0; i < IM_ARRAYSIZE(PAGES); i++) {
        const ImVec2 p = ImGui::GetCursorScreenPos();
        const bool selected = settingsPage == i;
        ImGui::PushStyleColor(ImGuiCol_Button, selected ? vec(t.fieldHovered) : ImVec4(0, 0, 0, 0));
        ImGui::PushStyleVar(ImGuiStyleVar_ButtonTextAlign, {0, 0.5f});
        if (ImGui::Button(PAGES[i], {-1, 0})) settingsPage = i;
        ImGui::PopStyleVar();
        ImGui::PopStyleColor();
        if (selected) ImGui::GetWindowDrawList()->AddRectFilled(p, {p.x + 3 * scale_, p.y + ImGui::GetFrameHeight()}, pack(accent));
    }
    const float footer = ImGui::GetFrameHeightWithSpacing() * (previousSettings_ ? 2 : 1);
    ImGui::SetCursorPosY(std::max(ImGui::GetCursorPosY() + 8 * scale_, ImGui::GetWindowHeight() - footer));
    if (previousSettings_ && ImGui::Button("Undo", {-1, 0})) {
        settings = *previousSettings_;
        previousSettings_.reset();
        changed = true;
    }
    if (ImGui::Button("Restore all", {-1, 0})) {
        previousSettings_ = settings;
        settings = Settings{};
        changed = true;
    }
    ImGui::EndChild();
    ImGui::SameLine();

    ImGui::PushID(settingsPage);
    ImGui::BeginChild("tiles", {0, 0});
    Tiles tiles(t, scale_);
    switch (settingsPage) {
    case 0:
        for (int i = 0; i < THEME_COUNT; i++)
            tiles.tile(THEME_NAMES[i], settings.theme == i ? "In use" : "Click to use it", [&] {
                // A small graph with the colors of the theme
                const Theme& other = baseTheme(i);
                const float height = 104 * scale_, width = ImGui::GetContentRegionAvail().x;
                ImGui::SetCursorPosY(ImGui::GetWindowHeight() - height - 12 * scale_);
                const ImVec2 p = ImGui::GetCursorScreenPos(), q = {p.x + width, p.y + height};
                if (ImGui::InvisibleButton("##theme", {width, height})) { settings.theme = i; changed = true; }
                ImDrawList* list = ImGui::GetWindowDrawList();
                const float side = width * 0.34f, middle = p.y + height * 0.5f;
                list->AddRectFilled(p, q, pack(other.background()), 5 * scale_);
                list->PushClipRect(p, q, true);
                for (int k = 1; k < 6; k++) {
                    const float x = p.x + side + (width - side) * k / 6;
                    list->AddLine({x, p.y}, {x, q.y}, pack(other.majorGrid()));
                }
                list->AddLine({p.x + side, middle}, {q.x, middle}, pack(other.axis()), 1.5f * scale_);
                for (int curve = 0; curve < 3; curve++) {
                    for (int k = 0; k <= 60; k++)
                        list->PathLineTo({p.x + side + (width - side) * k / 60, middle - height * (0.36f - 0.1f * curve) * std::sin(k * 0.105f * (curve + 1))});
                    list->PathStroke(pack(other.palette[curve]), 0, 2 * scale_);
                }
                list->AddRectFilled(p, {p.x + side, q.y}, pack(other.panel), 5 * scale_, ImDrawFlags_RoundCornersLeft);
                for (int k = 0; k < 5; k++) {
                    const float y = p.y + (14 + 18 * k) * scale_;
                    list->AddCircleFilled({p.x + 12 * scale_, y}, 4 * scale_, pack(other.palette[k]));
                    list->AddRectFilled({p.x + 24 * scale_, y - 2 * scale_}, {p.x + side - (8 + 7 * (k % 3)) * scale_, y + 2 * scale_}, pack(other.syntax[1 + k]), 2 * scale_);
                }
                list->PopClipRect();
                if (settings.theme == i || ImGui::IsItemHovered())
                    list->AddRect(p, q, pack(settings.theme == i ? accent : t.dimText), 5 * scale_, 0, 2 * scale_);
            }, 176);
        break;
    case 1: {
        static const char* const NAMES[] = {"Background", "Small grid", "Large grid", "Axes", "Numbers"};
        for (int i = 0; i < THEME_COLORS + PALETTE_SIZE; i++) {
            const std::string name = i < THEME_COLORS ? NAMES[i] : "Expression color " + std::to_string(i - THEME_COLORS + 1);
            tiles.tile(name.c_str(), settings.colors[i] < 0 ? "Color of the theme" : "Your color", [&] {
                glm::vec3 c = i < THEME_COLORS ? t.graph[i] : t.palette[i - THEME_COLORS];
                ImGui::SetNextItemWidth(ImGui::GetContentRegionAvail().x - (settings.colors[i] < 0 ? 0 : 68 * scale_));
                if (ImGui::ColorEdit3("##color", &c.x, ImGuiColorEditFlags_DisplayHex)) { settings.colors[i] = toHex(c); changed = true; }
                if (settings.colors[i] < 0) return;
                ImGui::SameLine();
                if (ImGui::Button("Reset", {-1, 0})) { settings.colors[i] = -1; changed = true; }
            }, 98);
        }
        break;
    }
    case 2:
        tiles.tile("Size", "Text and buttons.", [&] {
            // Applied when the mouse is released, because the slider also changes its size
            static float size = 0;
            if (!ImGui::IsAnyItemActive()) size = settings.interfaceSize * 100;
            bar("##size", size, 70, 200, "%.0f%%");
            if (ImGui::IsItemDeactivatedAfterEdit()) { settings.interfaceSize = size / 100; changed = true; }
        });
        tiles.tile("Windows", "Drag their titles to move them or to join them, and their borders to change their size. The ones that are closed are in the menu View.", [&] { if (ImGui::Button("Restore the layout")) restoreLayout(); });
        tiles.tile("Accent color", "Buttons and selected elements.", [&] {
            const float side = std::min(24 * scale_, (ImGui::GetContentRegionAvail().x - 6 * 5 * scale_) / 7);
            for (int i = 0; i < PALETTE_SIZE; i++) {
                ImGui::PushID(i);
                if (i) ImGui::SameLine(0, 5 * scale_);
                const ImVec2 p = ImGui::GetCursorScreenPos();
                if (ImGui::InvisibleButton("##accent", {side, side})) { settings.accent = i; changed = true; }
                const ImVec2 c = {p.x + side / 2, p.y + side / 2};
                ImGui::GetWindowDrawList()->AddCircleFilled(c, side / 2 - 3 * scale_, pack(t.palette[i]));
                if (settings.accent == i) ImGui::GetWindowDrawList()->AddCircle(c, side / 2, pack(t.title), 0, 1.5f * scale_);
                ImGui::PopID();
            }
        });
        tiles.tile("Colored expressions", "Functions, numbers and variables with different colors, like a code editor.", [&] { toggle("##highlight", settings.highlight); });
        tiles.tile("Math font", "Formulas with the letters of a book.", [&] { toggle("##font", settings.mathFont); });
        break;
    case 3:
        tiles.tile("Line width", "Thickness of the curves.", [&] { slider("##line", settings.lineWidth, 1, 8, "%.1f px"); });
        tiles.tile("Opacity of the regions", "For inequalities, such as y < x.", [&] {
            float percent = settings.regionOpacity * 100;
            if (bar("##region", percent, 5, 80, "%.0f%%")) { settings.regionOpacity = percent / 100; changed = true; }
        });
        tiles.tile("Distance between numbers", "Smallest space between the large lines of the grid.", [&] { slider("##spacing", settings.gridSpacing, 50, 200, "%.0f px"); });
        tiles.tile("Small grid", "Thin lines between the numbers.", [&] { toggle("##minor", settings.minorGrid); });
        tiles.tile("Large grid", "Lines at each number.", [&] { toggle("##major", settings.majorGrid); });
        tiles.tile("Axes", "Lines x = 0 and y = 0.", [&] { toggle("##axes", settings.axes); });
        tiles.tile("Numbers", "Values along the axes.", [&] { toggle("##numbers", settings.numbers); });
        tiles.tile("Coordinates", "Show the point when the mouse is on a curve.", [&] { toggle("##trace", settings.trace); });
        tiles.tile("Points of interest", "Axis crossings, maximums, minimums and intersections of the selected curve.", [&] { toggle("##points", settings.points); });
        break;
    case 4:
        tiles.tile("Detail of the surfaces", "More squares show smaller details, but need more work.", [&] {
            int level = settings.meshSize <= 120 ? 0 : settings.meshSize <= 240 ? 1 : 2;
            choose("mesh", level, {"Low", "Normal", "High"});
            const int size = 120 << level;
            if (changed && size != settings.meshSize) settings.meshSize = size;
        });
        tiles.tile("Field of view", "A larger angle gives more perspective.", [&] { slider("##fov", settings.fieldOfView, 20, 90, "%.0f\xC2\xB0"); });
        tiles.tile("Lines on the surfaces", "They help to see the shape.", [&] { toggle("##lines", settings.surfaceLines); });
        tiles.tile("Intersections", "Curves where two surfaces cross.", [&] { toggle("##crossings", settings.crossings); });
        tiles.tile("Box", "Edges of the cube around the graph.", [&] { toggle("##box", settings.box); });
        tiles.tile("Floor grid", "Lines on the plane z = 0.", [&] { toggle("##floor", settings.floorGrid); });
        tiles.tile("Axes", "Lines x, y and z.", [&] { toggle("##axes3", settings.axes3D); });
        tiles.tile("Numbers", "Values on the edges of the box.", [&] { toggle("##numbers3", settings.numbers3D); });
        break;
    case 5:
        tiles.tile("Imaginary unit", "The square root of -1. It is always j, and i can also be used.", [&] {
            int both = settings.math.alsoI;
            choose("unit", both, {"j", "j and i"});
            settings.math.alsoI = both != 0;
        });
        tiles.tile("Angles", "For sin, cos, tan, their inverses and arg.", [&] {
            int degrees = settings.math.degrees;
            choose("angles", degrees, {"Radians", "Degrees"});
            settings.math.degrees = degrees != 0;
        });
        tiles.tile("Curves with complex values", "Part of the value that is drawn. Use abs( ) or arg( ) to choose it in one line.", [&] {
            choose("complex", settings.math.complexAs, {"Real", "Imag.", "Magn.", "Arg."});
        });
        tiles.tile("Exact results", "The formula of each integral and derivative, under its line.", [&] { toggle("##exact", settings.math.exact); });
        tiles.tile("Integrals with their formulas", "Usually much faster. Without it they are calculated only with numbers.", [&] { toggle("##formulas", settings.math.formulas); });
        tiles.tile("Magnitude and argument", "Show them under each complex result.", [&] { toggle("##polar", settings.polar); });
        tiles.tile("Digits", "Of the results in the list.", [&] { whole("##digits", settings.digits, 2, 15); });
        tiles.tile("Maximum terms", "Of each sum in the graphics card. The processor does the longer ones.", [&] {
            whole("##terms", settings.math.maxTerms, 10, 5000, "%d", true);
        });
        break;
    case 6: {
        auto number = [&](const char* id, double& value, double other, bool isMinimum) {
            double v = value;
            ImGui::InputDouble(id, &v, 0, 0, "%.6g");
            if (ImGui::IsItemDeactivatedAfterEdit() && (isMinimum ? v < other : v > other)) { value = v; changed = true; }
        };
        tiles.tile("Smallest value", "Of the new sliders. Each one can be changed in the list.", [&] { number("##low", settings.sliderMin, settings.sliderMax, true); });
        tiles.tile("Largest value", "Of the new sliders.", [&] { number("##high", settings.sliderMax, settings.sliderMin, false); });
        tiles.tile("Speed", "Time that a moving slider takes from side to side.", [&] {
            float seconds = (float)settings.sweepTime;
            slider("##sweep", seconds, 1, 60, "%.0f s");
            settings.sweepTime = seconds;
        });
        break;
    }
    case 7:
        tiles.tile("Zoom speed", "Of the mouse wheel.", [&] { slider("##zoom", settings.zoomSpeed, 0.2f, 4, "%.1fx"); });
        tiles.tile("Turning speed", "When dragging a 3D graph.", [&] { slider("##turn", settings.turnSpeed, 0.2f, 4, "%.1fx"); });
        tiles.tile("Invert the wheel", "Turn it forward to zoom out.", [&] { toggle("##invert", settings.invertWheel); });
        break;
    default:
        tiles.tile("Open the last list", "Continue where you closed the program.", [&] { toggle("##restore", settings.restore); });
        tiles.tile("Vertical sync", "Avoids cuts in the image while it moves.", [&] { toggle("##vsync", settings.vsync); });
        break;
    }
    ImGui::EndChild();
    ImGui::PopID();
    ImGui::End();
    if (changed) settingChanged();
}
