#include "ui.h"

#include "imgui.h"
#include "imgui_internal.h"
#include "misc/cpp/imgui_stdlib.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <glm/gtc/matrix_transform.hpp>

namespace {

ImU32 color(glm::vec3 c, float alpha = 1) { return ImGui::GetColorU32(ImVec4(c.r, c.g, c.b, alpha)); }
ImVec4 vec(glm::vec3 c, float alpha = 1) { return {c.r, c.g, c.b, alpha}; }

struct Example { const char* name; std::vector<std::string> lines; };

const std::vector<Example>& examples(bool is3D) {
    static const std::vector<Example> flat = {
        {"Parabola with sliders", {"y = a x^2 + b x + c", "a = 1", "b = 0", "c = -2"}},
        {"Your own function", {"f(x) = sin(x^2)", "y = f(x/2) + 3", "y = -f(x) - 3"}},
        {"Square wave (Fourier)", {"f(x) = 4/pi*(sin(x) + sin(3x)/3 + sin(5x)/5 + sin(7x)/7)", "y = sign(sin(x))"}},
        {"Circle and heart", {"x^2 + y^2 = 16", "(x^2 + y^2 - 4)^3 = x^2 y^3"}},
        {"Regions", {"y > x^2 - 3", "y <= x + 1", "x^2 + y^2 < 9"}},
        {"Curves with jumps", {"y = tan(x)", "y = floor(x)", "y = 1/x"}},
        {"Fourier: square wave", {"f(x) = sign(sin(x))", "c(n) = 1/(2pi) int_-pi^pi f(t) e^(-i n t) dt", "N = 5",
                                  "g(x) = sum_(n=-N)^N c(n) e^(i n x)"}},
        {"Fourier: any period", {"T = 4", "f(x) = mod(x, T)", "c(n) = 1/T int_0^T f(t) e^(-2pi i n t/T) dt", "N = 8",
                                 "g(x) = sum_(n=-N)^N c(n) e^(2pi i n x/T)"}},
        {"Fourier: magnitudes", {"f(x) = sign(sin(x))", "c(n) = 1/(2pi) int_-pi^pi f(t) e^(-i n t) dt", "stem_(n=-9)^9 |c(n)|", "c(1)"}},
        {"Fourier: arguments", {"f(x) = sign(sin(x))", "c(n) = 1/(2pi) int_-pi^pi f(t) e^(-i n t) dt", "stem_(n=-9)^9 arg(c(n))"}},
        {"Complex plane", {"|x + i y - 3| + |x + i y + 3| = 8", "|x + i y - w| < 1", "w = 2 + i", "|w|", "arg(w)"}},
        {"Damped oscillation", {"y = 4e^(-a|x|)cos(b x)", "a = 0.3", "b = 5"}},
    };
    static const std::vector<Example> space = {
        {"Ripples", {"z = 4sin(a sqrt(x^2 + y^2))/sqrt(x^2 + y^2 + 1)", "a = 2"}},
        {"Saddle", {"z = (x^2 - y^2)/a", "a = 5"}},
        {"Sphere and plane", {"x^2 + y^2 + z^2 = 9", "z = x/2"}},
        {"Torus", {"(sqrt(x^2 + y^2) - 3)^2 + z^2 = a^2", "a = 1.2"}},
        {"Your own function", {"f(x, y) = sin(x) + cos(y)", "z = f(x, y) - 3"}},
        {"Magnitude of a complex function", {"z = |sin(x + i y)|"}},
        {"Gyroid", {"sin(x)cos(y) + sin(y)cos(z) + sin(z)cos(x) = 0"}},
    };
    return is3D ? space : flat;
}

std::string shortNumber(double v) {
    char text[64];
    std::snprintf(text, sizeof text, "%.6g", v == 0 ? 0.0 : v);
    return text;
}

// Text with an outline of the background color, readable over the curves
void label(ImDrawList* list, ImVec2 p, const std::string& text, const Theme& t) {
    for (int dx = -1; dx <= 1; dx++)
        for (int dy = -1; dy <= 1; dy++)
            if (dx || dy) list->AddText({p.x + dx * 1.5f, p.y + dy * 1.5f}, color(t.background(), 0.9f), text.c_str());
    list->AddText(p, color(t.numbers()), text.c_str());
}

void tooltip(const char* text) {
    if (ImGui::IsItemHovered(ImGuiHoveredFlags_ForTooltip)) ImGui::SetTooltip("%s", text);
}

} // namespace

std::vector<std::string> UI::exampleNames(bool is3D) {
    std::vector<std::string> names;
    for (const Example& e : examples(is3D)) names.push_back(e.name);
    return names;
}

void UI::loadFonts() {
    // Fonts of the operating system. Without them, Dear ImGui uses its own.
    auto load = [](std::initializer_list<const char*> paths) -> ImFont* {
        for (const char* path : paths) {
            std::error_code ignored;
            if (!std::filesystem::exists(path, ignored)) continue;
            if (ImFont* font = ImGui::GetIO().Fonts->AddFontFromFileTTF(path, 18)) return font;
        }
        return nullptr;
    };
    if (!load({"C:/Windows/Fonts/segoeui.ttf", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", "/usr/share/fonts/TTF/DejaVuSans.ttf",
               "/usr/share/fonts/noto/NotoSans-Regular.ttf"}))
        ImGui::GetIO().Fonts->AddFontDefault();
    codeFont_ = load({"C:/Windows/Fonts/consola.ttf", "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf",
                      "/usr/share/fonts/TTF/DejaVuSansMono.ttf", "/usr/share/fonts/noto/NotoSansMono-Regular.ttf"});
}

void UI::prepare(float dpi) {
    if (!restyle_ && dpi == dpi_) return;
    restyle_ = false;
    dpi_ = dpi;
    scale_ = dpi * settings.interfaceSize;
    theme_ = currentTheme(settings);
    const Theme& t = theme_;
    const glm::vec3 accent = t.palette[settings.accent];
    ImGuiStyle style;
    t.dark ? ImGui::StyleColorsDark(&style) : ImGui::StyleColorsLight(&style);
    style.WindowRounding = 6; style.ChildRounding = 5; style.FrameRounding = 4; style.PopupRounding = 6; style.GrabRounding = 4;
    style.WindowBorderSize = 0; style.FramePadding = {9, 6}; style.ItemSpacing = {8, 6}; style.WindowPadding = {10, 10};
    style.ScrollbarSize = 11; style.GrabMinSize = 16; style.WindowTitleAlign = {0.5f, 0.5f};
    auto& c = style.Colors;
    c[ImGuiCol_Text] = vec(t.text);
    c[ImGuiCol_TextDisabled] = vec(t.dimText);
    c[ImGuiCol_InputTextCursor] = vec(accent);
    c[ImGuiCol_WindowBg] = vec(t.panel);
    c[ImGuiCol_ChildBg] = {0, 0, 0, 0};
    c[ImGuiCol_PopupBg] = vec(t.window);
    c[ImGuiCol_Border] = c[ImGuiCol_Separator] = vec(t.border);
    c[ImGuiCol_TitleBg] = c[ImGuiCol_TitleBgActive] = c[ImGuiCol_TitleBgCollapsed] = vec(t.panel);
    c[ImGuiCol_FrameBg] = vec(t.field);
    c[ImGuiCol_FrameBgHovered] = c[ImGuiCol_FrameBgActive] = vec(t.fieldHovered);
    c[ImGuiCol_Button] = vec(t.fieldHovered);
    c[ImGuiCol_ButtonHovered] = vec(glm::mix(t.fieldHovered, t.text, 0.15f));
    c[ImGuiCol_ButtonActive] = vec(accent, 0.6f);
    c[ImGuiCol_SliderGrab] = c[ImGuiCol_SliderGrabActive] = c[ImGuiCol_CheckMark] = vec(accent);
    c[ImGuiCol_Header] = c[ImGuiCol_HeaderHovered] = vec(accent, 0.25f);
    c[ImGuiCol_HeaderActive] = c[ImGuiCol_TextSelectedBg] = vec(accent, 0.35f);
    c[ImGuiCol_ScrollbarBg] = {0, 0, 0, 0};
    c[ImGuiCol_ScrollbarGrab] = vec(t.dimText, 0.45f);
    c[ImGuiCol_ScrollbarGrabHovered] = c[ImGuiCol_ScrollbarGrabActive] = vec(t.dimText, 0.8f);
    c[ImGuiCol_ResizeGrip] = vec(t.dimText, 0.2f);
    c[ImGuiCol_ResizeGripHovered] = c[ImGuiCol_ResizeGripActive] = vec(accent, 0.6f);
    style.ScaleAllSizes(scale_);
    style.FontScaleDpi = scale_;
    ImGui::GetStyle() = style;
}

void UI::settingChanged() { saveSettings_ = restyle_ = true; }

bool UI::takeSettingsRequest() {
    const bool request = saveSettings_;
    saveSettings_ = false;
    return request;
}

std::string UI::number(const Value& v) const {
    auto real = [&](double x) {
        char text[64];
        std::snprintf(text, sizeof text, "%.*g", settings.digits, x == 0 ? 0.0 : x);
        return std::string(text);
    };
    if (std::isnan(v.re) || std::isnan(v.im)) return "undefined";
    if (!v.complex) return real(v.re);
    // A rounding error next to a much larger part is not shown
    const double size = std::hypot(v.re, v.im) * 1e-14;
    const double re = std::fabs(v.re) < size ? 0 : v.re, im = std::fabs(v.im) < size ? 0 : v.im;
    const std::string part = (std::fabs(im) == 1 ? "" : real(std::fabs(im))) + settings.math.imaginary;
    if (re == 0) return im == 0 ? "0" : (im < 0 ? "-" : "") + part;
    return im == 0 ? real(re) : real(re) + (im < 0 ? " - " : " + ") + part;
}

// The text of an expression with a color for each kind of piece, like a code editor
void UI::colorText(const std::string& text, float x, float y, float right, float scroll) {
    ImDrawList* list = ImGui::GetWindowDrawList();
    list->PushClipRect({x, y - 4 * scale_}, {right, y + ImGui::GetFontSize() + 4 * scale_}, true);
    size_t i = 0;
    for (const auto& [length, piece] : highlight(text, settings.math)) {
        const char *from = text.data() + i, *to = from + length;
        // Measured from the start, so it matches the cursor of the text field
        list->AddText({x - scroll + ImGui::CalcTextSize(text.data(), from).x, y}, color(theme_.syntax[(int)piece]), from, to);
        i += length;
    }
    list->PopClipRect();
}

bool UI::animating() const {
    return dragging_ || std::any_of(graph.expressions.begin(), graph.expressions.end(), [](const Expression& e) { return e.playing; });
}

bool UI::typing() const { return lastEdit_ >= 0 && ImGui::GetTime() - lastEdit_ < 0.2; }

bool UI::takeSaveRequest() {
    const bool request = saveRequest_;
    saveRequest_ = false;
    return request;
}

void UI::replaceAll(const std::vector<std::string>& texts) {
    previous_ = graph.expressions;
    graph.expressions.clear();
    for (const std::string& t : texts) graph.add(t);
    changed_ = true;
}

void UI::loadExample(bool is3D, int index) {
    graph.is3D = is3D;
    replaceAll(examples(is3D).at(index).lines);
    resetView();
}

void UI::resetView() {
    if (graph.is3D) view3D = View3D{};
    else { view2D = View2D{}; view2D.unitsPerPixel = 20.0 / std::max(std::min(area_.width, area_.height), 200); }
}

void UI::set3D(bool is3D) {
    if (graph.is3D == is3D) return;
    graph.is3D = is3D;
    changed_ = true;
}

void UI::insert(const std::string& text) {
    int index = -1;
    for (int i = 0; i < (int)graph.expressions.size(); i++)
        if (graph.expressions[i].id == activeId_) index = i;
    if (index < 0) index = graph.add("");
    Expression& e = graph.expressions[index];
    e.text += text;
    activeId_ = focusId_ = caretId_ = e.id;
    changed_ = true;
}

void UI::frame(double seconds) {
    const ImVec2 size = ImGui::GetIO().DisplaySize;
    const float panelWidth = panelOpen ? std::min(settings.panelWidth * scale_, size.x * 0.6f) : 0;
    const bool first = area_.width <= 1;
    area_ = {(int)panelWidth, 0, std::max((int)(size.x - panelWidth), 1), std::max((int)size.y, 1)};
    if (first) resetView();

    const MathOptions &a = settings.math, &b = graph.options;
    if (a.imaginary != b.imaginary || a.degrees != b.degrees || a.complexAs != b.complexAs || a.maxTerms != b.maxTerms) changed_ = true;
    graph.options = settings.math;
    graph.defaultMin = settings.sliderMin; graph.defaultMax = settings.sliderMax; graph.sweepTime = settings.sweepTime;

    if (graph.expressions.empty()) graph.add("");
    if (graph.animate(std::min(seconds, 0.1))) changed_ = true;
    if (changed_) { graph.analyze(); changed_ = false; saveRequest_ = true; }

    mouse();
    graph.is3D ? labels3D() : labels2D();
    if (panelOpen) panel(panelWidth, size.y);
    toolbar();
    if (ImGui::IsKeyChordPressed(ImGuiMod_Ctrl | ImGuiKey_Comma)) settingsOpen = !settingsOpen;
    if (settingsOpen) settingsWindow();
    if (changed_) { graph.analyze(); changed_ = false; saveRequest_ = true; }
}

void UI::panel(float width, float height) {
    const Theme& t = theme_;
    ImGui::SetNextWindowPos({0, 0});
    ImGui::SetNextWindowSize({width, height});
    ImGui::PushStyleVar(ImGuiStyleVar_WindowRounding, 0);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, {0, 0});
    ImGui::Begin("##panel", nullptr, ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoBringToFrontOnFocus);
    ImGui::PopStyleVar(2);

    const float pad = 10 * scale_;
    ImGui::SetCursorPos({pad, pad});
    if (ImGui::Button("+ Add")) {
        const int i = graph.add("");
        activeId_ = focusId_ = graph.expressions[i].id;
        changed_ = true;
    }
    tooltip("Add an expression (Enter)");
    ImGui::SameLine();
    auto menu = [&](const char* name, const char* popup) {
        if (ImGui::Button(name)) ImGui::OpenPopup(popup);
        if (ImGui::IsItemClicked() || ImGui::IsItemDeactivated()) {
            popupX_ = ImGui::GetItemRectMin().x;
            popupY_ = ImGui::GetItemRectMax().y + 4 * scale_;
        }
    };
    menu("Functions", "functions");
    ImGui::SameLine();
    menu("Examples", "examples");
    const float hideWidth = ImGui::CalcTextSize("<<").x + 18 * scale_;
    ImGui::SameLine(width - hideWidth - pad);
    if (ImGui::Button("<<")) panelOpen = false;
    tooltip("Hide the list");
    functionsPopup();
    examplesPopup();
    ImGui::SetCursorPosY(ImGui::GetCursorPosY() + 4 * scale_);
    ImGui::Separator();

    const float footer = ImGui::GetFrameHeight() + 22 * scale_;
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, {0, 0});
    ImGui::BeginChild("##list", {width - 5 * scale_, height - ImGui::GetCursorPosY() - footer});
    ImGui::PopStyleVar();
    for (int i = 0; i < (int)graph.expressions.size(); i++) {
        if (!row(i, ImGui::GetContentRegionAvail().x)) {
            graph.expressions.erase(graph.expressions.begin() + i);
            if (graph.expressions.empty()) graph.add("");
            const int next = std::max(i - 1, 0);
            activeId_ = focusId_ = caretId_ = graph.expressions[next].id;
            changed_ = true;
            break;
        }
    }
    // Like Desmos, a click on the empty part starts a new expression
    const ImVec2 rest = ImGui::GetContentRegionAvail();
    if (rest.y > 20 * scale_ && ImGui::InvisibleButton("##empty", {rest.x, rest.y - 4 * scale_})) {
        if (!graph.expressions.back().text.empty()) graph.add("");
        activeId_ = focusId_ = graph.expressions.back().id;
        changed_ = true;
    }
    ImGui::EndChild();

    ImGui::Separator();
    ImGui::SetCursorPosX(pad);
    if (ImGui::Button("Help")) ImGui::OpenPopup("help");
    ImGui::SameLine();
    if (ImGui::Button("Settings")) settingsOpen = true;
    tooltip("Ctrl + ,");
    ImGui::SameLine();
    if (ImGui::Button("Clear all")) replaceAll({""});
    if (previous_) {
        ImGui::SameLine();
        if (ImGui::Button("Undo")) {
            graph.expressions = *previous_;
            previous_.reset();
            changed_ = true;
        }
        tooltip("Bring back the list that was here before");
    }
    helpPopup();
    // The edge can be dragged to see longer expressions
    ImGui::SetCursorPos({width - 5 * scale_, 0});
    ImGui::InvisibleButton("##edge", {5 * scale_, height});
    if (ImGui::IsItemHovered() || ImGui::IsItemActive()) {
        ImGui::SetMouseCursor(ImGuiMouseCursor_ResizeEW);
        ImGui::GetWindowDrawList()->AddRectFilled({width - 3 * scale_, 0}, {width, height}, color(t.palette[settings.accent]));
    }
    if (ImGui::IsItemActive()) settings.panelWidth = std::clamp((int)(ImGui::GetIO().MousePos.x / scale_), 280, 900);
    if (ImGui::IsItemDeactivated()) saveSettings_ = true;
    ImGui::GetWindowDrawList()->AddLine({width - 1, 0}, {width - 1, height}, color(t.border), 1);
    ImGui::End();
}

bool UI::row(int index, float width) {
    Expression& e = graph.expressions[index];
    const Theme& t = theme_;
    ImDrawList* list = ImGui::GetWindowDrawList();
    bool keep = true;
    ImGui::PushID(e.id);
    const ImVec2 start = ImGui::GetCursorScreenPos();
    const float side = 44 * scale_, line = ImGui::GetFrameHeight() + 12 * scale_, close = 32 * scale_;
    const bool draws = (e.function && e.kind != Kind::Definition) || e.kind == Kind::Stem;

    // Color: click to show or hide, right click to change it
    if (draws) {
        if (ImGui::InvisibleButton("##color", {side, line})) { e.visible = !e.visible; changed_ = true; }
        if (ImGui::IsItemClicked(ImGuiMouseButton_Right)) ImGui::OpenPopup("palette");
        tooltip("Click: show or hide\nRight click: change the color");
        const ImVec2 c = {start.x + side / 2, start.y + line / 2};
        if (e.visible) list->AddCircleFilled(c, 10 * scale_, color(t.palette[e.color]));
        else list->AddCircle(c, 9 * scale_, color(t.palette[e.color], 0.7f), 0, 2 * scale_);
    } else {
        ImGui::Dummy({side, line});
        const std::string number = std::to_string(index + 1);
        const ImVec2 size = ImGui::CalcTextSize(number.c_str());
        list->AddText({start.x + (side - size.x) / 2, start.y + (line - size.y) / 2}, color(t.text, 0.45f), number.c_str());
    }
    if (ImGui::BeginPopup("palette")) {
        for (int i = 0; i < PALETTE_SIZE; i++) {
            ImGui::PushID(i);
            if (i) ImGui::SameLine();
            if (ImGui::ColorButton("##c", vec(t.palette[i]), ImGuiColorEditFlags_NoTooltip, {28 * scale_, 28 * scale_})) {
                e.color = i; saveRequest_ = true;
                ImGui::CloseCurrentPopup();
            }
            ImGui::PopID();
        }
        ImGui::EndPopup();
    }

    // Text
    ImGui::SetCursorScreenPos({start.x + side, start.y + 6 * scale_});
    ImGui::SetNextItemWidth(width - side - close);
    ImGui::PushStyleColor(ImGuiCol_FrameBg, 0);
    if (settings.codeFont && codeFont_) ImGui::PushFont(codeFont_, 0);
    if (settings.highlight && !e.text.empty()) ImGui::PushStyleColor(ImGuiCol_Text, 0);   // colorText draws it
    const bool colored = settings.highlight && !e.text.empty();
    const ImVec2 field = ImGui::GetCursorScreenPos();
    if (focusId_ == e.id) { ImGui::SetKeyboardFocusHere(); focusId_ = 0; }
    const bool wasEmpty = e.text.empty();
    rowId_ = e.id;
    auto moveCaret = [](ImGuiInputTextCallbackData* data) {
        UI* ui = (UI*)data->UserData;
        if (ui->caretId_ == ui->rowId_) {   // focusing selects everything: typing would delete the text
            data->CursorPos = data->SelectionStart = data->SelectionEnd = data->BufTextLen;
            ui->caretId_ = 0;
        }
        return 0;
    };
    const char* hint = index == 0 ? (graph.is3D ? "z = sin(x) + cos(y)" : "y = x^2") : "";
    if (ImGui::InputTextWithHint("##text", hint, &e.text, ImGuiInputTextFlags_CallbackAlways, moveCaret, this)) {
        e.playing = false;
        changed_ = true;
        lastEdit_ = ImGui::GetTime();
    }
    if (colored) ImGui::PopStyleColor();
    if (colored) {
        const ImGuiInputTextState* state = ImGui::GetInputTextState(ImGui::GetItemID());
        const ImVec2 padding = ImGui::GetStyle().FramePadding;
        colorText(e.text, field.x + padding.x, field.y + padding.y, ImGui::GetItemRectMax().x - padding.x,
                  state && ImGui::IsItemActive() ? state->Scroll.x : 0);
        // The whole expression, when it does not fit
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_ForTooltip) && ImGui::CalcTextSize(e.text.c_str()).x > ImGui::GetItemRectSize().x - 2 * padding.x)
            ImGui::SetTooltip("%s", e.text.c_str());
    }
    if (settings.codeFont && codeFont_) ImGui::PopFont();
    ImGui::PopStyleColor();
    const bool active = ImGui::IsItemActive();
    if (ImGui::IsItemActivated()) activeId_ = e.id;
    if (ImGui::IsItemDeactivated() && (ImGui::IsKeyPressed(ImGuiKey_Enter) || ImGui::IsKeyPressed(ImGuiKey_KeypadEnter))) {
        const int next = graph.add("", index + 1);   // e is not valid after this line
        activeId_ = focusId_ = graph.expressions[next].id;
        changed_ = true;
        ImGui::PopID();
        return true;
    }
    if (active && wasEmpty && ImGui::IsKeyPressed(ImGuiKey_Backspace) && graph.expressions.size() > 1) keep = false;
    if (active) {
        const int step = ImGui::IsKeyPressed(ImGuiKey_DownArrow) - ImGui::IsKeyPressed(ImGuiKey_UpArrow);
        const int next = index + step;
        if (step && next >= 0 && next < (int)graph.expressions.size())
            activeId_ = focusId_ = caretId_ = graph.expressions[next].id;
    }

    // Delete
    ImGui::SetCursorScreenPos({start.x + width - close, start.y});
    if (ImGui::InvisibleButton("##delete", {close - 4 * scale_, line})) keep = false;
    const float cross = ImGui::IsItemHovered() ? 1.0f : 0.4f, arm = 4.5f * scale_;
    const ImVec2 c = {start.x + width - close / 2 - 2 * scale_, start.y + line / 2};
    list->AddLine({c.x - arm, c.y - arm}, {c.x + arm, c.y + arm}, color(t.text, cross), 1.5f * scale_);
    list->AddLine({c.x - arm, c.y + arm}, {c.x + arm, c.y - arm}, color(t.text, cross), 1.5f * scale_);
    tooltip("Delete");

    // Second line: slider, value or error
    ImGui::SetCursorScreenPos({start.x + side, start.y + line});
    if (e.kind == Kind::Slider) {
        sliderRow(e, width - side - 12 * scale_);
    } else if (e.kind == Kind::Constant) {
        ImGui::SetCursorPosX(ImGui::GetCursorPosX() + 9 * scale_);
        ImGui::TextDisabled("= %s", number(e.value).c_str());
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
            ImGui::TextDisabled("Add slider:");
            for (const std::string& name : missing) {
                ImGui::SameLine();
                if (ImGui::SmallButton(name.c_str())) {
                    const int position = index + 1;
                    graph.add(name + " = 1", position);
                    changed_ = true;
                    ImGui::PopID();
                    return true;
                }
            }
        } else if (!active || e.text.size() > 2) {
            ImGui::PushStyleColor(ImGuiCol_Text, vec(t.error));
            ImGui::PushTextWrapPos(ImGui::GetCursorPosX() + width - side - 12 * scale_);
            ImGui::TextUnformatted(e.error.c_str());
            ImGui::PopTextWrapPos();
            ImGui::PopStyleColor();
        }
        ImGui::Dummy({1, 4 * scale_});
    }
    if (!e.note.empty()) {
        ImGui::SetCursorPosX(side + 9 * scale_);
        ImGui::PushTextWrapPos(ImGui::GetCursorPosX() + width - side - 24 * scale_);
        ImGui::TextDisabled("%s", e.note.c_str());
        ImGui::PopTextWrapPos();
        ImGui::Dummy({1, 4 * scale_});
    }
    const float bottom = std::max(ImGui::GetCursorScreenPos().y, start.y + line);
    if (activeId_ == e.id) list->AddRectFilled(start, {start.x + 3 * scale_, bottom}, color(t.palette[0]));
    list->AddLine({start.x, bottom}, {start.x + width, bottom}, color(t.border, 0.6f));
    ImGui::SetCursorScreenPos({start.x, bottom + 1});
    ImGui::Dummy({0, 0});
    ImGui::SetCursorScreenPos({start.x, bottom + 1});
    ImGui::PopID();
    return keep;
}

void UI::sliderRow(Expression& e, float width) {
    const Theme& t = theme_;
    const float button = ImGui::GetFrameHeight(), limit = 50 * scale_, space = 4 * scale_;
    const ImVec2 start = ImGui::GetCursorScreenPos();
    if (ImGui::Button("##play", {button, button})) {
        e.playing = !e.playing;
        e.exactValue = e.value.re;
    }
    tooltip(e.playing ? "Stop" : "Move it automatically");
    ImDrawList* list = ImGui::GetWindowDrawList();
    const ImVec2 c = {start.x + button / 2, start.y + button / 2};
    const float r = 5.5f * scale_;
    if (e.playing) list->AddRectFilled({c.x - r, c.y - r}, {c.x + r, c.y + r}, color(t.palette[0]));
    else list->AddTriangleFilled({c.x - r * 0.7f, c.y - r}, {c.x - r * 0.7f, c.y + r}, {c.x + r, c.y}, color(t.palette[0]));

    auto limitInput = [&](const char* id, double& value, const char* help) {
        ImGui::SetNextItemWidth(limit);
        double v = value;
        ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, {3 * scale_, 6 * scale_});
        ImGui::InputDouble(id, &v, 0, 0, "%.4g");
        ImGui::PopStyleVar();
        if (ImGui::IsItemDeactivatedAfterEdit()) {
            const double old = value;
            value = v;
            if (!(e.sliderMin < e.sliderMax)) value = old;
            saveRequest_ = true;
        }
        tooltip(help);
    };
    ImGui::SameLine(0, space);
    limitInput("##min", e.sliderMin, "Smallest value");
    ImGui::SameLine(0, space);
    ImGui::SetNextItemWidth(width - button - 2 * limit - 3 * space);
    double value = e.value.re;
    if (ImGui::SliderScalar("##value", ImGuiDataType_Double, &value, &e.sliderMin, &e.sliderMax, "", ImGuiSliderFlags_NoInput)) {
        e.playing = false;
        graph.setSlider(e, value);
        changed_ = true;
    }
    ImGui::SameLine(0, space);
    limitInput("##max", e.sliderMax, "Largest value");
    ImGui::Dummy({1, 4 * scale_});
}

void UI::functionsPopup() {
    // Beside the list, so it does not cover the expression
    ImGui::SetNextWindowPos({area_.x + 8 * scale_, popupY_}, ImGuiCond_Appearing);
    if (!ImGui::BeginPopup("functions")) return;
    ImGui::TextDisabled("Click to add it to the expression");
    const char* imaginary = settings.math.imaginary == 'j' ? "j" : "i";
    const std::pair<const char*, std::vector<const char*>> groups[] = {
        {"Variables", {"x", "y", "z", "pi", "e", imaginary}},
        {"Sums and integrals", {"sum_(n=1)^10 ", "prod_(n=1)^5 ", "int_0^1 t^2 dt", "stem_(n=0)^9 "}},
        {"Complex numbers", {"re(", "im(", "abs(", "arg(", "conj("}},
        {"Operations", {"+", "-", "*", "/", "^", "^2", "(", ")", "|", "=", "<", ">"}},
        {"Trigonometry", {"sin(", "cos(", "tan(", "asin(", "acos(", "atan("}},
        {"More functions", {"sqrt(", "cbrt(", "exp(", "ln(", "log(", "abs(", "floor(", "ceil(", "round(", "sign(", "min(", "max(", "mod(", "sinh(", "cosh(", "tanh("}},
    };
    for (const auto& [name, items] : groups) {
        ImGui::SeparatorText(name);
        int column = 0;
        for (const char* item : items) {
            const bool wide = std::string(item).size() > 7;
            if (column++ % (wide ? 3 : 6)) ImGui::SameLine();
            if (ImGui::Button(item, {(wide ? 132 : 62) * scale_, 0})) { insert(item); }
        }
    }
    if (ImGui::IsKeyPressed(ImGuiKey_Escape)) ImGui::CloseCurrentPopup();
    ImGui::EndPopup();
}

void UI::examplesPopup() {
    ImGui::SetNextWindowPos({popupX_, popupY_}, ImGuiCond_Appearing);
    if (!ImGui::BeginPopup("examples")) return;
    for (const bool is3D : {false, true}) {
        ImGui::SeparatorText(is3D ? "3D" : "2D");
        ImGui::PushID(is3D);
        const auto names = exampleNames(is3D);
        for (int i = 0; i < (int)names.size(); i++)
            if (ImGui::MenuItem(names[i].c_str())) loadExample(is3D, i);
        ImGui::PopID();
    }
    if (ImGui::IsKeyPressed(ImGuiKey_Escape)) ImGui::CloseCurrentPopup();
    ImGui::EndPopup();
}

void UI::helpPopup() {
    ImGui::SetNextWindowSize({500 * scale_, 0});
    if (!ImGui::BeginPopup("help")) return;
    auto table = [](const char* title, std::vector<std::pair<const char*, const char*>> rows) {
        ImGui::SeparatorText(title);
        if (ImGui::BeginTable(title, 2, ImGuiTableFlags_SizingStretchProp)) {
            for (const auto& [a, b] : rows) {
                ImGui::TableNextColumn(); ImGui::TextUnformatted(a);
                ImGui::TableNextColumn(); ImGui::TextDisabled("%s", b);
            }
            ImGui::EndTable();
        }
    };
    table("What you can write", {
        {"y = x^2", "A curve"}, {"f(x) = 2x + 1", "A function to use in other lines"},
        {"a = 2", "A slider"}, {"x^2 + y^2 = 9", "Any equation with x and y"},
        {"y < x", "A region"}, {"z = x*y", "A surface, in 3D"}, {"x^2 + y^2 + z^2 = 9", "Any equation, in 3D"}});
    table("Sums and complex numbers", {
        {"sum_(n=1)^N sin(n x)/n", "A sum. Also prod_(n=1)^N"}, {"int_0^1 t^2 dt", "An integral"},
        {"stem_(n=1)^9 1/n", "A value for each n"}, {"w = 3 + 4i", "A complex number"},
        {"|w|, arg(w), re(w), im(w)", "Its parts"}});
    table("Mouse", {{"Drag", "Move in 2D, turn in 3D"}, {"Wheel", "Zoom"}, {"Point at a curve", "See its coordinates"}});
    table("Keyboard", {{"Enter", "New expression"}, {"Up and Down", "Change line"}, {"Backspace", "Delete an empty line"}});
    if (ImGui::IsKeyPressed(ImGuiKey_Escape)) ImGui::CloseCurrentPopup();
    ImGui::EndPopup();
}

void UI::toolbar() {
    const Theme& t = theme_;
    const float margin = 12 * scale_;
    const ImGuiWindowFlags flags = ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove | ImGuiWindowFlags_AlwaysAutoResize |
                                   ImGuiWindowFlags_NoBackground | ImGuiWindowFlags_NoSavedSettings;
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, {0, 0});
    if (!panelOpen) {
        ImGui::SetNextWindowPos({margin, margin});
        ImGui::Begin("##open", nullptr, flags);
        if (ImGui::Button(">>")) panelOpen = true;
        tooltip("Show the list");
        ImGui::End();
    }

    // 2D | 3D
    ImGui::SetNextWindowPos({area_.x + area_.width * 0.5f, margin}, 0, {0.5f, 0});
    ImGui::Begin("##mode", nullptr, flags);
    ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, {2 * scale_, 0});
    for (const bool is3D : {false, true}) {
        if (is3D) ImGui::SameLine();
        const bool selected = graph.is3D == is3D;
        if (selected) {
            const ImVec4 c = vec(t.palette[settings.accent]);
            ImGui::PushStyleColor(ImGuiCol_Button, c);
            ImGui::PushStyleColor(ImGuiCol_ButtonHovered, c);
            ImGui::PushStyleColor(ImGuiCol_Text, t.dark ? vec(t.border) : ImVec4(1, 1, 1, 1));
        }
        if (ImGui::Button(is3D ? "3D" : "2D", {58 * scale_, 0})) set3D(is3D);
        if (selected) ImGui::PopStyleColor(3);
    }
    ImGui::PopStyleVar();
    ImGui::End();

    ImGui::SetNextWindowPos({area_.x + area_.width - margin, margin}, 0, {1, 0});
    ImGui::Begin("##view", nullptr, flags);
    const float size = ImGui::GetFrameHeight();
    auto zoom = [&](double factor) {
        if (graph.is3D) view3D.range = std::clamp(view3D.range * factor, 1e-3, 1e6);
        else view2D.zoom(factor, view2D.center);
    };
    if (ImGui::Button("+", {size, size})) zoom(0.8);
    tooltip("Zoom in");
    if (ImGui::Button("-", {size, size})) zoom(1.25);
    tooltip("Zoom out");
    const ImVec2 p = ImGui::GetCursorScreenPos();
    if (ImGui::Button("##home", {size, size})) resetView();
    tooltip("Back to the start");
    ImDrawList* list = ImGui::GetWindowDrawList();
    const ImVec2 c = {p.x + size / 2, p.y + size / 2};
    const float r = 7 * scale_;
    list->AddTriangleFilled({c.x - r, c.y}, {c.x + r, c.y}, {c.x, c.y - r}, color(t.text));
    list->AddRectFilled({c.x - r * 0.65f, c.y}, {c.x + r * 0.65f, c.y + r * 0.85f}, color(t.text));
    const ImVec2 q = ImGui::GetCursorScreenPos();
    if (ImGui::Button("##settings", {size, size})) settingsOpen = !settingsOpen;
    tooltip("Settings (Ctrl + ,)");
    const ImVec2 m = {q.x + size / 2, q.y + size / 2};
    for (int i = 0; i < 8; i++) {
        const float angle = i * 0.785398f, dx = std::cos(angle), dy = std::sin(angle);
        list->AddLine({m.x + dx * r * 0.6f, m.y + dy * r * 0.6f}, {m.x + dx * r * 1.15f, m.y + dy * r * 1.15f}, color(t.text), 3 * scale_);
    }
    list->AddCircle(m, r * 0.62f, color(t.text), 0, 2.6f * scale_);
    ImGui::End();

    if (!shaderError.empty()) {
        ImGui::SetNextWindowPos({area_.x + margin, area_.height - margin}, 0, {0, 1});
        ImGui::Begin("##error", nullptr, flags & ~ImGuiWindowFlags_NoBackground);
        ImGui::PushTextWrapPos(area_.width * 0.7f);
        ImGui::TextUnformatted(("The graphics card could not draw " + shaderError).c_str());
        ImGui::PopTextWrapPos();
        ImGui::End();
    }
    ImGui::PopStyleVar();
}

void UI::mouse() {
    const ImGuiIO& io = ImGui::GetIO();
    const bool inside = !io.WantCaptureMouse && io.MousePos.x >= area_.x;
    if (inside && ImGui::IsMouseClicked(ImGuiMouseButton_Left)) dragging_ = true;
    if (!ImGui::IsMouseDown(ImGuiMouseButton_Left)) dragging_ = false;
    if (dragging_) {
        if (graph.is3D) {
            view3D.yaw = std::remainder(view3D.yaw - io.MouseDelta.x * 0.35 * settings.turnSpeed / scale_, 360.0);
            view3D.pitch = std::clamp(view3D.pitch + io.MouseDelta.y * 0.35 * settings.turnSpeed / scale_, -89.0, 89.0);
        } else {
            view2D.center.x -= io.MouseDelta.x * view2D.unitsPerPixel;
            view2D.center.y += io.MouseDelta.y * view2D.unitsPerPixel;
        }
    }
    if (inside && io.MouseWheel != 0) {
        const double factor = std::pow(1.15, (settings.invertWheel ? 1 : -1) * io.MouseWheel * settings.zoomSpeed);
        if (graph.is3D) view3D.range = std::clamp(view3D.range * factor, 1e-3, 1e6);
        else view2D.zoom(factor, view2D.toGraph({io.MousePos.x, io.MousePos.y}, area_));
    }
}

void UI::labels2D() {
    const Theme& t = theme_;
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    const float right = (float)(area_.x + area_.width), bottom = (float)area_.height, gap = 5 * scale_;
    const double step = niceStep(settings.gridSpacing * dpi_ * view2D.unitsPerPixel);
    const glm::dvec2 low = view2D.toGraph({area_.x, bottom}, area_), high = view2D.toGraph({right, 0}, area_);
    const glm::dvec2 origin = view2D.toPixel({0, 0}, area_);

    auto text = [&](double v) {
        // Enough digits to tell apart two consecutive numbers
        const double size = std::max(std::fabs(v), step);
        char s[64];
        if (size >= 1e6 || step < 1e-5) std::snprintf(s, sizeof s, "%.*g", (int)std::ceil(std::log10(size / step)) + 2, v);
        else std::snprintf(s, sizeof s, "%.*f", std::max(0, (int)std::ceil(-std::log10(step) - 1e-9)), v);
        return std::string(s);
    };
    const float height = ImGui::GetFontSize();
    const float y = std::clamp((float)origin.y + gap, gap, bottom - height - gap);
    if (settings.numbers) for (double i = std::ceil(low.x / step); i * step <= high.x; i++) {
        if (i == 0) continue;
        const std::string s = text(i * step);
        const float w = ImGui::CalcTextSize(s.c_str()).x, px = (float)view2D.toPixel({i * step, 0}, area_).x;
        if (px - w / 2 > area_.x + gap && px + w / 2 < right - gap) label(list, {px - w / 2, y}, s, t);
    }
    if (settings.numbers) for (double i = std::ceil(low.y / step); i * step <= high.y; i++) {
        if (i == 0) continue;
        const std::string s = text(i * step);
        const float w = ImGui::CalcTextSize(s.c_str()).x, py = (float)view2D.toPixel({0, i * step}, area_).y;
        const float x = std::clamp((float)origin.x - w - gap, area_.x + gap, right - w - gap);
        if (py > height && py < bottom - height) label(list, {x, py - height / 2}, s, t);
    }
    if (settings.numbers && origin.x > area_.x + 20 * scale_ && origin.x < right && origin.y > 0 && origin.y < bottom - height)
        label(list, {(float)origin.x - ImGui::CalcTextSize("0").x - gap, (float)origin.y + gap}, "0", t);

    const ImGuiIO& io = ImGui::GetIO();
    // Stems: a line from the axis and a point for each value
    const Expression* best = nullptr;
    double bestDistance = 14 * scale_, bestY = 0, bestX = 0;
    list->PushClipRect({(float)area_.x, 0}, {right, bottom});
    for (const Expression& e : graph.expressions) {
        if (e.kind != Kind::Stem || !e.visible) continue;
        const ImU32 c = color(t.palette[e.color]);
        for (const auto& [x, y] : e.points) {
            if (!std::isfinite(y)) continue;
            const glm::dvec2 p = glm::clamp(view2D.toPixel({x, y}, area_), -1e5, 1e5);
            const ImVec2 tip = {(float)p.x, (float)p.y};
            list->AddLine({tip.x, (float)std::clamp(origin.y, -1e5, 1e5)}, tip, c, settings.lineWidth * dpi_ * 0.8f);
            list->AddCircleFilled(tip, settings.lineWidth * dpi_ * 1.7f, c);
            const double d = std::hypot(io.MousePos.x - p.x, io.MousePos.y - p.y);
            if (d < bestDistance) { best = &e; bestDistance = d; bestX = x; bestY = y; }
        }
    }
    list->PopClipRect();

    // Coordinates of the curve under the mouse
    if (!settings.trace) return;
    if (io.WantCaptureMouse || dragging_ || io.MousePos.x < area_.x) return;
    const glm::dvec2 m = view2D.toGraph({io.MousePos.x, io.MousePos.y}, area_);
    Values values = graph.constants;
    values["x"] = m.x;
    for (const Expression& e : graph.expressions) {
        if (e.kind != Kind::CurveY || !e.visible) continue;
        const double v = evaluate(e.function, values, graph.functions);
        const double d = std::fabs(v - m.y) / view2D.unitsPerPixel;
        if (std::isfinite(v) && d < bestDistance) { best = &e; bestDistance = d; bestX = m.x; bestY = v; }
    }
    if (!best) return;
    const glm::dvec2 p = view2D.toPixel({bestX, bestY}, area_);
    const ImVec2 c = {(float)p.x, (float)p.y};
    list->AddCircleFilled(c, 6 * scale_, color(t.background()));
    list->AddCircleFilled(c, 4.5f * scale_, color(t.palette[best->color]));
    char s[96];
    const int decimals = std::clamp((int)std::ceil(-std::log10(view2D.unitsPerPixel)), 0, 9);
    std::snprintf(s, sizeof s, "(%.*f, %.*f)", decimals, bestX, decimals, bestY);
    const ImVec2 size = ImGui::CalcTextSize(s);
    const ImVec2 a = {std::min(c.x + 12 * scale_, right - size.x - 14 * scale_), std::max(c.y - size.y - 16 * scale_, 4.0f)};
    list->AddRectFilled(a, {a.x + size.x + 12 * scale_, a.y + size.y + 6 * scale_}, color(t.palette[best->color]), 5 * scale_);
    list->AddText({a.x + 6 * scale_, a.y + 3 * scale_}, t.dark ? IM_COL32(15, 17, 20, 255) : IM_COL32_WHITE, s);
}

void UI::labels3D() {
    const Theme& t = theme_;
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    const glm::mat4 mvp = view3D.matrix(area_, settings.fieldOfView);
    auto project = [&](glm::vec3 p) {
        const glm::vec4 c = mvp * glm::vec4(p, 1);
        return ImVec2(area_.x + (c.x / c.w * 0.5f + 0.5f) * area_.width, (0.5f - c.y / c.w * 0.5f) * area_.height);
    };
    const double step = niceStep(view3D.range / 2.5);
    auto centered = [&](glm::vec3 p, const std::string& s) {
        const ImVec2 q = project(p), size = ImGui::CalcTextSize(s.c_str());
        label(list, {q.x - size.x / 2, q.y - size.y / 2}, s, t);
    };
    if (!settings.numbers3D) return;
    // Numbers on the edges of the box that the surfaces do not cover
    const glm::vec3 eye = view3D.eye();
    const float x = eye.x > 0 ? 1.0f : -1.0f, y = eye.y > 0 ? 1.0f : -1.0f, z = eye.z > 0 ? -1.0f : 1.0f;
    const float zx = project({x, -y, 0}).x < project({-x, y, 0}).x ? x : -x, zy = zx == x ? -y : y;
    for (int i = -(int)(view3D.range / step + 1e-6); i * step <= view3D.range * (1 + 1e-6); i++) {
        const float c = (float)(i * step / view3D.range);
        const std::string s = shortNumber(i * step);
        if (std::fabs(c) > 0.93f) continue;
        centered({c, 1.1f * y, z}, s);
        centered({1.1f * x, c, z}, s);
        centered({1.07f * zx, 1.07f * zy, c}, s);
    }
    centered({0, 1.27f * y, z}, "x");
    centered({1.27f * x, 0, z}, "y");
    centered({1.07f * zx, 1.07f * zy, 1.07f}, "z");
}
