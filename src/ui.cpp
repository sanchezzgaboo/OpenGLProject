#include "ui.h"

#include "imgui.h"
#include "imgui_internal.h"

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
        {"Pieces and limits", {"y = {x < -2: -x - 4, x < 2: x^2 - 6, 2 - x}", "y = a {-5 < x < 5}", "x^2 + y^2 = 64 {y > 0}", "a = 2 {0 <= a <= 5}"}},
        {"Curves with jumps", {"y = tan(x)", "y = floor(x)", "y = 1/x"}},
        {"Fourier: square wave", {"f(x) = sign(sin(x))", "c(n) = 1/(2pi) int_-pi^pi f(t) e^(-j n t) dt", "N = 5",
                                  "g(x) = sum_(n=-N)^N c(n) e^(j n x)"}},
        {"Fourier: any period", {"T = 4", "f(x) = mod(x, T)", "c(n) = 1/T int_0^T f(t) e^(-j 2pi n t/T) dt", "N = 8",
                                 "g(x) = sum_(n=-N)^N c(n) e^(j 2pi n x/T)"}},
        {"Fourier: magnitudes", {"f(x) = sign(sin(x))", "c(n) = 1/(2pi) int_-pi^pi f(t) e^(-j n t) dt", "stem_(n=-9)^9 |c(n)|", "c(1)"}},
        {"Fourier: arguments", {"f(x) = sign(sin(x))", "c(n) = 1/(2pi) int_-pi^pi f(t) e^(-j n t) dt", "stem_(n=-9)^9 arg(c(n))"}},
        {"Complex plane", {"|x + j y - 3| + |x + j y + 3| = 8", "|x + j y - w| < 1", "w = 2 + j", "|w|", "arg(w)"}},
        {"Period of a pendulum", {"T(a) = 4 ellipK(sin(a/2))", "y = T(x)", "y = 2pi"}},
        {"Damped oscillation", {"y = 4e^(-a|x|)cos(b x)", "a = 0.3", "b = 5"}},
    };
    static const std::vector<Example> space = {
        {"Ripples", {"z = 4sin(a sqrt(x^2 + y^2))/sqrt(x^2 + y^2 + 1)", "a = 2"}},
        {"Saddle", {"z = (x^2 - y^2)/a", "a = 5"}},
        {"Sphere and plane", {"x^2 + y^2 + z^2 = 9", "z = x/2"}},
        {"Torus", {"(sqrt(x^2 + y^2) - 3)^2 + z^2 = a^2", "a = 1.2"}},
        {"Your own function", {"f(x, y) = sin(x) + cos(y)", "z = f(x, y) - 3"}},
        {"Magnitude of a complex function", {"z = |sin(x + j y)|"}},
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
    textItalic_ = load({"C:/Windows/Fonts/segoeuii.ttf", "/usr/share/fonts/truetype/dejavu/DejaVuSans-Oblique.ttf", "/usr/share/fonts/TTF/DejaVuSans-Oblique.ttf"});
    // Formulas: Cambria has the letters and signs of mathematics
    mathFont_ = load({"C:/Windows/Fonts/cambria.ttc", "/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf", "/usr/share/fonts/TTF/DejaVuSerif.ttf"});
    mathItalic_ = load({"C:/Windows/Fonts/cambriai.ttf", "/usr/share/fonts/truetype/dejavu/DejaVuSerif-Italic.ttf", "/usr/share/fonts/TTF/DejaVuSerif-Italic.ttf"});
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
    const std::string part = (std::fabs(im) == 1 ? "" : real(std::fabs(im))) + "j";
    if (re == 0) return im == 0 ? "0" : (im < 0 ? "-" : "") + part;
    return im == 0 ? real(re) : real(re) + (im < 0 ? " - " : " + ") + part;
}

MathView UI::mathView() const {
    MathView view;
    ImFont* text = ImGui::GetIO().Fonts->Fonts[0];
    view.regular = settings.mathFont && mathFont_ ? mathFont_ : text;
    view.italic = settings.mathFont && mathItalic_ ? mathItalic_ : textItalic_ ? textItalic_ : text;
    view.theme = &theme_;
    view.colored = settings.highlight;
    return view;
}

// The formula of an expression, read again if the text changed in another place, such as a slider
UI::Field& UI::field(const Expression& e) {
    Field& f = fields_[e.id];
    if (f.text != e.text) { f.text = e.text; f.math.set(e.text); }
    return f;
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
    fields_.clear();
    chooseCurve_ = changed_ = true;
}

void UI::loadExample(bool is3D, int index) {
    graph.is3D = is3D;
    replaceAll(examples(is3D).at(index).lines);
    resetView();
}

void UI::resetView() {
    if (graph.is3D) view3D = View3D{};
    else { view2D = View2D{}; view2D.unitsPerPixel = glm::dvec2(20.0 / std::max(std::min(area_.width, area_.height), 200)); }
}

void UI::set3D(bool is3D) {
    if (graph.is3D == is3D) return;
    graph.is3D = is3D;
    changed_ = true;
}

void UI::insert(const std::string& keys) {
    int index = -1;
    for (int i = 0; i < (int)graph.expressions.size(); i++)
        if (graph.expressions[i].id == activeId_) index = i;
    if (index < 0) index = graph.add("");
    Expression& e = graph.expressions[index];
    Field& f = field(e);
    f.math.type(keys);
    f.text = e.text = f.math.latex();
    activeId_ = focusId_ = e.id;
    caretTime_ = lastEdit_ = ImGui::GetTime();
    changed_ = true;
}

void UI::frame(double seconds) {
    const ImVec2 size = ImGui::GetIO().DisplaySize;
    const float panelWidth = panelOpen ? std::min(settings.panelWidth * scale_, size.x * 0.6f) : 0;
    const bool first = area_.width <= 1;
    area_ = {(int)panelWidth, 0, std::max((int)(size.x - panelWidth), 1), std::max((int)size.y, 1)};
    if (first) resetView();

    const MathOptions &a = settings.math, &b = graph.options;
    if (a.alsoI != b.alsoI || a.degrees != b.degrees || a.complexAs != b.complexAs || a.maxTerms != b.maxTerms) changed_ = true;
    graph.options = settings.math;
    graph.defaultMin = settings.sliderMin; graph.defaultMax = settings.sliderMax; graph.sweepTime = settings.sweepTime;

    if (graph.expressions.empty()) graph.add("");
    if (graph.animate(std::min(seconds, 0.1))) changed_ = true;
    if (graph.lookAt(graph.is3D ? view3D.range : std::max(std::fabs(view2D.center.x) + 0.5 * area_.width * view2D.unitsPerPixel.x,
                                                          std::fabs(view2D.center.y) + 0.5 * area_.height * view2D.unitsPerPixel.y)) && !changed_) graph.analyze();
    if (changed_) { graph.analyze(); changed_ = false; saveRequest_ = true; }
    if (graph.finished()) graph.analyze();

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
    const float side = 44 * scale_, close = 32 * scale_;
    // The row is as high as its formula
    const MathView view = mathView();
    Field& f = field(e);
    view.layout(f.math, formulaSize());
    const float up = f.math.root().ascent + 13 * scale_, down = f.math.root().descent + 11 * scale_, line = up + down;
    const float baseline = std::round(start.y + up), middle = baseline - 5 * scale_;
    const bool draws = (e.function && e.kind != Kind::Definition) || e.kind == Kind::Stem;

    // Color: click to show or hide, right click to change it
    const JobPtr job = jobOf(e);
    if (job && job->seconds() > 0.1) {
        if (ImGui::InvisibleButton("##color", {side, line}) && draws) { e.visible = !e.visible; changed_ = true; }
        const float progress = job->progress();
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_ForTooltip)) {
            if (progress > 0) ImGui::SetTooltip("Calculating: %d%%", std::min((int)(progress * 100), 99));
            else ImGui::SetTooltip("Calculating");
        }
        const ImVec2 c = {start.x + side / 2, middle};
        const float turn = (float)std::fmod(ImGui::GetTime() * 5.5, 6.283185), radius = 9 * scale_;
        list->AddCircle(c, radius, color(t.text, 0.15f), 0, 2.5f * scale_);
        list->PathArcTo(c, radius, turn, turn + 1.7f, 16);
        list->PathStroke(color(t.palette[e.color]), 0, 2.5f * scale_);
    } else if (draws) {
        if (ImGui::InvisibleButton("##color", {side, line})) { e.visible = !e.visible; changed_ = true; }
        if (ImGui::IsItemClicked(ImGuiMouseButton_Right)) ImGui::OpenPopup("palette");
        tooltip("Click: show or hide\nRight click: change the color");
        const ImVec2 c = {start.x + side / 2, middle};
        if (e.visible) list->AddCircleFilled(c, 10 * scale_, color(t.palette[e.color]));
        else list->AddCircle(c, 9 * scale_, color(t.palette[e.color], 0.7f), 0, 2 * scale_);
    } else {
        ImGui::Dummy({side, line});
        const std::string number = std::to_string(index + 1);
        const ImVec2 size = ImGui::CalcTextSize(number.c_str());
        list->AddText({start.x + (side - size.x) / 2, middle - size.y / 2}, color(t.text, 0.45f), number.c_str());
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

    // Formula
    const ImVec2 origin = {start.x + side + 6 * scale_, baseline};
    const float visible = width - side - close - 12 * scale_;
    ImGui::SetCursorScreenPos({start.x + side, start.y});
    ImGui::InvisibleButton("##formula", {width - side - close, line});
    const bool hovered = ImGui::IsItemHovered();
    if (hovered) ImGui::SetMouseCursor(ImGuiMouseCursor_TextInput);
    if (ImGui::IsMouseClicked(ImGuiMouseButton_Left) && !hovered && focused_ == e.id) focused_ = 0;
    // The key that moved here from another row must not be read again in this one
    const bool reads = focused_ == e.id;
    if (focusId_ == e.id) { focused_ = activeId_ = e.id; focusId_ = 0; caretTime_ = ImGui::GetTime(); ImGui::ClearActiveID(); ImGui::SetScrollHereY(0.5f); }
    if (caretId_ == e.id) { f.math.end(); caretId_ = 0; }
    if (ImGui::IsItemActive()) {
        const ImVec2 mouse = ImGui::GetIO().MousePos;
        const MathCursor c = MathView::hit(f.math, {mouse.x - origin.x + f.scroll, mouse.y - origin.y});
        if (ImGui::IsItemActivated()) { focused_ = activeId_ = e.id; f.math.setCursor(c, ImGui::GetIO().KeyShift); caretTime_ = ImGui::GetTime(); }
        else if (ImGui::IsMouseDragging(ImGuiMouseButton_Left, 3)) f.math.setCursor(c, true);
        if (ImGui::IsMouseDoubleClicked(ImGuiMouseButton_Left)) f.math.selectAll();
    }
    const bool active = focused_ == e.id;
    Key action = Key::None;
    if (active && reads && !ImGui::GetIO().WantTextInput) {
        action = keyboard(f.math);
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
    if (f.math.empty() && index == 0 && graph.expressions.size() == 1) {
        MathField example(graph.is3D ? "z = sin(x) + cos(y)" : "y = x^2");
        view.layout(example, formulaSize());
        view.draw(list, example, {position.x + 4 * scale_, position.y}, 0.35f);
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
            ImGui::AlignTextToFramePadding();
            ImGui::TextDisabled("Add slider:");
            for (const std::string& name : missing) {
                ImGui::SameLine();
                // x_12 needs braces to keep the subscript together
                const size_t mark = name.find('_');
                const std::string latex = mark == std::string::npos ? name : name.substr(0, mark) + "_{" + name.substr(mark + 1) + "}";
                if (mathButton(latex.c_str(), 0)) {
                    const int position = index + 1;
                    graph.add(latex + " = 1", position);
                    changed_ = true;
                    ImGui::PopID();
                    return true;
                }
            }
        } else if (!active || ImGui::GetTime() - lastEdit_ > 0.8) {   // not while a formula is being written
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

UI::Key UI::keyboard(MathField& math) {
    const ImGuiIO& io = ImGui::GetIO();
    const bool shift = io.KeyShift, control = io.KeyCtrl && !io.KeyAlt;     // Ctrl + Alt writes characters in many keyboards
    auto pressed = [](ImGuiKey key) { return ImGui::IsKeyPressed(key); };
    const MathCursor before = math.cursor();
    Key action = Key::None;
    if (control) {
        if (pressed(ImGuiKey_A)) math.selectAll();
        if (pressed(ImGuiKey_C) || pressed(ImGuiKey_X)) {
            const std::string text = math.selectedLatex();
            if (!text.empty()) ImGui::SetClipboardText(text.c_str());
            if (!text.empty() && ImGui::IsKeyDown(ImGuiKey_X)) math.removeSelection();
        }
        if (pressed(ImGuiKey_V)) if (const char* text = ImGui::GetClipboardText()) math.insert(text);
        if (pressed(ImGuiKey_Z)) shift ? math.redo() : math.undo();
        if (pressed(ImGuiKey_Y)) math.redo();
    } else {
        for (const ImWchar c : io.InputQueueCharacters) {
            // In Spanish and Portuguese keyboards, ^ followed by e gives one character
            static const std::pair<ImWchar, const char*> accents[] = {{0xE2, "^a"}, {0xEA, "^e"}, {0xEE, "^i"}, {0xF4, "^o"}, {0xFB, "^u"},
                                                                      {0xC2, "^A"}, {0xCA, "^E"}, {0xCE, "^I"}, {0xD4, "^O"}, {0xDB, "^U"}};
            const char* keys = nullptr;
            for (const auto& [accent, text] : accents) if (accent == c) keys = text;
            if (keys) math.type(keys);
            else if (c < 128) math.type(std::string(1, (char)c));
            else {
                char text[5] = "";
                ImTextCharToUtf8(text, c);
                if (symbolsToLatex(text) != text) math.insert(text);     // such as Ï
            }
        }
    }
    if (pressed(ImGuiKey_LeftArrow)) math.left(shift);
    if (pressed(ImGuiKey_RightArrow)) math.right(shift);
    if (pressed(ImGuiKey_Home)) math.home(shift);
    if (pressed(ImGuiKey_End)) math.end(shift);
    if (pressed(ImGuiKey_Tab)) math.tab(shift);
    if (pressed(ImGuiKey_UpArrow) && !math.up()) action = Key::Up;
    if (pressed(ImGuiKey_DownArrow) && !math.down()) action = Key::Down;
    if (pressed(ImGuiKey_Delete)) math.remove();
    if (pressed(ImGuiKey_Backspace)) { if (math.empty()) action = Key::Delete; else math.backspace(); }
    if (pressed(ImGuiKey_Enter) || pressed(ImGuiKey_KeypadEnter)) action = Key::Enter;
    if (before.block != math.cursor().block || before.at != math.cursor().at || !io.InputQueueCharacters.empty()) caretTime_ = ImGui::GetTime();
    return action;
}

// Button with a formula. A width of 0 is the one of the formula
bool UI::mathButton(const char* latex, float width) {
    MathField math(latex);
    const MathView view = mathView();
    view.layout(math, formulaSize() * 0.86f);
    const MathBlock& b = math.root();
    ImGui::PushID(latex);
    const ImVec2 p = ImGui::GetCursorScreenPos(), size = {width > 0 ? width : b.width + 14 * scale_, width > 0 ? 44 * scale_ : ImGui::GetFrameHeight()};
    const bool clicked = ImGui::Button("##button", size);
    view.draw(ImGui::GetWindowDrawList(), math, {p.x + (size.x - b.width) / 2, p.y + (size.y + b.ascent - b.descent) / 2});
    ImGui::PopID();
    return clicked;
}

// min <= a <= max, and the step. They can be written as 2pi, or with the names of other lines
void UI::limitsRow(Expression& e, float width) {
    const std::string name = " \xE2\x89\xA4 " + e.name + " \xE2\x89\xA4 ";
    const float space = 4 * scale_, box = std::max((width - ImGui::CalcTextSize((name + "Step").c_str()).x - 5 * space) / 3, 30 * scale_);
    bool enter = false, active = false;
    auto input = [&](const char* id, int i, const char* hint) {
        ImGui::SetNextItemWidth(box);
        if (i == limitsFocus_) ImGui::SetKeyboardFocusHere();
        ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, {5 * scale_, 6 * scale_});
        if (limitsWrong_) { ImGui::PushStyleColor(ImGuiCol_Border, vec(theme_.palette[3])); ImGui::PushStyleVar(ImGuiStyleVar_FrameBorderSize, 1.5f * scale_); }
        enter |= ImGui::InputTextWithHint(id, hint, limits_[i], sizeof limits_[i], ImGuiInputTextFlags_EnterReturnsTrue | ImGuiInputTextFlags_AutoSelectAll);
        if (limitsWrong_) { ImGui::PopStyleVar(); ImGui::PopStyleColor(); }
        ImGui::PopStyleVar();
        active |= ImGui::IsItemActive() || ImGui::IsItemActivated();
    };
    input("##min", 0, "");
    ImGui::SameLine(0, space); ImGui::AlignTextToFramePadding(); ImGui::TextUnformatted(name.c_str());
    ImGui::SameLine(0, space); input("##max", 1, "");
    ImGui::SameLine(0, 2 * space); ImGui::AlignTextToFramePadding(); ImGui::TextUnformatted("Step");
    ImGui::SameLine(0, space); input("##step", 2, "auto");
    tooltip("Distance between two values. Empty: as small as needed");
    ImGui::Dummy({1, 4 * scale_});
    if (limitsFocus_ >= 0) { limitsFocus_ = -1; return; }
    if (ImGui::IsKeyPressed(ImGuiKey_Escape)) { limitsId_ = 0; return; }
    if (!enter && (active || !(ImGui::IsMouseClicked(ImGuiMouseButton_Left) || focused_))) return;
    if (graph.setLimits(e, limits_[0], limits_[1], limits_[2])) {
        limitsId_ = 0;
        if (e.value.re < e.sliderMin || e.value.re > e.sliderMax) graph.setSlider(e, e.value.re);
        changed_ = true;
    } else limitsWrong_ = true;
}

void UI::sliderRow(Expression& e, float width) {
    if (limitsId_ == e.id) { limitsRow(e, width); return; }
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

    auto limitButton = [&](const char* id, int box, double value, const char* help) {
        char text[40];
        std::snprintf(text, sizeof text, "%.4g##%s", value, id);
        ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, {3 * scale_, 6 * scale_});
        if (ImGui::Button(text, {limit, 0})) {
            limitsId_ = e.id;
            limitsFocus_ = box;
            limitsWrong_ = false;
            std::snprintf(limits_[0], sizeof limits_[0], "%.10g", e.sliderMin);
            std::snprintf(limits_[1], sizeof limits_[1], "%.10g", e.sliderMax);
            std::snprintf(limits_[2], sizeof limits_[2], e.step > 0 ? "%.10g" : "", e.step);
        }
        ImGui::PopStyleVar();
        tooltip(help);
    };
    ImGui::SameLine(0, space);
    limitButton("min", 0, e.sliderMin, "Smallest value. Click to change the limits");
    ImGui::SameLine(0, space);
    ImGui::SetNextItemWidth(width - button - 2 * limit - 3 * space);
    double value = e.value.re;
    if (ImGui::SliderScalar("##value", ImGuiDataType_Double, &value, &e.sliderMin, &e.sliderMax, "", ImGuiSliderFlags_NoInput)) {
        e.playing = false;
        graph.setSlider(e, value);
        changed_ = true;
    }
    ImGui::SameLine(0, space);
    limitButton("max", 1, e.sliderMax, "Largest value. Click to change the limits");
    ImGui::Dummy({1, 4 * scale_});
}

void UI::functionsPopup() {
    // Beside the list, so it does not cover the expression
    ImGui::SetNextWindowPos({area_.x + 8 * scale_, popupY_}, ImGuiCond_Appearing);
    if (!ImGui::BeginPopup("functions")) return;
    ImGui::TextDisabled("Click to add it to the expression");
    struct Item { const char* latex; const char* keys; };      // what the button shows, and what it types
    static const std::pair<const char*, std::vector<Item>> groups[] = {
        {"Formulas", {{"\\frac{ }{ }", "/"}, {"x^{ }", "^"}, {"x_{ }", "_"}, {"\\sqrt{ }", "sqrt"}, {"\\sqrt[ ]{ }", "nthroot"}, {"\\left| \\right|", "|"},
                      {"\\sum_{ }^{ }", "sum"}, {"\\prod_{ }^{ }", "prod"}, {"\\int_{ }^{ }", "int"}, {"\\operatorname{stem}", "stem"}, {"\\log_{ }", "log_"}, {"n!", "!"}, {"\\left\\{ \\right\\}", "{"}}},
        {"Variables and constants", {{"x", "x"}, {"y", "y"}, {"z", "z"}, {"\\pi", "pi"}, {"e", "e"}, {"j", "j"},
                      {"\\theta", "theta"}, {"\\omega", "omega"}, {"\\phi", "phi"}, {"\\tau", "tau"}, {"\\alpha", "alpha"}, {"\\beta", "beta"}}},
        {"Complex numbers", {{"\\operatorname{re}", "re("}, {"\\operatorname{im}", "im("}, {"\\operatorname{abs}", "abs("}, {"\\arg", "arg("}, {"\\operatorname{conj}", "conj("}}},
        {"Functions", {{"\\sin", "sin("}, {"\\cos", "cos("}, {"\\tan", "tan("}, {"\\arcsin", "arcsin("}, {"\\arccos", "arccos("}, {"\\arctan", "arctan("},
                      {"\\sinh", "sinh("}, {"\\cosh", "cosh("}, {"\\tanh", "tanh("}, {"\\exp", "exp("}, {"\\ln", "ln("}, {"\\log", "log("},
                      {"\\operatorname{floor}", "floor("}, {"\\operatorname{ceil}", "ceil("}, {"\\operatorname{round}", "round("},
                      {"\\operatorname{sign}", "sign("}, {"\\operatorname{mod}", "mod("}, {"\\min", "min("}, {"\\max", "max("}, {"\\operatorname{erf}", "erf("}}},
        {"Elliptic integrals", {{"\\operatorname{ellipK}", "ellipK("}, {"\\operatorname{ellipE}", "ellipE("}, {"\\operatorname{ellipF}", "ellipF("}, {"\\operatorname{ellipPi}", "ellipPi("}}},
        {"Signs", {{"=", "="}, {"<", "<"}, {">", ">"}, {"\\le", "<="}, {"\\ge", ">="}, {"\\cdot", "*"}, {":", ":"}, {",", ","}}},
    };
    for (const auto& [name, items] : groups) {
        ImGui::SeparatorText(name);
        int column = 0;
        for (const Item& item : items) {
            if (column++ % 6) ImGui::SameLine(0, 5 * scale_);
            if (mathButton(item.latex, 66 * scale_)) insert(item.keys);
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
        {"y < x", "A region"}, {"y = x^2 {0 < x < 5}", "Only a part of it"}, {"y = {x < 0: -x, x}", "A function with pieces"},
        {"a = 2 {0 <= a <= 5}", "A slider with its limits"}, {"z = x*y", "A surface, in 3D"}, {"x^2 + y^2 + z^2 = 9", "Any equation, in 3D"}});
    table("Formulas are drawn while you type", {
        {"/  ^  _", "Fraction, exponent, subscript"}, {"sqrt  sum  prod  int  pi", "Change into their symbols"},
        {"Right or Tab", "Leave a fraction, exponent or root"}, {"Up and Down", "Move between the parts"},
        {"sum, then 1, Right, 9, Right", "A sum from n = 1 to 9"}, {"int, 0, Right, 1, Right, t dt", "An integral"},
        {"stem", "Like sum, but draws each value"}});
    table("Complex numbers", {
        {"j", "Imaginary unit: sqrt(-1) = j"}, {"w = 3 + 4j", "A complex number"}, {"|w|, arg(w), re(w), im(w)", "Its parts"}});
    table("Mouse", {{"Drag", "Move in 2D, turn in 3D"}, {"Shift + drag an axis", "Change the scale of that axis"}, {"Shift + drag", "Change both scales"}, {"Wheel", "Zoom"}, {"Point at a curve", "See its coordinates"}, {"Click a curve", "Select it, to see its points of interest"}, {"Click a point", "Keep its coordinates"}});
    table("Keyboard", {{"Enter", "New expression"}, {"Ctrl + Z, C, X, V", "Undo and clipboard. It copies LaTeX"}, {"Backspace", "Delete an empty line"}});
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
    if (!graph.is3D && std::fabs(view2D.unitsPerPixel.x / view2D.unitsPerPixel.y - 1) > 1e-9) {
        ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, {0, 6 * scale_});
        if (ImGui::Button("1:1", {size, size})) view2D.unitsPerPixel = glm::dvec2(std::sqrt(view2D.unitsPerPixel.x * view2D.unitsPerPixel.y));
        ImGui::PopStyleVar();
        tooltip("The same scale in both axes");
    }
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

// What Shift and drag changes at this place: near an axis only that one
UI::Scaling UI::scalingAt(glm::dvec2 mouse) const {
    const glm::dvec2 low(area_.x, 0), high(area_.x + area_.width, area_.height);
    // An axis outside of the screen has its numbers at the border
    const glm::dvec2 d = glm::abs(mouse - glm::clamp(view2D.toPixel({0, 0}, area_), low, high));
    if (std::min(d.x, d.y) > 34 * scale_) return Scaling::Both;
    return d.y <= d.x ? Scaling::X : Scaling::Y;
}

// The point that was taken follows the mouse, and the origin does not move
void UI::scaleAxes(glm::dvec2 mouse) {
    const double least = 8 * scale_, smallest = view2D.precision * std::max({1.0, std::fabs(view2D.center.x), std::fabs(view2D.center.y)});
    const glm::dvec2 middle(area_.x + area_.width * 0.5, area_.height * 0.5), start = grabbed_, now = mouse - pivotPixel_;
    glm::dvec2 factor(1);
    for (int k = 0; k < 2; k++) {
        const double side = start[k] < 0 ? -1 : 1;
        if (scaling_ == (k ? Scaling::Y : Scaling::X)) factor[k] = std::max(start[k] * side, least) / std::max(now[k] * side, least);
    }
    if (scaling_ == Scaling::Both) factor = glm::dvec2(std::max(glm::length(start), least) / std::max(glm::length(now), least));
    view2D.unitsPerPixel = glm::clamp(startUnits_ * factor, smallest, 1e12);
    view2D.center = pivot_ + (middle - pivotPixel_) * view2D.unitsPerPixel * glm::dvec2(1, -1);
}

void UI::mouse() {
    const ImGuiIO& io = ImGui::GetIO();
    const bool inside = !io.WantCaptureMouse && io.MousePos.x >= area_.x;
    if (inside && ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
        dragging_ = true;
        if (!graph.is3D && io.KeyShift) {
            const glm::dvec2 mouse(io.MousePos.x, io.MousePos.y), origin = view2D.toPixel({0, 0}, area_);
            scaling_ = scalingAt(mouse);
            startUnits_ = view2D.unitsPerPixel;
            for (int k = 0; k < 2; k++) {               // without the origin on the screen, its center
                const double low = k ? 0 : area_.x, size = k ? area_.height : area_.width;
                pivotPixel_[k] = origin[k] >= low && origin[k] <= low + size ? origin[k] : low + size * 0.5;
            }
            pivot_ = view2D.toGraph(pivotPixel_, area_);
            grabbed_ = mouse - pivotPixel_;
        }
    }
    if (!ImGui::IsMouseDown(ImGuiMouseButton_Left) || graph.is3D) scaling_ = Scaling::None;
    if (!ImGui::IsMouseDown(ImGuiMouseButton_Left)) dragging_ = false;
    // The numbers of the graphics card have 7 digits. Curves far from the origin are calculated by the processor
    view2D.precision = 1e-12;
    for (const Expression& e : graph.expressions) if (e.kind == Kind::Implicit && e.visible) view2D.precision = 1e-6;
    if (const Scaling s = dragging_ ? scaling_ : !graph.is3D && inside && io.KeyShift ? scalingAt({io.MousePos.x, io.MousePos.y}) : Scaling::None; s != Scaling::None)
        ImGui::SetMouseCursor(s == Scaling::X ? ImGuiMouseCursor_ResizeEW : s == Scaling::Y ? ImGuiMouseCursor_ResizeNS : ImGuiMouseCursor_ResizeNESW);
    if (dragging_ && scaling_ != Scaling::None) scaleAxes({io.MousePos.x, io.MousePos.y});
    else if (dragging_) {
        if (graph.is3D) {
            view3D.yaw = std::remainder(view3D.yaw - io.MouseDelta.x * 0.35 * settings.turnSpeed / scale_, 360.0);
            view3D.pitch = std::clamp(view3D.pitch + io.MouseDelta.y * 0.35 * settings.turnSpeed / scale_, -89.0, 89.0);
        } else {
            view2D.center.x -= io.MouseDelta.x * view2D.unitsPerPixel.x;
            view2D.center.y += io.MouseDelta.y * view2D.unitsPerPixel.y;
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
    const double stepX = niceStep(settings.gridSpacing * dpi_ * view2D.unitsPerPixel.x), stepY = niceStep(settings.gridSpacing * dpi_ * view2D.unitsPerPixel.y);
    const glm::dvec2 low = view2D.toGraph({area_.x, bottom}, area_), high = view2D.toGraph({right, 0}, area_);
    const glm::dvec2 origin = view2D.toPixel({0, 0}, area_);

    auto text = [&](double v, double step) {
        // Enough digits to tell apart two consecutive numbers
        const double size = std::max(std::fabs(v), step);
        char s[64];
        if (size >= 1e6 || step < 1e-5) std::snprintf(s, sizeof s, "%.*g", (int)std::ceil(std::log10(size / step)) + 2, v);
        else std::snprintf(s, sizeof s, "%.*f", std::max(0, (int)std::ceil(-std::log10(step) - 1e-9)), v);
        return std::string(s);
    };
    const float height = ImGui::GetFontSize();
    const float y = std::clamp((float)origin.y + gap, gap, bottom - height - gap);
    if (settings.numbers) for (double i = std::ceil(low.x / stepX); i * stepX <= high.x; i++) {
        if (i == 0) continue;
        const std::string s = text(i * stepX, stepX);
        const float w = ImGui::CalcTextSize(s.c_str()).x, px = (float)view2D.toPixel({i * stepX, 0}, area_).x;
        if (px - w / 2 > area_.x + gap && px + w / 2 < right - gap) label(list, {px - w / 2, y}, s, t);
    }
    if (settings.numbers) for (double i = std::ceil(low.y / stepY); i * stepY <= high.y; i++) {
        if (i == 0) continue;
        const std::string s = text(i * stepY, stepY);
        const float w = ImGui::CalcTextSize(s.c_str()).x, py = (float)view2D.toPixel({0, i * stepY}, area_).y;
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
    interestingPoints();
    if (!settings.trace || overPoint_) return;
    if (io.WantCaptureMouse || dragging_ || io.MousePos.x < area_.x) return;
    const glm::dvec2 m = view2D.toGraph({io.MousePos.x, io.MousePos.y}, area_);
    Values values = graph.constants;
    values["x"] = m.x;
    for (const Expression& e : graph.expressions) {
        if (e.kind != Kind::CurveY || !e.visible) continue;
        Budget budget(300000);                         // in each frame
        const double v = evaluate(e.function, values, graph.functions);
        const double d = std::fabs(v - m.y) / view2D.unitsPerPixel.y;
        if (std::isfinite(v) && d < bestDistance) { best = &e; bestDistance = d; bestX = m.x; bestY = v; }
    }
    if (best) pointLabel(list, {bestX, bestY}, best->color, false);
}

// Coordinates next to a point. The exact ones have more digits, without the zeros at the end
void UI::pointLabel(ImDrawList* list, glm::dvec2 point, int colorIndex, bool exact) {
    const Theme& t = theme_;
    const float right = (float)(area_.x + area_.width);
    const glm::dvec2 p = view2D.toPixel(point, area_);
    const ImVec2 c = {(float)p.x, (float)p.y};
    list->AddCircleFilled(c, 6 * scale_, color(t.background()));
    list->AddCircleFilled(c, 4.5f * scale_, color(t.palette[colorIndex]));
    auto text = [&](double value, double pixel) {
        char s[64];
        std::snprintf(s, sizeof s, "%.*f", std::clamp((int)std::ceil(-std::log10(pixel)) + (exact ? 2 : 0), 0, 14), value);
        std::string number = s;
        if (exact && number.find('.') != std::string::npos) {
            number.erase(number.find_last_not_of('0') + 1);
            if (number.back() == '.') number.pop_back();
        }
        return number == "-0" ? "0" : number;
    };
    const std::string s = "(" + text(point.x, view2D.unitsPerPixel.x) + ", " + text(point.y, view2D.unitsPerPixel.y) + ")";
    const ImVec2 size = ImGui::CalcTextSize(s.c_str());
    const ImVec2 a = {std::min(c.x + 12 * scale_, right - size.x - 14 * scale_), std::max(c.y - size.y - 16 * scale_, 4.0f)};
    list->AddRectFilled(a, {a.x + size.x + 12 * scale_, a.y + size.y + 6 * scale_}, color(t.palette[colorIndex]), 5 * scale_);
    list->AddText({a.x + 6 * scale_, a.y + 3 * scale_}, t.dark ? IM_COL32(15, 17, 20, 255) : IM_COL32_WHITE, s.c_str());
}

int UI::curveAt(glm::dvec2 mouse) const {
    const double reach = 9 * scale_;
    const glm::dvec2 low = view2D.toGraph(mouse - reach, area_), high = view2D.toGraph(mouse + reach, area_);
    int found = 0;
    double best = reach;
    for (const Expression& e : graph.expressions) {
        if (!e.visible || !e.function || (e.kind != Kind::CurveY && e.kind != Kind::CurveX && e.kind != Kind::Implicit)) continue;
        Budget budget(3000000);
        Values values = graph.constants;
        const int N = 6;
        if (e.kind == Kind::Implicit) {                // the sign changes near the mouse
            int up = 0, down = 0;
            for (int i = 0; i <= N; i++)
                for (int k = 0; k <= N; k++) {
                    values["x"] = glm::mix(low.x, high.x, (double)i / N); values["y"] = glm::mix(low.y, high.y, (double)k / N);
                    const double v = evaluate(e.function, values, graph.functions);
                    up += v >= 0; down += v <= 0;
                }
            if (up && down && best > 0.5 * reach) { found = e.id; best = 0.5 * reach; }
            continue;
        }
        const int along = e.kind == Kind::CurveY ? 0 : 1, across = 1 - along;
        glm::dvec2 before(NAN);
        for (int i = 0; i <= 2 * N; i++) {
            glm::dvec2 p;
            p[along] = glm::mix(low[along], high[along], (double)i / (2 * N));
            values[along ? "y" : "x"] = p[along];
            p[across] = evaluate(e.function, values, graph.functions);
            const glm::dvec2 q = view2D.toPixel(p, area_) - mouse, step = q - before;
            // Distance to the segment between two places, so the steep curves also work
            double d = glm::length(q);
            if (const double l = glm::dot(step, step); std::isfinite(l) && l > 0 && std::fabs(before.y) < 1e4 && std::fabs(q.y) < 1e4)
                d = std::min(d, glm::length(before + std::clamp(-glm::dot(before, step) / l, 0.0, 1.0) * step));
            if (d < best) { best = d; found = e.id; }
            before = q;
        }
    }
    return found;
}

void UI::interestingPoints() {
    const ImGuiIO& io = ImGui::GetIO();
    const glm::dvec2 mouse(io.MousePos.x, io.MousePos.y);
    const bool inside = !io.WantCaptureMouse && io.MousePos.x >= area_.x;
    // A line of the list that is not a curve, such as a slider, does not change the selection
    auto curve = [&](int id) -> const Expression* {
        for (const Expression& e : graph.expressions)
            if (e.id == id && (e.kind == Kind::Loading || (e.function && (e.kind == Kind::CurveY || e.kind == Kind::CurveX || e.kind == Kind::Implicit)))) return &e;
        return nullptr;
    };
    if (chooseCurve_) for (const Expression& e : graph.expressions) if (e.visible && curve(e.id)) { selected_ = e.id; chooseCurve_ = false; break; }
    const int before = selected_;
    overPoint_ = false;
    if (focused_ && curve(focused_)) selected_ = focused_;
    // Without a movement it is a click, and not the start of a drag
    if (inside && ImGui::IsMouseClicked(ImGuiMouseButton_Left)) pressed_ = mouse;
    const bool clicked = inside && ImGui::IsMouseReleased(ImGuiMouseButton_Left) && glm::distance(pressed_, mouse) < 4 * scale_ && !io.KeyShift;
    const double reach = 10 * scale_;
    const InterestingPoint* near = nullptr;
    double distance = reach;
    if (settings.points && inside && scaling_ == Scaling::None)
        for (const InterestingPoint& p : points_.points()) {
            const double d = glm::distance(view2D.toPixel({p.x, p.y}, area_), mouse);
            if (d < distance) { distance = d; near = &p; }
        }
    if (clicked && !near) { selected_ = curveAt(mouse); pinned_.clear(); }
    if (!curve(selected_)) selected_ = 0;
    if (selected_ != before) pinned_.clear();
    const glm::dvec2 low = view2D.toGraph({area_.x, area_.height}, area_), high = view2D.toGraph({area_.x + area_.width, 0}, area_);
    if (clicked && near) {
        const glm::dvec2 p(near->x, near->y);
        const auto old = std::find_if(pinned_.begin(), pinned_.end(), [&](glm::dvec2 q) { return glm::distance(view2D.toPixel(q, area_), view2D.toPixel(p, area_)) < 3; });
        if (old == pinned_.end()) pinned_.push_back(p); else pinned_.erase(old);
    }
    const glm::dvec2 hovered = near ? glm::dvec2(near->x, near->y) : glm::dvec2(NAN);
    points_.update(graph, settings.points ? selected_ : 0, {low.x, low.y, high.x, high.y, view2D.unitsPerPixel.x, view2D.unitsPerPixel.y}, !jobs.empty());
    const Expression* e = curve(selected_);
    if (!e || !settings.points) return;

    ImDrawList* list = ImGui::GetBackgroundDrawList();
    list->PushClipRect({(float)area_.x, 0}, {(float)(area_.x + area_.width), (float)area_.height});
    for (const InterestingPoint& p : points_.points()) {
        const glm::dvec2 c = view2D.toPixel({p.x, p.y}, area_);
        const ImVec2 at = {(float)c.x, (float)c.y};
        list->AddCircleFilled(at, 4.6f * scale_, color(theme_.background()));
        list->AddCircleFilled(at, 3.6f * scale_, color(glm::mix(theme_.numbers(), theme_.background(), 0.15f)));
    }
    // While a slider moves, the coordinates follow their point
    for (glm::dvec2& pin : pinned_) {
        const InterestingPoint* best = nullptr;
        double d = 25 * scale_;
        for (const InterestingPoint& p : points_.points())
            if (const double k = glm::distance(view2D.toPixel({p.x, p.y}, area_), view2D.toPixel(pin, area_)); k < d) { d = k; best = &p; }
        if (!best) continue;
        pin = {best->x, best->y};
        pointLabel(list, pin, e->color, true);
    }
    if (near && !dragging_) pointLabel(list, hovered, e->color, true);
    list->PopClipRect();
    overPoint_ = near != nullptr;
}

JobPtr UI::jobOf(const Expression& e) const {
    const auto it = jobs.find(e.id);
    const JobPtr job = e.kind == Kind::Loading ? e.job : it != jobs.end() ? it->second : nullptr;
    return job && !job->done() ? job : nullptr;
}

bool UI::waiting() const {
    return std::any_of(graph.expressions.begin(), graph.expressions.end(), [&](const Expression& e) { return jobOf(e) != nullptr; });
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
