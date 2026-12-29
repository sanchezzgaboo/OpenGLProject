// One frame of the interface: the mouse over the graph, the numbers of the axes, the points of interest, undo and redo
#include "ui/ui.h"
#include "document/help.h"
#include "figure/fonts.h"
#include "ui/tools.h"

#include "imgui.h"
#include "imgui_internal.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <sstream>
#include <glm/gtc/matrix_transform.hpp>

namespace {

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

} // namespace

void UI::loadFonts() {
    // In Linux the font can be one without the signs of mathematics, so they come from Latin Modern, which is inside of the program
    auto addSigns = [](ImFont* font) {
#ifndef _WIN32
        ImFontConfig config;
        config.MergeMode = true;                      // only the letters that the font before it does not have
        config.DstFont = font;
        config.FontDataOwnedByAtlas = false;
        ImGui::GetIO().Fonts->AddFontFromMemoryTTF(const_cast<unsigned char*>(fonts::math), (int)fonts::mathSize, 14, &config);
#endif
        return font;
    };
    // Fonts of the operating system. Without them, Dear ImGui uses its own.
    auto load = [&](std::initializer_list<const char*> paths) -> ImFont* {
        for (const char* path : paths) {
            std::error_code ignored;
            if (!std::filesystem::exists(path, ignored)) continue;
            if (ImFont* font = ImGui::GetIO().Fonts->AddFontFromFileTTF(path, 18)) return addSigns(font);
        }
        return nullptr;
    };
    if (!load({"C:/Windows/Fonts/segoeui.ttf", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", "/usr/share/fonts/TTF/DejaVuSans.ttf",
               "/usr/share/fonts/noto/NotoSans-Regular.ttf"}))
        addSigns(ImGui::GetIO().Fonts->AddFontDefault());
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
    style.ScrollbarSize = 11; style.GrabMinSize = 16; style.WindowTitleAlign = {0.5f, 0.5f}; style.WindowMenuButtonPosition = ImGuiDir_None; style.DockingSeparatorSize = 3;
    auto& c = style.Colors;
    c[ImGuiCol_Text] = vec(t.text);
    c[ImGuiCol_TextDisabled] = vec(t.dimText);
    c[ImGuiCol_InputTextCursor] = vec(accent);
    c[ImGuiCol_WindowBg] = vec(t.panel);
    c[ImGuiCol_ChildBg] = {0, 0, 0, 0};
    c[ImGuiCol_PopupBg] = vec(t.window);
    c[ImGuiCol_Border] = c[ImGuiCol_Separator] = vec(t.border);
    c[ImGuiCol_TitleBg] = c[ImGuiCol_TitleBgActive] = c[ImGuiCol_TitleBgCollapsed] = vec(t.panel);
    c[ImGuiCol_Tab] = c[ImGuiCol_TabDimmed] = vec(t.panel);
    c[ImGuiCol_TabSelected] = c[ImGuiCol_TabDimmedSelected] = vec(t.fieldHovered);
    c[ImGuiCol_TabHovered] = vec(accent, 0.4f);
    c[ImGuiCol_TabSelectedOverline] = vec(accent);
    c[ImGuiCol_TabDimmedSelectedOverline] = {0, 0, 0, 0};
    c[ImGuiCol_DockingPreview] = vec(accent, 0.5f);
    c[ImGuiCol_DockingEmptyBg] = vec(t.background());
    c[ImGuiCol_SeparatorHovered] = c[ImGuiCol_SeparatorActive] = vec(accent);
    c[ImGuiCol_FrameBg] = vec(t.field);
    c[ImGuiCol_FrameBgHovered] = c[ImGuiCol_FrameBgActive] = vec(t.fieldHovered);
    c[ImGuiCol_Button] = vec(t.fieldHovered);
    c[ImGuiCol_ButtonHovered] = vec(glm::mix(t.fieldHovered, t.text, 0.15f));
    c[ImGuiCol_ButtonActive] = vec(accent, 0.6f);
    c[ImGuiCol_SliderGrab] = c[ImGuiCol_SliderGrabActive] = c[ImGuiCol_CheckMark] = vec(accent);
    c[ImGuiCol_Header] = c[ImGuiCol_HeaderHovered] = vec(accent, 0.25f);
    c[ImGuiCol_HeaderActive] = c[ImGuiCol_TextSelectedBg] = vec(accent, 0.35f);
    c[ImGuiCol_ModalWindowDimBg] = {0, 0, 0, t.dark ? 0.45f : 0.25f};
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
    if (std::isinf(v.re) && v.im == 0) return v.re > 0 ? "infinity" : "-infinity";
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
    return test_.running || dragging_ || pressing_ || (smoky() && simPlaying_ && !simStill_ && !gas_.follow && gas_.view && gas_.view->a) || (graph.magnetic && easing_) || (graph.simulate && simPlaying_ && simulator_.now()) || (graph.antenna && graph.ant.field == 2 && !simStill_ && antennaSheet_) || (graph.materials && materialNow_ && materialNow_->movie && simPlaying_) || (graph.materials && !graph.mat.moves() && (graph.mat.study == FemProblem::Wave ? graph.mat.show == 0 : graph.mat.moving && graph.mat.hertz > 0 && graph.mat.study == FemProblem::Magnetic) && !simStill_ && painting_) || (graph.materials && graph.mat.space && graph.mat.study == FemProblem::Wave && graph.mat.moving && graph.mat.stage == MaterialOptions::Field && !simStill_ && solids_.now()) || (graph.materials && graph.mat.space && solidNow_ && solidNow_->movie && simPlaying_) || (graph.motor && graph.mot.look == MotorOptions::Moving && simPlaying_ && !simStill_ && motors_.now()) || (graph.wave && simPlaying_ && !simStill_ && lines_.now()) || (graph.quantum && graph.quant.packet && graph.quant.space == QuantumOptions::Plane && simPlaying_ && !simStill_ && quantum_.now()) || (graph.quantum && quantumMoves_ && !quantumPause_ && !simStill_ && quantum_.now()) || std::any_of(graph.expressions.begin(), graph.expressions.end(), [](const Expression& e) { return e.playing; });
}

bool UI::typing() const { return lastEdit_ >= 0 && ImGui::GetTime() - lastEdit_ < 0.2; }

bool UI::takeSaveRequest() {
    const bool request = saveRequest_;
    saveRequest_ = false;
    return request;
}

void UI::replaceAll(const std::vector<std::string>& texts) {
    graph.expressions.clear();
    for (const std::string& t : texts) graph.add(t);
    fields_.clear();
    chooseCurve_ = changed_ = true;
}

void UI::resetView() {
    keepView_ = false;
    fitted_ = 0;                                                    // with equations, all of the solution is shown
    if (graph.quantum || graph.wave || graph.motor) { fitMaterials_ = true; quantumFit_.clear(); }
    motorFrom_ = motorTo_ = 0;
    if (graph.is3D) { view3D = View3D{}; if (graph.antenna) view3D.range = graph.ant.range; if (graph.materials) fitMaterials_ = true; }
    else if (graph.materials) { fitMaterials_ = std::any_of(graph.expressions.begin(), graph.expressions.end(), [](const Expression& e) { return !e.blank(); }); view2D = View2D{}; view2D.unitsPerPixel = glm::dvec2(8.0 / std::max(std::min(area_.width, area_.height), 200)); }
    else { view2D = View2D{}; view2D.unitsPerPixel = glm::dvec2(20.0 / std::max(std::min(area_.width, area_.height), 200)); }
}

void UI::setMode(int to) {
    if (mode() == to) return;
    graph.is3D = to != Flat && (to != Materials || graph.mat.space) && to != Cable && to != Motor && (to != Quantum || graph.quant.space == QuantumOptions::Atom);
    graph.quantum = to == Quantum;
    graph.wave = to == Cable;
    graph.motor = to == Motor;
    if (to == Motor) { fitMaterials_ = true; motorFrom_ = motorTo_ = 0; }
    if (to == Cable) { fitMaterials_ = true; lineHigh_ = 0; }
    if (to == Quantum) { fitMaterials_ = true; quantumFit_.clear(); }
    graph.magnetic = to == Magnetic;
    graph.simulate = to == Equations;
    graph.antenna = to == Antennas;
    graph.materials = to == Materials;
    if (to == Materials && std::none_of(graph.expressions.begin(), graph.expressions.end(), [](const Expression& e) { return !e.blank(); })) graph.mat.stage = MaterialOptions::Build;
    if (to >= Magnetic) lastSimulation_ = to;
    simProblem_.clear();
    changed_ = true;
}

// ------------------------------------------------------------------ Undo and redo

UI::Moment UI::moment() const {
    Moment m;
    std::ostringstream text;
    graph.write(text, Graph::Still);
    m.key = text.str();
    m.mode = mode();
    m.document = document_;
    m.field = graph.field;
    m.sim = graph.sim;
    m.ant = graph.ant;
    m.mat = graph.mat;
    m.quant = graph.quant;
    m.tl = graph.tl;
    m.mot = graph.mot;
    m.cutPart = graph.cutPart; m.cutLog = graph.cutLog;
    m.figure = graph.figure;
    m.active = activeId_;
    for (const Expression& e : graph.expressions) {                // only what the user edits
        Expression c;
        c.id = e.id; c.text = e.text; c.color = e.color; c.visible = e.visible; c.style = e.style; c.domain = e.domain; c.current = e.current; c.probe = e.probe; c.wall = e.wall; c.start = e.start;
        c.sliderMin = e.sliderMin; c.sliderMax = e.sliderMax; c.step = e.step; c.animation = e.animation; c.speed = e.speed;
        m.lines.push_back(std::move(c));
    }
    if (const auto it = fields_.find(activeId_); it != fields_.end()) m.place = it->second.math.place();
    return m;
}

void UI::remember(bool all) {
    std::ostringstream text;
    graph.write(text, Graph::Still);
    std::string key = text.str();
    const double now = ImGui::GetTime();
    if (settled_ != document_) {                                   // a document that has just been opened
        settled_ = document_;
        Document& d = documents_[document_];
        d.saved = key;
        d.notes = graph.notes;
        std::ostringstream lines;
        graph.write(lines, Graph::Lines);
        d.lines = lines.str();
        modified_ = false;
    }
    if (key != changing_) { changing_ = key; changedAt_ = now; modified_ = modified(); }
    if (key == now_.key) return;
    if (now_.key.empty()) { now_ = moment(); return; }             // the start
    const bool other = mode() != now_.mode || graph.expressions.size() != now_.lines.size();
    const bool typing = !other && (ImGui::GetIO().WantTextInput || focused_) && now - changedAt_ < PAUSE;
    if (!all && (typing || ImGui::IsMouseDown(ImGuiMouseButton_Left))) return;
    undo_.push_back(std::move(now_));
    if (undo_.size() > 300) undo_.erase(undo_.begin());
    redo_.clear();
    now_ = moment();
}

void UI::restore(const Moment& m) {
    if (m.mode == Quantum && (graph.quant.space != m.quant.space || graph.quant.packet != m.quant.packet)) fitMaterials_ = true;
    if (m.mode == Cable && graph.tl.evolves != m.tl.evolves) fitMaterials_ = true;
    graph.tl = m.tl;
    graph.mot = m.mot;
    graph.quant = m.quant;                                         // before, because an atom is in 3D
    setMode(m.mode);
    graph.field = m.field;
    graph.sim = m.sim;
    graph.ant = m.ant;
    graph.mat = m.mat;
    graph.cutPart = m.cutPart; graph.cutLog = m.cutLog;
    graph.figure = m.figure;
    graph.expressions = m.lines;
    if (m.document != document_) { document_ = settled_ = m.document; graph.notes = document().notes; }    // before it was opened
    now_ = m;
    changing_.clear();                                             // it is compared again after reading the lines
    activeId_ = m.active;
    limitsId_ = movingPoint_ = 0;
    changed_ = true;
    for (const Expression& e : graph.expressions) if (e.id == m.active) {
        field(e).math.setPlace(m.place);
        focusId_ = e.id;
        return;
    }
    focused_ = 0;
}

void UI::undo() {
    remember(true);
    if (undo_.empty()) return;
    redo_.push_back(now_);
    const Moment m = std::move(undo_.back());
    undo_.pop_back();
    restore(m);
}

void UI::redo() {
    remember(true);                                                // a new change removes them
    if (redo_.empty()) return;
    undo_.push_back(now_);
    const Moment m = std::move(redo_.back());
    redo_.pop_back();
    restore(m);
}

void UI::insert(const std::string& keys) {
    int index = -1;
    for (int i = 0; i < (int)graph.expressions.size(); i++)
        if (graph.expressions[i].id == activeId_) index = i;
    if (index < 0 || graph.expressions[index].isPart()) index = graph.add("");
    Expression& e = graph.expressions[index];
    Field& f = field(e);
    keys[0] == '\\' ? f.math.insert(keys) : f.math.type(keys);
    f.text = e.text = f.math.latex();
    activeId_ = focusId_ = e.id;
    caretTime_ = lastEdit_ = ImGui::GetTime();
    changed_ = true;
}

void UI::frame(double seconds) {
    bars_.clear();
    space();
    // The windows have their final size after some frames
    if (starting_ < 4) {
        const std::string view = graph.view;                        // applyView forgets it
        resetView(); applyView();
        if (++starting_ < 4) graph.view = view;
    }
    view3D.upright = graph.materials;
    shortcuts();
    advanceTest();

    const MathOptions &a = settings.math, &b = graph.options;
    if (a.alsoI != b.alsoI || a.degrees != b.degrees || a.complexAs != b.complexAs || a.maxTerms != b.maxTerms || a.exact != b.exact || a.formulas != b.formulas) changed_ = true;
    graph.options = settings.math;
    graph.defaultMin = settings.sliderMin; graph.defaultMax = settings.sliderMax; graph.sweepTime = settings.sweepTime;

    if (graph.expressions.empty()) graph.add("");
    // Inside of a box with a number, Dear ImGui has its own
    if (!ImGui::GetIO().WantTextInput && !ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
        if (ImGui::IsKeyChordPressed(ImGuiMod_Ctrl | ImGuiKey_Z, ImGuiInputFlags_Repeat)) undo();
        else if (ImGui::IsKeyChordPressed(ImGuiMod_Ctrl | ImGuiKey_Y, ImGuiInputFlags_Repeat) || ImGui::IsKeyChordPressed(ImGuiMod_Ctrl | ImGuiMod_Shift | ImGuiKey_Z, ImGuiInputFlags_Repeat)) redo();
    }
    if (graph.animate(std::min(seconds, 0.1))) changed_ = true;
    if (graph.lookAt(graph.is3D ? view3D.range : std::max(std::fabs(view2D.center.x) + 0.5 * area_.width * view2D.unitsPerPixel.x,
                                                          std::fabs(view2D.center.y) + 0.5 * area_.height * view2D.unitsPerPixel.y)) && !changed_) graph.analyze();
    if (changed_) { graph.analyze(); changed_ = false; saveRequest_ = true; }
    if (graph.finished()) graph.analyze();

    mouse();
    if (changed_) { graph.analyze(); changed_ = false; saveRequest_ = true; }     // a point moved
    if (graph.magnetic) askField(); else { solver_.clear(); scale3D_ = {}; easing_ = false; sweep_ = {}; }
    if (graph.simulate) askEquations(seconds); else { simulator_.clear(); simSheet_ = nullptr; simBlock_ = nullptr; }
    if (graph.antenna) askAntenna(seconds); else { antennas_.clear(); antennaSheet_ = nullptr; }
    if (!smoky()) leaveGas();
    if (graph.materials) askMaterials(seconds); else { materials_.clear(); painting_ = nullptr; materialNow_ = nullptr; materialMovie_.clear(); materialHigh_ = 0; solids_.clear(); designs_.clear(); solidNow_ = nullptr; looks_.clear(); model_ = nullptr; modelLook_.clear(); solidScale_ = {}; }
    makeCloud();
    if (graph.wave) askLine(seconds); else { lines_.clear(); lineHigh_ = 0; }
    if (graph.motor) askMotor(seconds); else motors_.clear();
    if (graph.quantum) askQuantum(seconds); else { quantum_.clear(); quantumPainting_ = nullptr; quantumBlock_ = nullptr; quantumFit_.clear(); }
    if (graph.is3D) labels3D(); else if (!graph.motor) labels2D();
    if (settings.mesh && graph.magnetic && solver_.now() && solver_.now()->field) meshNodes(solver_.now()->field->nodes());
    if (settings.mesh && graph.antenna && antennas_.now()) meshNodes(antennas_.now()->nodes);
    if (graph.antenna) antennaLabels();
    if (gas()) gasLabels(); else if (graph.materials) graph.mat.space ? solidLabels() : materialLabels();
    gasProgress(); gasCard(); busyNote();
    if (graph.quantum) quantumLabels();
    if (graph.wave) drawLine();
    if (graph.motor) drawMotor();
    if (graph.magnetic) fieldLabels();
    if (graph.magnetic || graph.materials) drawCuts(); else drawingCut_ = 0;
    if (graph.simulate) drawSimulation();
    if (menuOpen) menus();
    if (settings.showOptions && mode() >= Magnetic) optionsWindow();
    if (settings.showList) listWindow();
    toolbar();
    notesWindow();
    if (settingsOpen) settingsWindow();
    if (helpOpen) helpWindow();
    if (howOpen) howWindow();
    performanceWindow();
    questions();
    remember(false);
    figureStep();
    if (figureOpen) figureWindow();
    if (changed_) { graph.analyze(); changed_ = false; saveRequest_ = true; }
}

void UI::panel(float width) {
    const Theme& t = theme_;
    const float pad = 10 * scale_;
    ImGui::SetCursorPos({pad, ImGui::GetCursorPosY() + pad});
    if (ImGui::Button("+ Add")) addLine();
    tooltip("Add an expression (Enter)");
    ImGui::SameLine();
    if (ImGui::Button("Functions")) ImGui::OpenPopup("functions");
    tooltip("All the functions, in groups. Put the mouse over one to see what it does, and click it to write it");
    if (ImGui::IsItemClicked() || ImGui::IsItemDeactivated()) popupY_ = ImGui::GetItemRectMax().y + 4 * scale_;
    // Arrows that turn back and forward
    const float size = ImGui::GetFrameHeight();
    for (const bool forward : {false, true}) {
        const bool some = forward ? !redo_.empty() : !undo_.empty();
        ImGui::SameLine(width - pad - (forward ? 1 : 2) * (size + 4 * scale_) + 4 * scale_);
        const ImVec2 p = ImGui::GetCursorScreenPos(), c = {p.x + size / 2, p.y + size / 2 + 1.5f * scale_};
        ImGui::BeginDisabled(!some);
        if (ImGui::Button(forward ? "##redo" : "##undo", {size, size})) forward ? redo() : undo();
        ImGui::EndDisabled();
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_ForTooltip | ImGuiHoveredFlags_AllowWhenDisabled)) ImGui::SetTooltip(forward ? "Redo (Ctrl + Y)" : "Undo (Ctrl + Z)");
        ImDrawList* list = ImGui::GetWindowDrawList();
        const float r = 5.5f * scale_, side = forward ? 1.0f : -1.0f, a = 3.6f * scale_;
        const ImU32 ink = color(t.text, some ? 0.9f : 0.3f);
        list->PathArcTo(c, r, forward ? -3.6f : -2.7f, forward ? -0.45f : 0.45f, 20);
        list->PathStroke(ink, 0, 1.6f * scale_);
        const ImVec2 tip = {c.x + side * r * 0.94f, c.y - r * 0.35f};
        list->AddTriangleFilled({tip.x + side * a * 0.75f, tip.y - a * 0.9f}, {tip.x + side * a * 0.35f, tip.y + a * 0.85f}, {tip.x - side * a * 0.95f, tip.y + a * 0.1f}, ink);
    }
    functionsPopup();
    ImGui::SetCursorPosY(ImGui::GetCursorPosY() + 4 * scale_);
    ImGui::Separator();

    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, {0, 0});
    ImGui::BeginChild("##list", {width, ImGui::GetContentRegionAvail().y});
    ImGui::PopStyleVar();
    rows();
    // Like Desmos, a click on the empty part starts a new expression
    const ImVec2 rest = ImGui::GetContentRegionAvail();
    if (rest.y > 20 * scale_ && ImGui::InvisibleButton("##empty", {rest.x, rest.y - 4 * scale_})) {
        if (!graph.expressions.back().blank()) graph.add("");
        activeId_ = focusId_ = graph.expressions.back().id;
        changed_ = true;
    }
    ImGui::EndChild();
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

void UI::functionsPopup() {
    // Beside the list, so it does not cover the expression
    const float beside = ImGui::GetWindowPos().x + ImGui::GetWindowWidth() + 8 * scale_;
    ImGui::SetNextWindowPos({beside + 200 * scale_ < ImGui::GetIO().DisplaySize.x ? beside : 8 * scale_, popupY_}, ImGuiCond_Appearing);
    if (!ImGui::BeginPopup("functions")) return;
    ImGui::TextDisabled("Click to add it to the expression");
    functionGroups(false);
    if (ImGui::IsKeyPressed(ImGuiKey_Escape)) ImGui::CloseCurrentPopup();
    ImGui::EndPopup();
}

// One after another, or as menus
void UI::functionGroups(bool menus) {
    struct Item { const char* latex; const char* keys; };      // what the button shows, and what it types
    static const std::pair<const char*, std::vector<Item>> groups[] = {
        {"Formulas", {{"\\frac{ }{ }", "/"}, {"x^{ }", "^"}, {"x_{ }", "_"}, {"\\sqrt{ }", "sqrt"}, {"\\sqrt[ ]{ }", "nthroot"}, {"\\left| \\right|", "|"},
                      {"\\sum_{ }^{ }", "sum"}, {"\\prod_{ }^{ }", "prod"}, {"\\lim_{ }", "lim"}, {"\\int_{ }^{ }", "int"}, {"\\frac{d}{dx}", "\\frac{d}{dx}"}, {"\\operatorname{stem}", "stem"}, {"\\log_{ }", "log_"}, {"n!", "!"}, {"\\left\\{ \\right\\}", "{"}}},
        {"Variables and constants", {{"x", "x"}, {"y", "y"}, {"z", "z"}, {"\\pi", "pi"}, {"e", "e"}, {"j", "j"},
                      {"\\theta", "theta"}, {"\\omega", "omega"}, {"\\phi", "phi"}, {"\\rho", "rho"}, {"\\infty", "infty"}, {"\\tau", "tau"}, {"\\alpha", "alpha"}, {"\\beta", "beta"}}},
        {"Complex numbers", {{"\\operatorname{re}", "re("}, {"\\operatorname{im}", "im("}, {"\\operatorname{abs}", "abs("}, {"\\arg", "arg("}, {"\\operatorname{conj}", "conj("}}},
        {"Functions", {{"\\sin", "sin("}, {"\\cos", "cos("}, {"\\tan", "tan("}, {"\\arcsin", "arcsin("}, {"\\arccos", "arccos("}, {"\\arctan", "arctan("},
                      {"\\sinh", "sinh("}, {"\\cosh", "cosh("}, {"\\tanh", "tanh("}, {"\\exp", "exp("}, {"\\ln", "ln("}, {"\\log", "log("},
                      {"\\operatorname{floor}", "floor("}, {"\\operatorname{ceil}", "ceil("}, {"\\operatorname{round}", "round("},
                      {"\\operatorname{sign}", "sign("}, {"\\operatorname{mod}", "mod("}, {"\\min", "min("}, {"\\max", "max("}, {"\\operatorname{erf}", "erf("}, {"\\operatorname{Si}", "Si("}, {"\\operatorname{Ci}", "Ci("}, {"\\operatorname{Ei}", "Ei("},
                      {"\\operatorname{sinc}", "sinc("}, {"\\operatorname{rect}", "rect("}, {"\\operatorname{step}", "step("}, {"\\delta\\left(t\\right)", "delta("}, {"\\delta\\left[n\\right]", "delta["}}},
        {"Special functions, with their order first", {{"\\operatorname{legendre}", "legendre("}, {"\\operatorname{hermite}", "hermite("}, {"\\operatorname{laguerre}", "laguerre("}, {"\\operatorname{chebyshev}", "chebyshev("},
                      {"\\operatorname{besselJ}", "besselJ("}, {"\\operatorname{besselY}", "besselY("}, {"\\operatorname{besselI}", "besselI("}, {"\\operatorname{besselK}", "besselK("},
                      {"\\zeta\\left(s\\right)", "zeta("}, {"\\operatorname{harmonic}", "harmonic("}, {"\\operatorname{polylog}", "polylog("}, {"\\operatorname{binom}", "binom("}, {"\\operatorname{lambertw}", "lambertw("}}},
        {"Exact answers", {{"\\operatorname{solve}", "solve("}, {"\\operatorname{dsolve}", "dsolve("}, {"\\operatorname{simplify}", "simplify("}, {"\\operatorname{steps}", "steps("}, {"\\operatorname{series}", "series("},
                      {"\\operatorname{assume}", "assume("}, {"\\operatorname{digits}", "digits("}, {"\\operatorname{fit}", "fit("}, {"\\to", "->"}}},
        {"Vectors and matrices", {{"\\begin{bmatrix} & \\\\ & \\end{bmatrix}", "["}, {"\\operatorname{dot}", "dot("}, {"\\operatorname{cross}", "cross("}, {"\\operatorname{norm}", "norm("}, {"\\operatorname{unit}", "unit("},
                      {"\\det", "det("}, {"\\operatorname{inv}", "inv("}, {"\\operatorname{trace}", "trace("}, {"\\operatorname{rank}", "rank("}, {"\\operatorname{rref}", "rref("}, 
                      {"\\operatorname{expm}", "expm("}}},
        {"Transforms and residues", {{"\\operatorname{laplace}", "laplace("}, {"\\operatorname{invlaplace}", "invlaplace("}, {"\\operatorname{fourier}", "fourier("}, {"\\operatorname{invfourier}", "invfourier("},
                      {"\\operatorname{residue}", "residue("}, {"\\oint_{\\left|z\\right|=1}", "oint_(|z|=1) "}}},
        {"Several variables", {{"\\operatorname{grad}", "grad("}, {"\\operatorname{div}", "div("}, {"\\operatorname{curl}", "curl("}, {"\\frac{\\partial}{\\partial x}", "\\frac{\\partial}{\\partial x}"},
                      {"\\iint_{ }", "iint"}, {"\\iiint_{ }", "iiint"}, {"\\oint_{ }", "oint"}, {"\\oiint_{ }", "oiint"}}},
        {"Longer names", {{"\\operatorname{eigenvalues}", "eigenvalues("}, {"\\operatorname{laplacian}", "laplacian("}, {"\\operatorname{lagrange}", "lagrange("}, {"\\operatorname{extrema}", "extrema("}}},
        {"Colors", {{"\\operatorname{rgb}", "rgb("}, {"\\operatorname{hsv}", "hsv("}, {"\\operatorname{okhsv}", "okhsv("}, {"\\operatorname{oklab}", "oklab("}, {"\\operatorname{oklch}", "oklch("}}},
        {"Elliptic integrals", {{"\\operatorname{ellipK}", "ellipK("}, {"\\operatorname{ellipE}", "ellipE("}, {"\\operatorname{ellipF}", "ellipF("}, {"\\operatorname{ellipPi}", "ellipPi("}}},
        {"Signs", {{"=", "="}, {"<", "<"}, {">", ">"}, {"\\le", "<="}, {"\\ge", ">="}, {"\\cdot", "*"}, {":", ":"}, {",", ","}}},
    };
    for (const auto& [name, items] : groups) {
        if (menus && !ImGui::BeginMenu(name)) continue;
        if (!menus) ImGui::SeparatorText(name);
        int column = 0;
        for (const Item& item : items) {
            const bool wide = !std::strcmp(name, "Longer names");
            if (column++ % (wide ? 3 : 6)) ImGui::SameLine(0, 5 * scale_);
            if (mathButton(item.latex, (wide ? 137 : 66) * scale_)) insert(item.keys);
            if (const FunctionHelp* h = functionHelp(item.keys)) tooltip((std::string(h->text) + "\nExample:  " + h->example).c_str());
        }
        if (menus) ImGui::EndMenu();
    }
}

void UI::toolbar() {
    const Theme& t = theme_;
    const float margin = 12 * scale_;
    const ImGuiWindowFlags flags = ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove | ImGuiWindowFlags_AlwaysAutoResize |
                                   ImGuiWindowFlags_NoBackground | ImGuiWindowFlags_NoSavedSettings;
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, {0, 0});
    if (!settings.showList || (!settings.showOptions && mode() >= Magnetic)) {
        ImGui::SetNextWindowPos({area_.x + margin, area_.y + margin});
        ImGui::Begin("##open", nullptr, flags);
        if (ImGui::Button(">>")) { settings.showList = settings.showOptions = saveSettings_ = true; }
        tooltip("Show the list");
        ImGui::End();
    }

    if (settings.showButtons) {
    ImGui::SetNextWindowPos({area_.x + area_.width - margin, area_.y + margin}, 0, {1, 0});
    ImGui::Begin("##view", nullptr, flags);
    const float size = ImGui::GetFrameHeight();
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
    if (!graph.notes.empty()) {
        if (ImGui::Button("i", {size, size})) { settings.showNotes = !settings.showNotes; saveSettings_ = true; }
        tooltip("About this graph: what it shows, and how to check it");
    }
    ImGui::End();
    }

    if (!shaderError.empty()) {
        ImGui::SetNextWindowPos({area_.x + margin, bottomEdge() - margin}, 0, {0, 1});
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
    const glm::dvec2 low(area_.x, area_.y), high(area_.x + area_.width, bottomEdge());
    // An axis outside of the screen has its numbers at the border
    const glm::dvec2 d = glm::abs(mouse - glm::clamp(view2D.toPixel({0, 0}, area_), low, high));
    if (std::min(d.x, d.y) > 34 * scale_) return Scaling::Both;
    return d.y <= d.x ? Scaling::X : Scaling::Y;
}

// The point that was taken follows the mouse, and the origin does not move
void UI::scaleAxes(glm::dvec2 mouse) {
    const double least = 8 * scale_, smallest = view2D.precision * std::max({1.0, std::fabs(view2D.center.x), std::fabs(view2D.center.y)});
    const glm::dvec2 middle(area_.x + area_.width * 0.5, area_.y + area_.height * 0.5), start = grabbed_, now = mouse - pivotPixel_;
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
    if (moveParts() || (graph.motor && motorMouse())) { dragging_ = false; return; }
    // A point of the list moves instead of the graph
    if (inside && !graph.is3D && !io.KeyShift && ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
        double distance = 14 * scale_;
        for (const Expression& e : graph.expressions) {
            if (e.kind != Kind::Point || !e.visible || !e.shape->flat() || !(Graph::movable(graph, e, 0) || Graph::movable(graph, e, 1))) continue;
            const glm::dvec2 p = view2D.toPixel(glm::dvec2(e.place), area_), mouse(io.MousePos.x, io.MousePos.y);
            if (const double d = glm::distance(p, mouse); d < distance) { distance = d; movingPoint_ = e.id; grabbed_ = p - mouse; }
        }
    }
    if (movingPoint_ && ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
        if (io.MouseDelta.x != 0 || io.MouseDelta.y != 0)
            for (Expression& e : graph.expressions) if (e.id == movingPoint_ && e.kind == Kind::Point) {
                graph.moveTo(e, view2D.toGraph(glm::dvec2(io.MousePos.x, io.MousePos.y) + grabbed_, area_), view2D.unitsPerPixel);
                changed_ = true;
                break;
            }
    } else if (inside && ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
        dragging_ = true;
        if (!graph.is3D && io.KeyShift) {
            const glm::dvec2 mouse(io.MousePos.x, io.MousePos.y), origin = view2D.toPixel({0, 0}, area_);
            scaling_ = scalingAt(mouse);
            startUnits_ = view2D.unitsPerPixel;
            for (int k = 0; k < 2; k++) {               // without the origin on the screen, its center
                const double low = k ? area_.y : area_.x, size = k ? area_.height : area_.width;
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
    const float right = (float)(area_.x + area_.width), top = (float)area_.y, bottom = bottomEdge(), gap = 5 * scale_;
    const double stepX = niceStep(settings.gridSpacing * dpi_ * view2D.unitsPerPixel.x), stepY = niceStep(settings.gridSpacing * dpi_ * view2D.unitsPerPixel.y);
    const glm::dvec2 low = view2D.toGraph({area_.x, bottom}, area_), high = view2D.toGraph({right, top}, area_);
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
    const float y = std::clamp((float)origin.y + gap, top + gap, bottom - height - gap);
    // The film of the smoke is dark with any theme
    const std::shared_ptr<const GasView> film = gas();
    const auto over = [&](float x, float y) -> const Theme& {
        if (!film) return t;
        const glm::dvec2 p = view2D.toGraph({x, y}, area_);
        return p.x > film->low.x && p.x < film->high.x && p.y > film->low.y && p.y < film->high.y ? baseTheme(0) : t;
    };
    if (settings.numbers) for (double i = std::ceil(low.x / stepX); i * stepX <= high.x; i++) {
        if (i == 0) continue;
        const std::string s = text(i * stepX, stepX);
        const float w = ImGui::CalcTextSize(s.c_str()).x, px = (float)view2D.toPixel({i * stepX, 0}, area_).x;
        if (px - w / 2 > area_.x + gap && px + w / 2 < right - gap) label(list, {px - w / 2, y}, s, over(px, y + height / 2));
    }
    if (settings.numbers) for (double i = std::ceil(low.y / stepY); i * stepY <= high.y; i++) {
        if (i == 0) continue;
        const std::string s = text(i * stepY, stepY);
        const float w = ImGui::CalcTextSize(s.c_str()).x, py = (float)view2D.toPixel({0, i * stepY}, area_).y;
        const float x = std::clamp((float)origin.x - w - gap, area_.x + gap, right - w - gap);
        if (py > top + height && py < bottom - height) label(list, {x, py - height / 2}, s, over(x + w / 2, py));
    }
    if (settings.numbers && origin.x > area_.x + 20 * scale_ && origin.x < right && origin.y > top && origin.y < bottom - height)
        label(list, {(float)origin.x - ImGui::CalcTextSize("0").x - gap, (float)origin.y + gap}, "0", over((float)origin.x - gap, (float)origin.y + gap));

    const ImGuiIO& io = ImGui::GetIO();
    // Stems: a line from the axis and a point for each value
    const Expression* best = nullptr;
    double bestDistance = 14 * scale_, bestY = 0, bestX = 0;
    list->PushClipRect({(float)area_.x, top}, {right, bottom});
    for (const Expression& e : graph.expressions) {
        if ((e.kind != Kind::Stem && e.impulses.empty()) || !e.visible) continue;
        const ImU32 c = color(colorOf(e, t), e.opacity);
        const float thick = (e.lineWidth < 0 ? settings.lineWidth : e.lineWidth) * dpi_;
        if (thick <= 0) continue;
        for (const auto& [place, area] : e.impulses) {   // deltas: arrows from the axis, as high as their area
            const bool up = e.kind == Kind::CurveY;
            const glm::dvec2 at = up ? glm::dvec2(place, area) : glm::dvec2(area, place), foot = up ? glm::dvec2(place, 0) : glm::dvec2(0, place);
            const glm::dvec2 p = glm::clamp(view2D.toPixel(at, area_), -1e5, 1e5), q = glm::clamp(view2D.toPixel(foot, area_), -1e5, 1e5);
            const double length = glm::distance(p, q);
            if (length < 0.5) continue;
            const glm::dvec2 way = (p - q) / length, side = {-way.y, way.x};
            const double head = std::min(length, 5.0 * thick + 3 * scale_), half = head * 0.42;
            const glm::dvec2 neck = p - way * head;
            const auto vec = [](glm::dvec2 v) { return ImVec2((float)v.x, (float)v.y); };
            if (length > head) styledLine(list, {vec(q), vec(neck + way)}, c, thick, dashOf(e));
            list->AddTriangleFilled(vec(p), vec(neck + side * half), vec(neck - side * half), c);
            const double d = std::hypot(io.MousePos.x - p.x, io.MousePos.y - p.y);
            if (d < bestDistance) { best = &e; bestDistance = d; bestX = at.x; bestY = at.y; }
        }
        for (const auto& [x, y] : e.points) {
            if (!std::isfinite(y)) continue;
            const glm::dvec2 p = glm::clamp(view2D.toPixel({x, y}, area_), -1e5, 1e5);
            const ImVec2 tip = {(float)p.x, (float)p.y};
            if (e.style.lines) styledLine(list, {{tip.x, (float)std::clamp(origin.y, -1e5, 1e5)}, tip}, c, thick * 0.8f, dashOf(e));
            list->AddCircleFilled(tip, thick * 1.7f, c);
            const double d = std::hypot(io.MousePos.x - p.x, io.MousePos.y - p.y);
            if (d < bestDistance) { best = &e; bestDistance = d; bestX = x; bestY = y; }
        }
    }
    list->PopClipRect();

    // Coordinates of the curve under the mouse
    if (!graph.materials) interestingPoints();
    points2D();
    if (!settings.trace || overPoint_) return;
    if (io.WantCaptureMouse || dragging_ || io.MousePos.x < area_.x) return;
    const glm::dvec2 m = view2D.toGraph({io.MousePos.x, io.MousePos.y}, area_);
    for (const Expression& e : graph.expressions) {
        if (e.kind != Kind::CurveY || !e.visible) continue;
        double v;
        curveValues(e, &m.x, 1, &v);                    // in each frame
        const double d = std::fabs(v - m.y) / view2D.unitsPerPixel.y;
        if (std::isfinite(v) && d < bestDistance) { best = &e; bestDistance = d; bestX = m.x; bestY = v; }
    }
    for (const Expression& e : graph.expressions) {
        glm::dvec2 place;
        if (e.kind == Kind::Curve && e.visible && e.style.lines && traceShape(e, {io.MousePos.x, io.MousePos.y}, bestDistance, place)) { best = &e; bestX = place.x; bestY = place.y; }
    }
    if (best) pointLabel(list, {bestX, bestY}, colorOf(*best, t), false);
}

// Coordinates next to a point. The exact ones have more digits, without the zeros at the end
void UI::pointLabel(ImDrawList* list, glm::dvec2 point, glm::vec3 tint, bool exact) {
    const Theme& t = theme_;
    const float right = (float)(area_.x + area_.width);
    const glm::dvec2 p = view2D.toPixel(point, area_);
    const ImVec2 c = {(float)p.x, (float)p.y};
    list->AddCircleFilled(c, 6 * scale_, color(t.background()));
    list->AddCircleFilled(c, 4.5f * scale_, color(tint));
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
    const ImVec2 a = {std::min(c.x + 12 * scale_, right - size.x - 14 * scale_), std::max(c.y - size.y - 16 * scale_, area_.y + 4.0f)};
    list->AddRectFilled(a, {a.x + size.x + 12 * scale_, a.y + size.y + 6 * scale_}, color(tint), 5 * scale_);
    list->AddText({a.x + 6 * scale_, a.y + 3 * scale_}, t.dark ? IM_COL32(15, 17, 20, 255) : IM_COL32_WHITE, s.c_str());
}

bool UI::traceShape(const Expression& e, glm::dvec2 mouse, double& distance, glm::dvec2& place) const {
    if (e.kind != Kind::Curve || !e.shape->flat()) return false;
    const glm::dvec2 far = glm::abs(view2D.center) + glm::dvec2(area_.width, area_.height) * 0.5 * view2D.unitsPerPixel;
    const Shape::Parameter& p = e.shape->parameters[0];
    double low = p.from(glm::length(far)), high = p.to(glm::length(far));
    const int count = 1500;
    bool found = false;
    try {
        Budget budget(1500000);
        // All the curve, and then the parts beside the nearest point
        for (int level = 0; level < 3; level++) {
            const int n = level ? 60 : count;
            std::vector<double> t(n + 1);
            for (int i = 0; i <= n; i++) t[i] = low + (high - low) * i / n;
            const double* values[] = {t.data()};
            const std::vector<glm::dvec3> points = e.shape->run(values, t.size());
            double best = 1e300, at = 0;
            for (int i = 0; i <= n; i++) if (const double d = glm::distance(view2D.toPixel(glm::dvec2(points[i]), area_), mouse); d < best) {
                best = d; at = t[i];
                if (d < distance) { distance = d; place = glm::dvec2(points[i]); found = true; }
            }
            if (best > 1e299) return found;
            const double step = (high - low) / n;
            low = at - step; high = at + step;
            low = std::max(low, p.from(glm::length(far))); high = std::min(high, p.to(glm::length(far)));
        }
    } catch (const TooHeavy&) {}
    return found;
}

// What it is, and the value of the function, beside the point. Many of them would hide the graph
void UI::extremeLabel(ImDrawList* list, const Expression& e, const Expression::Found& x, ImVec2 p) const {
    if (e.extremes.size() > 8 || x.type == Extreme::Unknown) return;
    double largest = 1;                              // with it, a zero with the rounding of the others is written as 0
    for (const Expression::Found& f : e.extremes) largest = std::max(largest, std::fabs(f.value));
    char value[40];
    std::snprintf(value, sizeof value, " %.4g", std::fabs(x.value) < 1e-9 * largest && !x.text.empty() && x.text[0] == '0' ? 0.0 : x.value);
    label(list, {p.x + 9 * scale_, p.y + 3 * scale_}, x.name() + value, theme_);
}

// The points of the list. The ones with numbers or sliders can be moved
void UI::points2D() {
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    const ImGuiIO& io = ImGui::GetIO();
    const glm::dvec2 mouse(io.MousePos.x, io.MousePos.y);
    const bool inside = !io.WantCaptureMouse && io.MousePos.x >= area_.x;
    if (!ImGui::IsMouseDown(ImGuiMouseButton_Left)) movingPoint_ = 0;
    Expression* near = nullptr;
    double distance = 14 * scale_;
    list->PushClipRect({(float)area_.x, (float)area_.y}, {(float)(area_.x + area_.width), bottomEdge()});
    const Expression* over = nullptr;
    glm::dvec2 extreme(0);
    double closest = 12 * scale_;
    for (const Expression& e : graph.expressions) if (e.kind == Kind::Extremes && e.visible) for (const Expression::Found& x : e.extremes) {
        const float thick = (e.lineWidth < 0 ? settings.lineWidth : e.lineWidth) * dpi_;
        const glm::dvec2 p = glm::clamp(view2D.toPixel(glm::dvec2(x.place), area_), -1e5, 1e5);
        list->AddCircleFilled({(float)p.x, (float)p.y}, thick * 1.9f, color(colorOf(e, theme_), e.opacity));
        extremeLabel(list, e, x, {(float)p.x, (float)p.y});
        if (const double d = glm::distance(p, mouse); inside && !dragging_ && d < closest) { closest = d; over = &e; extreme = glm::dvec2(x.place); }
    }
    for (const Expression& e : graph.expressions) if (e.kind == Kind::Answers && e.visible) for (const glm::dvec3& x : e.places) {
        const glm::dvec2 p = view2D.toPixel(glm::dvec2(x), area_);
        if (glm::any(glm::greaterThan(glm::abs(p), glm::dvec2(1e5)))) continue;
        list->AddCircleFilled({(float)p.x, (float)p.y}, (e.lineWidth < 0 ? settings.lineWidth : e.lineWidth) * dpi_ * 1.9f, color(colorOf(e, theme_), e.opacity));
        if (const double d = glm::distance(p, mouse); inside && !dragging_ && d < closest) { closest = d; over = &e; extreme = glm::dvec2(x); }
    }
    if (over) pointLabel(list, extreme, colorOf(*over, theme_), true);
    for (Expression& e : graph.expressions) {
        if (e.kind != Kind::Point || !e.visible || !e.shape->flat() || !std::isfinite(e.place.x)) continue;
        const float thick = (e.lineWidth < 0 ? settings.lineWidth : e.lineWidth) * dpi_;
        const glm::dvec2 p = glm::clamp(view2D.toPixel(glm::dvec2(e.place), area_), -1e5, 1e5);
        const double d = glm::distance(p, mouse);
        if (inside && !dragging_ && d < distance) { near = &e; distance = d; }
        const bool moves = Graph::movable(graph, e, 0) || Graph::movable(graph, e, 1);
        const ImVec2 c = {(float)p.x, (float)p.y};
        if (moves) list->AddCircleFilled(c, thick * 1.9f + 6 * scale_, color(colorOf(e, theme_), movingPoint_ == e.id ? 0.4f : 0.22f * e.opacity));
        list->AddCircleFilled(c, thick * 1.9f, color(colorOf(e, theme_), e.opacity));
    }
    list->PopClipRect();
    for (Expression& e : graph.expressions) if (e.id == movingPoint_) near = &e;
    if (!near) return;
    overPoint_ = true;
    if (Graph::movable(graph, *near, 0) || Graph::movable(graph, *near, 1)) ImGui::SetMouseCursor(ImGuiMouseCursor_Hand);
    pointLabel(list, glm::dvec2(near->place), colorOf(*near, theme_), true);
}

void UI::curveValues(const Expression& e, const double* at, int count, double* values) const {
    std::fill_n(values, count, NAN);
    const std::string name = e.kind == Kind::CurveX ? "y" : "x";
    try {
        Budget budget(300000 * (1 + count / 4));
        std::shared_ptr<const LongFunction> f = e.slow;
        if (!f && e.terms > 20) {                      // the coefficients of a series stay calculated
            auto& [version, known] = measured_[e.id];
            if (!known || version != graph.version()) {
                if (measured_.size() > 100) { measured_.clear(); return; }
                known = LongFunction::build(e.function, graph.constants, graph.functions, {name}, -1);
                version = graph.version();
            }
            f = known;
        }
        if (f) { f->run(&at, count, values); return; }
        Values all = graph.constants;
        for (int i = 0; i < count; i++) { all[name] = at[i]; values[i] = evaluate(e.function, all, graph.functions); }
    } catch (const TooHeavy&) {}
    catch (const ExpressionError&) {}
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
        double places[2 * N + 1], heights[2 * N + 1];
        for (int i = 0; i <= 2 * N; i++) places[i] = glm::mix(low[along], high[along], (double)i / (2 * N));
        curveValues(e, places, 2 * N + 1, heights);
        for (int i = 0; i <= 2 * N; i++) {
            glm::dvec2 p;
            p[along] = places[i];
            p[across] = heights[i];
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
    const glm::dvec2 low = view2D.toGraph({area_.x, bottomEdge()}, area_), high = view2D.toGraph({area_.x + area_.width, area_.y}, area_);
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
    list->PushClipRect({(float)area_.x, (float)area_.y}, {(float)(area_.x + area_.width), bottomEdge()});
    const float size = points_.points().size() > 50 ? 0.45f * scale_ : scale_;      // many of them would hide the curve, such as with a ripple
    for (const InterestingPoint& p : points_.points()) {
        const glm::dvec2 c = view2D.toPixel({p.x, p.y}, area_);
        const ImVec2 at = {(float)c.x, (float)c.y};
        if (size == scale_) list->AddCircleFilled(at, 4.6f * size, color(theme_.background()));
        list->AddCircleFilled(at, 3.6f * size, color(glm::mix(theme_.numbers(), theme_.background(), 0.15f)));
    }
    // While a slider moves, the coordinates follow their point
    for (glm::dvec2& pin : pinned_) {
        const InterestingPoint* best = nullptr;
        double d = 25 * scale_;
        for (const InterestingPoint& p : points_.points())
            if (const double k = glm::distance(view2D.toPixel({p.x, p.y}, area_), view2D.toPixel(pin, area_)); k < d) { d = k; best = &p; }
        if (!best) continue;
        pin = {best->x, best->y};
        pointLabel(list, pin, colorOf(*e, theme_), true);
    }
    if (near && !dragging_) pointLabel(list, hovered, colorOf(*e, theme_), true);
    list->PopClipRect();
    overPoint_ = near != nullptr;
}

JobPtr UI::jobOf(const Expression& e) const {
    if (e.kind == Kind::Evolution) return simulator_.job();
    const auto it = jobs.find(e.id);
    const JobPtr job = e.kind == Kind::Loading ? e.job : it != jobs.end() ? it->second : nullptr;
    return job && !job->done() ? job : nullptr;
}

bool UI::waiting() const {
    return (graph.magnetic && solver_.job()) || (graph.antenna && antennas_.job()) || (graph.materials && (materials_.job() || solids_.job() || designs_.job())) || (graph.quantum && quantum_.job()) || (graph.wave && lines_.job()) || (graph.motor && motors_.job()) || std::any_of(graph.expressions.begin(), graph.expressions.end(), [&](const Expression& e) { return jobOf(e) != nullptr; });
}

void UI::labels3D() {
    const Theme& t = theme_;
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    const glm::mat4 mvp = view3D.matrix(area_, settings.fieldOfView);
    // With y up, the box is the same one with other names
    const bool upright = view3D.upright;
    auto project = [&](glm::vec3 p) {
        const glm::vec4 c = mvp * glm::vec4(upright ? glm::vec3(p.x, p.z, -p.y) : p, 1);
        return ImVec2(area_.x + (c.x / c.w * 0.5f + 0.5f) * area_.width, area_.y + (0.5f - c.y / c.w * 0.5f) * area_.height);
    };
    const double step = niceStep(view3D.range / 2.5);
    auto centered = [&](glm::vec3 p, const std::string& s) {
        const ImVec2 q = project(p), size = ImGui::CalcTextSize(s.c_str());
        label(list, {q.x - size.x / 2, q.y - size.y / 2}, s, t);
    };
    for (const Expression& e : graph.expressions) if (e.kind == Kind::Extremes && e.visible) for (const Expression::Found& f : e.extremes)
        if (const glm::dvec3 p = f.place / (double)view3D.range; std::max({std::fabs(p.x), std::fabs(p.y), std::fabs(p.z)}) <= 1) extremeLabel(list, e, f, project(glm::vec3(p)));
    if (!settings.numbers3D || gas()) return;
    // Numbers on the edges of the box that the surfaces do not cover
    glm::vec3 eye = view3D.eye();
    if (upright) eye = {eye.x, -eye.z, eye.y};
    const float x = eye.x > 0 ? 1.0f : -1.0f, y = eye.y > 0 ? 1.0f : -1.0f, z = eye.z > 0 ? -1.0f : 1.0f;
    const float zx = project({x, -y, 0}).x < project({-x, y, 0}).x ? x : -x, zy = zx == x ? -y : y;
    for (int i = -(int)(view3D.range / step + 1e-6); i * step <= view3D.range * (1 + 1e-6); i++) {
        const float c = (float)(i * step / view3D.range);
        const std::string s = shortNumber(i * step);
        if (std::fabs(c) > 0.93f) continue;
        centered({c, 1.1f * y, z}, s);
        centered({1.1f * x, upright ? -c : c, z}, s);
        centered({1.07f * zx, 1.07f * zy, c}, s);
    }
    centered({0, 1.27f * y, z}, "x");
    centered({1.27f * x, 0, z}, upright ? "z" : "y");
    centered({1.07f * zx, 1.07f * zy, 1.07f}, upright ? "y" : "z");
}

// Where the segments of the wires start and end
void UI::meshNodes(const std::vector<glm::dvec3>& nodes) {
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    const glm::mat4 mvp = view3D.matrix(area_, settings.fieldOfView);
    list->PushClipRect({(float)area_.x, (float)area_.y}, {(float)(area_.x + area_.width), bottomEdge()});
    ImVec2 last(-1e4f, -1e4f);
    for (const glm::dvec3& p : nodes) {
        if (!(std::max({std::fabs(p.x), std::fabs(p.y), std::fabs(p.z)}) <= view3D.range)) continue;
        const glm::vec4 c = mvp * glm::vec4(glm::vec3(p / view3D.range), 1);
        const ImVec2 q = {area_.x + (c.x / c.w * 0.5f + 0.5f) * area_.width, area_.y + (0.5f - c.y / c.w * 0.5f) * area_.height};
        // Smaller when they are near each other
        const float apart = std::hypot(q.x - last.x, q.y - last.y) / scale_;
        last = q;
        if (apart > 7) list->AddCircleFilled(q, 3 * scale_, color(theme_.background()), 10);
        list->AddCircleFilled(q, std::clamp(0.28f * apart, 0.7f, 2.0f) * scale_, color(theme_.text), 10);
    }
    list->PopClipRect();
}
