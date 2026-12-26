// The menus at the top, the files of the user and the examples, and the Help window
#include "ui.h"
#include "ui_tools.h"

#include "imgui_internal.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>

// ------------------------------------------------------------------ The document

static std::string written(const Graph& graph, Graph::Written what) {
    std::ostringstream text;
    graph.write(text, what);
    return text.str();
}

// Something that the user could miss
bool UI::modified() const {
    const Document& d = document();
    if (settled_ != document_) return false;                       // it has just been opened
    if (d.example) return written(graph, Graph::Lines) != d.lines; // moving its sliders is not a change
    if (written(graph, Graph::Still) == d.saved) return false;
    return !d.path.empty() || std::any_of(graph.expressions.begin(), graph.expressions.end(), [](const Expression& e) { return !e.blank(); });
}

std::string UI::title() const {
    const std::string name = document().name.empty() ? "Untitled" : document().name;
    return name + (modified_ ? "*" : "");
}

// The list was replaced by another one
void UI::startDocument(Document d) {
    document_ = nextDocument_++;
    documents_[document_] = std::move(d);
    settled_ = 0;
    fields_.clear();
    pinned_.clear();
    focused_ = selected_ = movingPoint_ = limitsId_ = 0;
    if (graph.expressions.empty()) graph.add("");
    activeId_ = graph.expressions.front().id;
    simProblem_.clear();
    simPlaying_ = !simStill_;
    chooseCurve_ = changed_ = true;
    if (mode() >= Magnetic) lastSimulation_ = mode();
    resetView();
    applyView();
}

void UI::newFile() {
    const int before = mode();
    graph.expressions.clear();
    graph.notes.clear(); graph.view.clear();
    graph.field = {}; graph.sim = {}; graph.ant = {};
    graph.add("");
    setMode(before);
    startDocument({});
    focusId_ = activeId_;
}

bool UI::open(std::string path) {
    if (!files::exists(path) || !graph.load(path)) {
        problem_ = "\"" + files::nameOf(path) + "\" could not be opened. It is not a file of this program, or it was moved.";
        recent_.erase(std::remove(recent_.begin(), recent_.end(), path), recent_.end());
        filesChanged_ = true;
        return false;
    }
    Document d;
    d.path = path;
    d.name = files::nameOf(path);
    startDocument(d);
    addRecent(path);
    return true;
}

// Topic/Name, as its folder and its file
bool UI::openExample(const std::string& place) {
    for (const files::Topic& t : examples()) for (const files::Example& e : t.examples) if (t.name + "/" + e.name == place) {
        std::istringstream text(e.text);
        if (!(e.path.empty() ? graph.read(text) : graph.load(e.path))) return false;
        Document d;
        d.name = e.name;
        d.example = true;
        d.place = place;
        startDocument(d);
        return true;
    }
    return false;
}

// The graph that made a film. It is a new document, as an example
bool UI::openFilm(const std::string& path) {
    const auto film = GasFilm::open(path);
    if (!film) { problem_ = "This film could not be read."; return false; }
    std::istringstream text(film->info.graph);
    if (!graph.read(text)) return false;
    Document d;
    d.name = film->info.name;
    startDocument(d);
    return true;
}

const std::vector<files::Topic>& UI::examples() {
    if (topics_.empty()) topics_ = files::readExamples(files::examplesFolder());
    return topics_;
}

bool UI::saveTo(std::string path) {
    graph.view = viewText();
    if (!graph.save(path)) { problem_ = "\"" + files::nameOf(path) + "\" could not be saved. Its folder may not accept changes."; return false; }
    Document& d = documents_[document_];
    d = {};
    d.path = path;
    d.name = files::nameOf(path);
    d.notes = graph.notes;
    d.saved = written(graph, Graph::Still);
    settled_ = document_;
    modified_ = false;
    addRecent(path);
    return true;
}

void UI::save(bool as) {
    if (as || document().path.empty()) dialog_ = Dialog::Save;     // the windows of the system open between two frames
    else saveTo(document().path);
}

void UI::addRecent(std::string path) {
    recent_.erase(std::remove(recent_.begin(), recent_.end(), path), recent_.end());
    recent_.insert(recent_.begin(), path);
    if (recent_.size() > 10) recent_.resize(10);
    filesChanged_ = true;
}

// ------------------------------------------------------------------ The visible part, in the file

std::string UI::viewText() const {
    char text[160];
    if (graph.is3D) std::snprintf(text, sizeof text, "%.6g,%.6g,%.9g", view3D.yaw, view3D.pitch, view3D.range);
    else std::snprintf(text, sizeof text, "%.12g,%.12g,%.9g,%.9g", view2D.center.x, view2D.center.y, view2D.unitsPerPixel.y * std::min(area_.width, area_.height), view2D.unitsPerPixel.x / view2D.unitsPerPixel.y);
    return text;
}

void UI::applyView() {
    if (graph.view.empty() || area_.width <= 1) return;            // without a window yet, the first frame does it
    double v[4] = {};
    const int count = std::sscanf(graph.view.c_str(), "%lf,%lf,%lf,%lf", &v[0], &v[1], &v[2], &v[3]);
    for (const double x : v) if (!std::isfinite(x)) return;
    if (count == 3 && v[2] > 0) { view3D.yaw = v[0]; view3D.pitch = std::clamp(v[1], -89.0, 89.0); view3D.range = std::clamp(v[2], 1e-3, 1e6); }
    else if (count == 4 && v[2] > 0 && v[3] > 0) { view2D.center = {v[0], v[1]}; const double y = v[2] / std::min(area_.width, area_.height); view2D.unitsPerPixel = {y * v[3], y}; }
    else return;
    fitMaterials_ = false;
    keepRange_ = graph.quantum;
    keepView_ = graph.simulate;
    graph.view.clear();
}

// ------------------------------------------------------------------ Things that close the document

void UI::start(Todo what, const std::string& path) {
    if (question_ || dialog_ != Dialog::None) return;
    asked_ = {what, path};
    // At the end, the list of a document without a file stays in the session
    const bool kept = what == Todo::Quit && settings.restore && document().path.empty();
    if (modified() && !kept) question_ = true; else carryOut();
}

void UI::carryOut() {
    const auto [what, path] = asked_;
    asked_ = {};
    question_ = false;
    switch (what) {
    case Todo::New: newFile(); break;
    case Todo::Open: if (path.empty()) dialog_ = Dialog::Open; else open(path); break;
    case Todo::Example: openExample(path); break;
    case Todo::Film: openFilm(path); break;
    case Todo::Quit: quitting_ = true; break;
    case Todo::None: break;
    }
}

void UI::runDialog(void* window) {
    const Dialog d = dialog_;
    if (d == Dialog::None) return;
    if (d == Dialog::Open) {
        if (const std::string path = files::askOpen(window); !path.empty()) open(path);
    } else {
        const Document& now = document();
        const std::string path = files::askSave(window, now.path.empty() ? now.name : now.path);
        if (path.empty() || !saveTo(path)) asked_ = {};
        else if (asked_.what != Todo::None) carryOut();
    }
    // What was asked before saving can need the other window
    if (dialog_ == d) dialog_ = Dialog::None;
}

void UI::questions() {
    const auto centered = [&](const char* name) {
        const ImVec2 screen = ImGui::GetIO().DisplaySize;
        ImGui::SetNextWindowPos({screen.x / 2, screen.y * 0.42f}, ImGuiCond_Always, {0.5f, 0.5f});
        ImGui::SetNextWindowSize({std::min(420 * scale_, screen.x - 20), 0});
        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, {18 * scale_, 16 * scale_});
        ImGui::PushStyleVar(ImGuiStyleVar_PopupBorderSize, 1);
        const bool open = ImGui::BeginPopupModal(name, nullptr, ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoSavedSettings);
        ImGui::PopStyleVar(2);
        return open;
    };
    const float wide = 104 * scale_;
    if (question_ && !ImGui::IsPopupOpen("##changes")) ImGui::OpenPopup("##changes");
    if (centered("##changes")) {
        ImGui::PushTextWrapPos(0);
        ImGui::TextUnformatted(("Save the changes of \"" + (document().name.empty() ? "Untitled" : document().name) + "\"?").c_str());
        ImGui::TextDisabled("Without saving they are lost.");
        ImGui::PopTextWrapPos();
        ImGui::Dummy({1, 6 * scale_});
        const bool escape = ImGui::IsKeyPressed(ImGuiKey_Escape), enter = ImGui::IsKeyPressed(ImGuiKey_Enter);
        ImGui::PushStyleColor(ImGuiCol_Button, vec(theme_.palette[settings.accent], 0.45f));
        const bool yes = ImGui::Button("Save", {wide, 0}) || enter;
        ImGui::PopStyleColor();
        ImGui::SameLine();
        const bool no = ImGui::Button("Do not save", {wide, 0});
        ImGui::SameLine();
        const bool cancel = ImGui::Button("Cancel", {wide, 0}) || escape;
        if (yes || no || cancel) { ImGui::CloseCurrentPopup(); question_ = false; }
        if (yes) {
            if (document().path.empty()) dialog_ = Dialog::Save;   // and then runDialog continues
            else if (saveTo(document().path)) carryOut();
            else asked_ = {};
        } else if (no) {
            if (asked_.what == Todo::Quit) discarded_ = true;
            carryOut();
        } else if (cancel) asked_ = {};
        ImGui::EndPopup();
    }
    if (!problem_.empty() && !question_ && !ImGui::IsPopupOpen("##problem")) ImGui::OpenPopup("##problem");
    if (centered("##problem")) {
        ImGui::PushTextWrapPos(0);
        ImGui::TextUnformatted(problem_.c_str());
        ImGui::PopTextWrapPos();
        ImGui::Dummy({1, 6 * scale_});
        if (ImGui::Button("OK", {wide, 0}) || ImGui::IsKeyPressed(ImGuiKey_Escape) || ImGui::IsKeyPressed(ImGuiKey_Enter)) { problem_.clear(); ImGui::CloseCurrentPopup(); }
        ImGui::EndPopup();
    }
}

// ------------------------------------------------------------------ Between sessions

// The list that was open, with the name of its file. "files.txt" has that name and the recent files
void UI::openSession(const std::string& session, const std::string& list) {
    std::ifstream file(std::filesystem::u8path(list));
    std::string path, example;
    for (std::string line; std::getline(file, line);) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        const std::string name = line.substr(0, line.find('=')), value = line.size() > name.size() ? line.substr(name.size() + 1) : "";
        if (name == "recent" && recent_.size() < 10) recent_.push_back(value);
        else if (name == "open") path = value;
        else if (name == "example") example = value;
    }
    file.close();
    const auto keys = [&](Document& d) {                           // of the file, to know if the session is different
        graph.options = settings.math;
        graph.analyze();
        d.saved = written(graph, Graph::Still);
        d.lines = written(graph, Graph::Lines);
    };
    if (settings.restore && !session.empty()) {
        Document d;
        if (files::exists(path) && graph.load(path)) { d.path = path; d.name = files::nameOf(path); keys(d); }
        else if (!example.empty() && openExample(example)) { d = document(); keys(d); }
        if (graph.load(session)) {
            if (d.saved.empty()) d.saved = "(it was never in a file)";    // so it asks before replacing it
            startDocument(d);
            if (!d.saved.empty()) settled_ = document_;            // it is compared with its file, and not with itself
            return;
        }
    }
    openExample(FIRST_EXAMPLE);
}

void UI::saveSession(const std::string& session, const std::string& list) {
    if (discarded_ && files::exists(document().path)) graph.load(document().path);    // the changes that the user did not want
    graph.view = viewText();
    graph.save(session);
    graph.view.clear();
    std::ofstream file(std::filesystem::u8path(list));
    if (!document().path.empty()) file << "open=" << document().path << '\n';
    if (document().example) file << "example=" << document().place << '\n';
    for (const std::string& path : recent_) file << "recent=" << path << '\n';
}

// ------------------------------------------------------------------ The menus

void UI::shortcuts() {
    if (question_ || !problem_.empty()) return;
    const auto pressed = [](ImGuiKeyChord keys) { return ImGui::IsKeyChordPressed(keys); };
    if (pressed(ImGuiMod_Ctrl | ImGuiKey_N)) start(Todo::New);
    else if (pressed(ImGuiMod_Ctrl | ImGuiKey_O)) start(Todo::Open);
    else if (pressed(ImGuiMod_Ctrl | ImGuiMod_Shift | ImGuiKey_S)) save(true);
    else if (pressed(ImGuiMod_Ctrl | ImGuiKey_S)) save(false);
    else if (pressed(ImGuiMod_Ctrl | ImGuiKey_Comma)) settingsOpen = !settingsOpen;
    else if (pressed(ImGuiMod_Ctrl | ImGuiKey_M)) { settings.mesh = !settings.mesh; saveSettings_ = true; }
    else if (pressed(ImGuiMod_Ctrl | ImGuiKey_P)) { settings.performance = !settings.performance; saveSettings_ = true; }
    else if (pressed(ImGuiKey_F1)) helpOpen = !helpOpen;
}

void UI::zoom(double factor) {
    if (graph.is3D) view3D.range = std::clamp(view3D.range * factor, 1e-3, 1e6);
    else view2D.zoom(factor, view2D.center);
}

void UI::addLine() {
    const int i = graph.add("");
    activeId_ = focusId_ = graph.expressions[i].id;
    changed_ = true;
}

void UI::menus() {
    const Theme& t = theme_;
    ImGui::PushStyleColor(ImGuiCol_MenuBarBg, vec(t.panel));
    ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 0);
    const bool visible = ImGui::BeginMainMenuBar();
    ImGui::PopStyleVar();
    ImGui::PopStyleColor();
    if (!visible) return;
    if (ImGui::BeginMenu("File")) {
        if (ImGui::MenuItem("New", "Ctrl+N")) start(Todo::New);
        if (ImGui::MenuItem("Open...", "Ctrl+O")) start(Todo::Open);
        if (ImGui::BeginMenu("Open recent", !recent_.empty())) {
            const std::vector<std::string> all = recent_;
            for (const std::string& path : all) {
                ImGui::PushID(path.c_str());
                if (ImGui::MenuItem(files::nameOf(path).c_str())) start(Todo::Open, path);
                tooltip(path.c_str());
                ImGui::PopID();
            }
            ImGui::Separator();
            if (ImGui::MenuItem("Clear this list")) { recent_.clear(); filesChanged_ = true; }
            ImGui::EndMenu();
        }
        ImGui::Separator();
        if (ImGui::MenuItem("Save", "Ctrl+S")) save(false);
        if (ImGui::MenuItem("Save as...", "Ctrl+Shift+S")) save(true);
        ImGui::Separator();
        if (ImGui::MenuItem("Exit")) start(Todo::Quit);
        ImGui::EndMenu();
    }
    if (ImGui::BeginMenu("Edit")) {
        if (ImGui::MenuItem("Undo", "Ctrl+Z", false, !undo_.empty())) undo();
        if (ImGui::MenuItem("Redo", "Ctrl+Y", false, !redo_.empty())) redo();
        ImGui::Separator();
        if (ImGui::MenuItem("Add a line", "Enter")) addLine();
        if (ImGui::MenuItem("Clear all the lines")) replaceAll({""});
        ImGui::Separator();
        if (ImGui::MenuItem("Settings...", "Ctrl+,")) settingsOpen = true;
        ImGui::EndMenu();
    }
    if (ImGui::BeginMenu("View")) {
        static const char* const modes[] = {"2D graph", "3D graph", "Magnetic field of wires", "Equations in time", "Antennas", "Materials (finite elements)", "Quantum particle", "Transmission line"};
        for (const int m : {Flat, Space, Equations, Magnetic, Antennas, Materials, Quantum, Cable}) if (ImGui::MenuItem(modes[m], nullptr, mode() == m)) setMode(m);
        ImGui::Separator();
        const auto option = [&](const char* name, bool& value, const char* keys = nullptr) { if (ImGui::MenuItem(name, keys, value)) { value = !value; saveSettings_ = true; } };
        option("Mesh of the calculation", settings.mesh, "Ctrl+M");
        if (graph.is3D) { option("Floor grid", settings.floorGrid); option("Box", settings.box); option("Axes", settings.axes3D); option("Numbers", settings.numbers3D); option("Lines on the surfaces", settings.surfaceLines); }
        else { option("Large grid", settings.majorGrid); option("Small grid", settings.minorGrid); option("Axes", settings.axes); option("Numbers", settings.numbers); option("Points of interest", settings.points); }
        ImGui::Separator();
        if (ImGui::MenuItem("Zoom in")) zoom(0.8);
        if (ImGui::MenuItem("Zoom out")) zoom(1.25);
        if (ImGui::MenuItem("Back to the start")) resetView();
        ImGui::Separator();
        if (ImGui::BeginMenu("Windows")) {
            option("Expressions", settings.showList);
            option("Simulation", settings.showOptions);
            option("Graph of the cuts", settings.showCuts);
            option("Graph in time", settings.showTime);
            option("Circuit of a transformer", settings.showCircuit);
            option("Performance", settings.performance, "Ctrl+P");
            option("Scale of colors", settings.showLegend);
            option("Buttons of the view", settings.showButtons);
            ImGui::Separator();
            if (ImGui::MenuItem("Restore the layout")) restoreLayout();
            tooltip("Drag the title of a window to move it. At the borders of the screen, or over another window, it joins them");
            ImGui::EndMenu();
        }
        if (ImGui::BeginMenu("Theme")) {
            for (int i = 0; i < THEME_COUNT; i++) if (ImGui::MenuItem(THEME_NAMES[i], nullptr, settings.theme == i)) { settings.theme = i; settingChanged(); }
            ImGui::EndMenu();
        }
        ImGui::EndMenu();
    }
    if (ImGui::BeginMenu("Insert")) { functionGroups(true); ImGui::EndMenu(); }
    if (ImGui::BeginMenu("Examples")) {
        if (ImGui::IsWindowAppearing()) topics_ = files::readExamples(files::examplesFolder());      // new ones could be there
        for (const files::Topic& topic : examples()) if (ImGui::BeginMenu(topic.name.c_str())) {
            for (const files::Example& e : topic.examples) {
                const std::string place = topic.name + "/" + e.name;
                if (ImGui::MenuItem(e.name.c_str(), nullptr, document().place == place)) { start(Todo::Example, place); }
                if (!e.notes.empty() && ImGui::IsItemHovered(ImGuiHoveredFlags_ForTooltip)) {
                    ImGui::BeginTooltip();
                    ImGui::PushTextWrapPos(320 * scale_);
                    ImGui::TextUnformatted(e.notes.c_str());
                    ImGui::PopTextWrapPos();
                    ImGui::EndTooltip();
                }
            }
            ImGui::EndMenu();
        }
        if (!files::examplesFolder().empty()) {
            ImGui::Separator();
            if (ImGui::MenuItem("Open their folder")) files::showFolder(files::examplesFolder());
            tooltip("Each folder is a topic. The files that you add there appear in this menu");
        }
        ImGui::EndMenu();
    }
    if (ImGui::BeginMenu("Help")) {
        if (ImGui::MenuItem("What you can write", "F1")) { helpOpen = true; helpPage_ = 0; }
        if (ImGui::MenuItem("Mouse and keyboard")) { helpOpen = true; helpPage_ = -1; }
        ImGui::Separator();
        if (ImGui::MenuItem("About")) { helpOpen = true; helpPage_ = -2; }
        ImGui::EndMenu();
    }
    const float left = ImGui::GetCursorPosX(), full = ImGui::GetWindowWidth();

    // 2D | 3D | Simulate, at the right side. Without space for them, they are in View
    const float narrow = 44 * scale_, wide = 84 * scale_, whole = 2 * narrow + wide + 10 * scale_;
    float right = full - whole;
    if (right > left) {
        ImGui::SetCursorPosX(right);
        ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, {2 * scale_, 0});
        ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, {4 * scale_, 3 * scale_});
        for (const int m : {Flat, Space, Magnetic}) {
            if (m) ImGui::SameLine();
            const bool selected = m == Magnetic ? mode() >= Magnetic : mode() == m;
            const ImVec4 c = vec(t.palette[settings.accent]);
            ImGui::PushStyleColor(ImGuiCol_Button, selected ? c : ImVec4(0, 0, 0, 0));
            if (selected) { ImGui::PushStyleColor(ImGuiCol_ButtonHovered, c); ImGui::PushStyleColor(ImGuiCol_Text, t.dark ? vec(t.border) : ImVec4(1, 1, 1, 1)); }
            ImGui::SetCursorPosY((ImGui::GetWindowHeight() - ImGui::GetFrameHeight()) / 2);
            if (ImGui::Button(m == Magnetic ? "Simulate" : m == Space ? "3D" : "2D", {m == Magnetic ? wide : narrow, 0}) && !(m == Magnetic && selected)) setMode(m == Magnetic ? lastSimulation_ : m);
            ImGui::PopStyleColor(selected ? 3 : 1);
            if (m == Magnetic) tooltip("Differential equations that evolve in time, the magnetic field of wires, antennas, and pieces of a material");
        }
        ImGui::PopStyleVar(2);
    } else right = full;

    // The name of the file, in the middle of what is left
    const std::string name = title();
    const float size = ImGui::CalcTextSize(name.c_str()).x;
    if (right - left > size + 24 * scale_) {
        const float x = std::clamp((full - size) / 2, left + 12 * scale_, right - size - 12 * scale_);
        ImGui::GetWindowDrawList()->AddText({x, (ImGui::GetWindowHeight() - ImGui::GetFontSize()) / 2}, color(t.dimText), name.c_str());
    }
    const float y = ImGui::GetWindowHeight() - 1;
    ImGui::GetWindowDrawList()->AddLine({0, y}, {full, y}, color(t.border));
    // Without the keyboard inside of the menus, Escape closes them
    if (ImGui::IsKeyPressed(ImGuiKey_Escape) && ImGui::IsPopupOpen("", ImGuiPopupFlags_AnyPopupId | ImGuiPopupFlags_AnyPopupLevel) && !question_ && problem_.empty()) ImGui::ClosePopupToLevel(0, true);
    ImGui::EndMainMenuBar();
}

// ------------------------------------------------------------------ Help

void UI::helpWindow() {
    using Rows = std::vector<std::pair<const char*, const char*>>;
    static const std::vector<std::pair<const char*, Rows>> pages = {
        {"What you can write", {
            {"y = x^2", "A curve"}, {"f(x) = 2x + 1", "A function to use in other lines"},
            {"a = 2", "A slider"}, {"x^2 + y^2 = 9", "Any equation with x and y"},
            {"y < x", "A region"}, {"y = x^2 {0 < x < 5}", "Only a part of it"}, {"y = {x < 0: -x, x}", "A function with pieces"},
            {"a = 2 {0 <= a <= 5}", "A slider with its limits"}, {"z = x*y", "A surface, in 3D"}, {"x^2 + y^2 + z^2 = 9", "Any equation, in 3D"}}},
        {"Other coordinates", {
            {"r = 1 + cos(theta)", "Polar. Also r < 2, r^2 = 9cos(2theta)"}, {"(cos(t), sin(t))", "A curve with a parameter"}, {"(1, 2)", "A point. It can be dragged"},
            {"r = 1 + z/3, z = r cos(theta)", "Cylindrical, in 3D"}, {"rho = 2 + cos(3theta)", "Spherical. phi is the angle from the z axis"},
            {"(cos(t), sin(t), t/5)", "A curve, in 3D"}, {"(u, v, u v)", "A surface, in 3D"}}},
        {"Vectors and matrices", {
            {"(-y, x), (x, y, z)", "A vector field, in 2D or 3D"}, {"[1, 2; 3, 4]", "A matrix. The comma adds a column and ; a row"}, {"grad(f), div(F), curl(F)", "Also laplacian(f)"},
            {"oint_C F * dr", "A line integral, with C = (cos(t), sin(t))"}, {"iint_S F * dS", "The flux through a surface S = (u, v, u v)"}, {"iint_(x^2+y^2<4) x^2 dA", "A double integral in a region"},
            {"lagrange(x y, x^2+y^2=8)", "Extremes with a restriction. Also extrema(f)"}}},
        {"Equations in time", {
            {"x'' = -4x", "Ordinary. Below it are its values at t = 0"}, {"E = x'^2/2 + 2x^2", "Something calculated from it"}, {"(sin(a), -cos(a)), then Plane", "A point that moves. Also with 3 parts"},
            {"u_t = 0.1 u_xx", "Heat in a rod, along x"}, {"u_tt = c^2 u_xx", "A wave. Its ends can have a value, a slope or be joined"}, {"u_t = \\nabla^2 u", "In 1D, 2D or 3D. Also u_xx + u_yy"}}},
        {"Magnetic field", {
            {"(3cos(t), 3sin(t), 0)", "A wire. Below it are its current and its direction"}, {"5cos(a)", "The current can use sliders, such as a"}, {"(0, 0, t) {-infty < t < infty}", "A wire without end"},
            {"(0, 0, 1)", "The field at a point"}, {"Wire, then Probe", "The curve measures the field along it"}}},
        {"Antennas", {
            {"(0, 0, t) {-2.5 < t < 2.5}", "A wire, with a source in its middle"}, {"Source, then No source", "A wire that only reflects, as in a Yagi"}, {"V = e^(-j pi/2)", "A source that is behind the others"},
            {"Wires that touch", "They are joined there"}, {"(10, 0, 0)", "The field at a point"}}},
        {"Materials", {
            {"1 < x < 3 {0 < y < 2}", "A piece. Below it are its material and its current"}, {"x^2 + y^2 < 4", "Any region: a circle, a gear, y < sin(x) {|x| < 3}"}, {"A line below another one", "It is over the first one, so air can make a hole"},
            {"Round", "The shape turns around the y axis, for coils and pots. Only x > 0 is used"}, {"Turns", "A coil of many wires, without induced currents"}, {"(1, 2)", "The field at a point"}, {"Waves", "Light or radio waves of one frequency. A piece with a current is a source"}}},
        {"Quantum particle", {
            {"V(x) = x^2/2", "The potential along a line. Outside of its limits there is a wall"}, {"V(x) = {|x| < 1: 0, 5}", "A well. The levels and their functions are drawn over it"}, {"V(x, y) = x^2 + 2y^2", "In a plane"},
            {"V(r) = -1/r", "An atom. Without this line it is the one of the nucleus"}, {"Click a level", "See only that state"}, {"Shift + click", "Add another state: they beat"}, {"In a plane, Packet", "The color is the phase. The curve at the right counts where it arrives"}, {"Packet", "A particle that moves, meets barriers and spreads"}}},
        {"Transmission lines", {
            {"Z(x) = 75", "Impedance of the line, in ohms, from the source at x = 0 to the load"}, {"Z(x) = {x < 1: 50, 75}", "Two pieces of line, one after the other"}, {"Z(x) = 50 (R/50)^(x/3)", "One that changes slowly joins two impedances in many frequencies"},
            {"V(t) = {t < 2: 1, 0}", "In time: a pulse of 2 ns. Without this line it is a step"}, {"Stub", "Another piece of line that is open or in short circuit at its end"}, {"Point at the line", "The impedance that is seen from there"}}},
        {"Transforms and residues", {
            {"F(s) = laplace(f)", "The transform of a line f(t). Also laplace(sin(3t))"}, {"y = invlaplace(1/(s^2+1))", "Its inverse, for t > 0"}, {"laplace(f(x), x, p)", "With other letters: from x to p"},
            {"fourier(f), invfourier(F)", "From t to w with e^(-jwt), and back"}, {"residue(e^z/z^3, z = 0)", "The residue at a pole"},
            {"oint_(|z-1| = 2) f(z) dz", "Around a circle. Also oint_C, with C = (3cos(t), 2sin(t))"}}},
        {"Writing formulas", {
            {"/  ^  _", "Fraction, exponent, subscript"}, {"sqrt  sum  prod  int  pi", "Change into their symbols"},
            {"Right or Tab", "Leave a fraction, exponent or root"}, {"Up and Down", "Move between the parts"},
            {"sum, then 1, Right, 9, Right", "A sum from n = 1 to 9"}, {"int, 0, Right, 1, Right, t dt", "An integral"},
            {"d/dx, Right, sin(x)", "A derivative. Also f'(x)"}, {"int x dx", "An integral without limits"}, {"delta(t), delta[n]", "The delta of Dirac, and the discrete one"}, {"infty", "Infinity, for the limits of an integral"},
            {"stem", "Like sum, but draws each value"}}},
        {"Complex numbers", {
            {"j", "Imaginary unit: sqrt(-1) = j"}, {"w = 3 + 4j", "A complex number"}, {"|w|, arg(w), re(w), im(w)", "Its parts"}}},
        {"Lines of the list", {
            {"Click its icon", "Show or hide it"}, {"Hold its icon, or right click it", "Color, opacity, width, dashes"}, {"Drag its icon", "Move it to another place"},
            {"Click a limit of a slider", "Change its limits and its step"}, {"C = rgb(86, 101, 179)", "A color. Also hsv, okhsv, oklab, oklch"}, {"C = hsv(40 x, 1, 1)", "A color that changes with x"}}},
        {"Mouse and keyboard", {{"Drag", "Move in 2D, turn in 3D"}, {"Shift + drag an axis", "Change the scale of that axis"}, {"Shift + drag", "Change both scales"}, {"Wheel", "Zoom"}, {"Point at a curve", "See its coordinates"}, {"Click a curve", "Select it, to see its points of interest"}, {"Click a point", "Keep its coordinates"},
            {"Enter", "New expression"}, {"Ctrl + Z, Ctrl + Y", "Undo and redo any change of the list"}, {"Ctrl + P", "Speed, and use of the computer"}, {"Ctrl + N, O, S", "New, open and save"}, {"Ctrl + M", "Show the mesh of the calculation"}, {"Ctrl + C, X, V", "Clipboard. It copies LaTeX"}, {"Backspace", "Delete an empty line"}}},
    };
    static const char* const ABOUT = "About";
    const int count = (int)pages.size();
    if (helpPage_ == -1) for (int i = 0; i < count; i++) if (std::string(pages[i].first) == "Mouse and keyboard") helpPage_ = i;
    if (helpPage_ < 0) helpPage_ = count;
    const ImVec2 screen = ImGui::GetIO().DisplaySize;
    ImGui::SetNextWindowSize({std::min(820 * scale_, screen.x - 20), std::min(480 * scale_, screen.y - 20)}, ImGuiCond_Appearing);
    ImGui::SetNextWindowPos({screen.x / 2, screen.y / 2}, ImGuiCond_Appearing, {0.5f, 0.5f});
    ImGui::SetNextWindowSizeConstraints({360 * scale_, 200 * scale_}, screen);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 1);
    const bool visible = ImGui::Begin("Help", &helpOpen, ImGuiWindowFlags_NoCollapse);
    ImGui::PopStyleVar();
    if (!visible) { ImGui::End(); return; }
    if (ImGui::IsWindowFocused(ImGuiFocusedFlags_RootAndChildWindows) && ImGui::IsKeyPressed(ImGuiKey_Escape)) helpOpen = false;
    const float side = std::min(210 * scale_, ImGui::GetContentRegionAvail().x * 0.4f);
    ImGui::BeginChild("pages", {side, 0});
    ImGui::PushStyleVar(ImGuiStyleVar_ButtonTextAlign, {0, 0.5f});
    for (int i = 0; i <= count; i++) {
        const ImVec2 p = ImGui::GetCursorScreenPos();
        ImGui::PushStyleColor(ImGuiCol_Button, helpPage_ == i ? vec(theme_.fieldHovered) : ImVec4(0, 0, 0, 0));
        if (ImGui::Button(i < count ? pages[i].first : ABOUT, {-1, 0})) helpPage_ = i;
        ImGui::PopStyleColor();
        if (helpPage_ == i) ImGui::GetWindowDrawList()->AddRectFilled(p, {p.x + 3 * scale_, p.y + ImGui::GetFrameHeight()}, color(theme_.palette[settings.accent]));
    }
    ImGui::PopStyleVar();
    ImGui::EndChild();
    ImGui::SameLine(0, 14 * scale_);
    ImGui::BeginChild("text", {0, 0});
    ImGui::PushTextWrapPos(0);
    if (helpPage_ == count) {
        ImGui::TextUnformatted("OpenGL Grapher " GRAPHER_VERSION);
        ImGui::TextDisabled("Graphs in 2D and 3D, calculus, transforms, equations in time, magnetic fields, antennas and finite elements.");
        ImGui::Dummy({1, 8 * scale_});
        ImGui::TextDisabled("It is made with OpenGL, GLFW, Dear ImGui, GLM, Eigen and glad. The file THIRD_PARTY.txt has their licenses.");
    } else if (ImGui::BeginTable("rows", 2, ImGuiTableFlags_SizingStretchProp | ImGuiTableFlags_PadOuterX)) {
        for (const auto& [a, b] : pages[helpPage_].second) {
            ImGui::TableNextRow(0, 28 * scale_);
            ImGui::TableNextColumn(); ImGui::PushTextWrapPos(0); ImGui::TextUnformatted(a); ImGui::PopTextWrapPos();
            ImGui::TableNextColumn(); ImGui::PushTextWrapPos(0); ImGui::TextDisabled("%s", b); ImGui::PopTextWrapPos();
        }
        ImGui::EndTable();
    }
    ImGui::PopTextWrapPos();
    ImGui::EndChild();
    ImGui::End();
}
