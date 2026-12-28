// The window "Figure": the graph, or another plot of the program, as it will be in a document, with the options that PGFPlots has.
// It is drawn again when something changes, it can be exported, and the same file can be written again with a key.
#include "ui/ui.h"
#include "ui/tools.h"
#include "ui/files.h"
#include "base/compress.h"
#include "figure/letters.h"
#include "figure/write.h"

#include <glad/gl.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <optional>

using figure::Options;
namespace fs = std::filesystem;

// ------------------------------------------------------------------ From the graph to the page

// In another thread
void UI::makeFigure(const FigureRequest& r, const std::function<void(FigureResult)>& send) {
    figure::collect(r.data, [&](figure::Data data) {
        FigureResult result;
        result.key = r.key();
        result.drawing = figure::layout(r.options, data);
        result.preview = figure::paint(result.drawing.page, r.scale, true);
        result.data = std::move(data);
        send(std::move(result));
    });
}

// Everything that the picture depends on. What the user edits is in changing_
std::string UI::figureState() const {
    char numbers[400];
    std::snprintf(numbers, sizeof numbers, "%ld %d %d %d %.10g %.10g %.10g %.10g %g %g %g %g %.9g %.9g %.9g %g %g %g ", graph.version(), document_, area_.width, area_.height, view2D.center.x, view2D.center.y, view2D.unitsPerPixel.x, view2D.unitsPerPixel.y,
                  view3D.yaw, view3D.pitch, view3D.range, view3D.nearer + view3D.center.x + 1.7 * view3D.center.y + 2.3 * view3D.center.z, simTime_, quantumTime_, antennaPhase_, motorFrom_, motorTo_, figureScale_);
    std::string all = numbers + changing_;
    const auto add = [&](const void* p) { char t[24]; std::snprintf(t, sizeof t, "%p ", p); all += t; };
    add(fieldPicture().get()); add(sheet().get()); add(block().get()); add(model().get()); add(painting().get()); add(gas().get());
    add(solidNow_.get()); add(materialNow_.get()); add(lines_.now().get()); add(motors_.now().get()); add(quantum_.now().get()); add(antennas_.now().get());
    if (const auto s = simulator_.now()) { add(s.get()); all += std::to_string(s->ready()); }
    std::snprintf(numbers, sizeof numbers, " %d %g %g %g %g %d", settings.theme, settings.lineWidth, settings.regionOpacity, settings.fieldOfView, fieldScale().low + 3 * fieldScale().high, settings.meshSize);
    return all + numbers;
}

bool UI::figureBusy() const { return (figureOpen || !figureAsked_.path.empty()) && figureMade_ != figureState_; }

void UI::figureStep() {
    if (!figureOpen && figureAsked_.path.empty()) {
        if (figureState_.empty()) return;
        figures_.clear();
        figureState_.clear(); figureMade_.clear(); figureKey_.clear(); figureBase_.reset(); picture_.reset(); pictureTaken_ = nullptr;
        return;
    }
    const double now = ImGui::GetTime();
    Options& o = graph.figure;
    // A file has what is seen when it is asked, although something moves while it is made
    const bool asked = !figureAsked_.path.empty();
    if (asked && figureAsked_.started) {}
    else if (std::string state = figureState(); state != figureState_ && !(asked && graph.loading())) {
        // Not in every frame of something that moves
        if (figureState_.empty() || asked || (state == figureNext_ && now - figureChanged_ > 0.1) || now - figureStarted_ > 0.6) {
            figureState_ = figureNext_ = std::move(state);
            figureStarted_ = now;
            figureAsked_.started = asked;
            const std::vector<FigureSource> all = figureSources();
            const auto it = std::find_if(all.begin(), all.end(), [&](const FigureSource& s) { return s.id == o.source; });
            const std::string source = it != all.end() ? it->id : all.empty() ? "" : all.front().id;
            figureBase_ = figureData(source);
            picture_.reset(); pictureTaken_ = nullptr;
            // The part that is not lines is drawn by the graphics card, as large as its place on the paper
            if (figureBase_->problem.empty() && source.empty() && (graph.is3D || painting() || (smoky() && gas()))) {
                Picture p;
                p.key = figureState_;
                p.settings = paperSettings();
                p.scale = (float)(o.thick * o.dots / 72.0 / std::max(settings.lineWidth, 0.1f));
                glm::dvec2 size;
                if (graph.is3D) {
                    const figure::Drawing d = figure::layout(o, *figureBase_);
                    size = d.panels[0].high - d.panels[0].low;
                } else {
                    const figure::Request r = figure::requestOf(graph, theme_, settings, o, *figureBase_);
                    size = r.size;
                    figureBase_->imageLow = r.low; figureBase_->imageHigh = r.high;
                }
                const double each = std::min(o.dots / 72.0, 5000 / std::max(size.x, size.y));
                p.width = std::max(2, (int)std::lround(size.x * each)); p.height = std::max(2, (int)std::lround(size.y * each));
                if (graph.is3D) {
                    p.space = view3D;
                    const Viewport all{0, 0, p.width, p.height};
                    // The box fills the paper, with place for its numbers. After moving the drawing by hand it is as on the screen
                    if (view3D.nearer == 1 && view3D.center == glm::dvec3(0)) {
                        const glm::mat4 m = view3D.matrix(all, settings.fieldOfView);
                        glm::dvec2 low(1e300), high(-1e300);
                        for (int k = 0; k < 8; k++) { const glm::vec4 c = m * glm::vec4(k & 1 ? 1 : -1, k & 2 ? 1 : -1, k & 4 ? 1 : -1, 1); const glm::dvec2 q(c.x / c.w, c.y / c.w); low = glm::min(low, q); high = glm::max(high, q); }
                        const glm::dvec2 room = 1.0 - (o.numbers ? 5.2 : 0.4) * o.letters / size;
                        const glm::dvec2 by = 2.0 * room / (high - low);
                        p.space.enlarge = std::min(by.x, by.y);
                        p.space.shift = -(low + high) * 0.5;
                    }
                    figureBase_->matrix = p.space.matrix(all, settings.fieldOfView);
                }
                p.flat.center = (figureBase_->imageLow + figureBase_->imageHigh) * 0.5;
                p.flat.unitsPerPixel = (figureBase_->imageHigh - figureBase_->imageLow) / glm::dvec2(p.width, p.height);
                picture_ = p;
            }
        } else if (state != figureNext_) { figureNext_ = std::move(state); figureChanged_ = now; }
    }
    if (figureBase_ && (!picture_ || pictureTaken_)) {
        if (pictureTaken_) figureBase_->image = pictureTaken_;
        const Theme ink = currentTheme(paperSettings());
        FigureRequest r{figure::requestOf(graph, ink, settings, o, std::move(*figureBase_)), o, figureScale_, ""};
        r.content = r.data.content + o.text() + std::to_string(figureScale_);
        figureBase_.reset(); picture_.reset(); pictureTaken_ = nullptr;
        figureKey_ = r.content;
        figureWanted_ = std::move(r);
    }
    if (figureWanted_) figures_.ask(*figureWanted_);
    if (figures_.receive()) figureFresh_ = true;
    if (figureWanted_ && figures_.now() && figures_.now()->key == figureKey_) { figureWanted_.reset(); figureMade_ = figureState_; }
    // A file that was waiting for the last changes
    if (asked && figureMade_ == figureState_ && !graph.loading()) {
        const std::string wrong = writeFigure(figureAsked_.path, figureAsked_.kind);
        figureNote_ = wrong.empty() ? "Saved " + fs::u8path(figureAsked_.path).filename().u8string() : wrong;
        figureFailed_ = !wrong.empty();
        figureSaved_ = now;
        figureAsked_ = {};
    }
}

// ------------------------------------------------------------------ The files

struct Kind_ { const char *name, *ending, *extension, *help; };
static const Kind_ KINDS[] = {
    {"PDF", ".pdf", "pdf", "Lines and letters without pixels, in one file. The letters are the ones of LaTeX. The fastest one for LaTeX, and it also works in other programs"},
    {"PDF and LaTeX texts", ".tex", "tex", "The lines in a PDF, and a small .tex that writes the texts over it, with the letters and the size of your document. Use it with \\input"},
    {"PGFPlots code", ".tex", "tex", "The code of the figure, to change it by hand. LaTeX has to draw it each time, so it is the slowest one. Use it with \\input"},
    {"SVG", ".svg", "svg", "For web pages, Inkscape or PowerPoint"},
    {"PNG", ".png", "png", "An image with pixels, for programs that do not understand the other ones"},
};
const char* UI::figureEnding(int kind) { return KINDS[std::clamp(kind, 0, 4)].extension; }

// Returns the problem, or nothing
std::string UI::writeFigure(const std::string& path, int kind) const {
    const auto made = figures_.now();
    if (!made) return "There is no figure yet";
    if (!made->data.problem.empty()) return made->data.problem;
    const fs::path file = fs::u8path(path);
    const std::string name = file.stem().u8string();
    const auto save = [](const fs::path& to, const std::string& content) { std::ofstream out(to, std::ios::binary); out.write(content.data(), (std::streamsize)content.size()); out.flush(); return out.good(); };
    const auto near = [&](const std::string& other) { return file.parent_path() / fs::u8path(other); };
    const figure::Page& page = made->drawing.page;
    bool good = true;
    if (kind == Options::Pdf) good = save(file, figure::pdf(page));
    else if (kind == Options::Texts) good = save(near(name + "-lines.pdf"), figure::pdf(page, false)) && save(file, figure::latexText(page, name + "-lines"));
    else if (kind == Options::Code) {
        const std::string image = name + "-image";
        if (made->data.image) good = save(near(image + ".png"), pngFile(made->data.image->pixels, made->data.image->width, made->data.image->height, 4, graph.figure.dots));
        good = good && save(file, figure::pgfplots(graph.figure, made->data, name));
    } else if (kind == Options::Svg) good = save(file, figure::svg(page));
    else good = save(file, figure::png(page, graph.figure.dots, !graph.figure.background));
    return good ? "" : "The file could not be written. If another program has it open, close it there";
}

// Where the last file is. In the graph it is written from its folder, so both can move together
std::string UI::figurePath() const {
    const std::string& f = graph.figure.file;
    if (f.empty()) return "";
    const fs::path p = fs::u8path(f);
    if (p.is_absolute() || document().path.empty()) return f;
    return (fs::u8path(document().path).parent_path() / p).lexically_normal().u8string();
}

void UI::askFigure(const std::string& path, int kind) { if (kind >= 0) graph.figure.output = kind; figureAsked_ = {path, graph.figure.output}; }

void UI::exportFigure(bool as) {
    const std::string last = figurePath();
    if (as || last.empty()) dialog_ = Dialog::Figure;
    else askFigure(last);
}

void UI::saveFigureAs(void* window) {
    const Kind_& kind = KINDS[std::clamp(graph.figure.output, 0, 4)];
    std::string name = figurePath();
    if (name.empty()) name = document().path.empty() ? document().name.empty() ? "figure" : document().name : document().path;
    fs::path first = fs::u8path(name);
    first.replace_extension(kind.ending);
    // Without a graph with a folder, only the name
    const std::string path = files::askSave(window, document().path.empty() && figurePath().empty() ? first.filename().u8string() : first.u8string(), kind.ending, kind.name);
    if (path.empty()) return;
    graph.figure.file = path;
    if (!document().path.empty()) {
        std::error_code error;
        const fs::path near = fs::relative(fs::u8path(path), fs::u8path(document().path).parent_path(), error);
        if (!error && !near.empty() && near.generic_u8string().rfind("..", 0) != 0) graph.figure.file = near.generic_u8string();
    }
    askFigure(path);
}

// What is written in the document
std::string UI::figureLatex() const {
    const Options& o = graph.figure;
    const fs::path file = fs::u8path(figurePath().empty() ? "figure" + std::string(KINDS[o.output].ending) : figurePath());
    const std::string name = file.stem().u8string();
    std::string label;
    for (const char c : name) label += std::isalnum((unsigned char)c) ? (char)std::tolower((unsigned char)c) : '-';
    std::string s = "\\begin{figure}[htbp]\n  \\centering\n  ";
    if (o.output == Options::Texts || o.output == Options::Code) s += "\\input{" + name + ".tex}";
    else if (o.output == Options::Png) { char w[60]; std::snprintf(w, sizeof w, "\\includegraphics[width=%.4gcm]{", o.width); s += w + name + ".png}"; }
    else s += "\\includegraphics{" + name + ".pdf}";
    return s + "\n  \\caption{" + (o.title.empty() ? "Write here what it shows." : figure::forLatex(o.title)) + "}\n  \\label{fig:" + label + "}\n\\end{figure}\n";
}

// ------------------------------------------------------------------ The window

void UI::figureWindow() {
    const ImVec2 screen = ImGui::GetIO().DisplaySize;
    ImGui::SetNextWindowSize({std::min(1060 * scale_, screen.x - 20), std::min(640 * scale_, screen.y - 40)}, ImGuiCond_FirstUseEver);
    ImGui::SetNextWindowPos({screen.x / 2, screen.y / 2}, ImGuiCond_FirstUseEver, {0.5f, 0.5f});
    ImGui::SetNextWindowSizeConstraints({560 * scale_, 320 * scale_}, screen);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 1);
    const bool visible = ImGui::Begin("Figure for a document###figure", &figureOpen, ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoSavedSettings);
    ImGui::PopStyleVar();
    if (visible) {
        const float right = std::min(390 * scale_, 0.5f * ImGui::GetContentRegionAvail().x), left = ImGui::GetContentRegionAvail().x - right - 10 * scale_;
        ImGui::BeginChild("##left", {left, 0});
        const float foot = 3 * ImGui::GetFrameHeightWithSpacing() + 8 * scale_;
        figurePreview({left, std::max(ImGui::GetContentRegionAvail().y - foot, 80 * scale_)});
        figureFiles(left);
        ImGui::EndChild();
        ImGui::SameLine(0, 10 * scale_);
        ImGui::BeginChild("##options", {right, 0});
        figureOptions(right);
        ImGui::EndChild();
    }
    if (ImGui::IsWindowFocused(ImGuiFocusedFlags_RootAndChildWindows) && !ImGui::IsAnyItemActive() && ImGui::IsKeyPressed(ImGuiKey_Escape)) figureOpen = false;
    ImGui::End();
}

// A number that is easy to read, near the one of the mouse
static std::string rounded(double v, double range) {
    const double step = std::pow(10.0, std::floor(std::log10(std::max(std::fabs(range), 1e-300) / 200)));
    char t[40];
    std::snprintf(t, sizeof t, "%.10g", std::round(v / step) * step + 0.0);
    return t;
}

void UI::figurePreview(ImVec2 size) {
    const auto made = figures_.now();
    Options& o = graph.figure;
    const ImVec2 a = ImGui::GetCursorScreenPos();
    ImGui::InvisibleButton("##paper", size);
    const bool hovered = ImGui::IsItemHovered(), active = ImGui::IsItemActive();
    ImDrawList* list = ImGui::GetWindowDrawList();
    list->AddRectFilled(a, {a.x + size.x, a.y + size.y}, color(theme_.graph[0]), 4 * scale_);
    const double margin = 14 * scale_, wide = made ? made->drawing.page.width : o.width * 72 / 2.54, tall = made ? made->drawing.page.height : o.height * 72 / 2.54;
    const double scale = std::max(0.2, std::min((size.x - 2 * margin) / wide, (size.y - 2 * margin) / tall));
    figureScale_ = std::round(scale * 20) / 20;                               // not a new one for each pixel of the window
    if (!made) { list->AddText({a.x + 14 * scale_, a.y + 12 * scale_}, color(theme_.dimText), "Drawing..."); return; }
    if (figureFresh_) {
        figureFresh_ = false;
        if (!figureTexture_) glGenTextures(1, &figureTexture_);
        glBindTexture(GL_TEXTURE_2D, figureTexture_);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
        glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
        glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA8, made->preview.width, made->preview.height, 0, GL_RGBA, GL_UNSIGNED_BYTE, made->preview.pixels.data());
    }
    const figure::Page& page = made->drawing.page;
    const double by = std::min({scale, (size.x - 2 * margin) / page.width, (size.y - 2 * margin) / page.height});
    const glm::dvec2 corner(std::round(a.x + (size.x - page.width * by) / 2), std::round(a.y + (size.y - page.height * by) / 2));
    const ImVec2 from((float)corner.x, (float)corner.y), to((float)(corner.x + page.width * by), (float)(corner.y + page.height * by));
    list->AddRectFilled({from.x + 3 * scale_, from.y + 3 * scale_}, {to.x + 3 * scale_, to.y + 3 * scale_}, IM_COL32(0, 0, 0, 60));
    list->AddImage((ImTextureID)(intptr_t)figureTexture_, from, to);
    if (!made->data.problem.empty()) list->AddText({a.x + 14 * scale_, a.y + 12 * scale_}, color(theme_.error), made->data.problem.c_str());
    if (figureBusy()) list->AddCircleFilled({a.x + size.x - 12 * scale_, a.y + 12 * scale_}, 4 * scale_, color(theme_.palette[settings.accent], 0.8f));

    // The notes, with the mouse
    const ImVec2 mouse = ImGui::GetIO().MousePos;
    const auto toPage = [&](ImVec2 p) { return glm::dvec2((p.x - from.x) / by, (to.y - p.y) / by); };
    const auto toScreen = [&](glm::dvec2 p) { return ImVec2((float)(from.x + p.x * by), (float)(to.y - p.y * by)); };
    const figure::Panel* over = nullptr;
    for (const figure::Panel& p : made->drawing.panels) if (const glm::dvec2 q = toPage(mouse); q.x > p.low.x && q.x < p.high.x && q.y > p.low.y && q.y < p.high.y) over = &p;
    const auto panelOf = [&](int index) -> const figure::Panel* { for (const figure::Panel& p : made->drawing.panels) if (p.index == index) return &p; return nullptr; };
    int near = -1;
    bool tip = false;
    double best = 11 * scale_;
    if (o.notes.size() && !made->data.space) for (size_t i = 0; i < o.notes.size(); i++) if (const figure::Panel* p = panelOf(o.notes[i].panel)) for (const bool end : {false, true}) {
        const figure::Note& n = o.notes[i];
        if (end && n.toX.empty()) continue;
        const glm::dvec2 v(figure::numberOf(end ? n.toX : n.x, graph.constants), figure::numberOf(end ? n.toY : n.y, graph.constants));
        if (!std::isfinite(v.x + v.y)) continue;
        const ImVec2 q = toScreen(p->toPage(v));
        const double d = std::hypot(q.x - mouse.x, q.y - mouse.y);
        if ((hovered || active) && figureTab_ == 3) list->AddCircle(q, 5 * scale_, color(theme_.palette[settings.accent]), 0, 1.5f * scale_);
        if (d < best) { best = d; near = (int)i; tip = end; }
    }
    if (hovered && over && !made->data.space) {
        const glm::dvec2 v = over->toValue(toPage(mouse));
        const std::string x = rounded(over->logX ? v.x : v.x, over->logX ? v.x : over->to.x - over->from.x), y = rounded(v.y, over->logY ? v.y : over->to.y - over->from.y);
        if (near >= 0 || figurePlacing_) ImGui::SetMouseCursor(ImGuiMouseCursor_Hand);
        if (ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
            if (figurePlacing_) { figureNoteAt_ = (int)o.notes.size(); o.notes.push_back({x, y, "Text", 0, "", "", over->index}); figurePlacing_ = false; figureTab_ = 3; figureGoTo_ = 3; saveRequest_ = true; }
            else if (near >= 0) { grabbedNote_ = near; grabbedTip_ = tip; figureNoteAt_ = near; figureGoTo_ = 3; }
        }
        if (!active && !ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
            if (figurePlacing_) ImGui::SetTooltip("Click where the note goes\n(%s, %s)", x.c_str(), y.c_str());
            else if (near >= 0) ImGui::SetTooltip("Drag it to move it");
            else list->AddText({a.x + 8 * scale_, a.y + size.y - ImGui::GetTextLineHeight() - 4 * scale_}, color(theme_.dimText), ("(" + x + ", " + y + ")").c_str());
        }
    }
    if (active && grabbedNote_ >= 0 && grabbedNote_ < (int)o.notes.size()) {
        figure::Note& n = o.notes[grabbedNote_];
        if (const figure::Panel* p = panelOf(n.panel); p && ImGui::IsMouseDragging(ImGuiMouseButton_Left, 3)) {
            const glm::dvec2 v = p->toValue(glm::clamp(toPage(mouse), p->low, p->high));
            const std::string x = rounded(v.x, p->logX ? v.x : p->to.x - p->from.x), y = rounded(v.y, p->logY ? v.y : p->to.y - p->from.y);
            (grabbedTip_ ? n.toX : n.x) = x; (grabbedTip_ ? n.toY : n.y) = y;
            saveRequest_ = true;
        }
    } else if (!active) grabbedNote_ = -1;
}

// Which plot it is, and what is done with it
void UI::figureFiles(float width) {
    Options& o = graph.figure;
    ImGui::Dummy({1, 2 * scale_});
    const auto button = [&](const char* name, const char* help, bool strong = false) {
        if (strong) { ImGui::PushStyleColor(ImGuiCol_Button, vec(theme_.palette[settings.accent], 0.45f)); ImGui::PushStyleColor(ImGuiCol_ButtonHovered, vec(theme_.palette[settings.accent], 0.6f)); }
        const bool pressed = ImGui::Button(name);
        if (strong) ImGui::PopStyleColor(2);
        tooltip(help);
        return pressed;
    };
    const float gap = 6 * scale_;
    ImGui::SetNextItemWidth(std::min(190 * scale_, width * 0.4f));
    if (ImGui::BeginCombo("##kind", KINDS[std::clamp(o.output, 0, 4)].name)) {
        for (int i = 0; i < 5; i++) { if (ImGui::Selectable(KINDS[i].name, o.output == i)) { if (o.output != i && !o.file.empty()) o.file = fs::u8path(o.file).replace_extension(KINDS[i].ending).u8string(); o.output = i; saveRequest_ = true; } tooltip(KINDS[i].help); }
        ImGui::EndCombo();
    }
    tooltip(KINDS[std::clamp(o.output, 0, 4)].help);
    ImGui::SameLine(0, gap);
    if (button("Save as...", "Choose the file of the figure. If it is near the file of the graph, both can move together", o.file.empty())) exportFigure(true);
    if (!o.file.empty()) {
        ImGui::SameLine(0, gap);
        if (button("Save again", "The same file again (Ctrl + E). It works also with this window closed", true)) exportFigure(false);
    }
    ImGui::SameLine(0, gap);
    if (button("Copy LaTeX", "What you paste in your document, with a caption and a label")) { ImGui::SetClipboardText(figureLatex().c_str()); figureNote_ = "Copied. Paste it in your document"; figureFailed_ = false; figureSaved_ = ImGui::GetTime(); }
    if (!o.file.empty()) {
        ImGui::AlignTextToFramePadding();
        if (toggle("##follow", o.follow)) saveRequest_ = true;
        ImGui::SameLine(0, gap);
        ImGui::TextUnformatted("Save it each time that the graph is saved");
        tooltip("Then Ctrl + S also writes the figure, and the document has the last one when LaTeX runs again");
    }
    const bool recent = ImGui::GetTime() - figureSaved_ < 8;
    if (recent && !figureNote_.empty()) {
        ImGui::PushStyleColor(ImGuiCol_Text, vec(figureFailed_ ? theme_.error : theme_.palette[2]));
        ImGui::TextWrapped("%s", figureNote_.c_str());
        ImGui::PopStyleColor();
    } else if (!o.file.empty()) ImGui::TextDisabled("%s", o.file.c_str());
    else if (const auto made = figures_.now()) ImGui::TextDisabled("%.4g x %.4g cm, the real size on the paper", made->drawing.page.width * 2.54 / 72, made->drawing.page.height * 2.54 / 72);
}

// ------------------------------------------------------------------ The options

void UI::figureOptions(float width) {
    Options& o = graph.figure;
    const auto made = figures_.now();
    const float pad = 8 * scale_, names = 104 * scale_, wide = width - names - 2 * pad - ImGui::GetStyle().ScrollbarSize;
    // A row: its name, that explains itself with the mouse over it, and what is after it
    const auto row = [&](const char* name) { ImGui::SetCursorPosX(pad); ImGui::AlignTextToFramePadding(); rowName("Figure", name); ImGui::SameLine(pad + names); };
    const auto edited = [&](bool yes) { if (yes) saveRequest_ = true; return yes; };
    const auto choose = [&](const char* name, int& value, const std::vector<const char*>& all) {
        row(name);
        ImGui::SetNextItemWidth(wide);
        ImGui::PushID(name);
        if (ImGui::BeginCombo("##choose", all[std::clamp(value, 0, (int)all.size() - 1)])) {
            for (int i = 0; i < (int)all.size(); i++) if (edited(ImGui::Selectable(all[i], value == i))) value = i;
            ImGui::EndCombo();
        }
        ImGui::PopID();
    };
    const auto number = [&](const char* name, double& value, double step, double low, double high, const char* format) {
        row(name);
        ImGui::SetNextItemWidth(std::min(wide, 130 * scale_));
        ImGui::PushID(name);
        double v = value;
        if (edited(ImGui::InputDouble("##number", &v, step, 0, format)) && std::isfinite(v)) value = std::clamp(v, low, high);
        ImGui::PopID();
    };
    const auto button = [&](const char* id, bool& value) { ImGui::SetCursorPosY(ImGui::GetCursorPosY() + (ImGui::GetFrameHeight() - 20 * scale_) / 2); return toggle(id, value); };       // in the middle of its row
    const auto yes = [&](const char* name, bool& value) { row(name); ImGui::PushID(name); edited(button("##yes", value)); ImGui::PopID(); };
    const auto write = [&](const char* name, std::string& text, const char* hint, const char* help, const char* id = nullptr) { row(name); if (textBox(0, id ? id : name, text, hint, wide, help)) saveRequest_ = true; };

    const std::vector<FigureSource> sources = figureSources();
    if (sources.size() > 1) {
        row("Plot");
        ImGui::SetNextItemWidth(wide);
        const auto now = std::find_if(sources.begin(), sources.end(), [&](const FigureSource& s) { return s.id == o.source; });
        if (ImGui::BeginCombo("##source", (now == sources.end() ? sources.front() : *now).name.c_str())) {
            for (const FigureSource& s : sources) if (edited(ImGui::Selectable(s.name.c_str(), s.id == o.source))) o.source = s.id;
            ImGui::EndCombo();
        }
    }
    if (!ImGui::BeginTabBar("##tabs")) return;
    const auto tab = [&](int index, const char* name) {
        const bool open = ImGui::BeginTabItem(name, nullptr, figureGoTo_ == index ? ImGuiTabItemFlags_SetSelected : 0);
        if (open) { if (figureGoTo_ == index) figureGoTo_ = -1; if (figureGoTo_ < 0) figureTab_ = index; ImGui::BeginChild("##page"); ImGui::Dummy({1, 2 * scale_}); }
        return open;
    };
    const auto close = [] { ImGui::Dummy({1, 6}); ImGui::EndChild(); ImGui::EndTabItem(); };
    const bool space = made && made->data.space;

    if (tab(0, "Figure")) {
        section("Size", "Of the paper, so nothing changes its size in the document and all the figures have equal letters", width);
        static const struct { const char* name; double width, height; } sizes[] = {{"Column of an article (8.6 cm)", 8.6, 6}, {"Column of IEEE (8.9 cm)", 8.89, 6}, {"Whole width of IEEE (18.1 cm)", 18.1, 7}, {"Page of a report (16 cm)", 16, 9}, {"Half of a report (7.8 cm)", 7.8, 5.6}, {"Square (8 cm)", 8, 8}, {"Slide (12.8 cm)", 12.8, 7.6}};
        const char* known = "Other";
        for (const auto& s : sizes) if (std::fabs(s.width - o.width) + std::fabs(s.height - o.height) < 1e-6) known = s.name;
        row("For");
        ImGui::SetNextItemWidth(wide);
        if (ImGui::BeginCombo("##size", known)) { for (const auto& s : sizes) if (edited(ImGui::Selectable(s.name))) { o.width = s.width; o.height = s.height; } ImGui::EndCombo(); }
        number("Width", o.width, 0.5, 2, 60, "%.4g cm"); number("Height", o.height, 0.5, 1.5, 60, "%.4g cm");
        if (made && made->drawing.panels.size() > 1) yes("Grows", o.grow);
        number("Letters", o.letters, 0.5, 4, 40, "%.4g pt"); number("Lines", o.thick, 0.1, 0.1, 10, "%.3g pt");
        section("Look", "", width);
        write("Title", o.title, "Without a title", "Text over the graph. A formula goes between $, as in LaTeX: Response of $v_C(t)$. In a document the caption usually has it");
        if (!space) {
            choose("Frame", o.frame, {"Box", "Left and below", "Through the origin", "Nothing"});
            choose("Grid", o.grid, {"None", "At the numbers", "Also at the small marks"});
            choose("Ticks", o.marks, {"Inside", "Outside", "None"});
            choose("Scale", o.scale, {"As on the screen", "Equal for x and y", "Free"});
        } else {
            yes("Box", o.box); yes("Numbers", o.numbers);
            bool grid = o.grid != 0;
            row("Grid"); if (edited(button("##grid3", grid))) o.grid = grid;
        }
        choose("Colors", o.colors, {"For paper", "The ones of the screen", "Only black"});
        yes("Background", o.background);
        if (!space) {
            section("Legend", "The names of the lines. Write them in the page Lines", width);
            choose("Place", o.legend, {"Automatic", "Above, right", "Above, left", "Below, right", "Below, left", "Over the graph", "Under the graph", "At the right", "None"});
            if (o.legend != Options::None) {
                double columns = o.columns;
                number("Columns", columns, 1, 1, 8, "%.0f"); o.columns = (int)columns;
                yes("Border", o.legendFrame);
            }
        }
        if (made && made->data.bar.used()) {
            section("Colors of the values", "The scale at the right", width);
            yes("Scale of colors", o.showBar);
            if (o.showBar) write("Its name", o.bar.label, made->data.bar.title.c_str(), "Text next to the scale of the colors. Formulas between $", "barlabel");
        }
        if (made && made->data.image) { double dots = o.dots; number("Dots per inch", dots, 50, 50, 1200, "%.0f"); o.dots = (int)std::lround(dots); }
        else if (o.output == Options::Png) { double dots = o.dots; number("Dots per inch", dots, 50, 50, 1200, "%.0f"); o.dots = (int)std::lround(dots); }
        // For all the figures of a document. It stays while the program is open
        static std::optional<Options> look;
        ImGui::Dummy({1, 8 * scale_});
        ImGui::SetCursorPosX(pad);
        if (ImGui::Button("Copy the look")) look = o;
        tooltip("What is in this page, to use it in the figure of another graph. All the figures of a document look equal");
        ImGui::SameLine(0, 6 * scale_);
        ImGui::BeginDisabled(!look);
        if (ImGui::Button("Paste the look") && look) {
            const std::string ending = KINDS[std::clamp(look->output, 0, 4)].ending;
            if (o.output != look->output && !o.file.empty()) o.file = fs::u8path(o.file).replace_extension(ending).u8string();
            o.takeLook(*look);
            saveRequest_ = true;
        }
        ImGui::EndDisabled();
        tooltip("The names, the limits, the lines and the notes of this graph do not change");
        close();
    }
    if (tab(1, "Axes")) {
        int panels = 1;
        if (made) for (const auto& p : made->drawing.panels) panels = std::max(panels, p.index + 1);
        const auto axis = [&](const char* title, figure::Axis& a, const std::string& id, const std::string& usual) {
            section(title, "", width);
            ImGui::PushID(id.c_str());
            write("Name", a.label, usual.empty() ? "Without a name" : usual.c_str(), "Text of the axis, with its unit. Formulas between $: Voltage $v_L$ (V)", (id + "label").c_str());
            if (space) { ImGui::PopID(); return; }
            row("Limits");
            const float half = (wide - 26 * scale_) / 2;
            if (textBox(0, (id + "low").c_str(), a.low, "from", half, "First value. It can be a formula such as -2pi, or the name of a slider. Empty: the program decides")) saveRequest_ = true;
            ImGui::SameLine(0, 5 * scale_); ImGui::TextDisabled("to"); ImGui::SameLine(0, 5 * scale_);
            if (textBox(0, (id + "high").c_str(), a.high, "to", half, "Last value")) saveRequest_ = true;
            yes("Logarithmic", a.log);
            choose("Format", a.format, {figure::FORMATS[0], figure::FORMATS[1], figure::FORMATS[2], figure::FORMATS[3], figure::FORMATS[4]});
            write("Each", a.step, "automatic", "Distance between two numbers, such as 0.5 or pi/2", (id + "step").c_str());
            write("Only at", a.ticks, "automatic", "The places of the numbers, separated by commas: 0, D T, T. Write none to remove them", (id + "ticks").c_str());
            write("Written as", a.names, "the numbers", "What is written at these places, separated by commas: $0$, $DT$, $T$", (id + "names").c_str());
            write("Multiplied by", a.factor, "1", "The numbers are the values multiplied by it. With 1000, seconds are written as milliseconds", (id + "factor").c_str());
            double minor = a.minor, turn = a.degrees;
            number("Small marks", minor, 1, -1, 20, a.minor < 0 ? "auto" : "%.0f"); a.minor = (int)minor;
            if (id == "x") { number("Turned", turn, 15, -90, 90, "%.0f\xC2\xB0"); a.degrees = (int)turn; }
            ImGui::PopID();
        };
        axis(space ? "First axis" : "Horizontal axis", o.x, "x", made ? made->data.x : "");
        if (space) { axis("Second axis", o.y[0], "y0", ""); axis("Vertical axis", o.y[1], "y1", ""); }
        else for (int k = 0; k < panels; k++) {
            const std::string title = panels > 1 ? "Vertical axis of graph " + std::to_string(k + 1) : "Vertical axis";
            axis(title.c_str(), o.y[k], "y" + std::to_string(k), made ? made->data.y[k] : "");
            if (panels > 1) { ImGui::PushID(k); number("Part of the height", o.share[k], 0.25, 0.1, 10, "%.3g"); ImGui::PopID(); }
        }
        close();
    }
    if (tab(2, "Lines")) {
        ImGui::PushTextWrapPos(width - pad);
        std::vector<const figure::Series*> all;
        if (made) for (const figure::Series& s : made->data.series) if (std::none_of(all.begin(), all.end(), [&](const figure::Series* q) { return q->key == s.key; })) all.push_back(&s);
        if (all.empty()) { ImGui::SetCursorPosX(pad); ImGui::TextDisabled(space ? "In 3D the drawing is an image, and it has the colors of the list" : "There are no lines"); }
        for (const figure::Series* s : all) {
            ImGui::PushID(s->key.c_str());
            Expression* of = nullptr;
            for (Expression& e : graph.expressions) if (std::to_string(e.id) == s->key) of = &e;
            std::string label = of ? of->text : s->key;
            if (label.size() > 40) label = label.substr(0, 38) + "...";
            const bool open = figureLine_ == s->key;
            ImGui::SetCursorPosX(pad);
            const ImVec2 p = ImGui::GetCursorScreenPos();
            const float tall = ImGui::GetTextLineHeight() + 8 * scale_;
            if (ImGui::Selectable("##line", open, 0, {width - 2 * pad - ImGui::GetStyle().ScrollbarSize, tall})) figureLine_ = open ? "" : s->key;
            tooltip(open ? "Click to close it" : "Click to change how it is drawn");
            ImGui::GetWindowDrawList()->AddLine({p.x + 4 * scale_, p.y + tall / 2}, {p.x + 24 * scale_, p.y + tall / 2}, color(s->color), 2.5f * scale_);
            ImGui::GetWindowDrawList()->AddText({p.x + 32 * scale_, p.y + 4 * scale_}, color(theme_.text), label.c_str());
            if (open) {
                std::map<std::string, std::string>& look = of ? of->start : o.series[s->key];
                const auto text = [&](const char* key) { const auto it = look.find(key); return it == look.end() ? std::string() : it->second; };
                const auto set = [&](const char* key, const std::string& value) { if (value.empty()) look.erase(key); else look[key] = value; saveRequest_ = true; };
                const auto list = [&](const char* name, const char* key, const char* const* names, int count, int normal) {
                    int value = text(key).empty() ? normal : std::atoi(text(key).c_str());
                    const int before = value;
                    std::vector<const char*> words(names, names + count);
                    choose(name, value, words);
                    if (value != before) set(key, value == normal ? "" : std::to_string(value));
                };
                const auto value = [&](const char* name, const char* key, double now, double step, double low, double high, const char* format) {
                    double v = now;
                    number(name, v, step, low, high, format);
                    if (v != now) { char t[40]; std::snprintf(t, sizeof t, "%.6g", v); set(key, t); }
                };
                std::string name = text("f_name");
                write("Name", name, s->name.empty() ? "Not in the legend" : s->name.c_str(), "For the legend. Formulas between $: Measured $i_L$", (s->key + "name").c_str());
                if (name != text("f_name")) set("f_name", name);
                bool shown = text("f_hide") != "1";
                row("In the legend"); if (button("##legend", shown)) set("f_hide", shown ? "" : "1");
                value("Graph", "f_panel", s->panel + 1, 1, 1, figure::PANELS, "%.0f");
                list("Drawn as", "f_plot", figure::PLOTS, 6, s->plot && text("f_plot").empty() ? s->plot : 0);
                list("Line", "f_dash", figure::DASHES, 7, 0);
                value("Thickness", "f_width", s->width, 0.2, 0, 20, "%.3g pt");
                list("Marks", "f_mark", figure::MARKS, 9, 0);
                if (s->mark || s->plot == 4 || s->plot == 3) { value("Their size", "f_size", s->size, 0.5, 0.2, 20, "%.3g pt"); value("One of each", "f_each", s->each, 1, 1, 10000, "%.0f"); }
                if (s->data && !s->ends) {
                    std::string spread = text("f_error");
                    write("Error", spread, "none", "What goes over and under each point: 0.1, 5% of its value, or a formula with x and y", (s->key + "error").c_str());
                    if (spread != text("f_error")) set("f_error", spread);
                }
                row("Color");
                float c[3] = {s->color.r, s->color.g, s->color.b};
                if (ImGui::ColorEdit3("##color", c, ImGuiColorEditFlags_NoInputs)) { char t[8]; std::snprintf(t, sizeof t, "%06X", toHex({c[0], c[1], c[2]})); set("f_color", t); }
                if (!text("f_color").empty()) { ImGui::SameLine(); if (ImGui::Button("The usual one")) set("f_color", ""); }
                ImGui::Dummy({1, 6 * scale_});
            }
            ImGui::PopID();
        }
        ImGui::PopTextWrapPos();
        close();
    }
    if (tab(3, "Notes")) {
        ImGui::SetCursorPosX(pad);
        if (figurePlacing_) ImGui::PushStyleColor(ImGuiCol_Button, vec(theme_.palette[settings.accent], 0.45f));
        const bool was = figurePlacing_;
        if (ImGui::Button("+ Add a note")) figurePlacing_ = !figurePlacing_;
        if (was) ImGui::PopStyleColor();
        tooltip("Then click on the figure where it goes. Drag it later to move it");
        if (space) { ImGui::SetCursorPosX(pad); ImGui::TextDisabled("Only for the graphs in 2D"); }
        if (figurePlacing_) { ImGui::SameLine(); ImGui::TextDisabled("Click on the figure"); }
        int remove = -1;
        for (int i = 0; i < (int)o.notes.size(); i++) {
            figure::Note& n = o.notes[i];
            ImGui::PushID(i);
            ImGui::SetCursorPosX(pad);
            const std::string title = n.text.empty() ? "Note " + std::to_string(i + 1) : n.text;
            if (ImGui::Selectable((title + "###note").c_str(), figureNoteAt_ == i, 0, {width - 2 * pad - ImGui::GetStyle().ScrollbarSize, 0})) figureNoteAt_ = figureNoteAt_ == i ? -1 : i;
            if (figureNoteAt_ == i) {
                const std::string id = "note" + std::to_string(i);
                write("Text", n.text, "", "Formulas between $: $\\Delta i_L$", (id + "text").c_str());
                const float half = (wide - 6 * scale_) / 2;
                row("Its place");
                if (textBox(0, (id + "x").c_str(), n.x, "x", half, "Its x. It can be a formula, so it follows a slider")) saveRequest_ = true;
                ImGui::SameLine(0, 6 * scale_);
                if (textBox(0, (id + "y").c_str(), n.y, "y", half, "Its y")) saveRequest_ = true;
                choose("Side", n.side, std::vector<const char*>(figure::SIDES, figure::SIDES + 9));
                row("Arrow to");
                if (textBox(0, (id + "tx").c_str(), n.toX, "no arrow", half, "x of the end of an arrow that starts at the text. Empty: without an arrow")) saveRequest_ = true;
                ImGui::SameLine(0, 6 * scale_);
                if (textBox(0, (id + "ty").c_str(), n.toY, "y", half, "Its y")) saveRequest_ = true;
                ImGui::SetCursorPosX(pad + names);
                if (ImGui::Button("Delete")) remove = i;
                ImGui::Dummy({1, 6 * scale_});
            }
            ImGui::PopID();
        }
        if (remove >= 0) { o.notes.erase(o.notes.begin() + remove); figureNoteAt_ = -1; saveRequest_ = true; }
        close();
    }
    ImGui::EndTabBar();
}
