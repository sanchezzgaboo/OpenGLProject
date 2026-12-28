// The window "How it works": the steps of a line with its own numbers, and the methods of the program with their history.
// The steps are written by another thread, see explain/explain.h. The methods are texts, see explain/methods.h
#include "ui/ui.h"
#include "explain/methods.h"
#include "ui/tools.h"

#include <algorithm>
#include <cstring>

// Opens it with the steps of a line. Without one, it is the last line of the list that has something to explain
void UI::explainLine(int id) {
    howOpen = true;
    const auto line = std::find_if(graph.expressions.begin(), graph.expressions.end(), [&](const Expression& e) { return e.id == id; });
    if (line == graph.expressions.end() || line->blank()) {
        id = 0;
        for (const bool any : {false, true}) if (!id) for (const Expression& e : graph.expressions) if (any ? !e.blank() && e.error.empty() : canExplain(e)) id = e.id;
    }
    if (const std::vector<std::string> used = methodsOf(graph); !used.empty() && (!id || (line != graph.expressions.end() && !canExplain(*line)))) { how_.line = 0; showMethod(used[0]); return; }
    how_.line = id;
    how_.method.clear();
    how_.search[0] = 0;
    how_.version = -1;
    how_.now = nullptr;
    how_.top = true;
}

void UI::showMethod(const std::string& key) {
    howOpen = true;
    how_.method = key;
    how_.search[0] = 0;
    how_.top = true;
}

// The steps again after a change. The old ones stay until the new ones are ready
void UI::askSteps() {
    if (how_.job && how_.job->done()) { how_.now = how_.next; how_.job = nullptr; }
    const auto e = std::find_if(graph.expressions.begin(), graph.expressions.end(), [&](const Expression& x) { return x.id == how_.line; });
    if (e == graph.expressions.end()) { how_.line = 0; how_.now = nullptr; return; }
    const double time = ImGui::GetTime();
    if (how_.version == graph.version() || how_.job || (how_.now && time - how_.asked < 0.3)) return;
    how_.version = graph.version();
    how_.asked = time;
    if (!e->error.empty() || e->blank()) { how_.now = std::make_shared<Worked>(); return; }
    how_.next = std::make_shared<Worked>();
    how_.job = Background::start([asked = graph.asked(*e), out = how_.next] { *out = explained(asked); }, true);
}

// ---- Its pieces

void UI::howFormula(const std::string& latex) {
    How::Formula& f = how_.formulas[latex];
    MathView view = mathView();
    view.limits = false;
    const float size = formulaSize() * 0.9f, room = std::max(ImGui::GetContentRegionAvail().x, 60 * scale_);
    if (f.size != size || f.room != room) {
        if (f.size == 0) f.field.set(latex);
        view.layout(f.field, size);
        if (const float w = f.field.root().width; w > room) view.layout(f.field, size * std::max(room / w, 0.68f));      // smaller, while it can be read
        f.size = size; f.room = room;
    }
    const MathBlock& b = f.field.root();
    const float gap = 4 * scale_, height = b.ascent + b.descent + 2 * gap;
    const ImVec2 p = ImGui::GetCursorScreenPos();
    if (ImGui::InvisibleButton(latex.c_str(), {std::max(b.width, 1.0f), height})) ImGui::SetClipboardText(latex.c_str());
    ImDrawList* list = ImGui::GetWindowDrawList();
    if (ImGui::IsItemHovered()) list->AddRectFilled({p.x - gap, p.y}, {p.x + b.width + gap, p.y + height}, color(theme_.text, 0.06f), 4 * scale_);
    if (ImGui::IsItemVisible()) view.draw(list, f.field, {p.x, p.y + gap + b.ascent}, 0.95f);
    if (ImGui::IsItemHovered(ImGuiHoveredFlags_ForTooltip)) ImGui::SetTooltip("Click to copy it as LaTeX");
}

void UI::howTable(const std::vector<std::vector<std::string>>& rows) {
    if (rows.empty() || !ImGui::BeginTable("table", (int)rows[0].size(), ImGuiTableFlags_SizingFixedFit | ImGuiTableFlags_BordersInnerV | ImGuiTableFlags_BordersOuter | ImGuiTableFlags_RowBg | ImGuiTableFlags_NoHostExtendX | ImGuiTableFlags_NoSavedSettings)) return;
    for (size_t i = 0; i < rows.size(); i++) {
        ImGui::TableNextRow();
        if (!i) ImGui::TableSetBgColor(ImGuiTableBgTarget_RowBg0, color(theme_.palette[settings.accent], 0.22f));
        for (size_t k = 0; k < rows[i].size(); k++) {
            const std::string& cell = rows[i][k];
            ImGui::TableNextColumn();
            ImGui::PushID((int)k);
            if (cell.empty()) ImGui::Dummy({1, 1});
            else if (cell[0] == '"') { ImGui::PushTextWrapPos(-1); ImGui::TextUnformatted(cell.c_str() + 1); ImGui::PopTextWrapPos(); }
            else {
                // In a table nothing is made smaller, because its column takes the width that it needs
                How::Formula& f = how_.cells[cell];
                MathView view = mathView();
                view.limits = false;
                const float size = formulaSize() * 0.78f;
                if (f.size != size) { if (f.size == 0) f.field.set(cell); view.layout(f.field, size); f.size = size; }
                const MathBlock& b = f.field.root();
                const ImVec2 p = ImGui::GetCursorScreenPos();
                const float line = ImGui::GetTextLineHeight(), up = std::max(b.ascent, 0.8f * line);
                ImGui::Dummy({b.width, up + std::max(b.descent, 0.3f * line)});
                if (ImGui::IsItemVisible()) view.draw(ImGui::GetWindowDrawList(), f.field, {p.x, p.y + up}, 0.95f);
            }
            ImGui::PopID();
        }
    }
    ImGui::EndTable();
}

// A step: its number, its words, and below them its formulas and its table
void UI::howStep(int number, const std::string& text, const std::vector<std::string>& formulas, const std::vector<std::vector<std::string>>& table) {
    ImGui::PushID(number);
    const float left = ImGui::GetCursorPosX(), indent = 26 * scale_;
    if (!text.empty()) {
        ImGui::PushStyleColor(ImGuiCol_Text, vec(theme_.palette[settings.accent]));
        ImGui::Text("%d", number);
        ImGui::PopStyleColor();
        ImGui::SameLine(left + indent);
        ImGui::TextUnformatted(text.c_str());
    }
    ImGui::Indent(indent + 10 * scale_);
    for (const std::string& f : formulas) howFormula(f);
    if (!table.empty()) { ImGui::Dummy({1, 2 * scale_}); howTable(table); }
    ImGui::Unindent(indent + 10 * scale_);
    ImGui::Dummy({1, 5 * scale_});
    ImGui::PopID();
}

void UI::howTitle(const std::string& text, float size) {
    ImGui::PushFont(nullptr, ImGui::GetStyle().FontSizeBase * size);
    ImGui::PushStyleColor(ImGuiCol_Text, vec(theme_.title));
    ImGui::TextUnformatted(text.c_str());
    ImGui::PopStyleColor();
    ImGui::PopFont();
}

// A method in general: what it is, its steps, what it cannot do, who invented it and where that is written
void UI::howMethod(const Method& m) {
    ImGui::PushID(m.key.c_str());
    const auto head = [&](const char* text) { ImGui::Dummy({1, 4 * scale_}); ImGui::SeparatorText(text); };
    ImGui::TextUnformatted(m.idea.c_str());
    head("Step by step");
    for (size_t i = 0; i < m.steps.size(); i++) howStep((int)i + 1, m.steps[i].text, m.steps[i].formulas, {});
    head("What it cannot do");
    ImGui::TextUnformatted(m.limit.c_str());
    head("Where it comes from");
    ImGui::TextUnformatted(m.history.c_str());
    ImGui::Dummy({1, 4 * scale_});
    for (const Method::Source& s : m.sources) {
        ImGui::TextDisabled("%s", s.text.c_str());
        ImGui::PushID(&s);
        std::string shown = s.link.substr(8);          // without https://, and in one line
        const float room = ImGui::GetWindowWidth() - ImGui::GetCursorPosX() - 40 * scale_;
        while (shown.size() > 12 && ImGui::CalcTextSize(shown.c_str()).x > room) shown = shown.substr(0, shown.size() - 6) + "...";
        ImGui::TextLinkOpenURL(shown.c_str(), s.link.c_str());
        ImGui::PopID();
    }
    head("In this program");
    ImGui::TextUnformatted(m.use.c_str());
    ImGui::TextDisabled("%s", m.code.c_str());
    ImGui::PopID();
}

void UI::howLine() {
    const auto e = std::find_if(graph.expressions.begin(), graph.expressions.end(), [&](const Expression& x) { return x.id == how_.line; });
    if (e == graph.expressions.end()) { ImGui::TextDisabled("This line is not in the list now."); return; }
    howFormula(e->text);
    ImGui::Dummy({1, 6 * scale_});
    if (!e->error.empty()) { ImGui::TextDisabled("%s", e->error.c_str()); return; }
    if (!how_.now) { ImGui::TextDisabled("Writing the steps..."); return; }
    const Worked& w = *how_.now;
    if (w.parts.empty() && how_.job) { ImGui::TextDisabled("Writing the steps..."); return; }
    for (size_t i = 0; i < w.parts.size(); i++) {
        const Worked::Part& p = w.parts[i];
        ImGui::PushID((int)i);
        if (i) ImGui::Dummy({1, 14 * scale_});
        howTitle(p.title, 1.2f);
        ImGui::Dummy({1, 2 * scale_});
        for (size_t k = 0, number = 0; k < p.steps.size(); k++) { ImGui::PushID((int)k); howStep((int)(number += !p.steps[k].text.empty()), p.steps[k].text, p.steps[k].formulas, p.steps[k].table); ImGui::PopID(); }
        if (!p.note.empty()) { ImGui::TextDisabled("%s", p.note.c_str()); ImGui::Dummy({1, 4 * scale_}); }
        if (const Method* m = methodNamed(p.method)) {
            const bool open = ImGui::TreeNodeEx("method", ImGuiTreeNodeFlags_Framed | ImGuiTreeNodeFlags_SpanAvailWidth, "%s: the method, and its history", m->name.c_str());
            if (open) { ImGui::Dummy({1, 4 * scale_}); howMethod(*m); ImGui::TreePop(); }
        }
        ImGui::PopID();
    }
    if (!w.parts.empty()) return;
    // Nothing to do by hand with it, so the method in general
    const Method* m = methodNamed(!w.method.empty() ? w.method : methodOf(*e));
    if (!m) { ImGui::TextDisabled("This line is only drawn, or it is only a number, so it has no steps. The methods of the program are at the left."); return; }
    ImGui::TextDisabled("With these numbers there are too many steps to write them. This is how the program does it.");
    ImGui::Dummy({1, 8 * scale_});
    howTitle(m->name, 1.2f);
    howMethod(*m);
}

void UI::howWindow() {
    if (how_.line) askSteps();
    const ImVec2 screen = ImGui::GetIO().DisplaySize;
    // Beside the list, so the line and its steps are seen together
    const float wide = std::clamp((float)area_.width - 24 * scale_, std::min(560 * scale_, screen.x - 20), 900 * scale_);
    ImGui::SetNextWindowSize({wide, std::min(720 * scale_, screen.y - 60 * scale_)}, ImGuiCond_FirstUseEver);
    ImGui::SetNextWindowPos({std::min(area_.x + 12 * scale_, screen.x - wide - 10), 42 * scale_}, ImGuiCond_FirstUseEver);
    ImGui::SetNextWindowSizeConstraints({420 * scale_, 240 * scale_}, screen);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 1);
    const bool visible = ImGui::Begin("How it works", &howOpen, ImGuiWindowFlags_NoCollapse);
    ImGui::PopStyleVar();
    if (!visible) { ImGui::End(); return; }
    if (ImGui::IsWindowFocused(ImGuiFocusedFlags_RootAndChildWindows) && ImGui::IsKeyPressed(ImGuiKey_Escape)) howOpen = false;

    // At the left, the line, the methods of this simulation, and all of them
    const auto lower = [](std::string s) { for (char& c : s) c = (char)std::tolower((unsigned char)c); return s; };
    const float side = std::min(264 * scale_, ImGui::GetContentRegionAvail().x * 0.36f);
    ImGui::BeginChild("methods", {side, 0});
    ImGui::SetNextItemWidth(-1);
    ImGui::InputTextWithHint("##search", "Search", how_.search, sizeof how_.search);
    if (!ImGui::IsItemActive()) tooltip("A method, a person or a word, such as newton, 1901 or matrix");
    ImGui::PushStyleVar(ImGuiStyleVar_ButtonTextAlign, {0, 0.5f});
    const auto choice = [&](const std::string& name, const std::string& id, bool here) {
        const ImVec2 p = ImGui::GetCursorScreenPos();
        ImGui::PushStyleColor(ImGuiCol_Button, here ? vec(theme_.fieldHovered) : ImVec4(0, 0, 0, 0));
        const bool pressed = ImGui::Button((name + "##" + id).c_str(), {-1, 0});
        ImGui::PopStyleColor();
        if (here) ImGui::GetWindowDrawList()->AddRectFilled(p, {p.x + 3 * scale_, p.y + ImGui::GetFrameHeight()}, color(theme_.palette[settings.accent]));
        return pressed;
    };
    const std::string wanted = lower(how_.search);
    if (wanted.empty()) {
        if (how_.line) {
            ImGui::SeparatorText("Your line");
            if (choice("Its steps", "line", how_.method.empty())) { how_.method.clear(); how_.top = true; }
        }
        if (const std::vector<std::string> used = methodsOf(graph); !used.empty()) {
            ImGui::SeparatorText("In this simulation");
            for (const std::string& key : used) if (const Method* m = methodNamed(key); m && choice(m->name, "used" + key, how_.method == key)) showMethod(key);
        }
        ImGui::SeparatorText("All the methods");
    }
    std::string group;
    bool open = false, any = false;
    for (const Method& m : methods()) {
        if (!wanted.empty()) {
            std::string text = m.name + ' ' + m.group + ' ' + m.use + ' ' + m.idea + ' ' + m.history;
            for (const Method::Step& s : m.steps) text += ' ' + s.text;
            if (lower(text).find(wanted) == std::string::npos) continue;
            any = true;
            if (choice(m.name, m.key, how_.method == m.key)) { how_.method = m.key; how_.top = true; }
            continue;
        }
        if (m.group != group) {
            group = m.group;
            const Method* chosen = methodNamed(how_.method);
            if (how_.top && chosen && chosen->group == group) ImGui::SetNextItemOpen(true);
            open = ImGui::CollapsingHeader(group.c_str());
        }
        if (open && choice(m.name, m.key, how_.method == m.key)) { how_.method = m.key; how_.top = true; }
    }
    if (!wanted.empty() && !any) ImGui::TextDisabled("No method has this word.");
    ImGui::PopStyleVar();
    ImGui::EndChild();

    ImGui::SameLine(0, 14 * scale_);
    const Method* m = methodNamed(how_.method);
    const bool steps = !m && how_.line;
    ImGui::BeginChild("right", {0, 0});
    if (steps && how_.now && !how_.now->parts.empty()) {
        if (ImGui::Button("Copy all as LaTeX")) ImGui::SetClipboardText(latexOf(*how_.now).c_str());
        tooltip("Every step, formula and table, to paste them in a document. It needs the package amsmath");
        if (how_.job && how_.job->seconds() > 0.4) { ImGui::SameLine(0, 12 * scale_); ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("Writing the steps again..."); }
    }
    ImGui::BeginChild("text", {0, 0}, 0, ImGuiWindowFlags_HorizontalScrollbar);
    if (how_.top) { ImGui::SetScrollY(0); ImGui::SetScrollX(0); how_.top = false; }
    ImGui::PushTextWrapPos(ImGui::GetWindowWidth() - ImGui::GetStyle().ScrollbarSize - 8 * scale_);
    if (m) { howTitle(m->name, 1.3f); howMethod(*m); }
    else if (steps) howLine();
    else {
        howTitle("How it works", 1.3f);
        ImGui::TextUnformatted("Choose a method at the left: what it is, its steps, what it cannot do, who invented it, and where that is written.");
        ImGui::Dummy({1, 6 * scale_});
        ImGui::TextUnformatted("To see the steps of an answer with your own numbers, press Steps under a line of the list, or choose How it is calculated in the menu of its icon. The line that you are writing also opens with Ctrl + H.");
    }
    ImGui::PopTextWrapPos();
    ImGui::EndChild();
    ImGui::EndChild();
    ImGui::End();
}
