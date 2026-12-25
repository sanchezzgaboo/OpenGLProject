#include "ui.h"
#include "ui_tools.h"

#include "imgui.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numeric>

// Speed of the program, what it uses, and a test that moves a slider to compare two versions of a graph

static std::string written(const char* format, double v) {
    char text[64];
    if (!std::isfinite(v)) return "not available";
    std::snprintf(text, sizeof text, format, v);
    return text;
}

void UI::frameDone(double milliseconds, double graphics, bool busy) {
    const double now = ImGui::GetTime();
    if (!settings.performance) { frames_.clear(); return; }
    frames_.push_back({now, milliseconds, graphics});
    while (frames_.size() > 2 && now - frames_.front().time > 2) frames_.pop_front();
    if (!test_.running) return;
    if (test_.skip > 0) { test_.skip--; test_.start = test_.asked = test_.last = now; return; }     // the first ones include the start of the test
    test_.frames.push_back((now - test_.last) * 1000);
    test_.last = now;
    if (!busy && test_.moved) {                       // the picture of the last value is complete
        test_.curves.push_back((now - test_.asked) * 1000);
        test_.moved = false;
    }
}

void UI::startTest() {
    test_ = {};
    test_.running = true;
    test_.skip = 5;
    test_.start = test_.asked = test_.last = ImGui::GetTime();
    for (Expression& e : graph.expressions) if (e.kind == Kind::Slider && !e.playing) { test_.slider = e.id; test_.text = e.text; break; }
}

void UI::advanceTest() {
    if (!test_.running) return;
    if (!settings.performance) { test_.running = false; }
    const auto it = std::find_if(graph.expressions.begin(), graph.expressions.end(), [&](const Expression& e) { return e.id == test_.slider && e.kind == Kind::Slider; });
    const bool slider = it != graph.expressions.end();
    if (test_.running && ImGui::GetTime() - test_.start < TEST_SECONDS) {
        if (slider && !test_.moved && test_.skip == 0) {
            // Values that did not appear before, so nothing is already calculated
            const double t = 0.5 + 0.45 * std::sin(0.37 * ++test_.step);
            graph.setSlider(*it, it->sliderMin + (it->sliderMax - it->sliderMin) * t);
            changed_ = test_.moved = true;
            test_.asked = ImGui::GetTime();
        }
        return;
    }
    if (slider) { it->text = test_.text; changed_ = true; }
    test_.running = false;
    if (test_.frames.size() < 3) return;
    TestResult r;
    std::vector<double> f = test_.frames;
    r.rate = 1000 * f.size() / std::accumulate(f.begin(), f.end(), 0.0);
    std::sort(f.begin(), f.end());
    r.slowest = f[(size_t)(0.99 * (f.size() - 1))];
    if (!test_.curves.empty()) { std::sort(test_.curves.begin(), test_.curves.end()); r.curve = test_.curves[test_.curves.size() / 2]; }
    r.name = name_() + (settings.math.formulas ? "" : ", without formulas");
    results_.push_back(r);
    if (results_.size() > 5) results_.erase(results_.begin());
}

std::string UI::name_() const {
    std::string t = title();
    if (!t.empty() && t.back() == '*') t.pop_back();
    while (!t.empty() && t.back() == ' ') t.pop_back();
    return t;
}

void UI::performanceWindow() {
    if (!settings.performance) { monitor_.stop(); return; }
    monitor_.start();
    const Usage u = monitor_.now();
    const float width = 300 * scale_;
    ImGui::SetNextWindowPos({area_.x + 12 * scale_, bottomEdge() - 12 * scale_}, ImGuiCond_Appearing, {0, 1});
    ImGui::SetNextWindowSizeConstraints({width, 0}, {width, 1e4f});
    bool open = true;
    if (ImGui::Begin("Performance", &open, ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoFocusOnAppearing)) {
        const auto row = [&](const char* name, const std::string& value, const std::string& all, const char* help) {
            ImGui::TableNextRow();
            ImGui::TableNextColumn(); ImGui::TextUnformatted(name);
            if (ImGui::IsItemHovered()) ImGui::SetTooltip("%s", help);
            ImGui::TableNextColumn(); ImGui::TextUnformatted(value.c_str());
            ImGui::TableNextColumn(); ImGui::TextDisabled("%s", all.c_str());
        };
        double worst = 0, sum = 0, gpu = 0;
        for (const Frame& f : frames_) { worst = std::max(worst, f.milliseconds); sum += f.milliseconds; gpu += f.graphics; }
        const double count = (double)std::max<size_t>(frames_.size(), 1), time = frames_.size() > 1 ? frames_.back().time - frames_.front().time : 0;
        const double rate = time > 0 ? (frames_.size() - 1) / time : std::nan("");
        if (ImGui::BeginTable("##values", 3, ImGuiTableFlags_SizingFixedFit)) {
            ImGui::TableSetupColumn("a", ImGuiTableColumnFlags_WidthFixed, 92 * scale_);
            ImGui::TableSetupColumn("b", ImGuiTableColumnFlags_WidthFixed, 78 * scale_);
            ImGui::TableSetupColumn("c", ImGuiTableColumnFlags_WidthStretch);
            row("FPS", written("%.0f", rate), rate < 10 ? "nothing moves" : "", "Images each second. When nothing moves the program waits, to save energy.");
            row("Frame", written("%.1f ms", sum / count), "slowest " + written("%.1f ms", worst), "Work of the processor for one image, in the last 2 seconds");
            row("GPU time", written("%.1f ms", gpu / count), "", "Work of the graphics card for one image");
            row("CPU", written("%.0f %%", u.processor), "all " + written("%.0f %%", u.processorAll), "Of all the cores: this program, and the whole computer");
            row("RAM", written("%.0f MB", u.memory), written("%.1f", u.memoryAll / 1024) + " of " + written("%.1f GB", u.memorySize / 1024), "This program, and the whole computer");
            row("GPU", written("%.0f %%", u.graphics), "all " + written("%.0f %%", u.graphicsAll), "Use of the 3D engine of the graphics card: this program, and the whole computer");
            row("GPU memory", written("%.0f MB", u.graphicsMemory), "", "Of this program");
            row("Temperature", std::isfinite(u.temperature) ? written("%.0f C", u.temperature) : "not available", "", u.sensor.empty() ? "Windows gives it only to programs of the administrator on this computer" : u.sensor.c_str());
            ImGui::EndTable();
        }
        ImGui::Separator();
        ImGui::BeginDisabled(test_.running);
        if (ImGui::Button(test_.running ? "Testing..." : "Test the speed")) startTest();
        ImGui::EndDisabled();
        tooltip("4 seconds without the limit of the screen, while the first slider moves");
        ImGui::SameLine();
        if (ImGui::Checkbox("Formulas", &settings.math.formulas)) { changed_ = true; saveSettings_ = true; }
        tooltip("Without them, sums and integrals are calculated number by number. Test both to compare.");
        for (size_t i = results_.size(); i-- > 0;) {
            const TestResult& r = results_[i];
            ImGui::TextDisabled("%s", r.name.c_str());
            ImGui::Text("%.0f FPS, slowest 1%% %.1f ms%s", r.rate, r.slowest, std::isfinite(r.curve) ? "," : "");
            if (std::isfinite(r.curve)) ImGui::Text("%.1f ms from the slider to the curve", r.curve);
        }
    }
    // It grows with the results of the tests
    const ImVec2 at = ImGui::GetWindowPos();
    const float over = at.y + ImGui::GetWindowHeight() - (bottomEdge() - 12 * scale_);
    if (over > 0 && !ImGui::IsMouseDragging(ImGuiMouseButton_Left)) ImGui::SetWindowPos({at.x, std::max(at.y - over, (float)area_.y)});
    ImGui::End();
    if (!open) { settings.performance = false; saveSettings_ = true; }
}
