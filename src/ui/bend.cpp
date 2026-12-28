// The part of the interface that is only for solids that bend: their options, their results and their drawing. See bend.h
#include "ui/ui.h"
#include "ui/tools.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

using Complex = std::complex<double>;
static const double PI = 3.14159265358979323846;
static std::string text(const char* format, double v) { char t[60]; std::snprintf(t, sizeof t, format, v); return t; }
static bool written(const std::string& s) { return s.find_first_not_of(' ') != std::string::npos; }

// How many times larger the movement is seen, so it can be seen
static double usualTimes(const BendSolution& s, double farthest, bool large) {
    const double size = s.mesh->radius * s.problem.unit;
    if (!(farthest > 0) || farthest > (large ? 0.01 : 0.03) * size) return 1;
    const double most = 0.07 * size / farthest, power = std::pow(10, std::floor(std::log10(most)));
    double times = power;
    for (const double k : {5.0, 2.0}) if (k * power <= most) { times = k * power; break; }
    // Two pieces that are near do not go one over the other
    int first = -1; bool apart = false;
    for (size_t i = 0; i < s.parts.size(); i++) if (s.problem.parts[i].solid && !s.mesh->empty[i]) { apart = apart || (first >= 0 && s.parts[i].body != first); first = s.parts[i].body; }
    if (!apart) return times;
    BendSolution larger = s;
    for (int k = 0; k < 9 && times > 1; k++) {
        const double now = times * farthest / std::max(s.farthest, 1e-300);
        for (size_t v = 0; v < s.moved.size(); v++) larger.moved[v] = s.moved[v] * now;
        if (followed(larger)) break;
        const double p = std::pow(10, std::floor(std::log10(times) + 1e-9)), digit = std::round(times / p);
        times = digit > 4 ? 2 * p : digit > 1 ? p : p / 2;
    }
    return std::max(times, 1.0);
}

// The moment, the way to vibrate and the size of the movement that are seen. True when something changed
bool UI::bendingNow(double seconds, bool fresh) {
    const auto all = materials_.now();
    MaterialOptions& o = graph.mat;
    if (!all || !all->error.empty() || all->request.options.study != FemProblem::Solid || (!all->bent && !all->bending)) { materialNow_ = all; bentNow_ = nullptr; return fresh; }
    const std::string key = all->request.key();
    bool another = fresh;
    if (const auto m = all->bending; m && !m->frames.empty()) {
        if (key != materialMovie_) { materialMovie_ = key; materialHigh_ = 0; if (!simStill_) simTime_ = 0; }
        if (simPlaying_) {
            simTime_ += std::min(seconds, 0.1) * m->seconds / 8;
            if (simTime_ > m->frames.back()) simTime_ = m->finished ? 0 : m->frames.back();
        }
        simTime_ = std::clamp(simTime_, 0.0, m->seconds);
        const int k = m->nearest(simTime_);
        if (k != materialFrame_ || fresh || !bentNow_) {
            materialFrame_ = k; another = true;
            bentNow_ = m->at(k);
            // The largest movement of all the time, so its size does not change
            if (fresh) {
                bentFar_ = 0;
                int far = 0;
                for (size_t q = 0; q < m->moved.size(); q++) for (size_t i = 0; i < m->moved[q].size(); i += 3) if (const double l = glm::length(m->moved[q][i]); l > bentFar_) { bentFar_ = l; far = (int)q; }
                bentLargest_ = far == k ? bentNow_ : m->at(far);
            }
        }
    } else if (all->bent) { if (fresh || !bentNow_) { bentNow_ = bentLargest_ = all->bent; bentFar_ = bentNow_->farthest; another = true; } }
    else { materialNow_ = nullptr; return true; }
    const BendSolution& s = *bentNow_;
    if (key != bentKey_) { bentKey_ = key; bentTimes_ = 0; }
    if (o.vibrates && !s.modes.empty()) {
        const int k = std::clamp(o.mode, 0, (int)s.modes.size() - 1);
        if (o.moving) antennaPhase_ = simStill_ ? simTime_ * 2 * PI : std::fmod(antennaPhase_ + std::min(seconds, 0.1) * PI * 1.4, 2 * PI);
        const double phase = o.moving ? std::cos(antennaPhase_) : 1, times = 0.05 * s.mesh->radius * s.problem.unit * (o.more > 0 ? o.more : 1) * phase;
        bentShown_ = o.more > 0 ? o.more : 1;
        const std::string look = std::to_string(k) + ' ' + std::to_string(times);
        if (!another && look == bentLook_) return false;
        bentLook_ = look;
        auto now = std::make_shared<MaterialPicture>(*all);
        now->solution = s.seen(times, &s.modes[k].moved);
        materialNow_ = now;
        return true;
    }
    if (!(bentTimes_ > 0) || fresh) {
        const double usual = usualTimes(bentLargest_ ? *bentLargest_ : s, bentFar_, o.large);
        if (!(bentTimes_ > 0) || bentFar_ * bentTimes_ > 0.3 * s.mesh->radius * s.problem.unit || usual > 4 * bentTimes_ || usual == 1) bentTimes_ = usual;       // it does not jump while a slider plays
    }
    bentShown_ = o.more > 0 ? o.more : bentTimes_;
    const std::string look = "s " + std::to_string(bentShown_);
    if (!another && look == bentLook_) return false;
    bentLook_ = look;
    auto now = std::make_shared<MaterialPicture>(*all);
    now->solution = s.seen(bentShown_);
    materialNow_ = now;
    return true;
}

// What is calculated
void UI::bendingRows(float width) {
    MaterialOptions& o = graph.mat;
    const float pad = 10 * scale_, gap = 6 * scale_, small = 2 * scale_;
    const ImVec4 accent = vec(theme_.palette[settings.accent], 0.45f);
    const auto choice = [&](const char* name, bool selected, const char* help) {
        if (selected) { ImGui::PushStyleColor(ImGuiCol_Button, accent); ImGui::PushStyleColor(ImGuiCol_ButtonHovered, accent); }
        ImGui::PushID(row_);
        const bool pressed = ImGui::Button(name);
        ImGui::PopID();
        if (selected) ImGui::PopStyleColor(2);
        tooltip(help);
        if (pressed) changed_ = true;
        return pressed;
    };
    const auto label = [&](const char* t) { if (*t) row_ = t; ImGui::SetCursorPosX(pad); ImGui::AlignTextToFramePadding(); rowName("Materials", t); ImGui::SameLine(pad + 72 * scale_); };
    const auto after = [&](const char* t) { ImGui::SameLine(0, gap); ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("%s", t); };
    const auto word = [&](const char* t) { after(t); ImGui::SameLine(0, gap); };
    const auto rest = [&](float most) { return std::clamp(width - ImGui::GetCursorPosX() - pad, 30 * scale_, most * scale_); };
    label("Look at");
    if (choice("At rest", !o.evolves && !o.vibrates, "How it stays with its forces, after a long time")) o.evolves = o.vibrates = false;
    ImGui::SameLine(0, small);
    if (choice("Vibrations", o.vibrates, "The six slowest ways to vibrate, with their frequencies. A force that comes and goes with one of them makes it shake a lot")) { o.vibrates = true; o.evolves = false; o.moving = true; }
    ImGui::SameLine(0, small);
    if (choice("In time", o.evolves, "Its movement since all the forces appear at once. The forces can be formulas with t, such as 5 sin(100 t)")) { o.evolves = true; o.vibrates = false; }
    label("Bends");
    if (choice("A little", !o.large, "The usual formulas. The result is the double with the double of the force. For pieces that turn less than some 5 degrees")) o.large = false;
    ImGui::SameLine(0, small);
    if (choice("A lot", o.large, "It can turn and bend without a limit, and a pressure follows its side. With a magnetic or an electric field, the field is calculated again with the new shape. It is slower")) o.large = true;
    label("Weight");
    textBox(0, "weight", o.weight, "9.81", 50 * scale_, "How much the Earth pulls down, for each kg. Write 0 to forget the weight");
    after("m/s\xC2\xB2");
    label("Pushed by");
    static const char* const fields[] = {"Forces", "Magnets", "Voltages", "Wind"}, * const why[] = {"Only its weight and the forces and pressures of each piece", "Also the forces of a magnetic field: write the currents of the pieces, or use magnets. The field is calculated with the same pieces",
        "Also the forces of an electric field: write the voltage of the metals", "Also the pressure of the air, or the water, that goes around the pieces. With A lot, the air is calculated again with the new shape"};
    for (int i = 0; i < (o.round ? 3 : 4); i++) { if (i) ImGui::SameLine(0, small); if (i && ImGui::GetCursorPosX() + ImGui::CalcTextSize(fields[i]).x + 16 * scale_ > width - pad) { ImGui::NewLine(); label(""); } if (choice(fields[i], o.pushes == i, why[i])) o.pushes = i; }
    if (o.pushes == MaterialOptions::MagneticField) {
        label("Frequency");
        textBox(0, "frequency", o.frequency, "0", rest(70), "Of all the currents, in Hz. At rest, the forces are the mean ones of each turn. In time, a current of 50 Hz pushes 100 times each second");
        after("Hz");
    }
    if (o.pushes == MaterialOptions::Wind) {
        label("Wind");
        textBox(0, "arrives", o.arrives, "10", 48 * scale_, "Speed far from the pieces. 1 m/s is almost nothing, 10 moves a tree, and 33 is a hurricane");
        word("m/s to");
        textBox(0, "direction", o.direction, "0", 40 * scale_, "Where it goes to, in degrees. 0: to the right. 90: upwards");
        after("\xC2\xB0");
        ImGui::SameLine(0, gap);
        if (choice(o.wet ? "Water" : "Air", false, "What moves. Click to change it. Water is 830 times heavier than air, so it pushes 830 times more")) o.wet = !o.wet;
    }
    if (o.pushes == MaterialOptions::MagneticField || o.pushes == MaterialOptions::ElectricField) {
        label("Outside");
        if (!o.round) { textBox(0, "outsidex", o.outsideX, "0", 60 * scale_, "Field that already existed, along x"); ImGui::SameLine(0, gap); }
        textBox(0, "outsidey", o.outsideY, "0", 60 * scale_, "Field that already existed, along y");
        after(o.pushes == MaterialOptions::ElectricField ? "V/m" : "T");
    }
    label("Heat");
    if (choice("Grows", o.warm, "Each piece grows with its temperature. Its heat is written in each piece, and the currents heat them too")) o.warm = !o.warm;
    if (o.warm) {
        word("from");
        textBox(0, "air", o.air, "20", 42 * scale_, "Temperature of the air. The pieces have no stress at this temperature");
        word("\xC2\xB0""C, cooling");
        textBox(0, "cooling", o.cooling, "10", rest(44), "Watts that each square metre of surface loses for each degree. About 5 to 10 in still air, 25 to 100 with a fan, and more than 500 in water");
    }
    if (!o.evolves) return;
    label("Time");
    const auto m = materialNow_ ? materialNow_->bending : nullptr;
    textBox(0, "span", o.span, m ? text("%.3g", m->seconds).c_str() : "auto", 56 * scale_, "Seconds that are calculated. If it is empty, some turns of its first way to vibrate");
    word("s in");
    textBox(0, "steps", o.steps, "auto", 44 * scale_, "Number of steps. More of them are slower and more precise");
    after("steps");
    label("Stops");
    textBox(0, "damping", o.damping, "2", 36 * scale_, "Damping, in % of the one that would not let it come back. A piece of metal has less than 1, and rubber 5 to 10");
    word("%, floor at y");
    textBox(0, "floor", o.floorAt, "none", rest(46), "Something that falls can bounce on it. It has no friction");
}

// What you see
void UI::bendingLook(float width) {
    MaterialOptions& o = graph.mat;
    const float pad = 10 * scale_, gap = 6 * scale_, small = 2 * scale_;
    const ImVec4 accent = vec(theme_.palette[settings.accent], 0.45f);
    const auto choice = [&](const char* name, bool selected, const char* help) {
        if (selected) { ImGui::PushStyleColor(ImGuiCol_Button, accent); ImGui::PushStyleColor(ImGuiCol_ButtonHovered, accent); }
        ImGui::PushID(row_);
        const bool pressed = ImGui::Button(name);
        ImGui::PopID();
        if (selected) ImGui::PopStyleColor(2);
        tooltip(help);
        if (pressed) changed_ = true;
        return pressed;
    };
    const auto label = [&](const char* t) { if (*t) row_ = t; ImGui::SetCursorPosX(pad); ImGui::AlignTextToFramePadding(); rowName("Materials", t); ImGui::SameLine(pad + 72 * scale_); };
    const auto after = [&](const char* t) { ImGui::SameLine(0, gap); ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("%s", t); };
    if (o.evolves) {
        timeBar(materialNow_ && materialNow_->bending ? materialNow_->bending->seconds : std::max(o.lapse, 1e-3), width);
        label("Graph");
        static const char* const curves[] = {"Moved x", "Moved y", "Energy"}, * const what[] = {"The mean movement of each piece to the right", "The mean movement of each piece upwards", "Of the movement, of what is bent, and what the material lost. All together are the work of the forces"};
        for (int i = 0; i < 3; i++) { if (i) ImGui::SameLine(0, small); const bool on = std::clamp(o.plot, 0, 3) == i + 1; if (choice(curves[i], on, what[i])) o.plot = on ? 0 : i + 1; }
    }
    if (o.vibrates) {
        label("Way");
        const auto s = bentNow_;
        for (int i = 0; i < (s ? (int)s->modes.size() : 0); i++) {
            const std::string name = withUnit(std::fabs(s->modes[i].hertz), "Hz", 3);
            if (i) ImGui::SameLine(0, small);
            if (i && ImGui::GetCursorPosX() + ImGui::CalcTextSize(name.c_str()).x + 16 * scale_ > width - pad) { ImGui::NewLine(); label(""); }
            ImGui::PushID(i);
            if (choice(name.c_str(), o.mode == i, "Click to see this way to vibrate. The size of the movement is not real: only its shape is")) { o.mode = i; changed_ = true; }
            ImGui::PopID();
        }
        if (!s) ImGui::NewLine();
        label("");
        if (choice("Moving", o.moving, "Much slower than the real one")) o.moving = !o.moving;
        ImGui::SameLine(0, gap);
    } else {
        label("Show");
        static const std::pair<const char*, int> shown[] = {{"Stress", 0}, {"Pull, push", 3}, {"Moved", 1}};
        static const char* const what[] = {"The stress of von Mises: one number for all the stresses of a place. A metal stays bent where it is over its strength", "Where the material is pulled, positive, or pushed, negative, in its strongest direction. Glass, brick and concrete break where they are pulled",
            "How much each place moved"};
        for (int i = 0; i < 3; i++) { if (i) ImGui::SameLine(0, small); if (choice(shown[i].first, o.show == shown[i].second, what[i])) { o.show = o.show == shown[i].second ? 2 : shown[i].second; o.scale.clear(); } }
        ImGui::SameLine(0, gap);
        if (ImGui::GetCursorPosX() + 130 * scale_ > width - pad) { ImGui::NewLine(); label(""); }
    }
    if (choice("Before", o.lines, "The shape without its forces")) o.lines = !o.lines;
    ImGui::SameLine(0, small);
    if (choice("Mesh", settings.mesh, "The triangles of the calculation (Ctrl + M)")) { settings.mesh = !settings.mesh; saveSettings_ = true; }
    label("Seen");
    textBox(0, "times", o.times, bentNow_ ? text("%.4g", bentShown_).c_str() : "auto", 60 * scale_, o.vibrates ? "Size of the movement, compared with the usual one" : "How many times larger the movement is seen. With 1 it is the real one, that is often too small to be seen. The numbers do not change");
    after(o.vibrates ? "x the usual size" : "times larger");
}

void UI::bendingResults(float width) {
    const auto s = bentNow_;
    const MaterialOptions& o = graph.mat;
    if (!s || !materialNow_) return;
    const float pad = 10 * scale_;
    const std::string per = o.round || materialNow_->request.options.length > 0 ? "" : "/m";
    const auto result = [&](const std::string& name, const std::string& help) { ImGui::SetCursorPosX(pad); ImGui::TextUnformatted(name.c_str()); tooltip(help.c_str()); };
    if (!o.vibrates) {
        result("Moves " + withUnit(s->farthest, "m", 4) + " at most", o.evolves ? "At this moment. The farthest place" : "The place that moves more");
        result("Largest stress " + withUnit(s->highest, "Pa", 4), "Of von Mises. At a sharp corner, or at the end of what is held, it would grow without end with smaller triangles: there it is not a real number");
        double pulled = 0, pushed = 0;
        for (const auto& t : s->stress) { double high, low, angle; t.main(high, low, angle); pulled = std::max({pulled, high, t.z}); pushed = std::min({pushed, low, t.z}); }
        if (o.show == 3) result("Pulled up to " + withUnit(pulled, "Pa", 4) + ", pushed up to " + withUnit(-pushed, "Pa", 4), "The largest ones in any direction");
        double least = 1e300; int which = -1;
        for (size_t i = 0; i < s->parts.size(); i++) if (const double strong = s->problem.parts[i].material.strength; s->problem.parts[i].solid && strong > 0 && s->parts[i].highest > 0 && strong / s->parts[i].highest < least) { least = strong / s->parts[i].highest; which = (int)i; }
        if (which >= 0 && least < 1e4) {
            const std::string name = findMaterial(materialNow_->request.pieces[which].material).name;
            if (least < 1) { ImGui::PushStyleColor(ImGuiCol_Text, vec(theme_.error)); result("Over the strength of its " + name + ", " + text("%.3g", 1 / least) + " times", "It would stay bent, or break. That is not calculated: here it always returns to its shape"); ImGui::PopStyleColor(); }
            else result("It could hold " + text("%.3g", least) + " times more", "Until the largest stress is the strength of " + name + ". Machines usually have 2 to 4, or more when the force comes and goes many times");
        }
    }
    if (o.vibrates) for (size_t i = 0; i < s->modes.size(); i++) if ((int)i == o.mode) result(text("%.6g", std::fabs(s->modes[i].hertz)) + " Hz" + (s->modes[i].hertz < 0 ? ", and it does not return: it folds" : ""), "Of the way that is seen. Without damping, which makes it a bit slower");
    if (o.evolves) if (const auto m = materialNow_->bending; m && !m->times.empty()) {
        if (m->first > 0) result("First way to vibrate " + withUnit(m->first, "Hz", 4), "To choose the time and the steps");
        double far = 0, when = 0, wrong = 0, most = 0;
        for (size_t k = 0; k < m->times.size(); k++) { for (const auto& q : m->means[k]) if (glm::length(q) > far) { far = glm::length(q); when = m->times[k]; } most = std::max({most, m->kinetic[k], m->elastic[k]}); wrong = std::max(wrong, std::fabs(m->kinetic[k] + m->elastic[k] - m->elastic[0] + m->lost[k] - m->work[k])); }
        result("Farthest at " + withUnit(when, "s", 3) + ", " + withUnit(far, "m", 4), "The middle of a piece, in all the time that is calculated");
        if (m->finished && most > 0) result("Energy that is wrong " + text("%.1e", wrong / most), "Part of the energy that appears or disappears in the steps. It has to be very small. If it is not, use more steps");
        if (!m->error.empty()) { ImGui::PushStyleColor(ImGuiCol_Text, vec(theme_.error)); result(m->error, ""); ImGui::PopStyleColor(); }
    } else {}
    if (!o.evolves && s->energy > 0) result("Energy " + withUnit(s->energy, ("J" + per).c_str(), 4), "Of what is bent, as in a spring");
    if (s->loose > 0 && !o.evolves && !o.vibrates) { ImGui::SetCursorPosX(pad); ImGui::TextDisabled("Something is not held. Only how it bends is seen."); tooltip("If its forces are not balanced it would move away, faster and faster: choose In time to see it. To hold it, choose Held in a piece"); }
    if (s->loose > 0 && o.vibrates) { ImGui::SetCursorPosX(pad); ImGui::TextDisabled("Nothing holds it. Moving without bending is not in the list."); }
    if (!s->warning.empty()) { ImGui::SetCursorPosX(pad); ImGui::TextDisabled("%s", s->warning.c_str()); }
    if (const auto w = materialNow_->breeze; w && w->error.empty() && !o.vibrates) {
        result("The " + std::string(o.wet ? "water" : "air") + " pushes with " + withUnit(glm::length(w->whole()), ("N" + per).c_str(), 4), "On all the pieces. As if they were long along z: around the ends of a short piece the air escapes, and it pushes less");
        result("Reynolds " + text("%.3g", w->reynolds) + (w->settled ? "" : ", it is not finished"), "How much stronger the push of the air is than its friction. With more than some 50 the air has whirls that come and go. The forces are about their mean ones: for blunt pieces, within 20 % of the ones of experiments");
    }
    ImGui::SetCursorPosX(pad);
    const auto m = materialNow_->bending;
    if (m) ImGui::TextDisabled("%d triangles, %d of %d steps", (int)s->mesh->triangles.size(), std::max((int)m->times.size() - 1, 0), m->steps);
    else { ImGui::TextDisabled("%d triangles, error about %s %%%s", (int)s->mesh->triangles.size(), text("%.2g", 100 * std::sqrt(s->error2)).c_str(), materialNow_->finished ? "" : "..."); tooltip("Of the stress. The movement has a smaller one"); }
}

// How it is held, and what pushes it
void UI::bendingRow(Expression& e, const std::function<void(const char*, std::string&, const char*, const char*, const char*, float, const char*)>& box, const std::function<void(float)>& next) {
    const NamedMaterial& m = findMaterial(e.piece->material);
    const MaterialOptions& o = graph.mat;
    const std::string force = o.round || o.length > 0 ? "N" : "N/m";
    if (m.flows) { box("press", e.start["press"], "Pressure", "Pa", "0", 60, "On all the solids that it touches. It is over the one of the atmosphere, that has 101325 Pa. Negative: it sucks"); return; }
    if (std::string(m.id) == "custom") {
        box("young", e.start["young"], "E", "GPa", "1", 50, "Stiffness (Young). Steel has 205, aluminium 69, plastics 1 to 4 and rubber 0.005");
        box("poisson", e.start["poisson"], "\xCE\xBD", "", "0.3", 40, "Poisson: how much thinner it gets when it is pulled. Rubber has almost 0.5");
        box("density", e.start["density"], "Density", "kg/m\xC2\xB3", "1000", 50, "For its weight and its vibrations");
        if (o.warm) box("expands", e.start["expands"], "Grows", "1e-6/\xC2\xB0""C", "0", 40, "How much longer it is for each degree. Steel has 12, and aluminium 24");
        box("strength", e.start["strength"], "Strength", "MPa", "not known", 50, "Stress where it starts to stay bent, or to break");
    }
    const bool x = written(e.start.count("holdx") ? e.start["holdx"] : ""), y = written(e.start.count("holdy") ? e.start["holdy"] : "");
    static const char* const names[] = {"Free", "Held", "Slides along y", "Slides along x"}, * const why[] = {"Nothing holds it, only the pieces that it touches", "It does not move, as if it were in a wall", "It cannot move to the sides", "It cannot go up or down"};
    const int now = x && y ? 1 : x ? 2 : y ? 3 : 0;
    next(ImGui::CalcTextSize(names[now]).x + 20 * scale_);
    if (ImGui::Button((std::string(names[now]) + "##holds").c_str())) ImGui::OpenPopup("holds");
    tooltip("How this piece is held. Click to change it. The pieces that touch are joined, as if they were glued");
    if (ImGui::BeginPopup("holds")) {
        for (int i = 0; i < 4; i++) if (o.round && i == 2) {} else if (ImGui::MenuItem(names[i], nullptr, i == now)) {
            if (i == 1 || i == 2) e.start["holdx"] = "0"; else e.start.erase("holdx");
            if (i == 1 || i == 3) e.start["holdy"] = "0"; else e.start.erase("holdy");
            changed_ = true;
        } else tooltip(why[i]);
        ImGui::EndPopup();
    }
    static const char* const lengths[] = {"m", "cm", "mm"};
    if (x && !o.round) box("holdx", e.start["holdx"], "moved x", lengths[o.unit], "0", 40, "How much it is moved to the right by what holds it");
    if (y) box("holdy", e.start["holdy"], "moved y", lengths[o.unit], "0", 40, "How much it is moved up by what holds it, as a press does");
    if (!(x && y)) {
        if (!o.round) box("pullx", e.start["pullx"], "Force", force.c_str(), "0", 50, "To the right, on all of this piece. For a force in one place, draw a small piece there. It can be a slider, or a formula with t");
        box("pully", e.start["pully"], o.round ? "Force up" : "up", force.c_str(), "0", 50, "Upwards, on all of this piece. Negative: down");
    }
    box("press", e.start["press"], "Pressure", "Pa", "0", 50, "From outside, on all its sides that touch the air. For only one side, draw a piece of air there and write its pressure");
}

void UI::bendingPiece(const Expression& e, float width) {
    const auto s = bentNow_;
    const auto p = materialNow_;
    const float left = ImGui::GetCursorPosX();
    const auto result = [&](const std::string& name, const std::string& help) { ImGui::SetCursorPosX(left); ImGui::PushTextWrapPos(left + width); ImGui::TextUnformatted(name.c_str()); ImGui::PopTextWrapPos(); if (!help.empty()) tooltip(help.c_str()); };
    if (!s || !p) { ImGui::Dummy({1, 1}); return; }
    if (e.kind == Kind::Point) {
        Complex v; FemSolution::Field g{0, 0}; int region = -1;
        // The place of the material, before it moved
        const auto still = s->seen(0);
        if (!still->at(glm::dvec2(e.place), v, g, region) || region < 0 || !s->problem.parts[region].solid) result("Nothing solid is here", "");
        else {
            const BendSolution::Stress t{g.x.real(), g.x.imag(), g.y.real(), g.y.imag()};
            result("Moved (" + withUnit(v.real(), "m", 4) + ", " + withUnit(v.imag(), "m", 4) + ")", "Of the material that was in this place");
            if (!graph.mat.vibrates) result("Stress " + withUnit(t.mises(), "Pa", 4) + "   x " + withUnit(t.x, "Pa", 3) + ", y " + withUnit(t.y, "Pa", 3) + ", xy " + withUnit(t.xy, "Pa", 3), "Of von Mises, and its parts");
        }
        ImGui::Dummy({1, 4 * scale_});
        return;
    }
    const int i = p->pieceOf(e.id);
    if (i < 0 || i >= (int)s->parts.size()) { ImGui::Dummy({1, 1}); return; }
    if (s->mesh->empty[i]) { ImGui::TextDisabled("Nothing of it is seen, or it is under others"); ImGui::Dummy({1, 4 * scale_}); return; }
    const BendSolution::Part& q = s->parts[i];
    const BendPart& given = s->problem.parts[i];
    const std::string per = p->request.options.round || p->request.options.length > 0 ? "" : "/m";
    if (given.solid && !graph.mat.vibrates) {
        if (q.held) {
            result("Holds " + withUnit(glm::length(q.holds), ("N" + per).c_str(), 4) + (p->request.options.round ? q.holds.y < 0 ? " down" : " up" : "   (" + withUnit(q.holds.x, "N", 3) + ", " + withUnit(q.holds.y, "N", 3) + ")"), "Force that is needed to hold it, with everything that hangs from it");
            if (!p->request.options.round && std::fabs(q.torque) > 0) result("and turns with " + withUnit(q.torque, ("N m" + per).c_str(), 4), "Torque that is needed too, around its middle. Positive is against the clock");
        }
        if (q.highest > 0 && !(std::isfinite(given.stays[0]) && std::isfinite(given.stays[1]))) result("Stress up to " + withUnit(q.highest, "Pa", 4) + " at (" + text("%.3g", q.where.x) + ", " + text("%.3g", q.where.y) + ")" + (given.material.strength > 0 ? ",  strength " + withUnit(given.material.strength, "Pa", 3) : ""), "Of von Mises, in the place that is written. Where it is held or at a sharp corner it is larger than the real one");
        if (q.farthest > 0) result("Moves " + withUnit(q.farthest, "m", 4), "Its farthest place");
    }
    if (p->breeze && i < (int)p->breeze->parts.size() && given.solid && !graph.mat.vibrates) if (const glm::dvec2 f = p->breeze->parts[i]; glm::length(f) > 0) result("The " + std::string(p->request.options.wet ? "water" : "wind") + " pushes it with " + withUnit(glm::length(f), ("N" + per).c_str(), 4) + "   (" + withUnit(f.x, "N", 3) + ", " + withUnit(f.y, "N", 3) + ")", "The pressure on its sides, and the friction");
    if (given.solid) result(withUnit(q.mass * 1000, ("g" + per).c_str(), 4), "Its mass");
    ImGui::Dummy({1, 4 * scale_});
}

// Under the colors: the shape without forces, the forces, and what is held
void UI::bendingLabels() {
    const auto s = bentNow_;
    const auto p = materialNow_;
    const MaterialOptions& o = graph.mat;
    if (!s || !p || !p->solution) return;
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    list->PushClipRect({(float)area_.x, (float)area_.y}, {(float)(area_.x + area_.width), bottomEdge()});
    const auto pixel = [&](const glm::dvec2& q) { const glm::dvec2 a = glm::clamp(view2D.toPixel(q, area_), -1e5, 1e5); return ImVec2((float)a.x, (float)a.y); };
    const auto firm = [&](int r) { return r >= 0 && s->problem.parts[r].solid; };
    // Where the air goes
    if (p->breeze && !o.vibrates) for (const auto& l : p->breeze->lines) {
        std::vector<ImVec2> way;
        for (const auto& q : l) way.push_back(pixel(glm::dvec2(q)));
        list->AddPolyline(way.data(), (int)way.size(), color(theme_.text, 0.28f), 0, scale_);
    }
    if (o.lines) for (const auto& b : s->mesh->borders) if (firm(b.left) != firm(b.right)) {
        const auto& m = s->mesh->points;
        list->AddLine(pixel(m[b.side.a]), pixel(m[b.side.middle]), color(theme_.text, 0.35f), scale_);
        list->AddLine(pixel(m[b.side.middle]), pixel(m[b.side.b]), color(theme_.text, 0.35f), scale_);
    }
    const Mesh& now = *p->solution->mesh;
    // Small lines over what is held, as in the drawings of machines
    for (const auto& b : now.borders) for (const int r : {b.left, b.right}) if (firm(r) && s->parts[r].held) {
        const int other = r == b.left ? b.right : b.left;
        if (firm(other) && s->parts[other].held) continue;
        ImVec2 a = pixel(now.points[b.side.a]), c = pixel(now.points[b.side.b]);
        if (r == b.right) std::swap(a, c);
        const float l = std::hypot(c.x - a.x, c.y - a.y), h = 7 * scale_;
        if (l < 0.5f) continue;
        // Inside of the piece is at the left side, with y upwards
        const ImVec2 in = {(c.y - a.y) / l, -(c.x - a.x) / l}, along = {(c.x - a.x) / l, (c.y - a.y) / l};
        const int from = (int)std::ceil((a.x + a.y) / h), to = (int)std::floor((c.x + c.y) / h);
        for (int k = std::min(from, to); k <= std::max(from, to); k++) {
            const float da = along.x + along.y;
            if (std::fabs(da) < 0.2f) break;
            const float t = (k * h - a.x - a.y) / da;
            if (t < 0 || t > l) continue;
            const ImVec2 q = {a.x + along.x * t, a.y + along.y * t};
            list->AddLine(q, {q.x + (in.x + 0.6f * along.x) * h, q.y + (in.y + 0.6f * along.y) * h}, color(theme_.text, 0.55f), scale_);
        }
    }
    if (o.evolves && std::isfinite(o.floor)) {
        const float y = pixel({0, o.floor}).y, right = (float)(area_.x + area_.width), h = 9 * scale_;
        list->AddLine({(float)area_.x, y}, {right, y}, color(theme_.text, 0.7f), 1.5f * scale_);
        for (float x = (float)area_.x; x < right + h; x += h) list->AddLine({x, y}, {x - 0.7f * h, y + 0.7f * h}, color(theme_.text, 0.4f), scale_);
    }
    // The forces that were written
    if (!o.vibrates) for (size_t i = 0; i < s->parts.size(); i++) {
        const BendPart& q = s->problem.parts[i];
        const double t = o.evolves ? simTime_ : -1;
        glm::dvec2 f = q.force;
        if (t >= 0 && q.forceX) f.x = q.forceX(t);
        if (t >= 0 && q.forceY) f.y = q.forceY(t);
        if (!q.solid || f == glm::dvec2(0) || s->mesh->empty[i]) continue;
        glm::dvec2 middle(0); double area = 0;
        for (const auto& e : now.triangles) if (e.region == (int)i) { const glm::dvec2 a = now.points[e.v[0]], b = now.points[e.v[1]], c = now.points[e.v[2]]; const double w = std::fabs((b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x)); middle += w * (a + b + c) / 3.0; area += w; }
        if (!(area > 0)) continue;
        const ImVec2 from = pixel(middle / area);
        const glm::dvec2 d = f / glm::length(f);
        const float l = 46 * scale_, w = 5 * scale_;
        const ImVec2 to = {from.x + (float)d.x * l, from.y - (float)d.y * l}, back = {to.x - (float)d.x * 2 * w, to.y + (float)d.y * 2 * w}, side = {(float)d.y * w, (float)d.x * w};
        const ImU32 ink = color(theme_.text, 0.95f);
        list->AddCircleFilled(from, 2.6f * scale_, ink);
        list->AddLine(from, back, ink, 2 * scale_);
        list->AddTriangleFilled(to, {back.x + side.x, back.y + side.y}, {back.x - side.x, back.y - side.y}, ink);
        const std::string name = withUnit(glm::length(f), o.round || o.length > 0 ? "N" : "N/m", 3);
        list->AddText({to.x + 6 * scale_, to.y - ImGui::GetTextLineHeight() / 2}, ink, name.c_str());
    }
    list->PopClipRect();
}

std::vector<std::string> UI::bendingPlace(const Complex& v, const FemSolution::Field& g) const {
    std::vector<std::string> out;
    if (graph.mat.vibrates) { out.push_back("Moves " + text("%.3g", std::abs(v)) + " of the farthest place"); return out; }
    const BendSolution::Stress t{g.x.real(), g.x.imag(), g.y.real(), g.y.imag()};
    double high, low, angle;
    t.main(high, low, angle);
    out.push_back("Stress " + withUnit(t.mises(), "Pa", 4));
    out.push_back("From " + withUnit(low, "Pa", 3) + " to " + withUnit(high, "Pa", 3) + ", at " + text("%.3g", angle * 180 / PI) + "\xC2\xB0");
    out.push_back("Moved (" + withUnit(v.real(), "m", 3) + ", " + withUnit(v.imag(), "m", 3) + ")");
    return out;
}
