// The part of the interface that is only for a stepper motor
#include "ui/ui.h"
#include "ui/tools.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

using Sample = MotorPicture::Sample;
static const double PI = 3.14159265358979323846, FULL = 2.2;         // FULL: teslas of the last color
static std::string text(const char* format, double v) { char t[80]; std::snprintf(t, sizeof t, format, v); return t; }
static std::string torqueText(double v) { return std::fabs(v) < 0.1 ? text("%.3g", v * 1e3) + " mN m" : text("%.3g", v) + " N m"; }

void UI::askMotor(double seconds) {
    const bool fresh = motors_.receive();
    motors_.ask(graph.machine());
    const auto p = motors_.now();
    if (!p || !p->error.empty() || p->times.empty() || p->request.options.look != MotorOptions::Moving) return;
    if (fresh && simProblem_ != "motor") { simProblem_ = "motor"; if (!simStill_) simTime_ = 0; }
    const double from = motorTo_ > motorFrom_ ? motorFrom_ : 0, to = motorTo_ > motorFrom_ ? motorTo_ : p->seconds;
    // Ten seconds to see all of it, or only the part that the graphs show
    if (simPlaying_ && p->finished) { simTime_ += std::min(seconds, 0.1) * (to - from) / 10; if (simTime_ > to || simTime_ < from) simTime_ = from; }
    simTime_ = std::clamp(simTime_, 0.0, p->times.back());
    if (fitMaterials_ && motorStrip() > 0) {
        fitMaterials_ = false;
        // At the left are the names, and at the right the teeth and the buttons
        const double tall = std::max((double)(bottomEdge() - area_.y) - motorStrip(), 60.0), names = area_.width > 760 * scale_ ? 215.0 * scale_ : 0.0;
        const double wide = std::max(area_.width - names - (graph.mot.inside && area_.width > 620 * scale_ ? std::min(tall * 0.9, 330.0 * scale_) + 40 * scale_ : 0.0), 60.0);
        const double size = 2.12e3 * p->data.outer / std::max(std::min(wide, tall), 60.0);
        view2D.unitsPerPixel = {size, size};
        view2D.center = {(0.5 * area_.width - names - 0.5 * wide) * size, -0.5 * (area_.height - tall) * size};
    }
}

// Pixels of the bottom that the graphs use
float UI::motorStrip() const {
    const MotorOptions& o = graph.mot;
    if (o.look != MotorOptions::Moving) return 0;
    const int count = o.position + o.error + o.current + o.voltage + o.torque + o.speeds;
    return count ? std::min((bottomEdge() - area_.y) * 0.62f, (count * 88 + 40) * scale_) : 1;
}

// The graphs have their own zoom, only of the time
bool UI::motorMouse() {
    const ImGuiIO& io = ImGui::GetIO();
    const auto p = motors_.now();
    if (!p || p->times.empty() || motorStrip() < 40 * scale_ || io.WantCaptureMouse || dragging_ || io.MousePos.x < area_.x || io.MousePos.y < bottomEdge() - motorStrip()) return false;
    const float left = area_.x + 74 * scale_, right = (float)(area_.x + area_.width) - 26 * scale_;
    const double from = motorTo_ > motorFrom_ ? motorFrom_ : 0, to = motorTo_ > motorFrom_ ? motorTo_ : p->seconds, part = std::clamp((io.MousePos.x - left) / (right - left), 0.0f, 1.0f), at = from + (to - from) * part;
    if (io.MouseWheel != 0) {
        const double size = std::clamp((to - from) * std::pow(0.8, io.MouseWheel), p->seconds * 1e-4, p->seconds);
        motorFrom_ = std::clamp(at - size * part, 0.0, p->seconds - size); motorTo_ = motorFrom_ + size;
        if (size >= p->seconds * (1 - 1e-9)) motorFrom_ = motorTo_ = 0;
    }
    if (ImGui::IsMouseDoubleClicked(ImGuiMouseButton_Left)) motorFrom_ = motorTo_ = 0;
    else if (ImGui::IsMouseDown(ImGuiMouseButton_Left)) { simTime_ = std::min(at, p->times.back()); simPlaying_ = false; }
    return true;
}

void UI::motorPanel(float width) {
    MotorOptions& o = graph.mot;
    const float pad = 10 * scale_, gap = 6 * scale_, small = 2 * scale_;
    const ImVec4 accent = vec(theme_.palette[settings.accent], 0.45f);
    ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, {8 * scale_, 4 * scale_});
    const auto choice = [&](const char* name, bool selected, const char* help) {
        if (selected) { ImGui::PushStyleColor(ImGuiCol_Button, accent); ImGui::PushStyleColor(ImGuiCol_ButtonHovered, accent); }
        ImGui::PushID(row_);                       // two rows can have the same word
        const bool pressed = ImGui::Button(name);
        ImGui::PopID();
        if (selected) ImGui::PopStyleColor(2);
        tooltip(help);
        if (pressed) changed_ = true;
        return pressed;
    };
    const auto label = [&](const char* t) { if (*t) row_ = t; ImGui::SetCursorPosX(pad); ImGui::AlignTextToFramePadding(); rowName("Motor", t); ImGui::SameLine(pad + 72 * scale_); };
    const auto word = [&](const char* t) { ImGui::SameLine(0, gap); ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("%s", t); ImGui::SameLine(0, gap); };
    const auto after = [&](const char* t) { ImGui::SameLine(0, gap); ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("%s", t); };
    // The next button of a row, or below when it does not fit
    const auto next = [&](const char* t) { const float wide = ImGui::CalcTextSize(t).x + 16 * scale_; ImGui::SameLine(0, small); if (ImGui::GetCursorPosX() + wide > width - pad) { ImGui::NewLine(); ImGui::SetCursorPosX(pad + 72 * scale_); } };
    const auto p = motors_.now();
    ImGui::SetCursorPosY(ImGui::GetCursorPosY() + 4 * scale_);
    label("Motor");
    if (ImGui::Button((o.data.name + "##motor").c_str())) ImGui::OpenPopup("motors");
    tooltip("Which motor. The numbers of each one are the ones that its maker writes. \"Your motor\" is for the ones of another datasheet");
    if (ImGui::BeginPopup("motors")) {
        for (const MotorData& d : motorList()) {
            if (ImGui::MenuItem(d.name.c_str(), nullptr, o.motor == d.id)) { o.motor = d.id; changed_ = true; }
            tooltip((text("%.3g A, ", d.amperes) + text("%.3g ohm, ", d.ohms) + text("%.3g mH, ", d.henries * 1e3) + text("%.3g N m. ", d.holding) + d.source).c_str());
        }
        if (ImGui::MenuItem("Your motor", nullptr, o.motor == "own")) { o.motor = "own"; changed_ = true; }
        tooltip("Write its numbers. Its teeth are the usual ones: 50 in the rotor and 48 in the stator, with 8 poles");
        ImGui::EndPopup();
    }
    if (o.motor == "own") {
        label("");
        textBox(0, "rated", o.rated, "1", 40 * scale_, "Current of each coil in its datasheet, in amperes");
        word("A");
        textBox(0, "ohms", o.ohms, "5", 40 * scale_, "Resistance of each coil, in ohms");
        word("ohm");
        textBox(0, "henries", o.henries, "8", 40 * scale_, "Inductance of each coil, in mH");
        after("mH");
        label("");
        textBox(0, "holding", o.holding, "0.49", 40 * scale_, "Holding torque in N m, with that current in both coils. 1 kg cm is 0.098 N m, and 1 N cm is 0.01 N m");
        word("N m");
        textBox(0, "inertia", o.inertia, "68", 40 * scale_, "Inertia of the rotor, in g cm\xC2\xB2. The length of the rotor is calculated from it");
        word("g cm\xC2\xB2");
        textBox(0, "radius", o.radius, "12", 34 * scale_, "Radius of the rotor in mm. About 12 in a NEMA 17, 19 in a NEMA 23, and 8 in a NEMA 11. With another value the teeth are calculated again, in some seconds");
        after("mm");
    }
    label("Look at");
    static const char* const looks[] = {"Movement", "By angle", "By speed", "Currents"};
    static const char* const abouts[] = {"The rotor and its currents in time", "The torque of the rotor while it is turned by hand, with the currents still", "The largest torque that it can give at each speed. After it, it loses steps. With a load, between about 1500 and 4000 steps/s it can lose them before, because it swings: see Movement", "The shape of the currents, and where the rotor stops with each one"};
    for (int i = 0; i < 4; i++) { if (i) next(looks[i]); if (choice(looks[i], o.look == i, abouts[i])) { o.look = i; fitMaterials_ = true; simPlaying_ = true; } }
    label("Supply");
    textBox(0, "volts", o.volts, "24", 40 * scale_, "Voltage of the drive. A higher one changes the current faster, so there is more torque at high speed");
    word("V,");
    textBox(0, "amperes", o.amperes, text("%.3g", o.data.amperes).c_str(), 45 * scale_, "Current of each coil, RMS. The largest value of its sine is 1.41 times this one. Empty: the one of the datasheet");
    after(("A, peak " + text("%.3g", o.A * std::sqrt(2.0)) + " A").c_str());
    if (o.look == MotorOptions::Moving) {
        label("Drive");
        static const char* const drives[] = {"Perfect", "Chopper", "Voltage"};
        static const char* const about[] = {"The current is always the wanted one, if the voltage is enough. To know what is of the motor, and not of the drive",
            "As in an A4988 or a DRV8825: the bridge connects the coil until its current arrives, and then it rests for a fixed time", "The shape is of the voltage, and nothing measures the current. With no movement the current is only V/R, so use a low voltage"};
        for (int i = 0; i < 3; i++) { if (i) next(drives[i]); if (choice(drives[i], o.drive == i, about[i])) o.drive = i; }
        if (o.drive == MotorOptions::Chopper) {
            label("Decay");
            static const char* const decays[] = {"Slow", "Mixed", "Fast"};
            static const char* const what[] = {"While it rests both ends of the coil are joined. Little ripple, but when the wanted current goes down the real one does not follow it", "First fast, for a third part of the time, and then slow", "While it rests the coil gives its energy back to the supply. It follows any change, with more ripple"};
            for (int i = 0; i < 3; i++) { if (i) next(decays[i]); if (choice(decays[i], o.decay == i, what[i])) o.decay = i; }
            word("rests");
            textBox(0, "off", o.off, "20", 34 * scale_, "How long it rests, in microseconds. A longer time has more ripple, and a shorter one more switching losses");
            after("us");
        }
        label("Steps");
        static const int sizes[] = {1, 2, 4, 8, 16, 32, 64, 256, 0};
        for (const int m : sizes) {
            const std::string name = m == 0 ? "Smooth" : m == 1 ? "Full" : "1/" + std::to_string(m);
            if (m != 1) next(name.c_str());
            if (choice(name.c_str(), o.micro == m, m == 0 ? "The currents change all the time, without steps" : m == 1 ? "Each pulse moves 1.8 degrees, with both coils on" : "Each pulse moves this part of 1.8 degrees")) o.micro = m;
        }
    }
    if (o.look == MotorOptions::Moving) {
        label("Currents");
        static const char* const shapes[] = {"Sine", "Corrected", "Yours"};
        static const char* const about[] = {"cos(u) and sin(u), where u turns 90 degrees for each full step", "The angle of the currents is changed a little, so the rotor stops exactly where it should. See Look at: Currents", "Write A(u) = ... and B(u) = ... in the list, as parts of the peak. For example B(u) = sin(u) + 0.1 sin(3u)"};
        for (int i = 0; i < 3; i++) { if (i) next(shapes[i]); if (choice(shapes[i], o.shape == i, about[i])) o.shape = i; }
        label("Moves");
        textBox(0, "speed", o.speed, "200", 50 * scale_, "Full steps for each second. 200 are one turn. Negative: to the other side. It can be the name of a slider");
        word("steps/s, only");
        textBox(0, "travel", o.travel, "all", 40 * scale_, "How many full steps, and then it stops. Empty: it does not stop");
        after("steps");
        label("");
        ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("%s rpm, %s Hz, faster by", text("%.4g", o.rate * 60 / (4 * o.data.teeth)).c_str(), text("%.4g", std::fabs(o.rate) / 4).c_str());
        tooltip("Turns of the shaft for each minute, and frequency of the current of each coil");
        ImGui::SameLine(0, gap);
        textBox(0, "ramp", o.ramp, "at once", 60 * scale_, "How fast its speed grows, in steps/s for each second. Empty: it starts at its full speed, and only a slow movement can do that. At the end it goes down in the same way");
        if (graph.functions.count("theta")) { label(""); ImGui::TextDisabled("It follows theta(t) of the list"); }
    }
    if (o.look == MotorOptions::Speed) {
        label("Until");
        textBox(0, "last", o.last, "10000", 60 * scale_, "Full steps for each second");
        after(("steps/s, " + text("%.4g", o.fastest * 60 / (4 * o.data.teeth)) + " rpm").c_str());
    }
    if (o.look == MotorOptions::Moving) {
        label("Load");
        textBox(0, "load", o.load, "0", 45 * scale_, "Torque against the movement, in N m, such as a weight that is lifted. For one that changes write M(t) = ... in the list");
        word("N m, inertia");
        textBox(0, "extra", o.extra, "0", 45 * scale_, "Of what it moves, in g cm\xC2\xB2. The one of the rotor is already there");
        after("g cm\xC2\xB2");
    }
    if (o.look == MotorOptions::Moving || o.look == MotorOptions::Speed) {
        label("Friction");
        textBox(0, "friction", o.friction, "2", 45 * scale_, "Of the bearings, in mN m. The losses of the iron are apart, and they are calculated");
        after("mN m");
    }
    if (o.look == MotorOptions::Moving) {
        label("Time");
        textBox(0, "span", o.span, text("%.4g", o.seconds * 1e3).c_str(), 60 * scale_, "Milliseconds that are calculated");
        after("ms");
        timeBar(p && !p->times.empty() ? p->seconds : o.seconds, width);
        label("Graphs");
        bool first = true;
        for (const auto& [name, member, help] : {std::tuple<const char*, bool MotorOptions::*, const char*>{"Position", &MotorOptions::position, "Degrees of the shaft, with the wanted ones"}, {"Error", &MotorOptions::error, "Position minus the wanted one"},
                 {"Current", &MotorOptions::current, "Of both coils, with the wanted ones"}, {"Voltage", &MotorOptions::voltage, "What the drive connects to the coil A. With a wheel of the mouse over the graph, the pulses are seen"},
                 {"Torque", &MotorOptions::torque, "Of the magnetic field over the rotor"}, {"Speed", &MotorOptions::speeds, "Turns for each minute"}}) {
            if (!first) next(name);
            first = false;
            if (choice(name, o.*member, help)) { o.*member = !(o.*member); fitMaterials_ = true; }
        }
        label("Drawing");
        if (choice("Teeth", o.inside, "The magnetic field between the teeth, from the finite elements. Point at another pole to see it")) { o.inside = !o.inside; fitMaterials_ = true; }
        next("Other wheel");
        if (choice("Other wheel", o.back, "The rotor has two wheels with teeth at both sides of its magnet. The other one is turned half a tooth")) o.back = !o.back;
    }

    ImGui::SetCursorPos({pad, ImGui::GetCursorPosY() + 2 * scale_});
    ImGui::PushTextWrapPos(width - pad);
    const auto result = [&](const std::string& name, const char* help, bool wrong = false) {
        ImGui::SetCursorPosX(pad);
        if (wrong) ImGui::PushStyleColor(ImGuiCol_Text, vec(theme_.error));
        ImGui::TextUnformatted(name.c_str());
        if (wrong) ImGui::PopStyleColor();
        tooltip(help);
    };
    const std::string error = !graph.motorError().empty() ? graph.motorError() : p ? p->error : "";
    if (!error.empty()) result(error, "", true);
    else if (!p || !p->table) ImGui::TextDisabled("%s", p ? p->doing.c_str() : "Calculating...");
    else {
        const MotorTable& t = *p->table;
        if (o.look == MotorOptions::Moving && !p->samples.empty()) {
            const double step = 360.0 / (4 * p->data.teeth);
            if (p->lost) result("It lost " + std::to_string(std::abs(p->lost)) + " steps", "The rotor did not follow the currents. It always loses a multiple of 4, because after 4 full steps the currents are the same. Use a ramp, less speed, more voltage or more current", true);
            result("Error " + text("%.3g\xC2\xB0", p->worst * step) + " at most, " + text("%.3g\xC2\xB0", p->usual * step) + " usual" + (o.micro > 1 && !p->lost ? " (" + text("%.3g", p->usual * o.micro) + " microsteps)" : ""), "Position minus the wanted one, that has no steps. The usual one is its RMS value");
            const double all = p->times.back();
            if (all > 0) result("The drive gives " + withUnit(p->given / all, "W", 3) + ": " + withUnit(p->heat / all, "W", 3) + " are heat of the coils" + (std::fabs(p->moved) > 1e-9 ? ", " + withUnit(p->moved / all, "W", 3) + " go to the load" : ""), "Mean power of all the movement");
            result("Swings " + text("%.3g", p->natural) + " times/s around a step", "Natural frequency of the rotor with this current and this load. With about this number of full steps for each second it shakes, and it can lose steps. Smaller steps shake much less");
            if (p->finished) { char line[80]; std::snprintf(line, sizeof line, "Energy that is lost by the calculation: %.1g", std::fabs(p->wrong)); ImGui::SetCursorPosX(pad); ImGui::TextDisabled("%s", line); tooltip("What the drive gives, minus the heat, the friction, the load, and what is in the field and in the movement, as a part of the first one"); }
        } else if (o.look == MotorOptions::Wave && p->curves.size() > 1) {
            result("With a sine the rotor stops " + text("%.3g\xC2\xB0", p->before) + " away, at most", "Largest error when it is still and without load. It is because of the shape of its teeth, and of the iron that saturates");
            std::string more;
            for (size_t k = 0; k + 1 < p->bends.size(); k += 2) if (std::fabs(p->bends[k]) > 0.02) more += (p->bends[k] < 0 ? " - " : more.empty() ? "" : " + ") + text("%.3g\xC2\xB0", std::fabs(p->bends[k])) + " sin(" + std::to_string(2 * (k + 2)) + "u)";
            result("To stop exactly, add to u: " + more, "The angle of the currents for each wanted angle u. With it the error is 0 without load. It can be written in the table of sines of a drive that lets you change it");
            ImGui::SetCursorPosX(pad);
            if (choice("Write them in the list", false, "Adds A(u) and B(u) with this correction, so they can be changed")) {
                std::string add = "u";
                for (size_t k = 0; k + 1 < p->bends.size(); k += 2) if (std::fabs(p->bends[k]) > 0.02) add += (p->bends[k] < 0 ? "-" : "+") + text("%.4f", std::fabs(p->bends[k]) * PI / 180) + "\\sin(" + std::to_string(2 * (k + 2)) + "u)";
                for (const char* name : {"A", "B"}) {
                    const std::string line = std::string(name) + "(u)=\\" + (*name == 'A' ? "cos" : "sin") + "(" + add + ")";
                    const auto it = std::find_if(graph.expressions.begin(), graph.expressions.end(), [&](const Expression& e) { return e.name == name; });
                    if (it != graph.expressions.end()) it->text = line;
                    else if (graph.expressions.size() == 1 && graph.expressions[0].blank()) graph.expressions[0].text = line;
                    else graph.add(line);
                }
                o.shape = MotorOptions::Own;
            }
        } else if (o.look == MotorOptions::Speed && p->curves.size() > 1) {
            result("In the iron: " + torqueText(t.hysteresis) + " and " + text("%.3g", t.eddy * 1e6) + " uN m for each rad/s", "Torque that is lost because the field of the teeth changes. Estimated for sheets of 0.5 mm");
        }
        result("Holds " + torqueText(t.holding) + ", and " + torqueText(t.detent) + " without current", "Largest torque of the table with the current of the datasheet in both coils, and the detent torque: the one that is felt when the shaft is turned by hand");
        result(text("%.3g mH, ", t.inductance * 1e3) + text("%.3g V", t.linked * p->data.teeth * 2 * PI) + " peak at 60 rpm", "Mean inductance of a coil, and the voltage that the magnet makes in it when the shaft gives one turn each second");
        result("Inside: " + text("%.3g", p->data.turns) + " turns in each pole, wire of " + text("%.2g mm", p->data.wire() * 1e3) + ", magnet of " + text("%.3g T", p->data.remanence), "Makers do not write this. The turns and the magnet are the ones that give the inductance and the torque of the datasheet, and the wire the one that gives its resistance");
        if (!p->doing.empty()) ImGui::TextDisabled("%s", p->doing.c_str());
    }
    ImGui::PopTextWrapPos();
    ImGui::PopStyleVar();
    ImGui::SetCursorPosY(ImGui::GetCursorPosY() + 2 * scale_);
    ImGui::Separator();
}

// ------------------------------------------------------------------ The drawing

void UI::drawMotor() {
    const auto p = motors_.now();
    const Theme& t = theme_;
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    const ImGuiIO& io = ImGui::GetIO();
    const float line = ImGui::GetTextLineHeight(), pad = 8 * scale_, margin = 12 * scale_;
    if (!p || !p->error.empty()) return;
    const bool moving = p->request.options.look == MotorOptions::Moving && graph.mot.look == MotorOptions::Moving;
    if (moving ? p->samples.empty() : p->curves.empty() || p->request.options.look != graph.mot.look) {
        const std::string doing = p->doing.empty() ? "Calculating..." : p->doing;
        list->AddText({area_.x + (area_.width - ImGui::CalcTextSize(doing.c_str()).x) / 2, area_.y + area_.height * 0.45f}, color(t.dimText), doing.c_str());
        return;
    }
    list->PushClipRect({(float)area_.x, (float)area_.y}, {(float)(area_.x + area_.width), bottomEdge()}, true);
    std::vector<std::string> under;
    if (!moving) motorCurves(*p, {area_.x + margin, area_.y + margin}, {(float)(area_.x + area_.width) - margin - 44 * scale_, bottomEdge() - margin}, under);
    else {
        // This moment
        const size_t next = std::upper_bound(p->times.begin(), p->times.end(), simTime_) - p->times.begin(), k = next ? next - 1 : 0;
        const Sample& now = p->samples[k];
        const MotorData& d = p->data;
        const double teeth = d.teeth, step = 2 * PI / (4 * teeth), angle = PI / 4 / teeth + now.position * step, wanted = PI / 4 / teeth + now.wanted * step;
        const auto s = p->table->network->solve(angle * teeth, now.ia, now.ib);
        const float bottom = bottomEdge() - std::max(motorStrip(), 0.0f);
        const auto place = [&](double r, double a) { const glm::dvec2 q = view2D.toPixel({r * std::cos(a + PI / 2), r * std::sin(a + PI / 2)}, area_); return ImVec2((float)std::clamp(q.x, -2e4, 4e4), (float)std::clamp(q.y, -2e4, 4e4)); };
        const auto local = [&](double r, double side, double a) { return place(std::hypot(r, side), a + std::atan2(side, r)); };
        // A piece of a ring, in parts that are almost straight
        const auto ring = [&](double r0, double r1, double a0, double a1, ImU32 ink) {
            const int parts = std::max(1, (int)std::ceil((a1 - a0) / 0.07));
            for (int i = 0; i < parts; i++) { const double u = a0 + (a1 - a0) * i / parts, v = a0 + (a1 - a0) * (i + 1) / parts; list->AddQuadFilled(place(r0, u), place(r1, u), place(r1, v), place(r0, v), ink); }
        };
        const auto iron = [&](double tesla) { return color(strengthColor(std::clamp(std::fabs(tesla) / FULL, 0.0, 1.0))); };
        list->PushClipRect({(float)area_.x, (float)area_.y}, {(float)(area_.x + area_.width), bottom}, true);
        const ImDrawListFlags flags = list->Flags;
        list->Flags &= ~ImDrawListFlags_AntiAliasedFill;                      // so there are no lines between two pieces
        const int wheel = graph.mot.back ? 1 : 0;
        const double r = d.radius * 1e3, bore = r + d.gap * 1e3, slot = bore + d.depth * 1e3, shoe = slot + d.pole * 0.25e3, inner = shoe + d.tall * 1e3, outer = d.outer * 1e3, pitch = 2 * PI / teeth, half = d.pole * 0.5e3;
        const double deep = (d.length() + d.stacks * d.thick) * 0.95, wheels = d.stacks * d.wheel();
        // The case, with its screws
        {
            const double a = outer * 1.007, cut = a * 0.2;
            const auto at = [&](double x, double y) { const glm::dvec2 q = view2D.toPixel({x, y}, area_); return ImVec2((float)q.x, (float)q.y); };
            const ImVec2 corners[] = {at(-a + cut, -a), at(a - cut, -a), at(a, -a + cut), at(a, a - cut), at(a - cut, a), at(-a + cut, a), at(-a, a - cut), at(-a, -a + cut)};
            list->AddConvexPolyFilled(corners, 8, color(glm::mix(t.background(), t.text, 0.10f)));
            for (const double x : {-1.0, 1.0}) for (const double y : {-1.0, 1.0}) list->AddCircleFilled(at(x * outer * 0.738, y * outer * 0.738), (float)(outer * 0.07 / view2D.unitsPerPixel.x), color(glm::mix(t.background(), t.text, 0.35f)));
        }
        // The ring around takes the flux of each pole to the next ones, by the shortest way
        double flux[8], turns[8], mean = 0;
        for (int q = 0; q < 8; q++) { flux[q] = s.through[q][0] + s.through[q][1]; turns[q] = (q ? turns[q - 1] : 0) + flux[q]; mean += turns[q] / 8; }
        for (int q = 0; q < 8; q++) ring(inner, outer, q * PI / 4, (q + 1) * PI / 4, iron((turns[q] - mean) / (2.3e-3 * deep)));
        const double tooth = d.perPole * d.toothStator * pitch * d.radius * wheels, arc = ((d.perPole - 1) * d.vernier + d.toothStator) * pitch / 2;
        const double peak = std::max(p->request.options.A * std::sqrt(2.0), 1e-9);
        int seen = 0;
        for (int q = 0; q < 8; q++) {
            const double a = q * PI / 4;
            const ImU32 body = iron(flux[q] / (d.pole * deep));
            list->AddQuadFilled(local(shoe - 0.2, -half, a), local(shoe - 0.2, half, a), local(inner + 0.1, half, a), local(inner + 0.1, -half, a), body);
            ring(slot, shoe, a - arc, a + arc, iron((s.through[q][wheel] / tooth * d.toothStator + flux[q] / (d.pole * deep)) / 2));
            for (int m = 0; m < d.perPole; m++) { const double c = a + (m - (d.perPole - 1) / 2.0) * pitch * d.vernier, w = d.toothStator * pitch / 2; ring(bore, slot + 0.02, c - w, c + w, iron(s.through[q][wheel] / tooth)); }
            // Its coil, with the direction of the current: a point comes to you, and a cross goes away
            const double i = (q % 2 ? now.ib : now.ia) * (q / 2 % 2 ? 1 : -1), thick = std::min(2 * PI * (shoe + d.tall * 0.5e3) / 16 - half - 0.4, half * 1.4);
            for (const double side : {-1.0, 1.0}) {
                const glm::vec3 copper(0.72f, 0.45f, 0.20f), ink = glm::mix(copper * 0.55f, signedColor(side * i > 0 ? 1 : 0), (float)std::min(1.0, 0.15 + 0.85 * std::fabs(i) / peak));
                list->AddQuadFilled(local(shoe + 0.3, side * (half + 0.15), a), local(shoe + 0.3, side * (half + thick * 0.75), a), local(inner - 0.4, side * (half + thick), a), local(inner - 0.4, side * (half + 0.15), a), color(ink));
                const ImVec2 c = local((shoe + inner) / 2, side * (half + thick * 0.5), a);
                const float size = (float)(std::min(1.0, std::fabs(i) / peak) * thick * 0.28 / view2D.unitsPerPixel.x);
                if (size < 1) continue;
                if (side * i > 0) list->AddCircleFilled(c, size * 0.6f, IM_COL32(255, 255, 255, 230));
                else for (const float z : {-1.0f, 1.0f}) list->AddLine({c.x - size * 0.7f, c.y - z * size * 0.7f}, {c.x + size * 0.7f, c.y + z * size * 0.7f}, IM_COL32(255, 255, 255, 230), std::max(1.5f, size * 0.25f));
            }
            // An arrow with the flux of the pole
            const double size = std::clamp(flux[q] / (4 * p->table->linked / (4 * d.turns)), -1.0, 1.0) * d.tall * 0.42e3, middle = (shoe + inner) / 2;
            if (std::fabs(size) > 0.12 * d.tall * 1e3) {
                const ImU32 ink = IM_COL32(255, 255, 255, 235);
                const double head = std::copysign(std::min(std::fabs(size), half * 0.8), size);
                list->AddLine(local(middle - size, 0, a), local(middle + size - head * 0.8, 0, a), ink, std::max(1.5f, (float)(half * 0.18 / view2D.unitsPerPixel.x)));
                const ImVec2 v[3] = {local(middle + size, 0, a), local(middle + size - head, half * 0.42, a), local(middle + size - head, -half * 0.42, a)};
                list->AddTriangleFilled(v[0], v[1], v[2], ink);
            }
            const glm::dvec2 mouse = view2D.toGraph({io.MousePos.x, io.MousePos.y}, area_);
            if (!io.WantCaptureMouse && io.MousePos.y < bottom && std::hypot(mouse.x, mouse.y) < outer && std::hypot(mouse.x, mouse.y) > r * 0.6 && std::fabs(std::remainder(std::atan2(mouse.y, mouse.x) - PI / 2 - a, 2 * PI)) < PI / 8) {
                seen = q;
                const char* const coil = q % 2 ? "B" : "A";
                under = {std::string("Pole of the coil ") + coil + ", " + withUnit(q % 2 ? now.ib : now.ia, "A", 3), "Teeth " + text("%.2f T", s.through[q][wheel] / tooth) + ", body " + text("%.2f T", flux[q] / (d.pole * deep))};
            }
        }
        // The rotor. In 0 one of its teeth is in front of the ones of the first pole
        const double front = angle + pitch / 2 + (wheel ? pitch / 2 : 0);
        const glm::vec3 side = glm::mix(t.background(), signedColor(wheel ? 0 : 1), 0.45f);
        ring(0.0, r - d.depth * 1e3 + 0.02, 0, 2 * PI, color(side));
        for (int m = 0; m < d.teeth; m++) {
            const double c = front + m * pitch, w = d.toothRotor * pitch / 2, near = std::remainder(c, PI / 4);
            const int q = ((int)std::lround((c - near) / (PI / 4)) % 8 + 8) % 8;
            ring(r - d.depth * 1e3, r, c - w, c + w, iron(std::fabs(near) < arc ? s.through[q][wheel] / tooth : 0));
        }
        list->Flags = flags;
        const float bold = std::max(1.5f, (float)(0.35 / view2D.unitsPerPixel.x));
        list->AddCircleFilled(place(0, 0), (float)(2.5 / view2D.unitsPerPixel.x), color(glm::mix(t.background(), t.text, 0.55f)), 48);
        list->AddLine(place(3.2, wanted), place(r - 1.2, wanted), color(t.palette[1]), bold);
        list->AddLine(place(3.2, angle), place(r - 1.2, angle), color(t.text), bold);
        list->AddCircleFilled(place(r - 1.6, angle), bold * 1.6f, color(t.text));
        for (int q = 0; q < 8; q++) {
            const char* const name = q % 2 ? "B" : "A";
            const ImVec2 c = place((inner + outer) / 2, q * PI / 4), size = ImGui::CalcTextSize(name);
            list->AddText({c.x - size.x / 2, c.y - size.y / 2}, IM_COL32(255, 255, 255, 240), name);
        }
        list->PopClipRect();
        // The colors, and the names of both hands
        {
            const ImVec2 c = {area_.x + margin + (area_.x < 20 * scale_ ? 44 * scale_ : 0), area_.y + margin};      // the button that shows the panel is there
            const float wide = 120 * scale_, tall = 8 * scale_;
            list->AddText(c, color(t.text), "Magnetic field, T");
            for (int i = 0; i < 40; i++) list->AddRectFilled({c.x + wide * i / 40, c.y + line + 4 * scale_}, {c.x + wide * (i + 1) / 40 + 0.5f, c.y + line + 4 * scale_ + tall}, color(strengthColor((i + 0.5) / 40)));
            list->AddText({c.x, c.y + line + 6 * scale_ + tall}, color(t.dimText), "0");
            const std::string most = text("%.2g", FULL);
            list->AddText({c.x + wide - ImGui::CalcTextSize(most.c_str()).x, c.y + line + 6 * scale_ + tall}, color(t.dimText), most.c_str());
            float y = c.y + 2 * line + 14 * scale_ + tall;
            for (const auto& [name, ink] : {std::pair<const char*, glm::vec3>{"The rotor", t.text}, {"Where it should be", t.palette[1]}}) {
                list->AddLine({c.x, y + line / 2}, {c.x + 16 * scale_, y + line / 2}, color(ink), 2.5f * scale_);
                list->AddText({c.x + 22 * scale_, y}, color(t.dimText), name);
                y += line + 2 * scale_;
            }
            list->AddText({c.x, y}, color(t.dimText), wheel ? "Wheel at the south of the magnet" : "Wheel at the north of the magnet");
        }
        const float high = bottom - area_.y;
        if (graph.mot.inside && area_.width > 620 * scale_ && high > 150 * scale_) {
            const float size = std::min(high * 0.9f, 330 * scale_) - margin;
            const ImVec2 b = {(float)(area_.x + area_.width) - margin - 44 * scale_, area_.y + margin + std::min(size, high - 2 * margin)}, a = {b.x - size, area_.y + margin};
            const double phase = angle * teeth - seen * teeth * PI / 4 + wheel * PI;
            drawTeeth(*p, s, phase, seen, wheel, a, b);
        }
        if (motorStrip() > 40 * scale_) motorGraphs(*p, {area_.x + margin, bottom}, {(float)(area_.x + area_.width) - margin, bottomEdge() - margin}, under);
    }
    list->PopClipRect();
    if (under.empty()) return;
    float wide = 0;
    for (const auto& s : under) wide = std::max(wide, ImGui::CalcTextSize(s.c_str()).x);
    ImVec2 q = {std::min(io.MousePos.x + 16 * scale_, area_.x + area_.width - wide - 2 * pad), io.MousePos.y + 12 * scale_};
    q.y = std::min(q.y, bottomEdge() - under.size() * line - 2 * pad);
    ImDrawList* front = ImGui::GetForegroundDrawList();
    front->AddRectFilled(q, {q.x + wide + 2 * pad, q.y + under.size() * line + 2 * pad}, color(t.window, 0.94f), 5 * scale_);
    for (size_t k = 0; k < under.size(); k++) front->AddText({q.x + pad, q.y + pad + k * line}, color(t.text), under[k].c_str());
}

// The finite elements of a tooth of this pole, three times
void UI::drawTeeth(const MotorPicture& p, const MotorNetwork::State& s, double electric, int pole, int wheel, ImVec2 a, ImVec2 b) {
    const Theme& t = theme_;
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    const float line = ImGui::GetTextLineHeight(), pad = 8 * scale_;
    const auto table = p.table->network->teeth;
    const ToothMesh& m = table->mesh;
    const int nx = m.across, ny = (int)m.y.size() - 1, most = table->positions() - 1;
    // The other half of the movement is the same, seen in a mirror
    double turn = std::remainder(electric, 2 * PI);
    const bool mirror = turn < 0;
    turn = std::fabs(turn) / PI * most;
    const double mmf = s.rotor[wheel] - s.tip[pole];
    const int position = std::clamp((int)std::lround(turn), 0, most), level = table->level(mmf);
    std::vector<glm::vec2> field;
    int shown = position;
    {
        std::lock_guard<std::mutex> lock(teeth_->mutex);
        const std::string key = table->shape.key() + std::to_string(table->most());
        if (teeth_->key != key) { teeth_->key = key; teeth_->fields.clear(); teeth_->job = nullptr; }
        const auto it = teeth_->fields.find({position, level});
        if (it != teeth_->fields.end()) field = it->second;
        else {
            if (!teeth_->job || teeth_->job->done())
                teeth_->job = Background::start([table, keep = teeth_, key, position, level] {
                    auto f = table->field(position, level);
                    std::lock_guard<std::mutex> lock(keep->mutex);
                    if (keep->key == key) keep->fields[{position, level}] = std::move(f);
                    Background::changed();
                }, true);
            // While it is calculated, the nearest one
            int best = 1 << 30;
            for (const auto& [where, f] : teeth_->fields) if (const int far = std::abs(where.first - position) * 2 + std::abs(where.second - level); far < best) { best = far; field = f; shown = where.first; }
        }
    }
    // As tall as its iron
    b.y = std::min(b.y, a.y + 3.4f * pad + 2 * line + (float)((m.y[ny] - m.y[0]) / (2.5 * table->shape.pitch)) * (b.x - a.x - 2 * pad));
    list->AddRectFilled(a, b, color(t.panel, 0.94f), 6 * scale_);
    list->PushClipRect(a, b, true);
    const std::string title = std::string("Between the teeth of a pole ") + (pole % 2 ? "B" : "A");
    list->AddText({a.x + pad, a.y + pad * 0.6f}, color(t.text), title.c_str());
    const std::string note = text("%.0f A across the air of ", mmf) + text("%.3g mm", table->shape.gap * 1e3);
    list->AddText({a.x + pad, b.y - pad * 0.6f - line}, color(t.dimText), note.c_str());
    const ImVec2 c = {a.x + pad, a.y + pad + line}, d = {b.x - pad, b.y - pad - line};
    if ((int)field.size() == nx * ny) {
        // Only the part near the air, in the scale of the drawing
        const double pitch = table->shape.pitch, size = (d.x - c.x) / (2.5 * pitch), middle = (m.y[m.face] + m.y[m.front]) / 2;
        const auto y = [&](double v) { return (c.y + d.y) / 2 - (float)((v - middle) * size); };
        const double left = turn - shown;                    // columns from the drawn position to the real one
        const auto moved = [&](int j) { return j <= m.face ? left : j >= m.front ? 0.0 : left * (m.y[m.front] - m.y[j]) / (m.y[m.front] - m.y[m.face]); };
        const auto x = [&](double column, int j) { const double u = (column + moved(j)) / nx - 0.5; return (c.x + d.x) / 2 + (float)((mirror ? -u : u) * pitch * size); };
        list->PushClipRect(c, d, true);
        const ImDrawListFlags flags = list->Flags;
        list->Flags &= ~ImDrawListFlags_AntiAliasedFill;
        const ImVec2 white = ImGui::GetFontTexUvWhitePixel();
        for (int j = 0; j < ny; j++) {
            if (y(m.y[j]) < c.y || y(m.y[j + 1]) > d.y) continue;
            for (int copy = -2; copy <= 2; copy++) for (int i = 0; i < nx; i++) {
                const double column = i + copy * nx;
                const ImVec2 q0(x(column, j), y(m.y[j])), q1(x(column + 1, j), y(m.y[j])), q2(x(column + 1, j + 1), y(m.y[j + 1])), q3(x(column, j + 1), y(m.y[j + 1]));
                if (std::max(std::max(q0.x, q1.x), std::max(q2.x, q3.x)) < c.x || std::min(std::min(q0.x, q1.x), std::min(q2.x, q3.x)) > d.x) continue;
                list->PrimReserve(6, 4);
                list->PrimQuadUV(q0, q1, q2, q3, white, white, white, white, color(strengthColor(std::min(1.0, glm::length(field[(size_t)j * nx + i]) / FULL))));
            }
        }
        list->Flags = flags;
        // The sides of the iron
        const ImU32 ink = color(t.background(), 0.75f);
        for (const bool rotor : {true, false}) {
            const int wide = rotor ? m.rotor : m.stator, low = rotor ? m.root : m.top, high = rotor ? m.face : m.front;
            const double from = nx / 2 - wide / 2 + (rotor ? shown : 0), to = from + wide;
            for (int copy = -2; copy <= 2; copy++) {
                const double e = copy * nx;
                const ImVec2 corners[] = {{x(to + e - nx, low), y(m.y[low])}, {x(from + e, low), y(m.y[low])}, {x(from + e, high), y(m.y[high])}, {x(to + e, high), y(m.y[high])}, {x(to + e, low), y(m.y[low])}};
                list->AddPolyline(corners, 5, ink, 0, 1.5f * scale_);
            }
        }
        list->PopClipRect();
        for (const auto& [name, at] : {std::pair<const char*, float>{"Stator", c.y + 4 * scale_}, {"Rotor", d.y - line - 4 * scale_}}) list->AddText({c.x + 6 * scale_, at}, IM_COL32(255, 255, 255, 235), name);
    } else list->AddText({c.x + pad, (c.y + d.y) / 2}, color(t.dimText), "Finite elements...");
    list->PopClipRect();
}

// ------------------------------------------------------------------ The graphs

void UI::motorGraphs(const MotorPicture& p, ImVec2 a, ImVec2 b, std::vector<std::string>& under) {
    const Theme& t = theme_;
    const MotorOptions& o = graph.mot;
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    const ImGuiIO& io = ImGui::GetIO();
    const float line = ImGui::GetTextLineHeight(), pad = 8 * scale_, left = area_.x + 74 * scale_, right = (float)(area_.x + area_.width) - 26 * scale_;
    struct Line { const char* name; float Sample::* value; float Sample::* less; double by; glm::vec3 ink; float thick; };
    struct Graph { const char* name; const char* unit; std::vector<Line> lines; };
    const double step = 360.0 / (4 * p.data.teeth);
    const glm::vec3 one = t.palette[0], two = t.palette[2], other = t.palette[1], dim = glm::mix(t.panel, t.text, 0.55f);
    std::vector<Graph> graphs;
    if (o.position) graphs.push_back({"Position", "\xC2\xB0", {{"wanted", &Sample::wanted, nullptr, step, other, 1.4f}, {"rotor", &Sample::position, nullptr, step, one, 1.8f}}});
    if (o.error) graphs.push_back({"Error", "\xC2\xB0", {{"rotor", &Sample::position, &Sample::wanted, step, one, 1.6f}}});
    if (o.current) graphs.push_back({"Current", "A", {{"wanted", &Sample::ra, nullptr, 1, dim, 1.2f}, {"", &Sample::rb, nullptr, 1, dim, 1.2f}, {"coil A", &Sample::ia, nullptr, 1, one, 1.6f}, {"coil B", &Sample::ib, nullptr, 1, two, 1.6f}}});
    if (o.voltage) graphs.push_back({"Voltage", "V", {{"coil A", &Sample::va, nullptr, 1, one, 1.2f}}});
    if (o.torque) graphs.push_back({"Torque", "mN m", {{"", &Sample::torque, nullptr, 1000, one, 1.4f}}});
    if (o.speeds) graphs.push_back({"Speed", "rpm", {{"", &Sample::speed, nullptr, 30 / PI, one, 1.4f}}});
    const double from = motorTo_ > motorFrom_ ? motorFrom_ : 0, to = motorTo_ > motorFrom_ ? motorTo_ : p.seconds;
    const auto px = [&](double time) { return left + (float)((time - from) / (to - from)) * (right - left); };
    list->AddRectFilled(a, b, color(t.panel, 0.94f), 6 * scale_);
    const size_t first = std::upper_bound(p.times.begin(), p.times.end(), from) - p.times.begin(), last = std::lower_bound(p.times.begin(), p.times.end(), to) - p.times.begin();
    const size_t begin = first ? first - 1 : 0, end = std::min(last + 1, p.times.size());
    const float floor = b.y - line - 6 * scale_, tall = (floor - a.y - 4 * scale_) / graphs.size();
    const bool over = !io.WantCaptureMouse && io.MousePos.x > left && io.MousePos.x < right && io.MousePos.y > a.y && io.MousePos.y < b.y;
    const double pointed = from + (io.MousePos.x - left) / (right - left) * (to - from);
    const size_t mouse = std::min<size_t>(std::max<ptrdiff_t>(std::upper_bound(p.times.begin(), p.times.end(), pointed) - p.times.begin() - 1, 0), p.times.size() - 1);
    // The time
    const double each = niceStep((to - from) / std::max(1.0f, (right - left) / (90 * scale_))), size = to < 1e-3 ? 1e6 : to < 2 ? 1e3 : 1;
    const char* const unit = size == 1e6 ? "us" : size == 1e3 ? "ms" : "s";
    const int digits = std::clamp((int)std::ceil(-std::log10(each * size) - 1e-9), 0, 6);
    for (double k = std::ceil(from / each - 1e-9); k * each <= to * (1 + 1e-12); k++) {
        const float x = px(k * each);
        char name[40];
        std::snprintf(name, sizeof name, "%.*f", digits, k * each * size + 0.0);
        list->AddLine({x, a.y + 4 * scale_}, {x, floor}, color(t.text, 0.08f), scale_);
        const float wide = ImGui::CalcTextSize(name).x;
        if (x + wide / 2 < right - ImGui::CalcTextSize(unit).x - 6 * scale_) list->AddText({x - wide / 2, floor + 2 * scale_}, color(t.dimText), name);
    }
    list->AddText({right - ImGui::CalcTextSize(unit).x, floor + 2 * scale_}, color(t.dimText), unit);
    for (size_t g = 0; g < graphs.size(); g++) {
        const float top = a.y + 4 * scale_ + g * tall, up = top + line + 4 * scale_, down = top + tall - 5 * scale_;
        double low = INFINITY, high = -INFINITY;
        for (const Line& l : graphs[g].lines) for (size_t k = begin; k < end; k++) { const double v = (p.samples[k].*l.value - (l.less ? p.samples[k].*l.less : 0)) * l.by; low = std::min(low, v); high = std::max(high, v); }
        if (!(high - low > 1e-9)) { low -= 0.5; high += 0.5; }
        const double room = 0.04 * (high - low);
        low -= room; high += room;
        const auto py = [&](double v) { return down - (float)((v - low) / (high - low)) * (down - up); };
        if (g) list->AddLine({a.x + pad, top}, {b.x - pad, top}, color(t.text, 0.15f), scale_);
        list->AddText({a.x + pad, top + 2 * scale_}, color(t.text), (std::string(graphs[g].name) + ", " + graphs[g].unit).c_str());
        // Two numbers or three
        double space = niceStep((high - low) / std::max(1.0f, (down - up) / (1.25f * line)));
        std::vector<double> numbers;
        for (double k = std::ceil(low / space); k * space <= high; k++) numbers.push_back(k * space + 0.0);
        if (numbers.size() < 2) {                                   // the 0, and the last round number of each side
            space /= 5;
            numbers = {std::ceil(low / space) * space + 0.0, std::floor(high / space) * space + 0.0};
            if (low < 0 && high > 0) numbers.push_back(0);
        }
        const int places = std::clamp((int)std::ceil(-std::log10(space) - 1e-9), 0, 6);
        for (const double v : numbers) {
            char name[40];
            std::snprintf(name, sizeof name, "%.*f", places, v);
            list->AddLine({left, py(v)}, {right, py(v)}, color(t.text, v == 0 ? 0.28f : 0.10f), scale_);
            if (v == 0 || std::fabs(py(v) - py(0)) > 0.9f * line || low > 0 || high < 0) list->AddText({left - 6 * scale_ - ImGui::CalcTextSize(name).x, py(v) - line / 2}, color(t.dimText), name);
        }
        float at = right - 6 * scale_;
        for (size_t k = graphs[g].lines.size(); k-- > 0;) if (const Line& l = graphs[g].lines[k]; *l.name) { at -= ImGui::CalcTextSize(l.name).x; list->AddText({at, top + 2 * scale_}, color(l.ink), l.name); at -= 12 * scale_; }
        list->PushClipRect({left, up - 2}, {right, down + 2}, true);
        for (const Line& l : graphs[g].lines) {
            // In each pixel, the largest and the smallest values
            std::vector<ImVec2> points;
            const auto value = [&](size_t k) { return (p.samples[k].*l.value - (l.less ? p.samples[k].*l.less : 0)) * l.by; };
            for (size_t k = begin; k < end;) {
                const float x = px(p.times[k]);
                size_t q = k, least = k, most = k;
                for (; q < end && px(p.times[q]) < x + 1; q++) { if (value(q) < value(least)) least = q; if (value(q) > value(most)) most = q; }
                points.push_back({x, py(value(std::min(least, most)))});
                if (least != most) points.push_back({x + 0.5f, py(value(std::max(least, most)))});
                k = std::max(q, k + 1);
            }
            list->AddPolyline(points.data(), (int)points.size(), color(l.ink), 0, l.thick * scale_);
        }
        list->PopClipRect();
        if (over) for (const Line& l : graphs[g].lines) {
            if (!*l.name && &l != &graphs[g].lines[0]) continue;
            const double v = (p.samples[mouse].*l.value - (l.less ? p.samples[mouse].*l.less : 0)) * l.by;
            under.push_back(std::string(graphs[g].name) + (graphs[g].lines.size() > 1 ? std::string(", ") + l.name : "") + ": " + text("%.4g ", v) + graphs[g].unit);
        }
    }
    if (over) { under.insert(under.begin(), "t = " + withUnit(p.times[mouse], "s", 5)); list->AddLine({io.MousePos.x, a.y + 4 * scale_}, {io.MousePos.x, floor}, color(t.text, 0.3f), scale_); }
    if (simTime_ >= from && simTime_ <= to) list->AddLine({px(simTime_), a.y + 4 * scale_}, {px(simTime_), floor}, color(t.text, 0.7f), 1.4f * scale_);
    if (p.times.back() < to) list->AddRectFilled({std::max(px(p.times.back()), left), a.y + 4 * scale_}, {right, floor}, color(t.panel, 0.6f));
}

void UI::motorCurves(const MotorPicture& p, ImVec2 a, ImVec2 b, std::vector<std::string>& under) {
    const Theme& t = theme_;
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    const ImGuiIO& io = ImGui::GetIO();
    const float line = ImGui::GetTextLineHeight(), pad = 12 * scale_;
    const auto chart = [&](ImVec2 a, ImVec2 b, const std::string& title, const char* across, const char* unit, const char* high, const std::vector<const MotorPicture::Curve*>& curves, bool zero) {
        list->AddRectFilled(a, b, color(t.panel, 0.94f), 6 * scale_);
        list->AddText({a.x + pad, a.y + pad * 0.7f}, color(t.text), (title + ", " + high).c_str());
        double x0 = INFINITY, x1 = -INFINITY, y0 = zero ? 0 : INFINITY, y1 = -INFINITY;
        for (const auto* c : curves) for (size_t k = 0; k < c->x.size(); k++) if (std::isfinite(c->y[k])) { x0 = std::min(x0, c->x[k]); x1 = std::max(x1, c->x[k]); y0 = std::min(y0, c->y[k]); y1 = std::max(y1, c->y[k]); }
        if (!(x1 > x0)) return;
        if (zero) x0 = 0;
        if (!(y1 - y0 > 1e-12)) { y0 -= 1; y1 += 1; }
        const double room = 0.05 * (y1 - y0);
        if (!zero) y0 -= room;
        y1 += room;
        const ImVec2 c = {a.x + 74 * scale_, a.y + 2 * pad + 2.4f * line}, d = {b.x - 2 * pad, b.y - pad - 1.4f * line};
        if (d.x - c.x < 60 * scale_ || d.y - c.y < 40 * scale_) return;
        const auto px = [&](double v) { return c.x + (float)((v - x0) / (x1 - x0)) * (d.x - c.x); };
        const auto py = [&](double v) { return d.y - (float)((v - y0) / (y1 - y0)) * (d.y - c.y); };
        for (const bool vertical : {false, true}) {
            const double low = vertical ? y0 : x0, top = vertical ? y1 : x1, space = niceStep((top - low) / std::max(1.0f, (vertical ? d.y - c.y : d.x - c.x) / ((vertical ? 38 : 90) * scale_)));
            const int places = std::clamp((int)std::ceil(-std::log10(space) - 1e-9), 0, 6);
            for (double k = std::ceil(low / space - 1e-9); k * space <= top * (1 + 1e-12) + 1e-12; k++) {
                char name[40];
                std::snprintf(name, sizeof name, "%.*f", places, k * space + 0.0);
                const float wide = ImGui::CalcTextSize(name).x;
                const ImU32 ink = color(t.text, k == 0 ? 0.35f : 0.10f);
                if (vertical) { list->AddLine({c.x, py(k * space)}, {d.x, py(k * space)}, ink, scale_); list->AddText({c.x - 6 * scale_ - wide, py(k * space) - line / 2}, color(t.dimText), name); }
                else { list->AddLine({px(k * space), c.y}, {px(k * space), d.y}, ink, scale_); list->AddText({px(k * space) - wide / 2, d.y + 3 * scale_}, color(t.dimText), name); }
            }
        }
        list->AddText({d.x - ImGui::CalcTextSize(across).x, d.y + 3 * scale_ - 1.3f * line}, color(t.dimText), across);
        float at = c.x;
        for (size_t k = 0; k < curves.size(); k++) {
            const auto& q = *curves[k];
            const glm::vec3 ink = t.palette[q.color];
            std::vector<ImVec2> points;
            const auto send = [&] { if (points.size() > 1) list->AddPolyline(points.data(), (int)points.size(), color(ink), 0, 2 * scale_); points.clear(); };
            for (size_t i = 0; i < q.x.size(); i++) {
                if (!std::isfinite(q.y[i])) { send(); continue; }
                const ImVec2 v = {px(q.x[i]), py(q.y[i])};
                if (q.dots) { list->AddCircleFilled(v, 5.5f * scale_, color(t.panel)); list->AddCircleFilled(v, 4 * scale_, color(ink)); } else points.push_back(v);
            }
            send();
            if (k && curves[k - 1]->name == q.name) continue;                    // the currents of both coils have one name
            const float wide = ImGui::CalcTextSize(q.name.c_str()).x;
            if (q.dots) list->AddCircleFilled({at + 5 * scale_, a.y + pad * 0.7f + 1.9f * line}, 4 * scale_, color(ink)); else list->AddLine({at, a.y + pad * 0.7f + 1.9f * line}, {at + 14 * scale_, a.y + pad * 0.7f + 1.9f * line}, color(ink), 2 * scale_);
            list->AddText({at + 20 * scale_, a.y + pad * 0.7f + 1.4f * line}, color(t.text), q.name.c_str());
            at += wide + 40 * scale_;
        }
        if (io.WantCaptureMouse || io.MousePos.x < c.x || io.MousePos.x > d.x || io.MousePos.y < c.y || io.MousePos.y > d.y) return;
        const double x = x0 + (io.MousePos.x - c.x) / (d.x - c.x) * (x1 - x0);
        list->AddLine({io.MousePos.x, c.y}, {io.MousePos.x, d.y}, color(t.text, 0.3f), scale_);
        under.push_back(text("%.5g ", x) + unit);
        for (const auto* q : curves) {
            size_t near = 0;
            for (size_t i = 1; i < q->x.size(); i++) if (std::fabs(q->x[i] - x) < std::fabs(q->x[near] - x)) near = i;
            if (q->dots && std::fabs(px(q->x[near]) - io.MousePos.x) > 12 * scale_) continue;
            // Between two points of the curve
            double y = q->y[near];
            if (!q->dots) { const size_t i = std::min(q->x.size() - 2, x < q->x[near] && near ? near - 1 : near); y = q->y[i] + (q->y[i + 1] - q->y[i]) * std::clamp((x - q->x[i]) / (q->x[i + 1] - q->x[i]), 0.0, 1.0); }
            if (std::isfinite(y)) under.push_back(q->name + ": " + text("%.4g", y));
        }
    };
    std::vector<const MotorPicture::Curve*> all;
    for (const auto& c : p.curves) all.push_back(&c);
    const int look = p.request.options.look;
    if (look == MotorOptions::Angle) chart(a, b, "Torque of the rotor when it is turned by hand", "degrees of the shaft", "degrees", "N m", all, false);
    else if (look == MotorOptions::Speed) chart(a, b, "Largest torque at each speed, with " + text("%.3g V", p.request.options.V) + " and " + text("%.3g A", p.request.options.A), "full steps for each second", "steps/s", "N m", all, true);
    else {
        // First the errors, and then two currents for each shape
        const size_t shapes = all.size() / 3;
        const float middle = (a.y + b.y) / 2;
        chart(a, {b.x, middle - 4 * scale_}, "Current of both coils", "u, degrees. 90 are a full step", "degrees of u", "A", {all.begin() + shapes, all.end()}, false);
        chart({a.x, middle + 4 * scale_}, b, "Where the rotor stops, minus where it should", "u, degrees", "degrees of u", "degrees of the shaft", {all.begin(), all.begin() + shapes}, false);
    }
}
