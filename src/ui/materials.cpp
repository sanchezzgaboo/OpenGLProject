// The part of the interface that is only for the pieces of a material: their options, the results and the colors of the field
#include "ui/ui.h"
#include "ui/tools.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

using Complex = std::complex<double>;
static const double PI = 3.14159265358979323846;

static std::string text(const char* format, double v) { char t[60]; std::snprintf(t, sizeof t, format, v); return t; }
static std::string degrees(double v) { return text("%.4g", v) + " \xC2\xB0""C"; }
static std::string complexUnit(Complex z, const char* unit) {
    const double size = std::abs(z);
    const std::string all = withUnit(size, unit, 4);
    if (std::fabs(z.imag()) < 1e-6 * size) return withUnit(z.real(), unit, 4);
    return all + " at " + text("%.3g", std::arg(z) * 180 / PI) + "\xC2\xB0";
}

void UI::askMaterials(double seconds) {
    if (smoky()) {
        if (graph.mat.stage != MaterialOptions::Build) graph.mat.stage = MaterialOptions::Field;
        materials_.clear(); painting_ = nullptr; materialNow_ = nullptr; materialFrame_ = -1; materialMovie_.clear();
        solids_.clear(); solidNow_ = nullptr; looks_.clear();
        gasModel();
        askGas(seconds);
        return;
    }
    // The regions of inequalities need the mesh to be drawn, also while the parts are built
    const bool regions = std::any_of(graph.expressions.begin(), graph.expressions.end(), [](const Expression& e) { return e.visible && e.piece && !e.part; });
    if (graph.mat.space || (graph.mat.stage == MaterialOptions::Build && !regions)) {
        painting_ = nullptr; materialNow_ = nullptr; materialFrame_ = -1;
        if (graph.mat.space) { materials_.clear(); askSolids(); }
        else if (fitMaterials_) fitParts();
        return;
    }
    const bool fresh = materials_.receive();
    const MaterialRequest r = graph.pieces();
    if (r.pieces.empty()) { materials_.clear(); painting_ = nullptr; materialNow_ = nullptr; return; }
    materials_.ask(r);
    bool another = false;                        // moment
    if (graph.mat.bends()) another = bendingNow(seconds, fresh);
    else if (fresh || !materials_.now() || !materials_.now()->movie) { materialNow_ = materials_.now(); bentNow_ = nullptr; }
    if (const auto all = materials_.now(); !graph.mat.bends() && all && all->movie && !all->movie->frames.empty() && all->movie->base) {
        const FemMovie& m = *all->movie;
        const std::string key = r.key();
        if (key != materialMovie_) { materialMovie_ = key; materialHigh_ = 0; materialSpacing_ = 0; if (!simStill_) simTime_ = 0; }
        if (simPlaying_) {
            simTime_ += std::min(seconds, 0.1) * m.seconds / 8;
            if (simTime_ > m.frames.back()->time) simTime_ = m.finished ? 0 : m.frames.back()->time;
        }
        simTime_ = std::clamp(simTime_, 0.0, m.seconds);
        const int k = m.nearest(simTime_);
        another = k != materialFrame_ || fresh;
        if (another) { materialFrame_ = k; auto now = std::make_shared<MaterialPicture>(*all); now->solution = m.at(k); materialNow_ = now; }
        if (fresh) for (const auto& f : m.frames) {              // the same number of lines at the strongest moment, and fewer in the other ones
            double low = 1e300, high = -1e300;
            for (size_t i = 0; i < f->value.size(); i++) { const double v = f->value[i] * (m.base->problem.axial ? 2 * PI * m.base->mesh->points[i].x * m.base->problem.unit : 1); low = std::min(low, v); high = std::max(high, v); }
            materialSpacing_ = std::max(materialSpacing_, (high - low) / 24);
        }
    }
    const auto p = materialNow_;
    if (!p || !p->error.empty() || !p->solution || p->request.options.study != graph.mat.study) { painting_ = nullptr; return; }
    const MaterialOptions& o = graph.mat;
    const bool wave = o.study == FemProblem::Wave;
    if (fitMaterials_ && o.bends() && bentNow_ && (fresh || !materials_.job())) {
        // All that is solid, and the floor
        fitMaterials_ = false;
        glm::dvec2 a(1e300), b(-1e300);
        const Mesh& m = *bentNow_->mesh;
        for (const auto& t : m.triangles) if (t.region >= 0) for (const int v : t.v) {
            const glm::dvec2 q = m.points[v], now = o.large && !o.vibrates && (size_t)v < bentNow_->moved.size() ? q + bentNow_->moved[v] / bentNow_->problem.unit : q;
            a = glm::min(a, glm::min(q, now)); b = glm::max(b, glm::max(q, now));
        }
        if (o.evolves && std::isfinite(o.floor)) { a.y = std::min(a.y, o.floor); b.y = std::max(b.y, o.floor); }
        if (o.round) a.x = -b.x;
        const bool below = o.evolves && o.plot;
        const double tall = (b.y - a.y) * (below ? 1.75 : 1.25), wide = (b.x - a.x) * 1.35, least = 0.35 * std::max(b.x - a.x, b.y - a.y);
        view2D.unitsPerPixel = glm::dvec2(std::max(std::max(tall, least) / std::max((double)area_.height, 200.0), std::max(wide, least) / std::max((double)area_.width - 60 * scale_, 200.0)));
        view2D.center = (a + b) * 0.5 - glm::dvec2(0, below ? 0.2 * (b.y - a.y) * 1.25 + 0.1 * view2D.unitsPerPixel.y * area_.height : 0);
    }
    if (fitMaterials_ && fresh) {
        fitMaterials_ = false;
        const Mesh& m = *p->solution->mesh;
        const bool below = o.moves() && o.plot;              // the graph needs its place
        const double half = m.radius * (wave ? 1.3 : below ? 0.95 : o.bends() ? 0.85 : 0.72);
        view2D.center = m.center + glm::dvec2(p->solution->problem.axial ? half * 0.8 : 0, below ? -0.25 * half : 0);
        view2D.unitsPerPixel = glm::dvec2(2 * half / std::max(std::min(area_.width, area_.height), 200));
    }
    if (o.stage == MaterialOptions::Build) { painting_ = nullptr; return; }
    const bool moves = wave ? o.show == 0 : o.moving && p->solution->problem.frequency > 0 && (wave || o.study == FemProblem::Magnetic);
    if (moves) antennaPhase_ = simStill_ ? simTime_ * 2 * PI : std::fmod(antennaPhase_ + std::min(seconds, 0.1) * PI, 2 * PI);
    const bool mesh = o.stage == MaterialOptions::Elements;
    const std::string look = std::to_string(mesh) + std::to_string(o.show) + std::to_string(o.lines) + std::to_string(moves) + ' ' + std::to_string(o.top);
    if (!fresh && !another && (wave || !moves) && look == paintingLook_ && painting_) return;
    paintingLook_ = look;
    const auto next = paint(*p, mesh ? 2 : o.bends() && o.vibrates ? 1 : o.show, o.lines && !mesh, moves && !wave ? antennaPhase_ : NAN);
    next->wire = mesh;
    if (p->movie && !o.bends()) {
        if (next->spacing > 0) next->spacing = materialSpacing_;
        if (o.study == FemProblem::Heat && o.show == 0) {         // the limits of all the time
            next->low = 1e300; next->high = -1e300;
            for (const auto& f : p->movie->frames) for (const auto& q : f->parts) if (q.area > 0) { next->low = std::min(next->low, q.coldest); next->high = std::max(next->high, q.hottest); }
            if (!(next->high > next->low)) next->high = next->low + 1;
        }
    }
    // The colors change their scale only when the field is quite different, so they do not jump while a slider plays
    const std::string kind = std::to_string(document_) + ' ' + std::to_string(o.study) + std::to_string(o.bends() && o.vibrates ? 1 : o.show) + std::to_string(moves || (o.bends() && o.vibrates));
    if (o.bends() && o.vibrates) next->high = 1;
    if (next->mean || next->both) {
        if (kind == materialKind_ && materialHigh_ > 0 && next->high <= materialHigh_ && (p->movie || p->bending || next->high > 0.55 * materialHigh_)) next->high = materialHigh_;
        materialHigh_ = next->high;
        if (next->both) next->low = -next->high;
    } else materialHigh_ = 0;
    if (o.top > 0 && !mesh && (o.show < 2 || o.bends())) { if (next->both) { next->low = -o.top; next->high = o.top; } else if (o.top > next->low) next->high = o.top; }
    materialKind_ = kind;
    painting_ = next;
}

void UI::materialsPanel(float width) {
    MaterialOptions& o = graph.mat;
    if (o.stage == MaterialOptions::Circuit && (!o.space || o.study != FemProblem::Magnetic)) o.stage = MaterialOptions::Field;
    const float pad = 10 * scale_, gap = 6 * scale_;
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
    const auto label = [&](const char* t) { if (*t) row_ = t; ImGui::SetCursorPosX(pad); ImGui::AlignTextToFramePadding(); rowName("Materials", t); ImGui::SameLine(pad + 72 * scale_); };
    const auto word = [&](const char* t) { ImGui::SameLine(0, gap); ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("%s", t); ImGui::SameLine(0, gap); };
    const auto after = [&](const char* t) { ImGui::SameLine(0, gap); ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("%s", t); };
    const auto rest = [&](float most) { return std::clamp(width - ImGui::GetCursorPosX() - pad, 30 * scale_, most * scale_); };
    const bool magnetic = o.study == FemProblem::Magnetic, electric = o.study == FemProblem::Electric, heat = o.study == FemProblem::Heat, wave = o.study == FemProblem::Wave, air = o.study == FemProblem::Air, gas = o.study == FemProblem::Gas, bends = o.bends();
    const float small = 2 * scale_;
    const bool space = o.space, building = o.stage == MaterialOptions::Build, elements = o.stage == MaterialOptions::Elements, results = o.stage == MaterialOptions::Field, circuit = o.stage == MaterialOptions::Circuit;
    ImGui::SetCursorPosY(ImGui::GetCursorPosY() + 4 * scale_);
    label("View");
    if (choice("2D cut", !o.space, "What a plane finds of the parts, as if it were the same along all of z. It is fast, and it has all the studies. In 3D the air and the fields also go around the parts, so the results are not the same") && o.space) { if (air) airWay(FemProblem::Gas, false); o.space = graph.is3D = false; fitMaterials_ = true; }
    ImGui::SameLine(0, small);
    if (choice("3D", o.space, "The whole parts, with their depth. The magnetic field of the coils and magnets, the currents that are induced, the heat, waves, and the air that moves around them") && !o.space) {
        if (o.study == FemProblem::Electric || o.bends()) { o.study = FemProblem::Magnetic; o.show = 0; }
        o.space = graph.is3D = true; fitMaterials_ = true;
    }
    const bool turns = o.round && !wave;
    if (!o.space && !turns && std::any_of(graph.expressions.begin(), graph.expressions.end(), [](const Expression& e) { return e.visible && e.part; })) {
        label("Cut at");
        ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("z ="); ImGui::SameLine(0, gap);
        textBox(0, "cutat", o.cutAt, "0", 60 * scale_, "Place of the plane that is seen, in units of the drawing. It can be the name of a slider");
        for (const Expression& e : graph.expressions) if (e.visible && e.part && !e.sections.empty() && !e.note.empty()) { ImGui::SetCursorPosX(pad); ImGui::PushTextWrapPos(width - pad); ImGui::TextDisabled("%s", e.note.c_str()); ImGui::PopTextWrapPos(); }
        std::string gone;
        int many = 0;
        for (size_t i = 0; i < graph.expressions.size(); i++) if (const Expression& e = graph.expressions[i]; e.visible && e.part && e.sections.empty()) { gone += (many++ ? ", " : "") + std::to_string(i + 1); }
        if (many) { ImGui::SetCursorPosX(pad); ImGui::PushTextWrapPos(width - pad); ImGui::TextDisabled("It does not go through the %s %s, so %s not in this calculation.", many > 1 ? "lines" : "line", gone.c_str(), many > 1 ? "they are" : "it is"); ImGui::PopTextWrapPos(); }
    }
    label("Step");
    static const char* const steps[] = {"1 Build", "2 Mesh", "3 Field", "4 Circuit"}, * const doing[] = {"Put the cores, the coils and the magnets, and write their sizes. Nothing is calculated yet",
        "The space is divided in small pieces, that are smaller where the field changes more", "The field that these parts have, and what can be measured in it",
        "The circuit of a transformer or an inductor: its resistances, its inductances and what the core loses, to use it in another program"};
    for (int i = 0; i < (space && magnetic ? 4 : 3); i++) {
        if (gas && i == MaterialOptions::Elements) continue;
        if (i) ImGui::SameLine(0, small);
        if (choice(gas && i ? "2 Smoke" : bends && i == 2 ? "3 Result" : steps[i], o.stage == i, gas && i ? "The air that moves around these parts. It is calculated only when you ask for it, and it is saved as a film" : doing[i])) o.stage = i;
    }
    ImGui::SetCursorPosX(pad);
    ImGui::PushTextWrapPos(width - pad);
    static const char* const now[2][4] = {{"Add parts and write their sizes. Drag a part to move it, and its blue points to change it.", "Each triangle has a simple formula for the field. All of them together are the finite elements (FEM).", "The field that satisfies the equations in all the triangles at the same time.", ""},
        {"Add parts and write their sizes. In the 2D cut they can also be moved with the mouse.", "The parts and the air are divided in bricks. The field is calculated at their corners.", "The field that satisfies the equations in all the bricks at the same time.", "What these parts are for a circuit, from their field. The first winding needs a source, and the second one can have a load."}};
    ImGui::TextDisabled("%s", bends && results ? "How the pieces bend. The ones that touch are joined, as if they were glued. Choose what holds them, and write their forces." : gas && !building ? "The equations of Navier and Stokes for a gas that can be compressed. The film is calculated once, and then it is played." : now[space][o.stage]);
    ImGui::PopTextWrapPos();
    if (building) {
        label("Add");
        static const char* const parts[][3] = {{"Core", "core", "Iron with a window for the wire: closed, E, U or a pot"}, {"Coil", "coil", "Turns of wire. It goes to the first free leg of a core"}, {"Magnet", "magnet", "A block of neodymium"},
            {"Block", "block", "A block of any material"}, {"Cylinder", "cylinder", "A bar or a ring of any material"}, {"Heat sink", "sink", "A plate with fins"}, {"Room", "room", "Walls, a floor and a ceiling. Blocks of air open its doors and windows"}, {"Fan", "fan", "Air that is moved with a known speed, for the study Smoke"}};
        for (int i = 0; i < 8; i++) {
            if (i) ImGui::SameLine(0, small);
            if (i && ImGui::GetCursorPosX() + ImGui::CalcTextSize(parts[i][0]).x + 16 * scale_ > width - pad) { ImGui::NewLine(); label(""); }
            if (choice(parts[i][0], false, parts[i][2])) build(parts[i][1]);
        }
        label("");
        if (ImGui::Button("Ready-made...")) ImGui::OpenPopup("readymade");
        tooltip("All the parts of a device, that can be changed later");
        if (ImGui::BeginPopup("readymade")) {
            for (const auto& [name, id] : {std::pair<const char*, const char*>{"Transformer", "transformer"}, {"Transformer with its wire gauges", "mains"}, {"Inductor with a gap", "inductor"}, {"Inductor with its wire gauge", "choke"}, {"Solenoid with a plunger", "solenoid"}, {"Toroid", "toroid"}, {"Heat sink with a fan", "cooler"}, {"House", "house"}, {"Dart", "dart"}}) if (ImGui::MenuItem(name)) build(id);
            ImGui::EndPopup();
        }
    }
    if (!elements) label("Study");
    static const char* const studies[] = {"Magnetic", "Electric", "Heat", "Waves", "Smoke"}, * const about[] = {"The field of currents and magnets, with iron that saturates and currents that are induced", "The field of metals with a voltage, and of insulators", "The temperature, with the heat of the currents of the magnetic study", "Light or radio waves of one frequency, with their reflections, in metals and insulators", "Air that moves around and inside of the parts, with the equations of Navier and Stokes: smoke, wind, fans, flames and shock waves, the heat that it takes from the parts, and its forces"};
    if (!elements) for (int i = 0; i < 5; i++) {
        if (space && i == FemProblem::Electric) continue;
        if (i) ImGui::SameLine(0, 2 * scale_);
        if (i && ImGui::GetCursorPosX() + ImGui::CalcTextSize(studies[i]).x + 16 * scale_ > width - pad) { ImGui::NewLine(); label(""); }
        const bool smoke = i == FemProblem::Air;
        if (choice(studies[i], smoke ? o.airy() : o.study == i || (space && i == FemProblem::Magnetic && electric), about[i]) && !(smoke && o.airy())) { o.study = smoke ? (int)FemProblem::Gas : i; o.show = smoke && gasHeats(graph.pieces()) ? (int)GasView::Heat : 0; o.scale.clear(); if (space || smoke) fitMaterials_ = true; }
    }
    if (!elements && !space) {
        ImGui::SameLine(0, 2 * scale_);
        if (ImGui::GetCursorPosX() + ImGui::CalcTextSize("Solids").x + 16 * scale_ > width - pad) { ImGui::NewLine(); label(""); }
        if (choice("Solids", bends, "How the pieces bend with their weight, forces, heat, magnets or voltages: their stresses, how they vibrate, and how they move") && !bends) { o.study = FemProblem::Solid; o.show = 0; o.scale.clear(); }
    }
    if (o.airy() && !elements) {
        label("Result");
        static const char* const ways[] = {"Film", "Final state", "Hours"}, * const why[] = {"Each moment of the air, with its whirls, its smoke and its sound, and the temperature of the parts. It uses the complete equations, for a gas that can be compressed. It is calculated once, and it is saved",
            "How the air and the temperatures are after a very long time. It is ready in much less time than a film, but it is for air that is much slower than the sound, and small whirls are only a formula", "How it becomes hot or cold in minutes or hours, that are too long for a film. It is for air that is much slower than the sound, and small whirls are only a formula"};
        for (int i = 0; i < 3; i++) {
            if (i) ImGui::SameLine(0, small);
            ImGui::BeginDisabled(i && !space);
            if (choice(ways[i], i ? air && o.evolves == (i == 2) : gas, i && !space ? "Only in 3D" : why[i])) airWay(i ? FemProblem::Air : FemProblem::Gas, i == 2);
            ImGui::EndDisabled();
        }
    }

    if (gas) { gasPanel(width); ImGui::PopStyleVar(); return; }
    if (results || circuit) section("What is calculated", "Each change here calculates it again", width);
    if (elements) {}
    else if (space) {
        label("1 unit");
        static const char* const lengths[] = {"m", "cm", "mm"};
        for (int i = 0; i < 3; i++) { if (i) ImGui::SameLine(0, small); if (choice(lengths[i], o.unit == i, "How long 1 is in the drawing. A thing of 1 cm and one of 1 m do not have the same field, heat or wind")) o.unit = i; }
    } else {
    label("Shape");
    if (bends) {
        if (choice("Plate", !o.round && !o.thick, "It is thin along z, and nothing pushes its two faces, as a piece cut from a sheet")) o.round = o.thick = false;
        ImGui::SameLine(0, 2 * scale_);
        if (choice("Long", !o.round && o.thick, "It is very long along z, as a wall, a pipe or a rail. It cannot become thicker along z")) { o.round = false; o.thick = true; }
    } else
    if (!wave && choice("Long", !o.round, "The drawing is a cut, and it is the same along z")) o.round = false;
    if (!wave) ImGui::SameLine(0, 2 * scale_);
    if (!wave && choice("Round", o.round, "The drawing turns around the axis y, as in a coil or a pot. Only the side x > 0 is used")) o.round = true;
    if (!wave) ImGui::SameLine(0, gap);
    ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("1 unit"); ImGui::SameLine(0, gap);
    static const char* const units[] = {"m", "cm", "mm"};
    if (choice(units[o.unit], false, "How long 1 is in the drawing. Click to change it between m, cm and mm")) o.unit = (o.unit + 1) % 3;
    if (!o.round && !wave) {
        word("Depth");
        textBox(0, "depth", o.depth, o.length > 0 && o.depth.empty() ? text("%.4g", o.length).c_str() : "1 m", rest(60), "Length along z, in units of the graph. If it is empty, it is the one of the largest core, and without a core the results are for each metre");
    }
    }

    if (wave && results) {
        label("Frequency");
        textBox(0, "frequency", o.frequency, "1e9", rest(70), "In Hz. The wave has 30 cm at 1e9. It can be the name of a slider");
        after("Hz");
        after(("wave of " + withUnit(299792458.0 / o.hertz, "m", 3)).c_str());
        if (space) { ImGui::SameLine(0, gap); if (choice("Moving", o.moving, "The field at each moment, very slowly. If not, the largest one at each place")) o.moving = !o.moving; }
        label("Arrives");
        textBox(0, "arrives", o.arrives, o.strength != 0 && o.arrives.empty() ? "1" : "0", 50 * scale_, "Strength of a flat wave that comes from far away. If it is empty and no piece has a current, it is 1");
        word("V/m towards");
        textBox(0, "direction", o.direction, "0", rest(50), "Direction where it goes, in degrees: 0 is to the right and 90 is up");
        after("\xC2\xB0");
        label("Field E");
        if (choice("Along z", !o.flat, "The electric field goes in and out of the screen, and the magnetic one is in the plane. It is zero at a metal")) o.flat = false;
        ImGui::SameLine(0, 2 * scale_);
        if (choice("In the plane", o.flat, "The electric field is in the plane and the magnetic one goes in and out of the screen. The currents of the pieces are then small loops, in volts")) o.flat = true;
    }
    if ((magnetic || heat) && (results || circuit)) {
        label("Frequency");
        textBox(0, "frequency", o.frequency, "0", rest(70), "Of all the currents, in Hz. The values are the largest ones of each turn. It can be the name of a slider");
        after("Hz");
        if (circuit && o.hertz > 0) {
            label("Voltage");
            if (choice("Sine", !o.square, "The source is a sine, as in a wall")) o.square = false;
            ImGui::SameLine(0, small);
            if (choice("Square", o.square, "The source is positive, zero, negative and zero, as in a converter. Its value is the one of the winding")) o.square = true;
            if (o.square) { word("on for"); textBox(0, "pulse", o.pulse, "100", 46 * scale_, "Part of each half turn when there is a voltage. 100 is a square wave without zeros"); after("%"); }
        }
        const bool still = !o.evolves;
        if (circuit) {}
        else if (magnetic && o.hertz > 0 && still) ImGui::SameLine(0, gap);
        if (!circuit && magnetic && o.hertz > 0 && still && choice("Moving", o.moving, "The field at each moment, very slowly. If not, the largest one at each place")) o.moving = !o.moving;
    }
    if (air && results) {
        label("Wind");
        textBox(0, "arrives", o.arrives, "0", 46 * scale_, "Its speed, far from the parts. With 0 the air only moves because of the fans and of the heat. It can be the name of a slider");
        word("m/s towards");
        textBox(0, "direction", o.direction, "0", rest(46), "Direction where it goes, in degrees: 0 is to the right and 90 is up");
        after("\xC2\xB0");
        label("Air");
        textBox(0, "air", o.air, "20", 46 * scale_, "Temperature of the air that comes from outside");
        after("\xC2\xB0""C");
        label("Sun");
        textBox(0, "sun", o.sun, "0", 46 * scale_, "Its power on something that faces it, 0 to 1000 W/m\xC2\xB2. On a clear day about 900. It goes through glass, and the heat inside does not");
        word("W/m\xC2\xB2 at");
        textBox(0, "high", o.high, "45", 36 * scale_, "Degrees over the horizon. 90 is just above");
        word("from");
        textBox(0, "from", o.from, "0", rest(46), "Where it is, in degrees seen from above: 0 is at the right (x) and 90 at the front (z)");
        after("\xC2\xB0");
        label("Swirls");
        static const char* const models[] = {"None", "Rooms", "Near walls"}, * const how[] = {"Only what the bricks can see. For small things and slow air", "A formula for the air of buildings (Chen and Xu, 1998)", "From the distance to the walls, for electronics and for wind around things (LVEL of Agonafer, Gan-Li and Spalding, 1996)"};
        for (int i = 0; i < 3; i++) { if (i) ImGui::SameLine(0, small); if (choice(models[i], o.airModel() == i, how[i])) o.swirls = i; }
    }
    if ((magnetic || heat || air) && results) {
        if (!air || o.evolves) label("Time");
        if (!air && choice("Steady", !o.evolves, magnetic ? "One result: the one of a constant current, or of one frequency" : "The temperature after a very long time")) o.evolves = false;
        if (!air) ImGui::SameLine(0, 2 * scale_);
        if (!air && choice("In time", o.evolves, magnetic ? "All that happens since the sources are connected. The iron saturates at each moment, and the voltages and currents can be formulas with t, such as 24 {mod(t, 0.001) < 0.0005}" : "How it becomes hot or cold, since the beginning")) { o.evolves = true; simPlaying_ = true; simStill_ = false; }
        if (o.evolves) {
            if (!air) word("for");
            char usual[30];
            std::snprintf(usual, sizeof usual, "%.3g", o.lapse);
            textBox(0, "span", o.span, usual, 56 * scale_, "Seconds that are calculated");
            word("s in");
            textBox(0, "steps", o.steps, "auto", rest(44), "Number of steps. More of them are slower and more precise");
        }
    }
    if (!results || (space && !heat)) {}
    else if (magnetic || electric) {
        label("Outside");
        if (!o.round) { textBox(0, "outsidex", o.outsideX, "0", 60 * scale_, "Field that already existed, along x"); ImGui::SameLine(0, gap); }
        textBox(0, "outsidey", o.outsideY, "0", 60 * scale_, "Field that already existed, along y");
        after(electric ? "V/m" : "T");
    } else if (heat) {
        label("Air");
        textBox(0, "air", o.air, "20", 50 * scale_, "Its temperature, far from the pieces");
        word("\xC2\xB0""C, cooling");
        textBox(0, "cooling", o.cooling, "10", rest(50), "Watts that each square metre of surface loses for each degree. About 5 to 10 in still air, 25 to 100 with a fan, and more than 500 in water");
    }

    if (bends && results) bendingRows(width);
    if (!building) {
    label("Detail");
    static const char* const details[] = {"Quick", "Normal", "Fine"};
    for (int i = 0; i < 3; i++) {
        if (i) ImGui::SameLine(0, 2 * scale_);
        if (choice(details[i], o.detail == i, space ? "More bricks are slower and more precise" : "The triangles become smaller where the field changes more, until the error is small")) o.detail = i;
    }
    }
    if (results) section("What you see", "These options only change the drawing. Nothing is calculated again", width);
    if (bends && results) bendingLook(width);
    if (o.moves() && results && !bends) {
        timeBar(space ? solidNow_ && solidNow_->movie ? solidNow_->movie->seconds : o.lapse : materialNow_ && materialNow_->movie ? materialNow_->movie->seconds : o.lapse, width);
        label("Graph");
        static const char* const curves[] = {"Current", "Voltage", "Energy", "Force"}, * const what[] = {"Of each winding and of each piece with a current", "At the ends of each winding", "Of all the field", "On each piece of iron or magnet"};
        for (int i = 0; i < (magnetic ? 4 : 1); i++) {
            if (i) ImGui::SameLine(0, 2 * scale_);
            const bool on = magnetic ? o.plot == i + 1 : o.plot != 0;
            if (choice(magnetic ? curves[i] : "Temperature", on, magnetic ? what[i] : "The mean one of each piece")) o.plot = on ? 0 : i + 1;
        }
    }

    if (results && space) {
        if (magnetic && (o.evolves ? solidNow_ && solidNow_->movie && solidNow_->movie->most(SolidSolution::Current) > 0 : o.hertz > 0)) {
            label("Colors");
            if (choice("|B|", o.show != 1, "The magnetic field") && o.show == 1) { o.show = 0; o.scale.clear(); }
            ImGui::SameLine(0, small);
            if (choice("Currents", o.show == 1, "The density of the currents that are induced in the solid metals. The coils are made of thin wires, without them") && o.show != 1) { o.show = 1; o.scale.clear(); }
        }
        if (air) {
            label("Colors");
            static const char* const names[] = {"Speed", "Temperature", "Pressure", "Age"}, * const about[] = {"Of the air", "Of the air and of the parts", "Of the air, without the one of its weight", "How long ago the air of each place entered in the room. The older, the more dust, smoke and CO2 it has. It needs a Room, and it is not for something that changes with time"};
            const bool rooms = std::any_of(graph.expressions.begin(), graph.expressions.end(), [](const Expression& e) { return e.visible && e.part && e.part->kind == BuildPart::Room; });
            for (int i = 0; i < 3 + (rooms && !o.evolves); i++) { if (i) ImGui::SameLine(0, small); if (choice(names[i], o.show == i, about[i]) && o.show != i) { o.show = i; o.scale.clear(); } }
        }
        lookRows(o.look, width, 72 * scale_);
        label("Parts");
        if (!wave && choice(heat ? "Temperature" : "Painted", o.painted, air ? "The parts have the colors of their temperature, or of the pressure on them" : "The parts have the colors of what is under their surface. If not, the one of their material")) o.painted = !o.painted;
        if (!wave) ImGui::SameLine(0, small);
        if (choice("Cut open", o.open, "The side of the plane that is nearer to you is not seen")) o.open = !o.open;
    } else if (space && elements) {
        label("Parts");
        if (choice("Cut open", o.open, "The side of the plane that is nearer to you is not seen")) o.open = !o.open;
        word("at");
        static const char* const planes[] = {"z", "y", "x"};
        for (int i = 0; i < 3; i++) { if (i) ImGui::SameLine(0, small); if (choice(planes[i], o.look.plane == i, "The plane with the colors has these two axes. Write its place in the third one")) o.look.plane = i; }
        word("=");
        textBox(0, "at", o.look.at, "0", rest(60), "Place of the plane. It can be the name of a slider");
    } else if (results && !bends) {
    label("Show");
    static const char* const shown[4][2] = {{"|B|", "Current"}, {"|E|", "Voltage"}, {"Temperature", "Heat flow"}, {"Wave", "Strength"}};
    for (int i = 0; i < 2; i++) {
        if (i) ImGui::SameLine(0, 2 * scale_);
        if (choice(shown[o.study][i], o.show == i, "What the colors are. Click again to hide them")) { o.show = o.show == i ? 2 : i; o.scale.clear(); }
    }
    ImGui::SameLine(0, gap);
    if (choice(wave ? "Pattern" : "Lines", o.lines, wave ? "Power that goes away in each direction, without the wave that arrives. Around the pieces" : magnetic ? "Lines that follow the field. It is stronger where they are nearer" : electric ? "Lines with the same voltage" : "Lines with the same temperature")) o.lines = !o.lines;
    ImGui::SameLine(0, gap);
    if (choice("Mesh", settings.mesh, "The triangles of the calculation (Ctrl + M)")) { settings.mesh = !settings.mesh; saveSettings_ = true; }
    }
    if (results && (space || o.show < 2 || (bends && o.show == 3)) && !(bends && o.vibrates)) {
        const SolidSolution::Quantity what = solidQuantity();
        static const char* const flat[4][2] = {{"T", "A/m\xC2\xB2"}, {"V/m", "V"}, {"\xC2\xB0""C", "W/m\xC2\xB2"}, {"V/m", "V/m"}};
        const char* const unit = bends ? o.show == 1 ? "m" : "Pa" : !space ? flat[std::clamp(o.study, 0, 3)][o.show] : what == SolidSolution::Age ? "s" : what == SolidSolution::Pressure ? "Pa" : what == SolidSolution::Heat ? "\xC2\xB0""C" : what == SolidSolution::Current ? "A/m\xC2\xB2" : air ? "m/s" : wave ? "V/m" : "T";
        const double now = space ? solidScale_.high : painting_ ? painting_->high : 0;
        label("Colors to");
        textBox(0, "scale", o.scale, now > 0 ? text("%.4g", now).c_str() : "auto", 60 * scale_, "The value of the last color. If it is empty, the program chooses it. Write the same number in two graphs, for example in 2D and in 3D, and the same color is then the same value in both");
        after(unit);
    }
    if (results) cutPanel(width);
    // The results
    const auto p = materialNow_;
    if (results && (space ? (bool)solidNow_ : (bool)p)) section("Results", "The numbers of all the drawing. The ones of each part are under its line. With the mouse over the drawing you see the value of each place", width);
    if (space) solidPanel(width);
    if (space || building) { ImGui::PopStyleVar(); ImGui::SetCursorPosY(ImGui::GetCursorPosY() + 2 * scale_); ImGui::Separator(); return; }
    ImGui::SetCursorPos({pad, ImGui::GetCursorPosY() + 2 * scale_});
    ImGui::PushTextWrapPos(width - pad);
    if (p && !p->error.empty()) { ImGui::PushStyleColor(ImGuiCol_Text, vec(theme_.error)); ImGui::TextUnformatted(p->error.c_str()); ImGui::PopStyleColor(); }
    else if (p && p->solution && p->request.options.study == o.study) {
        const FemSolution& s = *p->solution;
        const FemProblem& f = s.problem;
        const std::string per = f.axial || p->request.options.length > 0 ? "" : "/m";
        const auto result = [&](const std::string& name, const std::string& help) { ImGui::SetCursorPosX(pad); ImGui::TextUnformatted(name.c_str()); tooltip(help.c_str()); };
        if (elements) {}
        else if (bends) bendingResults(width);
        else if (magnetic) {
            result((f.frequency > 0 ? "Mean energy " : "Energy ") + withUnit(s.energy, ("J" + per).c_str(), 4), "Of all the field, without end");
            // Inductance, when there is only one current
            double amperes = 0;
            bool one = f.outside == glm::dvec2(0) && f.windings.empty();
            for (size_t i = 0; i < f.parts.size(); i++) if (const double a = std::fabs(f.parts[i].amperes / f.parts[i].turns); a > 0 && !s.mesh->empty[i]) { one = one && (amperes == 0 || std::fabs(a / amperes - 1) < 1e-9); amperes = a; }
            for (const FemPart& q : f.parts) one = one && (q.phase == 0 || f.frequency == 0) && q.material.remanence == glm::dvec2(0);
            if (one && !p->movie && amperes > 0 && !(per.size() && std::abs(s.net) > 1e-9 * amperes)) result("Inductance " + withUnit(2 * (f.frequency > 0 ? 2 : 1) * s.energy / (amperes * amperes), ("H" + per).c_str(), 4), s.steps ? "2 W / I^2, with the current that it has now. It changes when the iron saturates" : "Of all the coils in series: 2 W / I^2");
            if (per.size() && std::abs(s.net) > 1e-9 * std::max(amperes, 1e-300)) result("Net current " + (f.frequency > 0 ? withUnit(std::abs(s.net), "A", 4) : withUnit(s.net.real(), "A", 4)), "The currents do not cancel, so the energy of the whole space has no end. It is counted until the end of the triangles");
            const size_t n = f.windings.size();
            if (s.windings.size() == n && s.inductance.size() == n * n) for (size_t i = 0; i < n; i++) {
                result("L" + std::to_string(f.windings[i].number) + " = " + withUnit(s.inductance[i * n + i].real(), ("H" + per).c_str(), 4), "Inductance of this winding when the other ones are open");
                for (size_t k = 0; k < i; k++) if (const double both = s.inductance[i * n + i].real() * s.inductance[k * n + k].real(); both > 0) {
                    const double m = s.inductance[i * n + k].real(), c = m / std::sqrt(both);
                    result("Coupling of " + std::to_string(f.windings[k].number) + " and " + std::to_string(f.windings[i].number) + ": " + text("%.5g", c), ("1 when all the flux goes through both. Mutual inductance " + withUnit(m, ("H" + per).c_str(), 4) + ", and leakage " + withUnit((1 - c * c) * s.inductance[k * n + k].real(), ("H" + per).c_str(), 4) + " seen from winding " + std::to_string(f.windings[k].number)).c_str());
                }
            }
            double gives = 0, load = 0;
            for (size_t i = 0; i < s.windings.size(); i++) { if (s.windings[i].gives > 0) gives += s.windings[i].gives; if (f.windings[i].volts == 0) load += s.windings[i].load; }
            if (gives > 0 && load > 0 && !p->movie) result("Efficiency " + text("%.4g", 100 * load / (gives + s.core)) + " %,  " + withUnit(load, ("W" + per).c_str(), 4) + " of " + withUnit(gives + s.core, ("W" + per).c_str(), 4), "Power of the loads divided by the one of the sources, with the losses of the core");
            if (s.lost > 0) result("Losses " + withUnit(s.lost, ("W" + per).c_str(), 4), p->movie ? "Heat of the currents at this moment. The sheets and the ferrites have more" : f.frequency > 0 ? "Mean heat of the currents, also of the induced ones, and of the core" : "Heat of the currents");
            if (s.core > 0) result("Core " + withUnit(s.core, ("W" + per).c_str(), 4), "The part of the sheets and the ferrites: hysteresis and small currents inside of each sheet or grain. It is an estimate for a sine, with the usual numbers of a good material (formula of Steinmetz)");
            if (p->movie) for (size_t i = 0; i < n && i < p->movie->amperes.size(); i++) if (!f.windings[i].open) {
                double most = 0, when = 0;
                const FemMovie& m = *p->movie;
                for (size_t k = 0; k < m.times.size(); k++) if (std::fabs(m.amperes[i][k]) > std::fabs(most)) { most = m.amperes[i][k]; when = m.times[k]; }
                result("Largest I" + std::to_string(f.windings[i].number) + " = " + withUnit(most, "A", 4) + " at " + withUnit(when, "s", 3), "Of all the time that is calculated");
            }
        } else if (wave) {
            if (s.entered != 0) result("Power of the currents " + withUnit(s.entered, "W/m", 4), "That enters for each metre of depth");
            result((s.entered != 0 ? "Goes away " : "Scattered ") + withUnit(s.radiated, "W/m", 4), "Of the waves that move away from the pieces");
            if (f.arrives != 0) result("As a shadow of " + withUnit((s.radiated + s.absorbed) * 2 * 376.730313668 / (f.arrives * f.arrives), "m", 4), "Width of the arriving wave that has the power that is scattered and absorbed. A large object has two times its real width");
            if (s.absorbed > 1e-9 * s.radiated) result("Absorbed " + withUnit(s.absorbed, "W/m", 4), "By the materials");
            if (s.radiated > 0) {
                double best = 0, high = 0;
                for (int i = 0; i < 720; i++) if (const double g = s.pattern(i * PI / 360); g > high * 1.000001) { high = g; best = i * 0.5; }
                if (high > 1.01) result("Strongest at " + text("%.4g", best) + "\xC2\xB0, " + text("%.3g", 10 * std::log10(high)) + " dB", "Compared with the same power in all the directions of the plane");
            }
        } else if (electric) {
            result("Energy " + withUnit(s.energy, ("J" + per).c_str(), 4), "Of all the field");
            std::vector<double> levels;
            bool fixed = true;
            for (size_t i = 0; i < f.parts.size(); i++) if (f.parts[i].metal && !s.mesh->empty[i]) { fixed = fixed && !(f.parts[i].floating && f.parts[i].charge != 0); if (!f.parts[i].floating && std::none_of(levels.begin(), levels.end(), [&](double v) { return v == f.parts[i].volts; })) levels.push_back(f.parts[i].volts); }
            if (fixed && f.outside == glm::dvec2(0) && (levels.size() == 2 || (levels.size() == 1 && f.axial && levels[0] != 0))) {
                const double v = levels.size() == 2 ? levels[0] - levels[1] : levels[0], c = 2 * s.energy / (v * v);
                result("Capacitance " + withUnit(c, ("F" + per).c_str(), 4), levels.size() == 2 ? "Between the two voltages: 2 W / V^2" : "With the space around it: 2 W / V^2");
                if (p->empty > 0 && levels.size() == 2 && per.size()) {
                    const double c0 = 2 * p->empty / (v * v), light = 299792458.0;
                    result("Impedance as a line " + withUnit(1 / (light * std::sqrt(c * c0)), "ohm", 4), "Characteristic impedance of this cut as a cable or a track, without losses");
                    result("Speed " + text("%.4g", 100 * std::sqrt(c0 / c)) + " % of the light, effective permittivity " + text("%.4g", c / c0), "Of a wave along it");
                }
            }
        } else {
            double high = -1e300, watts = 0;
            for (const auto& q : s.parts) if (q.area > 0) high = std::max(high, q.hottest);
            for (size_t i = 0; i < f.parts.size(); i++) if (!s.mesh->empty[i]) watts += f.parts[i].watts + (p->movie && p->magnetic ? p->magnetic->parts[i].lost : 0);
            result("Hottest place " + degrees(high), p->movie ? "At this moment" : "When the temperature does not change any more");
            result("Heat " + withUnit(watts, ("W" + per).c_str(), 4), "That appears inside of the pieces. A piece with a fixed temperature gives or takes the rest");
        }
        if (!s.warning.empty() && !bends) { ImGui::SetCursorPosX(pad); ImGui::TextDisabled("%s", s.warning.c_str()); }
        ImGui::SetCursorPosX(pad);
        if (bends) { if (elements) ImGui::TextDisabled("%d triangles", (int)s.mesh->triangles.size()); }
        else if (p->movie) ImGui::TextDisabled("%d triangles, %d of %d steps", (int)s.mesh->triangles.size(), std::max((int)p->movie->times.size() - 1, (int)std::lround(p->movie->frames.back()->time / p->movie->seconds * p->movie->steps)), p->movie->steps);
        else ImGui::TextDisabled("%d triangles, error about %s %%%s", (int)s.mesh->triangles.size(), text("%.2g", 100 * std::sqrt(s.error2)).c_str(), p->finished ? "" : "...");
        if (!p->movie && !bends) tooltip("Of the field. The forces, the energy and the inductance have a smaller one");
    } else {
        const bool any = std::any_of(graph.expressions.begin(), graph.expressions.end(), [](const Expression& e) { return e.piece && e.visible; });
        ImGui::TextDisabled(any ? "Calculating..." : "Add a part in the step 1, or write a region such as 1 < x < 3 {0 < y < 2}. There are more in Examples.");
    }
    ImGui::PopTextWrapPos();
    ImGui::PopStyleVar();
    ImGui::SetCursorPosY(ImGui::GetCursorPosY() + 2 * scale_);
    ImGui::Separator();
}

// Its material and what it has
void UI::materialRow(Expression& e, float width) {
    const float gap = 6 * scale_, left = ImGui::GetCursorPosX() + gap, right = left + width - gap;
    const NamedMaterial& m = findMaterial(e.piece->material);
    const MaterialOptions& o = graph.mat;
    ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, {8 * scale_, 4 * scale_});
    const bool wave = o.study == FemProblem::Wave;
    ImGui::SetCursorPosX(left);
    if (ImGui::Button((std::string(m.name) + "##material").c_str())) ImGui::OpenPopup("materials");
    tooltip("Click to choose another material");
    if (ImGui::BeginPopup("materials")) {
        for (const NamedMaterial& other : materialList()) if (ImGui::MenuItem(other.name, nullptr, &other == &m)) { e.start["of"] = other.id; changed_ = true; }
        ImGui::EndPopup();
    }
    // Each box goes to the next line when there is no space for it
    const auto box = [&](const char* name, std::string& value, const char* before, const char* after, const char* hint, float size, const char* help) {
        const float all = size * scale_ + ImGui::CalcTextSize(before).x + ImGui::CalcTextSize(after).x + 3 * gap;
        ImGui::SameLine(0, 2 * gap);
        if (ImGui::GetCursorPosX() + all > right) { ImGui::NewLine(); ImGui::SetCursorPosX(left); }
        ImGui::AlignTextToFramePadding();
        ImGui::TextDisabled("%s", before);
        ImGui::SameLine(0, gap);
        const auto amount = e.piece->amounts.find(name);
        textBox(e.id, name, value, hint, size * scale_, help, amount != e.piece->amounts.end() && !std::isfinite(amount->second));
        if (*after) { ImGui::SameLine(0, gap); ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("%s", after); }
    };
    const FemMaterial& f = m.material;
    const bool custom = std::string(m.id) == "custom", magnetic = o.uses(FemProblem::Magnetic), air = o.study == FemProblem::Air, heat = o.uses(FemProblem::Heat) || air, gas = o.study == FemProblem::Gas, electric = o.uses(FemProblem::Electric);
    const bool conducts = custom ? e.piece->amounts.count("conductivity") != 0 : f.conductivity > 1 || std::string(m.id) == "superconductor";
    if (custom && (magnetic || wave)) box("mu", e.start["mu"], "\xCE\xBCr", "", "1", 50, "Relative permeability, with little field");
    if (custom && magnetic) {
        box("saturation", e.start["saturation"], "saturates at", "T", "never", 50, "Field that the material can add");
    }
    if (o.bends()) bendingRow(e, box, [&](float size) { ImGui::SameLine(0, 2 * gap); if (ImGui::GetCursorPosX() + size > right) { ImGui::NewLine(); ImGui::SetCursorPosX(left); } });
    if (custom && !gas && (!o.bends() || magnetic || heat || electric)) box("conductivity", e.start["conductivity"], "\xCF\x83", "S/m", "0", 60, "Conductivity. Copper has 5.8e7");
    if (custom && (wave || electric)) box("epsilon", e.start["epsilon"], "\xCE\xB5r", "", "1", 50, "Relative permittivity");
    if (custom && (heat || gas)) box("conduction", e.start["conduction"], "k", "W/(m K)", "1", 50, "How well it conducts heat. Copper has 400, and plastic 0.3");
    if (custom && ((heat && o.evolves) || gas)) box("capacity", e.start["capacity"], "c", "J/(m\xC2\xB3 K)", "2e6", 60, "Energy that each cubic metre needs for one degree more: density by specific heat");
    if (magnetic && (f.remanence != glm::dvec2(0) || custom)) {
        box("remanence", e.start["remanence"], "Br", "T", custom ? "0" : text("%.3g", glm::length(f.remanence)).c_str(), 40, "Remanence: field that the magnet has inside when it is closed on itself");
        box("angle", e.start["angle"], "at", "\xC2\xB0", "90", 40, o.round ? "Direction of its north: 90 is up and -90 is down" : "Direction of its north: 0 is to the right and 90 is up");
    }
    const bool wire = f.mu < 1.5 && f.remanence == glm::dvec2(0) && (!e.part || e.part->kind == BuildPart::Coil || !o.space);
    if ((magnetic || heat) && conducts && std::string(m.id) != "superconductor" && (wire || !e.current.empty())) {
        const std::string number = e.start.count("winding") ? e.start["winding"] : "";
        const bool winding = number.find_first_not_of(' ') != std::string::npos, returns = winding && number.find('-') != std::string::npos;
        ImGui::SameLine(0, 2 * gap);
        if (ImGui::GetCursorPosX() + 90 * scale_ > right) { ImGui::NewLine(); ImGui::SetCursorPosX(left); }
        if (ImGui::Button(winding ? "Winding" : "Current")) { if (winding) e.start.erase("winding"); else { e.start["winding"] = e.current.find('-') == std::string::npos ? "1" : "-1"; e.current.clear(); } changed_ = true; }
        tooltip(winding ? "It is a coil in a circuit, and its current is calculated. Click to write its current" : "Its current is known. Click to join it to a circuit, with a voltage or a load, as in a transformer");
        if (winding) {
            box("winding", e.start["winding"], "", "", "1", 30, "Number of the coil. All the pieces with the same number are joined in series. With a minus sign the wires come back, so 1 and -1 are the two sides of a coil");
            box("turns", e.start["turns"], "x", "turns", e.part ? "100" : "1", 40, "Wires in this piece");
            if (!returns) {
                const bool feeds = e.piece->amounts.count("feed") != 0, some = feeds || e.piece->amounts.count("ohms") != 0;
                box("feed", e.start["feed"], "V", "V", "none", 50, o.evolves ? "Voltage of a source: the largest one of each turn, or a formula with t. For 120 V of a wall it is 170. If it is empty there is no source" : "Voltage of a source, the largest one of each turn. For 120 V of a wall it is 170. If it is empty there is no source");
                if (feeds && o.hertz > 0) box("phase", e.start["phase"], "at", "\xC2\xB0", "0", 40, o.evolves ? "Phase of its source. With 0 it starts at its largest value, and with -90 it starts at 0" : "Phase of its source");
                box("ohms", e.start["ohms"], "R", "ohm", feeds ? "0" : "open", 50, feeds ? "In series with the source. The one of the wire is added" : "The load. If it is empty nothing is connected, and there is only a voltage. With 0 it is a short circuit");
                if (some && o.hertz > 0) box("farads", e.start["farads"], "C", "F", "none", 50, "A capacitor in series");
            }
        } else box("current", e.current, "I", "A", e.part ? "1" : "0", 60, "Current, towards you when it is positive. If the drawing is round, it goes into the screen at the right side of the axis, and its field goes up.\nWith a frequency it is the largest one. It can be the name of a slider");
        if (!winding && o.hertz > 0 && !e.current.empty()) box("phase", e.start["phase"], "at", "\xC2\xB0", "0", 40, "Phase of this current. Three of them with 0, 120 and 240 make a field that turns");
        if (!winding) box("turns", e.start["turns"], "x", "turns", e.part ? "100" : "1", 40, "Wires in this piece, each one with this current. If it is empty the piece is solid, and an alternating current is not uniform in it");
    }
    if (wave) {
        if (o.space) box("current", e.current, "I", "A", e.part && e.part->kind == BuildPart::Coil ? "1" : "none", 60, e.part && e.part->kind == BuildPart::Coil ? "The current of its turns. It is a loop antenna" : "A source: a current along its length, as the gap of an antenna. Then its material does not count");
        else box("current", e.current, o.flat ? "V" : "I", o.flat ? "V" : "A", "none", 60, o.flat ? "A source: a small loop of current. Then its material does not count" : "A source: the current of a wire, towards you. Then its material does not count");
        if (e.current.find_first_not_of(' ') != std::string::npos) box("phase", e.start["phase"], "at", "\xC2\xB0", "0", 50, "Phase of this current. It can be the name of a slider");
    }
    if (electric && conducts) {
        const bool free = e.piece->amounts.count("free") != 0;
        ImGui::SameLine(0, 2 * gap);
        if (ImGui::Button(free ? "Free" : "Voltage")) { free ? (void)e.start.erase("free") : (void)(e.start["free"] = "1"); changed_ = true; }
        tooltip(free ? "It is not connected, so its charge is known and not its voltage. Click to connect it" : "It is connected to a source. Click to leave it alone");
        free ? box("charge", e.start["charge"], "Q", "C", "0", 60, "Its charge") : box("volts", e.start["volts"], "", "V", "0", 60, "Its voltage. It can be the name of a slider");
    }
    const bool fans = air && e.part && (e.part->kind == BuildPart::Block || e.part->kind == BuildPart::Cylinder);
    if (fans) box("speed", e.start["speed"], "Fan", "m/s", "no", 46, "Speed of the air that crosses it, along the axis of a cylinder or the thinnest side of a block. Negative: to the other side. Then it is not solid. It can be the name of a slider");
    if (fans && e.start["speed"].find_first_not_of(' ') != std::string::npos) box("pressure", e.start["pressure"], "Up to", "Pa", "any", 50, "The pressure that stops all its air, from the data of its maker. Then the speed is the one when nothing stops it, and the fan gives less when the air has less space. If it is empty, its speed never changes. A fan of 8 cm for a computer has about 20 Pa");
    if (air && e.part && e.part->material != "air" && !(fans && e.start["speed"].find_first_not_of(' ') != std::string::npos)) box("emissivity", e.start["emissivity"], "Emissivity", "", text("%.3g", findMaterial(e.part->material).emits).c_str(), 40, "How much heat its surface radiates, from 0 to 1. Clean metal 0.05 to 0.1, and black, painted or anodized 0.9. With 0 there is no radiation");
    if (air && o.light != glm::dvec3(0) && e.part && e.part->material != "air" && e.part->material != "glass") box("absorbs", e.start["absorbs"], "Takes sun", "", text("%.3g", findMaterial(e.part->material).takes).c_str(), 40, "Part of the light of the sun that its surface takes, from 0 to 1. White paint 0.2, red brick 0.65, black 0.95");
    if (air && custom) box("density", e.start["density"], "Density", "kg/m\xC2\xB3", "1000", 50, "For its mass");
    if (heat) {
        box("watts", e.start["watts"], "Heat", o.space || o.round || o.length > 0 ? "W" : "W/m", "0", 50, "That appears in it, more than the one of its current");
        box("hot", e.start["hot"], "Fixed at", "\xC2\xB0""C", "free", 50, "Something keeps this temperature. If it is empty, it is calculated");
        if (o.evolves) box("begins", e.start["begins"], "Starts at", "\xC2\xB0""C", text("%.3g", o.celsius).c_str(), 50, "Its temperature at the beginning. If it is empty, the one of the air");
    }
    if (gas) {
        const bool source = std::string(m.id) == "air", blower = e.part && (e.part->kind == BuildPart::Block || e.part->kind == BuildPart::Cylinder);
        if (source || blower) box("speed", e.start["speed"], source ? "Blows" : "Fan", "m/s", "no", 46, blower && o.space ? "Speed of the air in it, along the axis of a cylinder or the thinnest side of a block. Negative: to the other side" : "Speed that the air always has in it. It can be the name of a slider");
        if ((!o.space || !e.part) && e.start["speed"].find_first_not_of(' ') != std::string::npos) box("angle", e.start["angle"], "at", "\xC2\xB0", "0", 40, "Where it goes: 0 is to the right and 90 is up");
        const bool blows = !source && e.start["speed"].find_first_not_of(' ') != std::string::npos;
        if (blower && e.start["speed"].find_first_not_of(' ') != std::string::npos) box("pressure", e.start["pressure"], "Up to", "Pa", "any", 50, "The pressure that stops all its air, from the data of its maker. Then the speed is the one when nothing stops it. If it is empty, its speed never changes. A fan of 8 cm for a computer has about 20 Pa");
        box("watts", e.start["watts"], "Heat", o.space || o.length > 0 ? "W" : "W/m", "0", 50, source ? "That this air receives, as over a heater" : "That appears in it, as in a processor");
        box("hot", e.start["hot"], source || blows ? "At" : "Fixed at", "\xC2\xB0""C", source || blows ? "same" : "free", 50, source || blows ? "Temperature of this air. Over 700 it glows" : "Something keeps this temperature. If it is empty, it is calculated when there is something hot or cold");
        if (!source && !blows) {
            box("begins", e.start["begins"], "Starts at", "\xC2\xB0""C", text("%.3g", o.celsius).c_str(), 50, "Its temperature at the beginning. If it is empty, the one of the air");
            if (gas_.room.info.heats) box("emissivity", e.start["emissivity"], "Emissivity", "", text("%.3g", m.emits).c_str(), 40, "How much heat its surface radiates, from 0 to 1. Clean metal 0.05 to 0.1, and black, painted or anodized 0.9. With 0 there is no radiation");
            if (o.light != glm::dvec3(0) && m.clear < 0.5) box("absorbs", e.start["absorbs"], "Takes sun", "", text("%.3g", m.takes).c_str(), 40, "Part of the light of the sun that its surface takes, from 0 to 1. White paint 0.2, red brick 0.65, black 0.95");
        }
        if (source) {
            box("smoke", e.start["smoke"], "Smoke", "", "1", 36, "How much smoke of its color there is in it, from 0 to 1");
            box("burst", e.start["burst"], "Bursts with", "x", "no", 40, "Only at the beginning: how many times the pressure of the air. With 20 it is an explosion");
        }
    }
    ImGui::PopStyleVar();
    ImGui::Dummy({1, 1});
}

void UI::materialResults(const Expression& e, float width) {
    if (smoky()) { gasResults(e, width); return; }
    const auto p = materialNow_;
    if (!e.visible || graph.mat.stage != MaterialOptions::Field || !p || !p->error.empty() || !p->solution || p->request.options.study != graph.mat.study) { ImGui::Dummy({1, 1}); return; }
    if (graph.mat.bends()) { bendingPiece(e, width); return; }
    const FemSolution& s = *p->solution;
    const FemProblem& f = s.problem;
    const bool magnetic = f.kind == FemProblem::Magnetic, electric = f.kind == FemProblem::Electric, wave = f.kind == FemProblem::Wave, alternating = f.frequency > 0;
    const float left = ImGui::GetCursorPosX();
    const auto result = [&](const std::string& name, const std::string& help) { ImGui::SetCursorPosX(left); ImGui::PushTextWrapPos(left + width); ImGui::TextUnformatted(name.c_str()); ImGui::PopTextWrapPos(); if (!help.empty()) tooltip(help.c_str()); };
    const auto vector = [&](const FemSolution::Field& v, const char* unit) {
        const double all = alternating ? std::sqrt((std::norm(v.x) + std::norm(v.y) + std::abs(v.x * v.x + v.y * v.y)) / 2) : std::hypot(v.x.real(), v.y.real());
        return withUnit(all, unit, 4) + (alternating ? "" : "   (" + withUnit(v.x.real(), unit, 3) + ", " + withUnit(v.y.real(), unit, 3) + ")");
    };
    if (e.kind == Kind::Point) {
        Complex v;
        FemSolution::Field g{0, 0};
        int region = -1;
        const glm::dvec2 place(e.place);
        if (f.axial && place.x < 0) { ImGui::TextDisabled("Only x > 0 is used"); return; }
        if (!s.at(place, v, g, region)) s.outside(place, v, g);
        if (wave) {
            result((f.flat ? "377 |H| = " : "|E| = ") + withUnit(std::abs(v), "V/m", 4) + " at " + text("%.3g", std::arg(v) * 180 / PI) + "\xC2\xB0", "Strength and phase of the field along z");
            result((f.flat ? "|E| = " : "377 |H| = ") + vector(g, "V/m"), "The field in the plane, where it is largest");
        } else if (magnetic) result("|B| = " + vector(g, "T"), "");
        else if (electric) { result("V = " + withUnit(v.real(), "V", 4), ""); result("|E| = " + vector(g, "V/m"), ""); }
        else result(region < 0 ? "In the air" : "T = " + degrees(v.real()), "");
        ImGui::Dummy({1, 4 * scale_});
        return;
    }
    const int i = p->pieceOf(e.id);
    if (i < 0) { ImGui::Dummy({1, 1}); return; }
    if (s.mesh->empty[i]) { ImGui::TextDisabled("Nothing of it is seen, or it is under others"); ImGui::Dummy({1, 4 * scale_}); return; }
    const FemSolution::Part& q = s.parts[i];
    const FemPart& given = f.parts[i];
    double lost = 0;                             // the two sides of a coil, and both of a ring
    for (size_t k = 0; k < s.parts.size(); k++) if (p->request.pieces[k].id == e.id) lost += s.parts[k].lost;
    const std::string per = f.axial || p->request.options.length > 0 ? "" : "/m";
    const auto force = [&](const glm::dvec2& v, const char* name, const std::string& help) {
        const std::string unit = "N" + per;
        if (f.axial) result(std::string(name) + " " + withUnit(std::fabs(v.y), unit.c_str(), 4) + (v.y < 0 ? " down" : " up"), help);
        else result(std::string(name) + " " + withUnit(glm::length(v), unit.c_str(), 4) + " at " + text("%.3g", std::fabs(std::atan2(v.y, v.x)) < 1e-3 ? 0 : std::fabs(std::atan2(v.y, v.x) * 180 / PI + 180) < 0.05 ? 180 : std::atan2(v.y, v.x) * 180 / PI) + "\xC2\xB0", help);
    };
    if (magnetic) {
        const bool coil = given.amperes != 0;
        // What is only an error of the numbers is not written
        const double scale = s.highest * s.highest / (4e-7 * PI) * q.volume / std::sqrt(q.area) * 2e-4;
        const bool soft = given.material.mu != 1 || given.material.remanence != glm::dvec2(0);
        if (soft) {
            if (glm::length(q.force) > scale) force(q.force, "Force", q.alone ? "Of the field on this piece" : "Of the field on this piece and on the ones that touch it, together");
            if (!f.axial && std::fabs(q.torque) > std::max(scale, 0.01 * glm::length(q.force)) * std::sqrt(q.area)) result("Torque " + withUnit(q.torque, ("N m" + per).c_str(), 4), "Around the origin. Positive is to the left");
        } else if (coil || lost > 0) if (glm::length(q.push) > scale * 0.3) force(q.push, "Force", "Of the field on its current");
        if (given.winding >= 0 && given.winding < (int)s.windings.size()) {
            const auto& w = s.windings[given.winding];
            const FemWinding& c = f.windings[given.winding];
            const auto show = [&](const Complex& v, const char* unit) { return alternating ? complexUnit(v, unit) : withUnit(v.real(), unit, 4); };
            if (given.sense > 0) {
                if (!c.open) result("I = " + show(w.amperes, "A"), "Current of each wire of this winding, with its angle");
                result("V = " + show(w.volts, ("V" + per).c_str()), c.open ? "Voltage at its ends, with nothing connected" : "Voltage at its ends");
                if (w.resistance > 0) result("Wire " + withUnit(w.resistance, ("ohm" + per).c_str(), 4), "Resistance of all the winding, without space between the wires");
                if (w.load > 0) result("Load " + withUnit(w.load, ("W" + per).c_str(), 4), "Power of its resistance R");
            }
        } else if (alternating && given.solid && given.material.conductivity > 0) {
            result("Current " + complexUnit(q.amperes, "A"), "All the current that goes through it, with its angle");
            if (given.driven && std::abs(q.amperes) > 0) { const Complex z = q.volts / q.amperes; result("Z = " + withUnit(z.real(), ("ohm" + per).c_str(), 4) + (z.imag() < 0 ? " - j " : " + j ") + withUnit(std::fabs(z.imag()), ("ohm" + per).c_str(), 4), "Voltage along it divided by its current. The real part is its resistance at this frequency" + std::string(per.empty() ? "" : ". The other part needs the wire where the current returns")); }
        } else if (coil && f.axial) {
            const double a = given.amperes / given.turns;
            result("Flux " + complexUnit(q.linkage, "Wb") + ",  flux/I " + withUnit((q.linkage / std::polar(1.0, alternating ? given.phase : 0)).real() / a, "H", 4), "Through all its turns. Divided by the current it is the inductance, when there are no other currents or magnets");
        }
        if (lost > 0) result("Heat " + withUnit(lost, ("W" + per).c_str(), 4) + (given.driven && given.amperes != 0 && !alternating ? ",  R " + withUnit(lost / std::pow(given.amperes / given.turns, 2), ("ohm" + per).c_str(), 4) : ""), "Without space between the wires, at 20 degrees");
        if (soft) result("|B| mean " + withUnit(q.mean, "T", 3) + ",  largest " + withUnit(q.highest, "T", 3), "The largest one is usually at a corner, where it would grow without end with smaller triangles");
    } else if (wave) {
        if (given.driven && std::abs(given.amperes) > 0) {
            const Complex z = -q.linkage / std::polar(given.amperes, given.phase) * (f.flat ? 1 / (376.730313668 * 376.730313668) : 1.0);
            result(std::string(f.flat ? "Y" : "Z") + " = " + withUnit(z.real() * (f.flat ? 376.730313668 : 1), f.flat ? "S/m" : "ohm/m", 4) + (z.imag() < 0 ? " - j " : " + j ") + withUnit(std::fabs(z.imag()) * (f.flat ? 376.730313668 : 1), f.flat ? "S/m" : "ohm/m", 4), "What it needs for each metre of depth, divided by its current. The real part is the power that it gives, also because of the other pieces");
        } else {
            if (lost > 0) result("Absorbs " + withUnit(lost, "W/m", 4), "");
            result(reflects(given.material) ? "It reflects everything" : (f.flat ? "|E| largest " : "|E| largest ") + withUnit(q.highest, "V/m", 3), "");
        }
    } else if (electric) {
        if (given.metal) result("Charge " + withUnit(q.charge, ("C" + per).c_str(), 4), "At its surface");
        if (given.metal && given.floating) { for (const auto& t : s.mesh->triangles) if (t.region == i) { result("V = " + withUnit(s.value[t.v[0]].real(), "V", 4), "The voltage that it takes"); break; } }
        if (glm::length(q.force) > s.highest * s.highest * 8.854e-12 * std::sqrt(q.area) * f.depth * 1e-5) force(q.force, "Force", q.alone ? "Of the field on this piece" : "Of the field on this piece and on the ones that touch it, together");
        if (!given.metal) result("|E| largest " + withUnit(q.highest, "V/m", 3), "It is usually at a corner. Air breaks at about 3 MV/m");
    } else {
        result(degrees(q.mean) + ",  from " + text("%.4g", q.coldest) + " to " + text("%.4g", q.hottest), "Mean temperature, and the limits");
        if (p->magnetic && p->magnetic->parts[i].lost > 0) result("Its current makes " + withUnit(p->magnetic->parts[i].lost, ("W" + per).c_str(), 4), "With the resistance that it has at this temperature");
    }
    ImGui::Dummy({1, 4 * scale_});
}

// The colors, and the field under the mouse
void UI::materialLabels() {
    const auto p = materialNow_;
    if (graph.mat.stage != MaterialOptions::Field || !painting_ || !p || !p->solution) { drawBuild(); return; }
    // The border of each piece
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    list->PushClipRect({(float)area_.x, (float)area_.y}, {(float)(area_.x + area_.width), bottomEdge()});
    std::map<int, const Expression*> lines;
    for (const Expression& e : graph.expressions) lines[e.id] = &e;
    for (const Painting::Border& b : painting_->borders) {
        const auto it = lines.find(p->request.pieces[b.piece].id);
        if (it == lines.end() || !it->second->style.lines) continue;
        const Expression& e = *it->second;
        std::vector<ImVec2> points;
        for (const glm::dvec2& q : b.points) { const glm::dvec2 at = glm::clamp(view2D.toPixel(q, area_), -1e5, 1e5); points.push_back({(float)at.x, (float)at.y}); }
        styledLine(list, points, color(colorOf(e, theme_), e.opacity), (e.lineWidth < 0 ? settings.lineWidth : e.lineWidth) * dpi_ * 0.8f, e.style.dash ? e.style.dash : Style::Solid);
    }
    const FemSolution& s = *p->solution;
    const FemProblem& f = s.problem;
    const MaterialOptions& o = graph.mat;
    if (f.kind == FemProblem::Wave && o.lines && s.radiated > 0) {       // the pattern, from the circle of the triangles to outside
        std::vector<double> g;
        for (int i = 0; i <= 720; i++) g.push_back(s.pattern(i * PI / 360));
        const double high = *std::max_element(g.begin(), g.end()), R = s.mesh->radius;
        std::vector<ImVec2> points, circle;
        for (int i = 0; i <= 720; i++) for (const bool curve : {false, true}) {
            const double r = R * (1 + (curve ? 0.4 * g[i] / high : 0));
            const glm::dvec2 at = glm::clamp(view2D.toPixel(s.mesh->center + r * glm::dvec2(std::cos(i * PI / 360), std::sin(i * PI / 360)), area_), -1e5, 1e5);
            (curve ? points : circle).push_back({(float)at.x, (float)at.y});
        }
        const ImU32 ink = IM_COL32(20, 22, 28, 235);     // the colors of a wave are light in the middle
        list->AddPolyline(circle.data(), (int)circle.size(), IM_COL32(20, 22, 28, 90), 0, dpi_);
        list->AddPolyline(points.data(), (int)points.size(), ink, 0, 2 * dpi_);
    }
    list->PopClipRect();
    const bool bends = f.kind == FemProblem::Solid;
    if (bends) bendingLabels();
    if (f.kind == FemProblem::Magnetic) drawBuild();
    static const char* const names[4][2] = {{"Magnetic field |B|", "Current density J"}, {"Electric field |E|", "Voltage"}, {"Temperature", "Heat flow"}, {"Electric field E", "Largest |E|"}}, * const units[4][2] = {{"T", "A/m\xC2\xB2"}, {"V/m", "V"}, {"", "W/m\xC2\xB2"}, {"V/m", "V/m"}};
    const char* title = bends ? o.vibrates ? "How much it moves" : o.show == 3 ? "Pulled (+) or pushed (-)" : o.show == 1 ? "Moved" : "Stress (von Mises)" : o.show < 2 ? f.kind == FemProblem::Wave && f.flat ? o.show ? "Largest 377 |H|" : "Magnetic field 377 H" : names[f.kind][o.show] : "";
    materialGraph();
    const auto value = [&](double v, int digits) { return bends ? o.vibrates ? text("%.2g", v) : withUnit(v, o.show == 1 ? "m" : "Pa", digits) : f.kind == FemProblem::Heat && o.show == 0 ? degrees(v) : withUnit(v, units[f.kind][o.show], digits); };
    const auto job = materials_.job();
    if (o.show < 2 || (bends && (o.show == 3 || o.vibrates))) 
        legend(bottomEdge() - 16 * scale_, {title, bends ? o.vibrates ? "" : o.show == 1 ? "m" : "Pa" : f.kind == FemProblem::Heat && o.show == 0 ? "\xC2\xB0""C" : units[f.kind][o.show], painting_->low, painting_->high, [&](double v) { return value(v, 3); },
               painting_->both ? signedColor : strengthColor}, job && job->seconds() > 0.8);

    const ImGuiIO& io = ImGui::GetIO();
    if (io.WantCaptureMouse || dragging_ || drawingCut_ || movingPoint_ || io.MousePos.x < area_.x || io.MousePos.y < area_.y) return;
    const glm::dvec2 place = view2D.toGraph({io.MousePos.x, io.MousePos.y}, area_);
    if (f.axial && place.x < 0) return;
    Complex v;
    FemSolution::Field g{0, 0};
    int region = -1;
    Complex rate = 0;
    if (!s.at(place, v, g, region, &rate)) { if (f.kind == FemProblem::Heat || bends) return; s.outside(place, v, g); }
    if ((f.kind == FemProblem::Heat && region < 0) || (bends && (region < 0 || !bentNow_ || !bentNow_->problem.parts[region].solid))) return;
    std::vector<std::string> texts;
    const bool alternating = f.frequency > 0;
    const double all = alternating ? std::sqrt((std::norm(g.x) + std::norm(g.y) + std::abs(g.x * g.x + g.y * g.y)) / 2) : std::hypot(g.x.real(), g.y.real());
    if (bends) texts = bendingPlace(v, g);
    else if (f.kind == FemProblem::Wave) {
        texts.push_back((f.flat ? "377 |H| = " : "|E| = ") + withUnit(std::abs(v), "V/m", 4) + " at " + text("%.3g", std::arg(v) * 180 / PI) + "\xC2\xB0");
        texts.push_back((f.flat ? "|E| = " : "377 |H| = ") + withUnit(all, "V/m", 4));
    } else if (f.kind == FemProblem::Magnetic) {
        texts.push_back("|B| = " + withUnit(all, "T", 4));
        if (const Complex j = s.current(place, region, v, rate); std::abs(j) > 0) texts.push_back("J = " + complexUnit(j, "A/m\xC2\xB2"));
    } else if (f.kind == FemProblem::Electric) { texts.push_back("|E| = " + withUnit(all, "V/m", 4)); texts.push_back("V = " + withUnit(v.real(), "V", 4)); }
    else texts.push_back("T = " + degrees(v.real()));
    char where[120];
    std::snprintf(where, sizeof where, "(%.4g, %.4g)%s%s", place.x, place.y, region < 0 ? "" : "  ", region < 0 ? "" : findMaterial(p->request.pieces[region].material).name);
    texts.push_back(where);
    mouseLabel(texts);
}

// Lines against time, with the place of the moment that is seen
float UI::timeHeight() const { return std::clamp((bottomEdge() - area_.y) * 0.4f, 110 * scale_, 180 * scale_); }

// Currents, forces, temperatures... of all the calculated moments. Without curves when there is nothing
UI::TimeGraph UI::timeGraph() const {
    TimeGraph out;
    if (!graph.materials) return out;
    const MaterialOptions& o = graph.mat;
    const auto film = smoky() && gas_.film && gas_.film->info.heats && gas_.film->count() > 1 ? gas_.film : nullptr;
    const auto p = o.space || film ? nullptr : materialNow_;
    const auto solid = o.space && !film ? solidNow_ : nullptr;
    if (!o.plot || !(film ? true : solid ? solid->movie && solid->movie->frames.size() > 1 : p && p->bending ? p->bending->times.size() > 1 : p && !o.bends() && p->movie && p->solution && p->movie->frames.size() > 1)) return out;
    const MaterialRequest& request = film ? gas_.request : solid ? solid->solution->request : p->request;
    const auto bent = !film && !solid ? p->bending : nullptr;
    const bool heat = film || request.options.study == FemProblem::Heat || request.options.study == FemProblem::Air;
    out.any = true;
    out.heat = heat;
    out.seconds = film ? film->info.span : solid ? solid->movie->seconds : bent ? bent->seconds : p->movie->seconds;
    using Curve = TimeGraph::Curve;
    std::vector<Curve>& curves = out.curves;
    const auto inkOf = [&](size_t part) { for (const Expression& e : graph.expressions) if (e.id == request.pieces[part].id) return colorOf(e, theme_); return theme_.text; };
    const char* unit = bent ? o.plot >= 3 ? "J" : "m" : heat ? "" : o.plot == 1 ? "A" : o.plot == 2 ? "V" : o.plot == 3 ? "J" : "N";
    out.title = bent ? o.plot >= 3 ? "Energy" : o.plot == 2 ? "Moved upwards" : "Moved to the right" : heat ? "Mean temperature" : o.plot == 1 ? "Current" : o.plot == 2 ? "Voltage" : o.plot == 3 ? "Energy" : "Force";
    std::string per;
    const auto collect = [&](const auto& m, const std::string& name, const glm::vec3& ink, const auto& value) { Curve c{name, ink, {}, {}}; for (const auto& q : m.frames) { c.t.push_back(q->time); c.v.push_back(value(*q)); } curves.push_back(std::move(c)); };
    if (film) {
        const auto moments = film->moments();
        for (size_t b = 0; b < film->info.bodies.size(); b++) {
            Curve c{"", theme_.text, {}, {}};
            for (const Expression& e : graph.expressions) if (e.id == film->info.bodies[b]) c.ink = colorOf(e, theme_);
            for (const auto& m : moments) if (b < m.heat.size()) { c.t.push_back(m.time); c.v.push_back(m.heat[b].warm - 273.15); }
            if (c.v.size() > 1) curves.push_back(std::move(c));
        }
    } else if (solid) {
        const SolidMovie& m = *solid->movie;
        const auto frames = [&](const std::string& name, const glm::vec3& ink, const auto& value) { collect(m, name, ink, value); };
        const std::vector<SolidSolution::Part>& parts = m.base->parts;
        if (heat) { for (size_t i = 0; i < parts.size(); i++) if (parts[i].room > 0) frames("", inkOf(i), [i](const SolidFrame& q) { return q.parts[i].indoors; }); else if (request.parts[i].material != "air" && !(request.pieces[i].amounts.count("speed") && request.options.study == FemProblem::Air)) frames("", inkOf(i), [i](const SolidFrame& q) { return q.parts[i].warm; }); }
        else if (o.plot < 3) for (size_t k = 0; k < m.amperes.size(); k++) {
            const auto& v = o.plot == 1 ? m.amperes[k] : m.volts[k];
            curves.push_back({(o.plot == 1 ? "I" : "V") + std::to_string(k + 1), inkOf(m.base->coils[k].parts[0]), {m.times.begin(), m.times.begin() + v.size()}, v});
        } else if (o.plot == 3) frames("", theme_.palette[settings.accent], [](const SolidFrame& q) { return q.energy; });
        else for (size_t i = 0; i < parts.size(); i++) if (parts[i].body || parts[i].solid) frames("", inkOf(i), [i](const SolidFrame& q) { return glm::length(q.parts[i].force); });
    } else if (bent) {
        const BendMovie& m = *bent;
        per = o.plot >= 3 && !(request.options.round || request.options.length > 0) ? "/m" : "";
        if (o.plot >= 3) {
            curves.push_back({"moving", theme_.palette[settings.accent], m.times, m.kinetic});
            curves.push_back({"bent", theme_.text, m.times, m.elastic});
            if (m.lost.back() > 0) curves.push_back({"lost", theme_.error, m.times, m.lost});
            for (double& v : curves[1].v) v -= std::min(0.0, m.elastic[0]);
        } else for (size_t i = 0; i < m.base->problem.parts.size(); i++) {
            const BendPart& q = m.base->problem.parts[i];
            if (!q.solid || m.base->mesh->empty[i] || (std::isfinite(q.stays[0]) && q.stays[0] == 0 && std::isfinite(q.stays[1]) && q.stays[1] == 0)) continue;
            Curve c{"", inkOf(i), m.times, {}};
            for (const auto& w : m.means) c.v.push_back(o.plot == 2 ? w[i].y : w[i].x);
            curves.push_back(std::move(c));
        }
    } else {
        const FemMovie& m = *p->movie;
        const FemProblem& f = m.base->problem;
        per = f.axial || request.options.length > 0 ? "" : "/m";
        const auto frames = [&](const std::string& name, const glm::vec3& ink, const auto& value) { collect(m, name, ink, value); };
        if (heat) {
            for (size_t i = 0; i < f.parts.size(); i++) if (!m.base->mesh->empty[i]) frames("", inkOf(i), [i](const FemFrame& q) { return q.parts[i].mean; });
        } else if (o.plot < 3) {
            for (size_t k = 0; k < f.windings.size(); k++) {
                size_t part = 0;
                while (part < f.parts.size() && !(f.parts[part].winding == (int)k && f.parts[part].sense > 0)) part++;
                if (part == f.parts.size() || (o.plot == 1 && f.windings[k].open)) continue;
                const auto& v = o.plot == 1 ? m.amperes[k] : m.volts[k];
                curves.push_back({(o.plot == 1 ? "I" : "V") + std::to_string(f.windings[k].number), inkOf(part), {m.times.begin(), m.times.begin() + v.size()}, v});
            }
            if (o.plot == 1) for (size_t i = 0; i < f.parts.size(); i++) if (f.parts[i].winding < 0 && !m.base->mesh->empty[i] && (f.parts[i].driven || (f.parts[i].solid && f.axial))) frames("", inkOf(i), [i, &f](const FemFrame& q) { return f.parts[i].solid ? q.parts[i].amperes.real() : q.amperes[i] / f.parts[i].turns; });
        } else if (o.plot == 3) frames("", theme_.palette[settings.accent], [](const FemFrame& q) { return q.energy; });
        else for (size_t i = 0; i < f.parts.size(); i++) if (!m.base->mesh->empty[i] && (f.parts[i].material.mu != 1 || f.parts[i].material.remanence != glm::dvec2(0))) frames("", inkOf(i), [i](const FemFrame& q) { return glm::length(q.parts[i].force); });
    }
    out.unit = heat ? "\xC2\xB0""C" : std::string(unit) + (o.plot >= 2 || bent ? per : "");
    out.faster = film && film->info.faster > 1 ? film->info.faster : 1;
    return out;
}

void UI::materialGraph() {
    if (!settings.showTime) return;
    const TimeGraph all = timeGraph();
    if (!all.any) return;
    using Curve = TimeGraph::Curve;
    const std::vector<Curve>& curves = all.curves;
    const bool heat = all.heat;
    const double seconds = all.seconds;
    const float margin = 16 * scale_, pad = 8 * scale_, line = ImGui::GetTextLineHeight();
    const Theme& t = theme_;
    if (!beginFloating("###time", all.title, settings.showTime, {area_.x + margin, bottomEdge() - margin}, {std::min(520 * scale_, std::max(area_.width - 290 * scale_, 200 * scale_)), timeHeight()})) { ImGui::End(); return; }
    const ImVec2 a = ImGui::GetCursorScreenPos(), room = ImGui::GetContentRegionAvail(), b = {a.x + room.x, a.y + room.y};
    if (room.x < 160 * scale_ || room.y < 60 * scale_) { ImGui::End(); return; }
    ImDrawList* list = ImGui::GetWindowDrawList();
    double low = 0, high = 0;
    if (heat) { low = 1e300; high = -1e300; }
    for (const Curve& c : curves) for (const double v : c.v) if (std::isfinite(v)) { low = std::min(low, v); high = std::max(high, v); }
    if (curves.empty()) { list->AddText({a.x + pad, a.y + pad * 0.6f}, color(t.text), "Nothing here has one"); ImGui::End(); return; }
    if (!(high > low)) { high = low + 1; }
    const auto name = [&](double v) { return heat ? degrees(v) : withUnit(v, all.unit.c_str(), 3); };
    const std::string top = name(high), bottom = name(low);
    const float wide = std::max(ImGui::CalcTextSize(top.c_str()).x, ImGui::CalcTextSize(bottom.c_str()).x);
    const ImVec2 c = {a.x + 2 * pad + wide, a.y + pad + line + 4 * scale_}, d = {b.x - pad, b.y - pad - line};
    list->AddText({c.x - pad - ImGui::CalcTextSize(top.c_str()).x, c.y - line * 0.5f}, color(t.dimText), top.c_str());
    list->AddText({c.x - pad - ImGui::CalcTextSize(bottom.c_str()).x, d.y - line * 0.5f}, color(t.dimText), bottom.c_str());
    const auto x = [&](double v) { return c.x + (float)(v / seconds) * (d.x - c.x); };
    const auto y = [&](double v) { return d.y - (float)((v - low) / (high - low)) * (d.y - c.y); };
    if (low < 0 && high > 0) list->AddLine({c.x, y(0)}, {d.x, y(0)}, color(t.text, 0.25f), scale_);
    list->AddLine({c.x, d.y}, {d.x, d.y}, color(t.text, 0.25f), scale_);
    const std::string end = withUnit(seconds, "s", 3) + (all.faster > 1 ? ", and " + lasting(seconds * all.faster) + " of the solids" : "");
    list->AddText({c.x, d.y + 3 * scale_}, color(t.dimText), "0");
    list->AddText({d.x - ImGui::CalcTextSize(end.c_str()).x, d.y + 3 * scale_}, color(t.dimText), end.c_str());
    const float now = x(simTime_);
    list->AddLine({now, c.y}, {now, d.y}, color(t.text, 0.45f), scale_);
    float right = b.x - pad;
    for (const Curve& q : curves) {
        std::vector<ImVec2> points;
        double value = q.v.front();
        // Between two pixels only the largest and the smallest one matter
        const size_t each = std::max<size_t>(1, q.v.size() / std::max<size_t>(1, (size_t)(d.x - c.x)));
        for (size_t i = 0; i < q.v.size(); i += each) {
            const auto [least, most] = std::minmax_element(q.v.begin() + i, q.v.begin() + std::min(i + each, q.v.size()));
            points.push_back({x(q.t[i]), y(least < most ? *least : *most)});
            if (each > 1) points.push_back({x(q.t[i]), y(least < most ? *most : *least)});
        }
        for (size_t i = 0; i < q.t.size() && q.t[i] <= simTime_ * (1 + 1e-9); i++) value = q.v[i];
        list->AddPolyline(points.data(), (int)points.size(), color(q.ink), 0, 1.6f * scale_);
        list->AddCircleFilled({now, y(value)}, 3.2f * scale_, color(q.ink));
    }
    for (size_t k = curves.size(); k-- > 0 && curves.size() < 5;) {          // the values of this moment
        const Curve& q = curves[k];
        double value = q.v.front();
        for (size_t i = 0; i < q.t.size() && q.t[i] <= simTime_ * (1 + 1e-9); i++) value = q.v[i];
        const std::string text = (q.name.empty() ? "" : q.name + " = ") + name(value);
        right -= ImGui::CalcTextSize(text.c_str()).x;
        if (right < a.x + 120 * scale_) break;
        list->AddText({right, a.y + pad * 0.6f}, color(q.ink), text.c_str());
        right -= 12 * scale_;
    }
    ImGui::End();
}
