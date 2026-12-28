// The part of the interface that is for the smoke: what is calculated, how it advances, and the film. See docs/GAS.md
#include "ui/ui.h"
#include "ui/tools.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <sstream>

using glm::dvec3;
using glm::vec3;

static std::string text(const char* format, double v) { char t[80]; std::snprintf(t, sizeof t, format, v); return t; }
static std::string lapse(double s) {
    if (!std::isfinite(s)) return "...";
    if (s < 90) return text("%.0f s", std::max(s, 1.0));
    if (s < 5400) return text("%.0f min", s / 60);
    return text("%.1f h", s / 3600);
}
static std::string megabytes(double mb) { return mb >= 1000 ? text("%.1f GB", mb / 1024) : text(mb < 10 ? "%.1f MB" : "%.0f MB", mb); }

bool gasSigned(int show) { return show == GasView::Heat || show == GasView::Swirls || show == GasView::Pressure; }
vec3 gasColor(int show, double part) {
    static const vec3 heat[] = {{0.62f, 0.86f, 1.0f}, {0.16f, 0.46f, 1.0f}, {0.04f, 0.16f, 0.52f}, {0.01f, 0.04f, 0.14f}, {0.0f, 0.0f, 0.0f}, {0.30f, 0.03f, 0.01f}, {0.92f, 0.20f, 0.03f}, {1.0f, 0.66f, 0.14f}, {1.0f, 0.97f, 0.82f}},
        speed[] = {{0.015f, 0.02f, 0.06f}, {0.03f, 0.09f, 0.27f}, {0.05f, 0.24f, 0.55f}, {0.06f, 0.47f, 0.72f}, {0.13f, 0.70f, 0.66f}, {0.44f, 0.85f, 0.45f}, {0.86f, 0.90f, 0.32f}, {1.0f, 0.70f, 0.20f}, {1.0f, 0.34f, 0.16f}},
        swirl[] = {{0.72f, 1.0f, 1.0f}, {0.16f, 0.76f, 1.0f}, {0.05f, 0.36f, 0.85f}, {0.02f, 0.11f, 0.32f}, {0.0f, 0.0f, 0.0f}, {0.34f, 0.09f, 0.01f}, {0.90f, 0.31f, 0.03f}, {1.0f, 0.65f, 0.17f}, {1.0f, 0.98f, 0.75f}},
        press[] = {{0.70f, 0.82f, 1.0f}, {0.24f, 0.46f, 1.0f}, {0.08f, 0.20f, 0.80f}, {0.03f, 0.06f, 0.30f}, {0.0f, 0.0f, 0.0f}, {0.32f, 0.03f, 0.05f}, {0.82f, 0.08f, 0.10f}, {1.0f, 0.38f, 0.28f}, {1.0f, 0.84f, 0.74f}},
        shock[] = {{0.015f, 0.018f, 0.028f}, {0.07f, 0.08f, 0.12f}, {0.15f, 0.18f, 0.25f}, {0.26f, 0.30f, 0.40f}, {0.40f, 0.45f, 0.55f}, {0.57f, 0.61f, 0.69f}, {0.74f, 0.76f, 0.80f}, {0.90f, 0.89f, 0.87f}, {1.0f, 0.98f, 0.93f}};
    const vec3* c = show == GasView::Heat ? heat : show == GasView::Swirls ? swirl : show == GasView::Pressure ? press : show == GasView::Shocks ? shock : speed;
    const double x = 8 * std::clamp(part, 0.0, 1.0);
    const int i = std::min((int)x, 7);
    return glm::mix(c[i], c[i + 1], (float)(x - i));
}

vec3 scaleColor(const FieldScale& scale, double part) { return scale.colors < 0 ? strengthColor(part) : gasColor(scale.colors, part); }

// How much of the light of a lamp above, at the left and in front, arrives through the smoke
static void lightOf(GasFrame& f, const int* c, const std::vector<unsigned char>* cover) {
    const int nx = c[0], ny = c[1], nz = c[2];
    const size_t all = (size_t)nx * ny * nz;
    f.light.assign(all, 255);
    const vec3 to = glm::normalize(vec3(-0.35f, 0.85f, 0.4f));
    const float dx = to.x / to.y, dz = to.z / to.y, way = 1 / to.y, dark = 26.0f / std::max({nx, ny, nz}) * way / 255;
    std::vector<float> above((size_t)nx * nz, 1.0f), now(above);
    for (int j = ny - 1; j >= 0; j--) {
        parallelFor(nz, [&](int k) {
            for (int i = 0; i < nx; i++) {
                // From the place of the layer above where the light comes from
                const float x = i + dx, z = k + dz;
                float light = 1;
                if (j < ny - 1 && x > -1 && x < nx && z > -1 && z < nz) {
                    const int i0 = (int)std::floor(x), k0 = (int)std::floor(z);
                    const float a = x - i0, b = z - k0;
                    const auto at = [&](int p, int q) { return p < 0 || q < 0 || p >= nx || q >= nz ? 1.0f : above[p + (size_t)nx * q]; };
                    light = (at(i0, k0) * (1 - a) + at(i0 + 1, k0) * a) * (1 - b) + (at(i0, k0 + 1) * (1 - a) + at(i0 + 1, k0 + 1) * a) * b;
                }
                const size_t n = i + (size_t)nx * (j + (size_t)ny * k);
                f.light[n] = (unsigned char)std::lround(255 * light);
                float smoke = 0;
                for (int s = 0; s < 3; s++) if (!f.part[s].empty()) smoke = std::max(smoke, f.high[s] * f.part[s][n]);
                if (smoke > 0) light *= std::exp(-dark * smoke);
                if (cover && !cover->empty()) light *= 1 - (*cover)[n] / 255.0f;
                now[i + (size_t)nx * k] = light;
            }
        });
        above.swap(now);
    }
}

// The value that is over almost all the other ones, of some pictures, for the colors
static void limits(const GasFilm& film, float (&most)[GasView::SHOWS], float& coldest) {
    coldest = 0;                                 // how much colder than the air outside
    const int count = film.count(), many = std::min(count, 8);
    std::vector<float> found[GasView::SHOWS];
    for (int k = 0; k < many; k++) {
        const auto f = film.read(many < 2 ? 0 : (int)((count - 1) * (0.25 + 0.75 * k / (many - 1))));
        if (!f) continue;
        {
            std::vector<float> v;
            const size_t all = film.info.bricks(), jump = std::max<size_t>(1, all / 60000) | 1;
            for (size_t n = 0; n < all; n += jump) if (const float s = (float)std::max({f->value(Smoke1, n), f->value(Smoke2, n), f->value(Smoke3, n)}); s > 0.02f) v.push_back(s);
            if (v.size() > 20) { const auto at = v.begin() + (size_t)(0.6 * (v.size() - 1)); std::nth_element(v.begin(), at, v.end()); found[GasView::Dye].push_back(*at); }
        }
        for (int show = GasView::Heat; show < GasView::SHOWS; show++) {
            const int channel = show == GasView::Heat ? Warm : show == GasView::Speed ? SpeedX : show == GasView::Swirls ? Swirl : show == GasView::Pressure ? Press : Edge;
            std::vector<float> v;
            const size_t all = film.info.bricks(), jump = std::max<size_t>(1, all / 60000) | 1;
            for (size_t n = 0; n < all; n += jump) v.push_back((float)(show == GasView::Speed && film.info.flat() ? std::hypot(f->value(SpeedX, n), f->value(SpeedY, n)) : std::fabs(f->value(channel, n))));
            if (v.empty()) continue;
            if (show == GasView::Heat) {
                std::vector<float> cold;
                for (size_t n = 0; n < all; n += jump) cold.push_back((float)std::max(-f->value(channel, n), 0.0));
                const auto at = cold.begin() + (size_t)(0.9985 * (cold.size() - 1));
                std::nth_element(cold.begin(), at, cold.end());
                coldest = std::max(coldest, *at);
            }
            const double part = show == GasView::Heat ? 0.9985 : show == GasView::Swirls ? film.info.flat() ? 0.975 : 0.992 : show == GasView::Shocks ? 0.985 : 0.996;
            const auto at = v.begin() + (size_t)(part * (v.size() - 1));
            std::nth_element(v.begin(), at, v.end());
            found[show].push_back(*at);
        }
    }
    // Smoke that is mixed with a lot of air would be almost black
    most[GasView::Dye] = 1;
    if (auto& f = found[GasView::Dye]; !f.empty()) { std::sort(f.begin(), f.end()); most[GasView::Dye] = std::clamp(f[f.size() / 2] / 0.5f, 0.12f, 1.0f); }
    for (int show = GasView::Heat; show < GasView::SHOWS; show++) {
        double high = 0;
        if (!found[show].empty()) { std::sort(found[show].begin(), found[show].end()); high = found[show][(found[show].size() - 1) * 3 / 4]; }
        // Without a limit something that is only noise would have all the colors
        const double least = show == GasView::Heat ? 2 : show == GasView::Speed ? 0.2 * film.info.speed : show == GasView::Pressure ? 0.02 * film.info.density * film.info.speed * film.info.speed : (show == GasView::Swirls ? 0.5 * film.info.speed : 0.01) / std::max(film.info.size, 1e-9);
        most[show] = (float)niceAbove(std::max(high, least));
    }
}

// The cube that has all the space
static double widest(const GasRoom& r) { const dvec3 a = glm::max(glm::abs(r.low), glm::abs(r.high)); return 1.02 * std::max({a.x, a.y, a.z, 1e-9}); }

void UI::askGas(double seconds) {
    GasNow& g = gas_;
    const MaterialOptions& o = graph.mat;
    const MaterialRequest r = graph.pieces();
    const std::string key = gasKey(r);
    if (key != g.key) {
        g.key = key;
        g.request = r;
        g.room = roomOf(r, false);
        const auto running = g.run.film();
        if (running && running->info.key == key) g.film = running;
        else {
            const auto open = [&](const std::string& path) { return path.empty() || std::find(g.trash.begin(), g.trash.end(), path) != g.trash.end() ? nullptr : GasFilm::open(path); };
            g.film = open(films::find(key));
            // One of the list is always seen, also when this version would calculate it in another way
            if (!g.wanted.empty() && g.wantedFor.empty()) g.wantedFor = key;
            if (!g.film && g.wantedFor == key) g.film = open(g.wanted);
        }
        g.other = g.film && g.film->info.key != key;
        g.shared = std::make_shared<GasNow::Shared>();
        g.reading = g.measuring = nullptr;
        g.measured = 0;
        g.follow = g.run.busy() && g.film && g.film == running;
        g.a = g.b = nullptr;
        if (!simStill_) { simTime_ = 0; simPlaying_ = true; }
    }
    if (fitMaterials_ && g.room.high.x > g.room.low.x) {
        fitMaterials_ = false;
        const dvec3 size = g.room.high - g.room.low, middle = (g.room.high + g.room.low) / 2.0;
        if (o.space) view3D.range = widest(g.room);
        else { view2D.center = glm::dvec2(middle); view2D.unitsPerPixel = glm::dvec2(1.05 * std::max(size.x / std::max(area_.width, 200), size.y / std::max(area_.height, 200))); }
    }
    if (o.space && g.room.high.x > g.room.low.x) {
        // The space is in the middle of the drawing, and as large as it can be
        view3D.center = (g.room.low + g.room.high) / 2.0;
        view3D.nearer = 1.95 * widest(g.room) / (glm::length(g.room.high - g.room.low) / 2);
    } else { view3D.center = dvec3(0); view3D.nearer = 1; }
    // The shapes, when the previous ones are ready. While a slider moves the old ones stay
    if (g.shaped != key && (!g.shaping || g.shaping->done()) && g.room.error.empty()) {
        g.shaped = key;
        g.shaping = Background::start([r, keep = g.shapes] {
            auto s = std::make_shared<GasNow::Shape>();
            GasRoom room = roomOf(r, true);
            if (!room.cover.empty()) s->cover = std::make_shared<std::vector<unsigned char>>(std::move(room.cover));
            s->lines = std::move(room.lines);
            for (int k = 0; k < 3; k++) s->c[k] = room.problem.c[k];
            std::lock_guard<std::mutex> lock(keep->mutex);
            keep->next = s;
        });
    }
    { std::lock_guard<std::mutex> lock(g.shapes->mutex); if (g.shapes->next) { g.shape = g.shapes->next; g.shapes->next = nullptr; } }

    if (g.begin) { g.begin = false; if (!(g.film && g.film->finished())) startGas(); }
    if (calculateNow && g.room.error.empty() && !g.run.busy() && !(g.film && g.film->finished()) && g.run.report().state != GasRun::Failed) startGas();

    auto view = std::make_shared<GasView>();
    view->low = g.room.low; view->high = g.room.high; view->step = g.room.problem.step; view->kelvin = (float)g.room.problem.kelvin;
    view->rest = (float)std::fabs(o.sides == MaterialOptions::Closed ? 0 : o.strength);
    view->show = std::clamp(o.show, 0, (int)GasView::SHOWS - 1); view->light = (float)o.bright;
    for (int k = 0; k < 3; k++) view->c[k] = g.room.problem.c[k];
    if (o.space) {
        view->cut = !o.look.volume && o.stage != MaterialOptions::Build; view->open = o.open; view->axis = 2 - o.look.plane; view->place = o.look.offset;
        for (const Expression& e : graph.expressions) if (e.visible && e.piece && !e.part && e.piece->material != "air") { view->walls = true; view->ink = materialColor(e.piece->material); break; }
    }
    if (g.film) {
        const GasFilmInfo& info = g.film->info;
        view->low = info.low / info.unit; view->high = (info.low + info.step * dvec3(info.c[0], info.c[1], info.c[2])) / info.unit; view->step = info.step; view->kelvin = (float)info.kelvin;
        std::copy(info.c, info.c + 3, view->c);
        view->heats = info.heats;
    }
    if (g.shape && std::equal(view->c, view->c + 3, g.shape->c)) view->cover = g.shape->cover;
    const int count = g.film ? g.film->count() : 0;
    if (count > 0) {
        const GasFilmInfo& info = g.film->info;
        const double last = g.film->time(count - 1);
        if (!(g.run.busy() && g.film == g.run.film())) g.follow = false;
        if (g.follow && o.stage != MaterialOptions::Build) simTime_ = last;
        else if (simPlaying_ && !simStill_) { simTime_ += std::min(seconds, 0.1) * info.span / o.lasts; if (simTime_ > last) simTime_ = 0; }
        simTime_ = std::clamp(simTime_, 0.0, last);
        const double at = std::clamp(simTime_ / info.span * info.frames, 0.0, (double)count - 1);
        const int a = std::min((int)(at + 1e-6), count - 1), b = std::min(a + 1, count - 1);
        // The pictures of now and the next ones are read in another thread
        std::shared_ptr<const GasFrame> fa, fb;
        std::vector<int> missing;
        const size_t each = info.bricks() * (info.flat() ? 8 : 7), room = std::clamp<size_t>(320000000 / each, 8, 400);
        {
            std::lock_guard<std::mutex> lock(g.shared->mutex);
            auto& frames = g.shared->frames;
            const int ahead = simPlaying_ && !g.follow ? (int)std::min<size_t>(room / 2, 10) : 1;
            for (int k = a; k <= a + ahead; k++) { const int n = k < count ? k : simPlaying_ && !g.follow && count > 2 * ahead ? k - count : -1; if (n >= 0 && !frames.count(n) && std::find(missing.begin(), missing.end(), n) == missing.end()) missing.push_back(n); }
            if (const auto it = frames.find(a); it != frames.end()) fa = it->second;
            if (const auto it = frames.find(b); it != frames.end()) fb = it->second;
            // The one that is farthest behind goes away
            while (frames.size() > room) {
                auto worst = frames.begin();
                int far = -1;
                for (auto it = frames.begin(); it != frames.end(); ++it) if (const int d = (a - 1 - it->first + 2 * count) % count; it->first != a && it->first != b && d < count - ahead - 1 && count - d > far) { far = count - d; worst = it; }
                if (far < 0) worst = frames.begin()->first < a ? frames.begin() : std::prev(frames.end());
                frames.erase(worst);
            }
        }
        if (!missing.empty() && (!g.reading || g.reading->done())) {
            const auto cover = view->cover;
            g.reading = Background::start([film = g.film, shared = g.shared, missing, cover] {
                for (const int k : missing) {
                    Background::spend(1);
                    const auto f = film->read(k);
                    if (!f) return;
                    if (!film->info.flat()) lightOf(*f, film->info.c, cover.get());
                    { std::lock_guard<std::mutex> lock(shared->mutex); shared->frames[k] = f; }
                    Background::changed();
                }
            }, true);
        }
        if ((g.measured == 0 || count >= 1.6 * g.measured || (g.film->finished() && g.measured != count)) && count > 1 && (!g.measuring || g.measuring->done())) {
            g.measured = count;
            g.measuring = Background::start([film = g.film, shared = g.shared] { float most[GasView::SHOWS], coldest; limits(*film, most, coldest); std::lock_guard<std::mutex> lock(shared->mutex); std::copy(most, most + GasView::SHOWS, shared->most); shared->coldest = coldest; });
        }
        if (fa && fb) { g.a = fa; g.b = fb; g.part = (float)std::clamp(at - a, 0.0, 1.0); if (g.part < 1e-4f || a == b) g.part = 0; }
        view->a = g.a; view->b = g.b; view->part = g.part; view->lapse = info.span / info.frames;
        std::lock_guard<std::mutex> lock(g.shared->mutex);
        view->most = o.top > 0 && view->show != GasView::Dye ? (float)std::max(view->show == GasView::Heat && info.heats ? o.top - (info.kelvin - 273.15) : o.top, 1e-9) : g.shared->most[view->show];
        view->light /= g.shared->most[GasView::Dye];
    }
    if (o.stage == MaterialOptions::Build) { view->a = view->b = nullptr; view->part = 0; }
    if (!g.room.error.empty() && !view->a && !view->cover && g.room.problem.c[0] < 2) { g.view = nullptr; return; }
    if (!g.view || !g.view->same(*view)) g.view = view;
}

void UI::startGas() {
    GasNow& g = gas_;
    if (g.run.busy() || !g.room.error.empty()) return;
    g.note.clear();
    if (g.other) { g.film = nullptr; g.other = false; }
    if (!g.film) {
        GasFilmInfo info = g.room.info;
        info.key = g.key;
        info.name = document().name.empty() ? "Smoke" : document().name;
        std::ostringstream all;
        graph.write(all);
        info.graph = all.str();
        g.film = GasFilm::create(films::pathOf(g.key, info.name), info, g.note);
        if (!g.film) return;
        g.shared = std::make_shared<GasNow::Shared>();
        g.measured = 0; g.a = g.b = nullptr;
    }
    g.run.start(g.film, [r = g.request] { return std::move(roomOf(r, true).problem); });
    g.follow = true; simPlaying_ = true;
    if (graph.mat.stage == MaterialOptions::Build) graph.mat.stage = MaterialOptions::Field;
}

void UI::deleteFilm(const std::string& path) {
    GasNow& g = gas_;
    if (g.run.film() && g.run.film()->path == path) { if (g.run.busy()) return; g.run.forget(); }
    if (g.film && g.film->path == path) { g.film = nullptr; g.shared = std::make_shared<GasNow::Shared>(); g.a = g.b = nullptr; g.measured = 0; }
    g.trash.push_back(path);
    g.listed = false;
}

// The film and the final state do not have the same colors, nor the same time: one has seconds and the other one hours
void UI::airWay(int study, bool evolves) {
    MaterialOptions& o = graph.mat;
    if (study != o.study) {
        if (study == FemProblem::Gas ? o.show == 3 : o.show != GasView::Heat && o.show != GasView::Speed && o.show != GasView::Pressure) o.scale.clear();     // it was of something else
        static const int toFilm[] = {GasView::Speed, GasView::Heat, GasView::Pressure, GasView::Dye}, fromFilm[] = {0, 1, 0, 0, 2, 0};
        o.show = study == FemProblem::Gas ? toFilm[std::clamp(o.show, 0, 3)] : fromFilm[std::clamp(o.show, 0, 5)];
        std::swap(o.span, o.otherSpan); std::swap(o.steps, o.otherSteps);
        o.look.slice = true;
        fitMaterials_ = true;
    }
    o.study = study; o.evolves = evolves;
    if (evolves) { simPlaying_ = true; simStill_ = false; }
}

void UI::gasPanel(float width) {
    MaterialOptions& o = graph.mat;
    GasNow& g = gas_;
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
    const auto label = [&](const char* t) { if (*t) row_ = t; ImGui::SetCursorPosX(pad); ImGui::AlignTextToFramePadding(); rowName("Smoke film", t); ImGui::SameLine(pad + 72 * scale_); };
    const auto word = [&](const char* t) { ImGui::SameLine(0, gap); ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("%s", t); ImGui::SameLine(0, gap); };
    const auto after = [&](const char* t) { ImGui::SameLine(0, gap); ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("%s", t); };
    const auto rest = [&](float most) { return std::clamp(width - ImGui::GetCursorPosX() - pad, 30 * scale_, most * scale_); };
    const auto say = [&](const std::string& t, const char* help = "") { ImGui::SetCursorPosX(pad); ImGui::PushTextWrapPos(width - pad); ImGui::TextDisabled("%s", t.c_str()); ImGui::PopTextWrapPos(); if (*help) tooltip(help); };
    const GasRoom& room = g.room;
    const bool results = o.stage != MaterialOptions::Build, mine = g.run.film() && g.film == g.run.film(), busy = g.run.busy();
    const GasRun::Report now = g.run.report();

    if (!results) {
        label("1 unit");
        static const char* const lengths[] = {"m", "cm", "mm"};
        for (int i = 0; i < 3; i++) { if (i) ImGui::SameLine(0, small); if (choice(lengths[i], o.unit == i, "How long 1 is in the drawing. A thing of 1 cm and one of 1 m do not have the same field, heat or wind")) o.unit = i; }
        ImGui::SetCursorPosY(ImGui::GetCursorPosY() + 2 * scale_); ImGui::Separator();
        return;
    }
    if (!room.error.empty()) { ImGui::SetCursorPosX(pad); ImGui::PushTextWrapPos(width - pad); ImGui::PushStyleColor(ImGuiCol_Text, vec(theme_.error)); ImGui::TextUnformatted(room.error.c_str()); ImGui::PopStyleColor(); ImGui::PopTextWrapPos(); }
    // The calculation
    const float button = ImGui::GetFrameHeight();
    const bool other = busy && !mine;
    if (g.other) {
        say("Another version of the program made this film. It can be seen, but not continued, because its bricks are not the same ones.");
        ImGui::SetCursorPosX(pad);
        ImGui::BeginDisabled(busy);
        if (ImGui::Button("Calculate it again")) startGas();
        ImGui::EndDisabled();
        tooltip("A new film of this graph. The old one stays in Films until you delete it");
        after(("about " + lapse(room.seconds(gasRate()))).c_str());
    } else if (other || (mine && (busy || now.state == GasRun::Failed)) || (g.film && !g.film->finished()) || !g.film) {
        const auto film = other ? g.run.film() : g.film;
        const double part = film ? std::clamp(busy ? now.time / film->info.span : film->count() ? film->time(film->count() - 1) / film->info.span : 0, 0.0, 1.0) : 0;
        if (film) {
            ImGui::SetCursorPosX(pad);
            static const char* const doing[] = {"Waiting", "Preparing", "Calculating", "Paused", "Saving", "Finished", "Stopped", "Stopped"};
            const std::string title = std::string(busy || mine ? doing[now.state] : "Not finished") + (now.state == GasRun::Starting && busy ? "" : ": " + text("%.0f", 100 * part) + " %") + (busy && now.state == GasRun::Running && std::isfinite(now.left) ? ", " + lapse(now.left) + " left" : "");
            ImGui::PushStyleColor(ImGuiCol_PlotHistogram, accent);
            const ImVec2 corner = ImGui::GetCursorScreenPos(), size = ImGui::CalcTextSize(title.c_str());
            ImGui::ProgressBar((float)part, {width - 2 * pad, button}, "");
            ImGui::GetWindowDrawList()->AddText({corner.x + (width - 2 * pad - size.x) / 2, corner.y + (button - size.y) / 2}, color(theme_.text), title.c_str());
            ImGui::PopStyleColor();
        }
        if (other) say("It is another film: " + film->info.name);
        ImGui::SetCursorPosX(pad);
        if (busy) {
            if (now.state == GasRun::Paused) { if (ImGui::Button("Go on")) g.run.pause(false); }
            else if (ImGui::Button("Pause")) g.run.pause(true);
            tooltip("The computer is free while it waits, and what is done is saved");
            ImGui::SameLine(0, gap);
            if (ImGui::Button("Stop")) g.run.stop();
            tooltip("It saves its state, so it can continue later, also after the program closes");
            if (mine) { ImGui::SameLine(0, gap); if (choice("Follow", g.follow, "The last picture is seen as soon as it is ready")) g.follow = !g.follow; }
        } else {
            ImGui::BeginDisabled(!room.error.empty());
            ImGui::PushStyleColor(ImGuiCol_Button, accent);
            if (ImGui::Button(g.film && g.film->count() > 0 ? "Continue" : "Calculate")) startGas();
            ImGui::PopStyleColor();
            ImGui::EndDisabled();
            tooltip("It works in other threads with little priority, and it can be stopped at any moment. The film is saved while it is made");
            if (!g.film || !g.film->count()) if (room.error.empty()) { after(("about " + lapse(room.seconds(gasRate())) + ", " + megabytes(GasSolver::memory(room.problem) + room.problem.bricks() * 80.0 / 1048576) + " of memory").c_str()); }
        }
        if (mine && !now.message.empty() && now.state == GasRun::Failed) { ImGui::SetCursorPosX(pad); ImGui::PushTextWrapPos(width - pad); ImGui::PushStyleColor(ImGuiCol_Text, vec(theme_.error)); ImGui::TextUnformatted(now.message.c_str()); ImGui::PopStyleColor(); ImGui::PopTextWrapPos(); }
        if (!g.note.empty()) { ImGui::SetCursorPosX(pad); ImGui::PushTextWrapPos(width - pad); ImGui::PushStyleColor(ImGuiCol_Text, vec(theme_.error)); ImGui::TextUnformatted(g.note.c_str()); ImGui::PopStyleColor(); ImGui::PopTextWrapPos(); }
        if (busy && now.steps > 0) {
            if (now.rate > 0 && now.state == GasRun::Running) g.rate[!film->info.flat()] = now.rate;
            const bool well = now.retries == 0 && now.careful > 0.99;
            const ImVec2 p = ImGui::GetCursorScreenPos();
            ImGui::GetWindowDrawList()->AddCircleFilled({p.x + pad + 4 * scale_, p.y + ImGui::GetTextLineHeight() / 2}, 4 * scale_, well ? IM_COL32(80, 200, 120, 255) : IM_COL32(235, 170, 60, 255));
            ImGui::SetCursorPosX(pad + 14 * scale_);
            ImGui::TextUnformatted(well ? "Stable" : ("Difficult: it went back " + std::to_string(now.retries) + (now.retries == 1 ? " time" : " times") + ", with shorter steps").c_str());
            tooltip("If a value becomes impossible, it goes back to the last picture and tries again with shorter steps. After five times it stops, and what was calculated is still there");
            say(withUnit(now.time, "s", 3) + " of " + withUnit(film->info.span, "s", 3) + ", picture " + std::to_string(film->count()) + " of " + std::to_string(film->info.frames + 1));
            say(std::to_string(now.steps) + " steps, each one of " + withUnit(now.last, "s", 3) + (now.rate > 0 ? ". " + text("%.1f", now.rate / 1e6) + " million bricks each second" : ""));
            say("Largest Mach " + text("%.2f", now.mach) + ", mass of the air " + text("%+.2g", 100 * (now.mass - 1)) + " %", "The Mach number is the speed divided by the one of the sound that is used");
            say("Film " + megabytes(film->bytes() / 1048576) + ". Free: " + megabytes(films::freeDisk()) + " of disk, " + megabytes(films::freeMemory()) + " of memory");
        }
    }

    // The film
    if (g.film && g.film->count() > 1) {
        section("What you see", "These options only change the drawing. Nothing is calculated again", width);
        const double before = simTime_;
        const bool played = simPlaying_;
        timeBar(g.film->info.span, width);
        if (g.follow && (simTime_ != before || simPlaying_ != played)) g.follow = false;
        label("Show");
        static const char* const shows[] = {"Smoke", "Heat", "Speed", "Whirls", "Pressure", "Shocks"}, * const about[] = {"The smoke. What is very hot also glows", "Red where it is hotter than the air outside, and blue where it is colder", "How fast it goes, and lines along it", "How fast the air turns at each place, and to which side", "Red where there is more than outside, and blue where there is less",
            "Where the density changes, as a schlieren camera sees it: shock waves, sound and hot air"};
        for (int i = 0; i < 6; i++) { if (i == 3) label(" "); else if (i) ImGui::SameLine(0, small); if (choice(shows[i], o.show == i, about[i]) && o.show != i) { o.show = i; o.scale.clear(); } }
        if (o.show == GasView::Dye) {
            bool gives = o.strength != 0 && o.sides != MaterialOptions::Closed && o.smoke != MaterialOptions::NoSmoke;
            for (const Expression& e : graph.expressions) if (e.visible && e.piece) {
                const auto has = [&](const char* name) { const auto it = e.piece->amounts.find(name); return it != e.piece->amounts.end() && std::isfinite(it->second) && (it->second != 0 || !std::strcmp(name, "hot")); };
                const bool none = e.piece->amounts.count("smoke") && e.piece->amounts.at("smoke") == 0;
                gives = gives || (!none && (has("speed") || (e.piece->material == "air" && (has("hot") || has("burst") || has("smoke") || has("watts")))));
            }
            if (!gives) say(std::string("Nothing gives smoke here, so all is black. Choose Heat or Speed") + (o.strength != 0 ? ", or some lines of smoke in the wind" : ", or write some smoke in a piece of air"));
        }
        if (o.space) {
            label("Seen as");
            if (choice("Cut", !o.look.volume, "One plane, with the same colors as a film in 2D. With the mouse over it you see its values")) o.look.volume = false;
            ImGui::SameLine(0, small);
            if (choice("Cloud", o.look.volume, "All the smoke, that can be seen through. It has a shadow of itself, as the real one")) o.look.volume = true;
            if (!o.look.volume) {
                ImGui::SameLine(0, gap);
                if (choice("Open the parts", o.open, "The side of the parts and of the space that is nearer to you is not seen")) o.open = !o.open;
                label("Plane");
                static const char* const planes[] = {"xy", "xz", "yz"}, * const axes[] = {"z =", "y =", "x ="}, * const ways[] = {"Upright, seen from the front. It is the one of a film in 2D", "Flat, seen from above", "Upright, seen from a side"};
                for (int i = 0; i < 3; i++) { if (i) ImGui::SameLine(0, small); if (choice(planes[i], o.look.plane == i, ways[i])) o.look.plane = i; }
                word(axes[o.look.plane]);
                textBox(0, "at", o.look.at, "0", rest(60), "Place of the plane. It can be the name of a slider, to move it");
            }
        }
        if (o.show != GasView::Dye && g.view) {
            static const char* const units[] = {"", "\xC2\xB0""C", "m/s", "1/s", "Pa", "1/m"};
            label("Colors to");
            textBox(0, "scale", o.scale, text("%.4g", g.view->most + (o.show == GasView::Heat && g.view->heats ? g.view->kelvin - 273.15 : 0)).c_str(), 60 * scale_, "The value of the last color. If it is empty, the program chooses it for this film. Write the same number in two films, for example in 2D and in 3D, and the same color is then the same value in both");
            after(units[o.show]);
        }
        if (o.show == GasView::Dye || (o.space && o.look.volume)) {
        label("Light");
        double light = std::log(o.bright);
        if (track("##bright", light, std::log(0.2), std::log(5.0), width - ImGui::GetCursorPosX() - pad)) { o.bright = std::exp(light); changed_ = true; }
        tooltip("Brighter or darker smoke. In a cloud, also how much it hides what is behind");
        }
        label("Plays in");
        textBox(0, "pace", o.pace, "10", 40 * scale_, "Seconds that the whole film takes on the screen");
        const double slower = o.lasts / g.film->info.span;
        after(("s, " + (slower >= 1 ? text("%.3g", slower) + " times slower" : text("%.3g", 1 / slower) + " times faster") + " than real").c_str());
        if (g.film->info.heats) {
            label("Graph");
            if (choice("Temperature", o.plot != 0, "The mean one of each solid, along the film")) o.plot = o.plot ? 0 : 1;
            // How much the solids still change in the last tenth of it, against all that they changed
            if (const auto moments = g.film->moments(); g.film->finished() && moments.size() > 20) {
                double still = 0, all = 0;
                const auto &last = moments.back().heat, &before = moments[moments.size() * 9 / 10].heat, &first = moments.front().heat;
                for (size_t b = 0; b < last.size() && b < before.size() && b < first.size(); b++) if (std::fabs(last[b].warm - first[b].warm) > all) { all = std::fabs(last[b].warm - first[b].warm); still = last[b].warm - before[b].warm; }
                if (all > 0.5 && std::fabs(still) > 0.05 * all) say(std::string("At the end they still ") + (still > 0 ? "rise" : "fall") + ": " + text("%.2g", std::fabs(still)) + " \xC2\xB0""C in the last tenth", "The film ends before the temperatures do. For their final values make the solids change faster, or use a longer time");
            }
        }
        gasForces(width);
    }
    ImGui::SetCursorPos({pad, ImGui::GetCursorPosY() + 3 * scale_});
    if (ImGui::Button("Films...")) { ImGui::OpenPopup("films"); g.listed = false; }
    tooltip("The ones that are saved in this computer. A film is found again when its graph is opened");
    if (g.film && !(busy && mine)) {
        ImGui::SameLine(0, gap);
        if (ImGui::Button("Delete this film")) ImGui::OpenPopup("sure");
        if (ImGui::BeginPopup("sure")) {
            ImGui::TextUnformatted(("It has " + megabytes(g.film->bytes() / 1048576) + ", and it would have to be calculated again").c_str());
            if (ImGui::Button("Delete it")) { deleteFilm(std::string(g.film->path)); ImGui::CloseCurrentPopup(); }
            ImGui::SameLine();
            if (ImGui::Button("Keep it")) ImGui::CloseCurrentPopup();
            ImGui::EndPopup();
        }
    }
    filmList();
    section("What is calculated", "Each change here is another film. The ones that you already have stay saved, so they are found again when you go back", width);

    // What is calculated
    label("1 unit");
    static const char* const lengths[] = {"m", "cm", "mm"};
    for (int i = 0; i < 3; i++) { if (i) ImGui::SameLine(0, small); if (choice(lengths[i], o.unit == i, "How long 1 is in the drawing. A thing of 1 cm and one of 1 m do not have the same field, heat or wind")) o.unit = i; }
    label("Wind");
    textBox(0, "arrives", o.arrives, "0", 46 * scale_, "Its speed. With 0 the air only moves because of what is hot, blows or explodes. Over 343 m/s it is supersonic. It can be the name of a slider");
    word("m/s towards");
    textBox(0, "direction", o.direction, "0", rest(46), "Direction where it goes, in degrees: 0 is to the right and 90 is up");
    after("\xC2\xB0");
    if (o.strength != 0 && o.sides != MaterialOptions::Closed) {
        label("Smoke");
        static const char* const smokes[] = {"Rainbow", "Two", "White", "None"}, * const what[] = {"Lines of smoke that enter with the wind, each one with its color", "Blue below and orange above, to see how they mix", "As in a real wind tunnel", "Only the one of the pieces of air"};
        for (int i = 0; i < 4; i++) { if (i) ImGui::SameLine(0, small); if (choice(smokes[i], o.smoke == i, what[i])) o.smoke = i; }
        if (o.smoke != MaterialOptions::NoSmoke) { label(" "); textBox(0, "rows", o.lineCount, o.space ? "9" : "16", 40 * scale_, "How many lines there are in the height of the space"); after("lines"); }
    }
    if (room.info.heats) {
        label("Solids");
        ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("change"); ImGui::SameLine(0, gap);
        textBox(0, "hurry", o.hurry, text("%.9g", room.usualFaster).c_str(), 60 * scale_, "The air needs some seconds, and a solid minutes or hours. So in the film the solids become hot or cold this many times faster, and how they end is the same. With 1 they are as slow as the real ones");
        after("times faster");
        say("The film has " + withUnit(room.info.span, "s", 3) + " of the air and " + lasting(room.info.span * room.info.faster) + " of the solids", "The heat that goes through each surface is the real one. Only the energy that a solid needs for each degree is divided by this number");
    }
    label("Sides");
    static const char* const sides[] = {"Open", "Ground", "Tunnel", "Closed"}, * const kinds[] = {"The air comes and goes at all of them, and so does the sound", "There is a floor under it", "A wind tunnel: the air cannot go through the sides that are along the wind", "A closed box"};
    for (int i = 0; i < 4; i++) { if (i) ImGui::SameLine(0, small); if (choice(sides[i], o.sides == i, kinds[i])) o.sides = i; }
    label("Time");
    textBox(0, "span", o.span, text("%.3g", room.usualSpan).c_str(), 60 * scale_, "Seconds that are calculated. If it is empty, about what the air needs to cross the space three times");
    word("s in");
    textBox(0, "steps", o.steps, o.space ? "240" : "360", rest(46), "Pictures that are saved. Between them the smoke is moved with the air, so it is always smooth");
    after("pictures");
    label("Detail");
    static const char* const details[] = {"Draft", "Quick", "Normal", "Fine"}, * const flat[] = {"160 bricks along the longest side. To see soon if the idea is good, but small whirls are lost", "320 bricks along the longest side", "640 bricks along the longest side. About 8 times longer than Quick", "1120 bricks along the longest side. About 40 times longer than Quick"},
        * const deep[] = {"65 thousand bricks. To see soon if the idea is good, but small whirls are lost", "260 thousand bricks", "900 thousand bricks. About 5 times longer than Quick", "2.6 million bricks. About 20 times longer than Quick"};
    for (int i = 0; i < 4; i++) { if (i) ImGui::SameLine(0, small); if (choice(details[i], i ? !o.draft && o.detail == i - 1 : o.draft, o.space ? deep[i] : flat[i])) { o.draft = !i; if (i) o.detail = i - 1; } }
    // The ones that are almost never changed
    const auto some = [](const std::string& s) { return s.find_first_not_of(' ') != std::string::npos; };
    std::string used;
    const auto use = [&](bool yes, const char* name) { if (yes) used += (used.empty() ? "" : ", ") + std::string(name); };
    use(some(o.air) || some(o.sticky), "air"); use(some(o.sun), "sun"); use(std::any_of(std::begin(o.edges), std::end(o.edges), some), "space"); use(o.fast, "sound");
    ImGui::SetCursorPosX(pad);
    if (ImGui::Button(g.more ? "Fewer options" : "More options")) g.more = !g.more;
    tooltip("The temperature of the air, the sun, the limits of the space, and the speed of the sound");
    if (!g.more && !used.empty()) after(("changed: " + used).c_str());
    if (g.more || (!room.error.empty() && used.find("space") != std::string::npos)) {
    label("Air");
    textBox(0, "air", o.air, "20", 40 * scale_, "Its temperature");
    word("\xC2\xB0""C, viscosity x");
    textBox(0, "sticky", o.sticky, "1", rest(46), "How many times the viscosity of the air. More of it is as a smaller or slower thing: the whirls are larger and calmer");
    label("Sun");
    textBox(0, "sun", o.sun, "0", 40 * scale_, "Its power on something that faces it, 0 to 1000 W/m\xC2\xB2. On a clear day about 900. It goes through glass, and the heat inside does not");
    word("W/m\xC2\xB2 at");
    textBox(0, "high", o.high, "45", 32 * scale_, "Degrees over the horizon. 90 is just above");
    if (o.space) { word("from"); textBox(0, "from", o.from, "0", rest(40), "Where it is, in degrees seen from above: 0 is at the right (x) and 90 at the front (z)"); }
    after("\xC2\xB0");
    static const char* const names[] = {"x0", "x1", "y0", "y1", "z0", "z1"};
    for (int k = 0; k < (o.space ? 3 : 2); k++) {
        label(k == 0 ? "Space" : k == 1 ? "" : " ");
        const auto usual = [&](double v) { return text("%.3g", v); };
        ImGui::AlignTextToFramePadding(); ImGui::TextDisabled(k == 0 ? "x" : k == 1 ? "y" : "z"); ImGui::SameLine(0, gap);
        textBox(0, names[2 * k], o.edges[2 * k], usual(room.usualLow[k]).c_str(), 52 * scale_, "Where the space that is calculated starts. If it is empty, it is chosen for these pieces");
        word("to");
        textBox(0, names[2 * k + 1], o.edges[2 * k + 1], usual(room.usualHigh[k]).c_str(), rest(52), "Where it ends");
    }
    label("Sound");
    if (choice("Slower", !o.fast, "Slow air is almost the same with a slower sound, and it is calculated many times faster. The sound is then six times faster than the wind. It is never changed when there are shocks or fast air")) o.fast = false;
    ImGui::SameLine(0, small);
    if (choice("Real", o.fast, "343 m/s at 20 degrees. With a slow wind it takes many more steps")) o.fast = true;
    }

    // What it will be
    ImGui::SetCursorPosY(ImGui::GetCursorPosY() + 2 * scale_);
    if (room.error.empty()) {
        if (room.thin >= 0) {
            std::string name;
            for (size_t i = 0; i < graph.expressions.size(); i++) if (graph.expressions[i].id == room.thin) name = "The line " + std::to_string(i + 1);
            say(name + " has only " + withUnit(room.thickness, "m", 3) + ", and a brick " + withUnit(room.info.step, "m", 2) + ". Choose a finer detail, less space" + (o.space ? ", or the final state" : ""), "A wall needs two bricks at least. If not, it has holes, and its temperature is not good");
        }
        const int* c = room.info.c;
        const std::string bricks = std::to_string(c[0]) + " x " + std::to_string(c[1]) + (o.space ? " x " + std::to_string(c[2]) : "") + " bricks";
        const std::string number = room.reynolds >= 1e4 ? text("%.2e", room.reynolds) : text("%.0f", room.reynolds);
        say(bricks + ", Reynolds " + number + (room.slowed ? "" : ", Mach " + text("%.2g", room.info.speed / room.info.realSound)), "Reynolds: how much the air goes on by itself, against how much its friction stops it. Over some thousands the wake is turbulent, and whirls that are smaller than a brick are not seen");
        if (o.strength != 0 && room.info.bodies.size() == 1) {
            const double across = room.info.size / room.info.step;
            say(text("%.0f", across) + " bricks across the solid" + (across < 23.5 ? ". Its forces need 24" : ""), "With fewer bricks the smoke is still a good picture, but the force across the wind can be very different");
        }
    }

    ImGui::SetCursorPosY(ImGui::GetCursorPosY() + 2 * scale_);
    ImGui::Separator();
}

void UI::leaveGas() {
    GasNow& g = gas_;
    if (g.key.empty()) return;
    g.key.clear(); g.shaped.clear();
    view3D.center = dvec3(0); view3D.nearer = 1;
    g.film = nullptr; g.a = g.b = nullptr; g.view = nullptr; g.shape = nullptr;
    g.shared = std::make_shared<GasNow::Shared>();
}

// A calculation goes on when its panel is not seen: another graph, or another tab
void UI::gasProgress() {
    GasNow& g = gas_;
    for (size_t i = g.trash.size(); i-- > 0;) if (films::remove(g.trash[i]) || !files::exists(g.trash[i])) g.trash.erase(g.trash.begin() + i);      // it waits until nobody reads it
    const auto film = g.run.film();
    if (!film || calculateNow) return;
    const GasRun::Report now = g.run.report();
    const bool busy = g.run.busy(), seen = smoky() && g.film == film && settings.showOptions;
    if (busy) g.told = false;
    if (seen && !busy) g.told = true;
    if (seen || g.told) return;
    ImGui::SetNextWindowPos({area_.x + area_.width / 2.0f, area_.y + 12 * scale_}, 0, {0.5f, 0});
    ImGui::SetNextWindowBgAlpha(0.92f);
    if (ImGui::Begin("###smoke", nullptr, ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_NoDocking | ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_NoMove)) {
        const double part = std::clamp(now.time / film->info.span, 0.0, 1.0);
        static const char* const doing[] = {"", "preparing", "", "paused, ", "saving, ", "ready", "stopped, ", "stopped, "};
        const std::string done = now.state == GasRun::Starting || now.state == GasRun::Finished ? "" : text("%.0f", 100 * part) + " %";
        ImGui::AlignTextToFramePadding();
        ImGui::TextUnformatted((film->info.name + ": " + doing[now.state] + done + (busy && now.state == GasRun::Running && std::isfinite(now.left) ? ", " + lapse(now.left) + " left" : "")).c_str());
        if (!now.message.empty()) tooltip(now.message.c_str());
        ImGui::SameLine();
        if (busy) {
            if (ImGui::Button(now.state == GasRun::Paused ? "Go on" : "Pause")) g.run.pause(now.state != GasRun::Paused);
            ImGui::SameLine();
            if (ImGui::Button("Stop")) g.run.stop();
            tooltip("It saves its state, so it can continue later");
        }
        if (!(smoky() && g.film == film)) { if (busy) ImGui::SameLine(); if (ImGui::Button("See it")) { g.told = !busy; start(Todo::Film, film->path); } }
        if (!busy) { ImGui::SameLine(); if (ImGui::Button("Close")) g.told = true; }
        ImGui::PushStyleColor(ImGuiCol_PlotHistogram, vec(theme_.palette[settings.accent], 0.75f));
        ImGui::ProgressBar((float)part, {-1, 4 * scale_}, "");
        ImGui::PopStyleColor();
    }
    ImGui::End();
}

// What to do with a film that nobody has calculated yet: without this the space would only be black
void UI::gasCard() {
    GasNow& g = gas_;
    MaterialOptions& o = graph.mat;
    if (!smoky() || o.stage == MaterialOptions::Build || calculateNow || !g.room.error.empty() || g.room.problem.c[0] < 2 || (g.film && (g.film->count() > 0 || (g.run.busy() && g.film == g.run.film())))) return;
    if (g.quickFor != g.key) { g.quickFor = g.key; MaterialRequest r = g.request; r.options.draft = true; g.quick = roomOf(r, false).seconds(1); }
    const bool busy = g.run.busy();
    ImGui::SetNextWindowPos({area_.x + area_.width / 2.0f, bottomEdge() - 18 * scale_}, 0, {0.5f, 1});
    ImGui::SetNextWindowBgAlpha(0.95f);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, {14 * scale_, 11 * scale_});
    if (ImGui::Begin("###card", nullptr, ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_NoDocking | ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_NoMove)) {
        const float wide = std::min(400 * scale_, area_.width - 60.0f * scale_);
        ImGui::TextUnformatted("This film is not calculated yet");
        ImGui::PushTextWrapPos(ImGui::GetCursorPosX() + wide);
        ImGui::TextDisabled("%s", busy ? "The computer is busy with another film. When it is ready, or if you stop it, this one can start." : "The black space is the air. It is calculated once, for every moment, and then it plays. You can use the program meanwhile, and stop and continue it when you want.");
        ImGui::PopTextWrapPos();
        ImGui::BeginDisabled(busy);
        ImGui::PushStyleColor(ImGuiCol_Button, vec(theme_.palette[settings.accent], 0.55f));
        if (ImGui::Button(("Calculate, about " + lapse(g.room.seconds(gasRate()))).c_str())) startGas();
        ImGui::PopStyleColor();
        tooltip("With the detail that is chosen in the options");
        if (!o.draft) {
            ImGui::SameLine();
            if (ImGui::Button(("Only a draft, about " + lapse(g.quick / gasRate())).c_str())) { o.draft = true; g.begin = changed_ = true; }
            tooltip("Larger bricks, to see soon if this is what you want. Later choose Quick, Normal or Fine in Detail for a better one");
        }
        ImGui::EndDisabled();
        if (!g.note.empty()) { ImGui::PushTextWrapPos(ImGui::GetCursorPosX() + wide); ImGui::TextUnformatted(g.note.c_str()); ImGui::PopTextWrapPos(); }
    }
    ImGui::End();
    ImGui::PopStyleVar();
}

// Some seconds without any change look like an error, so it says what it is doing
void UI::busyNote() {
    if (!graph.materials || smoky() || calculateNow) return;
    const JobPtr job = graph.mat.space ? solids_.job() : materials_.job();
    if (!job || job->seconds() < 1.5) return;
    const bool air = graph.mat.study == FemProblem::Air, first = !(graph.mat.space ? (bool)solidNow_ : (bool)materialNow_);
    const std::string t = std::string(air ? "Calculating the air" : "Calculating") + ", " + text("%.0f s", job->seconds()) + (first ? "" : ". What you see is still rough, or the one before");
    const ImVec2 size = ImGui::CalcTextSize(t.c_str()), p = {area_.x + (area_.width - size.x) / 2 + 12 * scale_, area_.y + (gas_.run.busy() ? 62 : 16) * scale_};
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    list->AddRectFilled({p.x - 34 * scale_, p.y - 7 * scale_}, {p.x + size.x + 12 * scale_, p.y + size.y + 7 * scale_}, color(theme_.panel, 0.92f), 6 * scale_);
    const ImVec2 c = {p.x - 17 * scale_, p.y + size.y / 2};
    const float turn = (float)std::fmod(ImGui::GetTime() * 5.5, 6.283185);
    list->AddCircle(c, 7 * scale_, color(theme_.text, 0.15f), 0, 2.2f * scale_);
    list->PathArcTo(c, 7 * scale_, turn, turn + 1.7f, 16);
    list->PathStroke(color(theme_.palette[settings.accent]), 0, 2.2f * scale_);
    list->AddText(p, color(theme_.text), t.c_str());
}

void UI::filmList() {
    GasNow& g = gas_;
    ImGui::SetNextWindowSizeConstraints({360 * scale_, 0}, {620 * scale_, 460 * scale_});
    if (!ImGui::BeginPopup("films")) return;
    if (!g.listed) { g.list = films::all(); g.listed = true; g.sure.clear(); }
    double all = 0;
    for (const auto& f : g.list) all += f.bytes;
    ImGui::TextDisabled("%s", g.list.empty() ? "There are no films yet" : (std::to_string(g.list.size()) + (g.list.size() == 1 ? " film, " : " films, ") + megabytes(all / 1048576) + ". Click one to open its graph").c_str());
    std::string gone, chosen;
    for (const auto& f : g.list) {
        ImGui::PushID(f.path.c_str());
        const bool here = g.run.busy() && g.run.film() && g.run.film()->path == f.path;
        if (ImGui::Selectable((f.name + "##film").c_str(), g.film && g.film->path == f.path, ImGuiSelectableFlags_AllowOverlap, {0, ImGui::GetFrameHeight()})) chosen = f.path;
        ImGui::SameLine(210 * scale_);
        ImGui::TextDisabled("%s, %s", megabytes(f.bytes / 1048576).c_str(), f.frames >= f.wanted ? "finished" : (text("%.0f", 100.0 * std::max(f.frames - 1, 0) / std::max(f.wanted - 1, 1)) + " %").c_str());
        ImGui::SameLine(330 * scale_);
        ImGui::BeginDisabled(here);
        const bool sure = g.sure == f.path;
        if (ImGui::SmallButton(sure ? "Sure?" : "Delete")) { if (sure) gone = f.path; else g.sure = f.path; }
        ImGui::EndDisabled();
        ImGui::PopID();
    }
    if (ImGui::Button("Show the folder")) files::showFolder(films::folder());
    if (!gone.empty()) deleteFilm(gone);
    if (!chosen.empty()) { start(Todo::Film, chosen); ImGui::CloseCurrentPopup(); }
    ImGui::EndPopup();
}

// The temperature of a solid at the moment that is seen
void UI::gasResults(const Expression& e, float width) {
    const GasNow& g = gas_;
    const float left = ImGui::GetCursorPosX();
    if (g.film && g.film->info.heats && graph.mat.stage != MaterialOptions::Build && e.visible) {
        const GasFilmInfo& info = g.film->info;
        const size_t b = std::find(info.bodies.begin(), info.bodies.end(), e.id) - info.bodies.begin();
        const auto moments = g.film->moments();
        const GasFilm::Moment* now = nullptr;
        for (const auto& m : moments) if (b < m.heat.size() && (!now || m.time <= simTime_ * (1 + 1e-9))) now = &m;
        if (now) {
            const GasHeat& h = now->heat[b];
            const double deep = info.flat() && info.depth > 0 ? info.depth : 1;
            const char* const unit = info.flat() && !(info.depth > 0) ? "W/m" : "W";
            const auto result = [&](const std::string& name, const char* help) { ImGui::SetCursorPosX(left); ImGui::PushTextWrapPos(left + width); ImGui::TextUnformatted(name.c_str()); ImGui::PopTextWrapPos(); tooltip(help); };
            result(text("%.4g", h.warm - 273.15) + " \xC2\xB0""C,  from " + text("%.4g", h.coldest - 273.15) + " to " + text("%.4g", h.hottest - 273.15), "Mean temperature at this moment, and the limits");
            std::string takes = h.gives < 0 ? "Takes " + withUnit(-h.gives * deep, unit, 3) + " from the air" : "Gives " + withUnit(h.gives * deep, unit, 3) + " to the air";
            if (std::fabs(h.radiates) > 1e-3 * std::fabs(h.gives)) takes += ",  radiates " + withUnit(h.radiates * deep, unit, 3);
            if (h.sun > 0) takes += ",  takes " + withUnit(h.sun * deep, unit, 3) + " of sun";
            result(takes, "The mean heat since the picture before. What is radiated goes to the other solids and to the outside, as light that is not seen");
            ImGui::Dummy({1, 4 * scale_});
            return;
        }
    }
    ImGui::Dummy({1, 1});
}

// What the air does to each solid, along the time
void UI::gasForces(float width) {
    const auto film = gas_.film;
    const auto moments = film->moments();
    const GasFilmInfo& info = film->info;
    if (moments.size() < 4 || info.bodies.empty() || (info.heats && graph.mat.strength == 0)) return;
    for (size_t k = 1; k < moments.size(); k++) if (moments[k].force.size() < info.bodies.size()) return;      // a damaged file
    const float pad = 10 * scale_, height = 74 * scale_;
    const char* const unit = info.flat() ? "N/m" : "N";
    // The first moments are only how it starts
    const size_t from = moments.size() * 2 / 5;
    for (size_t b = 0; b < info.bodies.size() && b < 3; b++) {
        const Expression* line = nullptr;
        for (const Expression& e : graph.expressions) if (e.id == info.bodies[b]) line = &e;
        double low = 1e300, high = -1e300, mean[3] = {};
        std::vector<double> sorted;
        for (size_t k = 1; k < moments.size(); k++) for (int d = 0; d < 2; d++) sorted.push_back(moments[k].force[b][d]);
        if (sorted.size() < 6) return;
        std::sort(sorted.begin(), sorted.end());
        low = std::min(0.0, sorted[sorted.size() / 50]); high = std::max(0.0, sorted[sorted.size() - 1 - sorted.size() / 50]);
        if (!(high > low)) continue;
        for (size_t k = from; k < moments.size(); k++) for (int d = 0; d < 3; d++) mean[d] += moments[k].force[b][d] / (moments.size() - from);
        ImGui::SetCursorPosX(pad);
        const std::string name = info.bodies.size() > 1 && line ? "On the line " + std::to_string(line - graph.expressions.data() + 1) + ": " : "";
        ImGui::TextUnformatted((name + "Force " + withUnit(mean[0], unit, 3) + " to the right, " + withUnit(mean[1], unit, 3) + " up").c_str());
        tooltip(info.flat() ? "The mean one of the last part of the film, for each metre along z" : "The mean one of the last part of the film");
        const double wind = graph.mat.strength, press = 0.5 * info.density * wind * wind;
        if (wind != 0 && info.flat() && info.size > 0) {
            ImGui::SetCursorPosX(pad);
            const double cx = std::cos(graph.mat.angle), cy = std::sin(graph.mat.angle);
            ImGui::TextDisabled("Drag coefficient %.3g, lift %.3g, by its height", (mean[0] * cx + mean[1] * cy) / press / info.size, (mean[1] * cx - mean[0] * cy) / press / info.size);
            tooltip("The force divided by the pressure of the wind and by the height of the pieces, across the wind. For a wing the books divide by its length, so multiply them by its height and divide by its length");
        }
        if (const double pace = wind != 0 && info.size > 0 ? GasFilm::pace(moments, b, {-std::sin(graph.mat.angle), std::cos(graph.mat.angle), 0}) : 0; pace > 0) {
            ImGui::SetCursorPosX(pad);
            ImGui::TextDisabled("Goes up and down %.3g times each second, Strouhal %.2g", pace, pace * info.size / wind);
            tooltip("Each whirl that leaves it pushes it to one side, and the next one to the other. This pace, multiplied by its height across the wind and divided by the wind, is the number of Strouhal. For a cylinder it is about 0.2, from a wire to a chimney");
        }
        ImDrawList* list = ImGui::GetWindowDrawList();
        for (int d = 0; d < 2; d++) {
            if (d) ImGui::SameLine(0, 14 * scale_); else ImGui::SetCursorPosX(pad);
            const ImVec2 q = ImGui::GetCursorScreenPos();
            const float y = q.y + ImGui::GetTextLineHeight() / 2;
            list->AddLine({q.x, y}, {q.x + 16 * scale_, y}, color(theme_.palette[d ? 1 : 0]), 2 * scale_);
            ImGui::Dummy({16 * scale_, 1}); ImGui::SameLine(0, 5 * scale_);
            ImGui::TextDisabled(d ? "up" : "to the right");
        }
        ImGui::SetCursorPosX(pad);
        const ImVec2 p = ImGui::GetCursorScreenPos();
        const float w = width - 2 * pad;
        ImGui::Dummy({w, height});
        list->AddRectFilled(p, {p.x + w, p.y + height}, color(theme_.field), 4 * scale_);
        const auto place = [&](double t, double v) { return ImVec2(p.x + (float)(t / info.span) * w, p.y + height - 5 * scale_ - (float)((std::clamp(v, low, high) - low) / (high - low)) * (height - 10 * scale_)); };
        list->AddLine(place(0, 0), place(info.span, 0), color(theme_.text, 0.25f));
        for (int d = 0; d < 2; d++) {
            std::vector<ImVec2> points;
            for (size_t k = 1; k < moments.size(); k++) points.push_back(place(moments[k].time, moments[k].force[b][d]));
            list->AddPolyline(points.data(), (int)points.size(), color(theme_.palette[d ? 1 : 0]), 0, 1.5f * scale_);
        }
        list->AddLine({place(simTime_, 0).x, p.y}, {place(simTime_, 0).x, p.y + height}, color(theme_.text, 0.5f));
    }
}

void UI::gasLabels() {
    GasNow& g = gas_;
    const MaterialOptions& o = graph.mat;
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    if (!o.space) {
        list->PushClipRect({(float)area_.x, (float)area_.y}, {(float)(area_.x + area_.width), bottomEdge()});
        const auto pixel = [&](glm::dvec2 p) { const glm::dvec2 q = glm::clamp(view2D.toPixel(p, area_), -1e5, 1e5); return ImVec2((float)q.x, (float)q.y); };
        if (g.shape) for (const auto& s : g.shape->lines) {
            const auto it = std::find_if(graph.expressions.begin(), graph.expressions.end(), [&](const Expression& e) { return e.id == s.id; });
            if (it == graph.expressions.end() || !it->visible || (s.solid && o.stage != MaterialOptions::Build)) continue;
            const ImU32 ink = color(colorOf(*it, baseTheme(0)), s.solid || o.stage == MaterialOptions::Build ? 0.95f : 0.35f);
            for (size_t i = 0; i + 1 < s.points.size(); i += 2) list->AddLine(pixel(s.points[i]), pixel(s.points[i + 1]), ink, (s.solid ? 1.8f : 1.2f) * scale_);
        }
        list->PopClipRect();
        if (o.stage == MaterialOptions::Build) { drawBuild(); return; }
    }
    if (o.space && g.view) {
        // The length of three edges of its box
        const glm::mat4 mvp = view3D.matrix(area_, settings.fieldOfView);
        const auto spot = [&](const dvec3& p) { const glm::vec4 c = mvp * glm::vec4(glm::vec3(p / view3D.range), 1); return ImVec2(area_.x + (c.x / c.w * 0.5f + 0.5f) * area_.width, area_.y + (0.5f - c.y / c.w * 0.5f) * area_.height); };
        const dvec3 low = g.view->low, high = g.view->high;
        const vec3 eye = view3D.eye() * (float)view3D.range;
        const double unit = o.unit == 0 ? 1 : o.unit == 1 ? 0.01 : 0.001;
        for (int k = 0; k < 3; k++) {
            // The two sides where they are not over the smoke: below, and the one that is nearer
            dvec3 p = (low + high) / 2.0;
            p.y = k == 1 ? p.y : low.y;
            if (k != 0) p.x = k == 1 ? (eye.x > p.x ? low.x : high.x) : (eye.x > p.x ? high.x : low.x);
            if (k != 2) p.z = eye.z > p.z ? high.z : low.z;
            const ImVec2 q = spot(p), middle = spot((low + high) / 2.0);
            const std::string t = std::string(1, "xyz"[k]) + "  " + withUnit((high[k] - low[k]) * unit, "m", 3) + "\n" + text("%.3g", low[k]) + " to " + text("%.3g", high[k]);
            const ImVec2 size = ImGui::CalcTextSize(t.c_str());
            const float away = std::hypot(q.x - middle.x, q.y - middle.y) + 1;
            const ImVec2 at = {q.x + (q.x - middle.x) / away * (size.x / 2 + 8 * scale_) - size.x / 2, q.y + (q.y - middle.y) / away * (size.y / 2 + 8 * scale_) - size.y / 2};
            list->AddText({std::clamp(at.x, area_.x + 4.0f, std::max(area_.x + area_.width - size.x - 4, area_.x + 4.0f)), at.y}, color(theme_.text, 0.75f), t.c_str());
        }
    }
    materialGraph();
    if (!g.view || !g.view->a) return;
    const char* const titles[] = {"", g.view->heats ? "Temperature" : "Hotter than the air outside", "Speed", "Whirls", "Pressure over the one outside", "Change of the density"}, * const units[] = {"", " \xC2\xB0""C", "m/s", " 1/s", "Pa", " 1/m"};
    const int show = g.view->show;
    if (show != GasView::Dye && settings.showLegend) {
        const float margin = 16 * scale_, line = ImGui::GetTextLineHeight(), pad = 8 * scale_, height = 12 * scale_, w = std::min(220 * scale_, area_.width * 0.5f);
        const ImVec2 a = {area_.x + area_.width - margin - w, bottomEdge() - 16 * scale_ - line - height - 4 * scale_};
        list->AddRectFilled({a.x - pad, a.y - line - 4 * scale_ - pad}, {a.x + w + pad, a.y + height + line + 4 * scale_ + pad}, color(theme_.panel, 0.85f), 6 * scale_);
        list->AddText({a.x, a.y - line - 4 * scale_}, color(theme_.text), titles[show]);
        float coldest;
        { std::lock_guard<std::mutex> lock(g.shared->mutex); coldest = g.shared->coldest; }
        const bool two = gasSigned(show) && !(show == GasView::Swirls && o.space) && !(show == GasView::Heat && coldest < 0.04f * g.view->most);
        for (int i = 0; i < 32; i++) {
            const auto at = [&](int k) { const double x = k / 32.0; return color(gasColor(show, gasSigned(show) && !two ? 0.5 + 0.5 * x : show == GasView::Shocks ? 1 - std::exp(-3.2 * x) : x)); };
            list->AddRectFilledMultiColor({a.x + w * i / 32, a.y}, {a.x + w * (i + 1) / 32, a.y + height}, at(i), at(i + 1), at(i + 1), at(i));
        }
        const auto value = [&](double v) { return show == GasView::Speed || show == GasView::Pressure ? withUnit(v, units[show], 3) : text("%.4g", v) + units[show]; };
        const double middle = show == GasView::Heat && g.view->heats ? g.view->kelvin - 273.15 : 0;
        const std::string low = value(middle + (two ? -g.view->most : 0)), high = value(middle + g.view->most);
        const float y = a.y + height + 3 * scale_;
        list->AddText({a.x, y}, color(theme_.text, 0.8f), low.c_str());
        list->AddText({a.x + w - ImGui::CalcTextSize(high.c_str()).x, y}, color(theme_.text, 0.8f), high.c_str());
    }
    // The values under the mouse
    const ImGuiIO& io = ImGui::GetIO();
    if ((o.space && !g.view->cut) || io.WantCaptureMouse || dragging_ || io.MousePos.x < area_.x || io.MousePos.y < area_.y) return;
    dvec3 place(view2D.toGraph({io.MousePos.x, io.MousePos.y}, area_), 0);
    if (o.space && !onPlane(o.look, place)) return;
    const dvec3 in = (place - g.view->low) / glm::max(g.view->high - g.view->low, dvec3(1e-300)) * dvec3(g.view->c[0], g.view->c[1], g.view->c[2]);
    if (!(in.x >= 0 && in.y >= 0 && in.x < g.view->c[0] && in.y < g.view->c[1]) || (o.space && !(in.z >= 0 && in.z < g.view->c[2]))) return;
    const size_t n = (size_t)in.x + (size_t)g.view->c[0] * ((size_t)in.y + (o.space ? (size_t)g.view->c[1] * (size_t)in.z : 0));
    const GasFrame& f = g.view->part > 0.5f && g.view->b ? *g.view->b : *g.view->a;
    if (g.view->cover && (*g.view->cover)[n] > 200) { if (g.view->heats && !f.part[Warm].empty()) mouseLabel({"T = " + text("%.4g", f.value(Warm, n) + g.view->kelvin - 273.15) + units[1]}); return; }
    const std::string fast = o.space ? withUnit(f.value(SpeedX, n), "m/s", 3) : withUnit(std::hypot(f.value(SpeedX, n), f.value(SpeedY, n)), "m/s", 3) + "   (" + withUnit(f.value(SpeedX, n), "m/s", 2) + ", " + withUnit(f.value(SpeedY, n), "m/s", 2) + ")";
    std::vector<std::string> texts = {"v = " + fast, "p = " + withUnit(f.value(Press, n), "Pa", 3) + " over the one outside"};
    if (!f.part[Warm].empty()) texts.push_back("T = " + text("%.4g", f.value(Warm, n) + g.view->kelvin - 273.15) + units[1]);
    mouseLabel(texts);
}
