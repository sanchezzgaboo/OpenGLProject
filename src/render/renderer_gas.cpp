// A gas between two pictures of its film, in the plane and in the space. See Gas.shader and Cloud.shader
#include "render/renderer.h"
#include "base/background.h"
#include "render/gl_debug.h"
#include "render/shader.h"

#include <algorithm>
#include <cmath>
#include <glm/gtc/matrix_transform.hpp>

// In renderer.cpp
void set(unsigned int p, const char* name, float v);
void set(unsigned int p, const char* name, int v);
void set(unsigned int p, const char* name, glm::vec2 v);
void set(unsigned int p, const char* name, glm::vec3 v);
void set(unsigned int p, const char* name, const glm::mat4& v);

static void values(unsigned int texture, bool flat, const int* c, int parts, const std::vector<unsigned char>& data) {
    const unsigned int kind = flat ? GL_TEXTURE_2D : GL_TEXTURE_3D, inside = parts == 1 ? GL_R8 : GL_RGBA8, format = parts == 1 ? GL_RED : GL_RGBA;
    glBindTexture(kind, texture);
    glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
    for (const unsigned int side : {GL_TEXTURE_WRAP_S, GL_TEXTURE_WRAP_T, GL_TEXTURE_WRAP_R}) if (!flat || side != GL_TEXTURE_WRAP_R) glTexParameteri(kind, side, GL_CLAMP_TO_EDGE);
    for (const unsigned int filter : {GL_TEXTURE_MIN_FILTER, GL_TEXTURE_MAG_FILTER}) glTexParameteri(kind, filter, GL_LINEAR);
    if (flat) { GLCall(glTexImage2D(kind, 0, inside, c[0], c[1], 0, format, GL_UNSIGNED_BYTE, data.data())); }
    else { GLCall(glTexImage3D(kind, 0, inside, c[0], c[1], c[2], 0, format, GL_UNSIGNED_BYTE, data.data())); }
    glPixelStorei(GL_UNPACK_ALIGNMENT, 4);
}
static int channelOf(int show) { return show == GasView::Speed ? SpeedX : show == GasView::Swirls ? Swirl : show == GasView::Pressure ? Press : show == GasView::Shocks ? Edge : Warm; }

int Renderer::gasOf(const GasView& g, const std::shared_ptr<const GasFrame>& frame, int other) {
    const bool flat = g.c[2] == 1;
    const int show = flat ? 0 : channelOf(g.show);          // in 3D only what is seen is copied
    for (int k = 0; k < 2; k++) if (gasFrames_[k] == frame && gasShow_[k] == show) return k;
    const int k = other == 0 ? 1 : other == 1 ? 0 : gasFrames_[0] == g.b ? 1 : 0;
    const size_t all = (size_t)g.c[0] * g.c[1] * g.c[2];
    if (!gasTextures_[k][0]) glGenTextures(3, gasTextures_[k]);
    std::vector<unsigned char> data(all * 4);
    const auto put = [&](int place, int channel, unsigned char none) {
        const auto& from = channel < 0 ? frame->light : frame->part[channel];
        const bool some = from.size() == all;
        parallelFor(g.c[2] == 1 ? 1 : g.c[2], [&](int b) { const size_t part = all / (g.c[2] == 1 ? 1 : g.c[2]); for (size_t i = b * part; i < (b + 1) * part; i++) data[4 * i + place] = some ? from[i] : none; });
    };
    if (gasFrames_[k] != frame || flat) {
        put(0, Smoke1, 0); put(1, Smoke2, 0); put(2, Smoke3, 0); put(3, flat ? (int)Warm : -1, flat ? 128 : 255);
        values(gasTextures_[k][0], flat, g.c, 4, data);
    }
    if (flat) {
        put(0, SpeedX, 128); put(1, SpeedY, 128); put(2, Press, 128); put(3, Swirl, 128);
        values(gasTextures_[k][1], flat, g.c, 4, data);
        values(gasTextures_[k][2], flat, g.c, 1, frame->part[Edge].size() == all ? frame->part[Edge] : std::vector<unsigned char>(all, 0));
    } else {
        const auto& from = frame->part[show];
        values(gasTextures_[k][1], flat, g.c, 1, from.size() == all ? from : std::vector<unsigned char>(all, GasFrame::both(show) && show != SpeedX ? 128 : 0));
    }
    gasFrames_[k] = frame; gasShow_[k] = show;
    return k;
}

void Renderer::copyCover(const GasView& g) {
    if (!gasCover_) glGenTextures(1, &gasCover_);
    if (gasCovered_ != g.cover) {
        gasCovered_ = g.cover;
        if (g.cover) values(gasCover_, g.c[2] == 1, g.c, 1, *g.cover);
    }
}

static void bind(unsigned int program, const char* name, int place, unsigned int kind, unsigned int texture) {
    glActiveTexture(GL_TEXTURE0 + place);
    glBindTexture(kind, texture);
    set(program, name, place);
}
// The kind of a texture is chosen the first time that it is used, so the ones of the plane do not work for the space
void Renderer::gasKind(bool plane) {
    if (gasPlane_ == plane) return;
    gasPlane_ = plane;
    for (auto& t : gasTextures_) if (t[0]) { glDeleteTextures(3, t); t[0] = 0; }
    for (auto& f : gasFrames_) f = nullptr;
    for (int& show : gasShow_) show = -1;
    if (gasCover_) { glDeleteTextures(1, &gasCover_); gasCover_ = 0; }
    gasCovered_ = nullptr;
}

void Renderer::drawGas(const View2D& view, const Viewport& v) {
    const GasView& g = *gas;
    gasKind(true);
    int a = 0, b = 0;
    if (g.a) { a = gasOf(g, g.a, g.b && gasFrames_[0] == g.b ? 0 : g.b && gasFrames_[1] == g.b ? 1 : -1); b = g.b && g.b != g.a ? gasOf(g, g.b, a) : a; }
    copyCover(g);
    if (!gasNoise_) {
        // White noise that is a little smooth, and repeats without a border
        const int n = 256;
        std::vector<float> raw(n * n), soft(n * n);
        unsigned seed = 7;
        for (float& x : raw) { seed = seed * 1664525u + 1013904223u; x = (seed >> 16 & 1023) / 1023.0f; }
        for (int j = 0; j < n; j++) for (int i = 0; i < n; i++) { float sum = 0, w = 0; for (int y = -1; y <= 1; y++) for (int x = -1; x <= 1; x++) { const float q = std::exp(-0.9f * (x * x + y * y)); sum += q * raw[(i + x + n) % n + n * ((j + y + n) % n)]; w += q; } soft[i + n * j] = sum / w; }
        std::vector<unsigned char> bytes(n * n);
        for (int i = 0; i < n * n; i++) bytes[i] = (unsigned char)std::lround(255 * std::clamp((soft[i] - 0.5f) * 1.5f + 0.5f, 0.0f, 1.0f));
        glGenTextures(1, &gasNoise_);
        const int c[] = {n, n, 1};
        values(gasNoise_, true, c, 1, bytes);
        for (const unsigned int side : {GL_TEXTURE_WRAP_S, GL_TEXTURE_WRAP_T}) glTexParameteri(GL_TEXTURE_2D, side, GL_REPEAT);
    }
    const unsigned int p = gasFlat_;
    glUseProgram(p);
    static const char* const names[2][3] = {{"u_smokeA", "u_flowA", "u_moreA"}, {"u_smokeB", "u_flowB", "u_moreB"}};
    for (int k = 0; k < 2; k++) for (int i = 0; i < 3; i++) bind(p, names[k][i], 3 * k + i, GL_TEXTURE_2D, gasTextures_[k ? b : a][i]);
    bind(p, "u_cover", 6, GL_TEXTURE_2D, gasCover_);
    bind(p, "u_noise", 7, GL_TEXTURE_2D, gasNoise_);
    glActiveTexture(GL_TEXTURE0);
    set(p, "u_halfSize", glm::vec2(glm::dvec2(v.width, v.height) * 0.5 * view.unitsPerPixel));
    set(p, "u_low", glm::vec2(glm::dvec2(g.low) - view.center));
    set(p, "u_high", glm::vec2(glm::dvec2(g.high) - view.center));
    set(p, "u_size", glm::vec2(g.c[0], g.c[1]));
    set(p, "u_pixel", glm::vec2(view.unitsPerPixel));
    const auto scales = [&](const char* name, const GasFrame* f) {
        glm::vec4 s[3] = {glm::vec4(0), glm::vec4(0), glm::vec4(0)};
        if (f) { s[0] = {f->high[Smoke1], f->high[Smoke2], f->high[Smoke3], f->high[Warm]}; s[1] = {f->high[SpeedX], f->high[SpeedY], f->high[Press], f->high[Swirl]}; s[2].r = f->high[Edge]; }
        glUniform4fv(glGetUniformLocation(p, name), 3, &s[0].x);
    };
    scales("u_scaleA", g.a.get()); scales("u_scaleB", g.b ? g.b.get() : g.a.get());
    set(p, "u_part", g.b ? g.part : 0.0f);
    set(p, "u_move", glm::vec2(g.b ? glm::dvec2(g.lapse / (g.step * g.c[0]), g.lapse / (g.step * g.c[1])) : glm::dvec2(0)));
    set(p, "u_show", g.show); set(p, "u_most", g.most); set(p, "u_light", g.light); set(p, "u_kelvin", g.kelvin);
    glm::vec3 colors[9];
    for (int i = 0; i < 9; i++) colors[i] = gasColor(g.show, i / 8.0);
    glUniform3fv(glGetUniformLocation(p, "u_colors"), 9, &colors[0].x);
    set(p, "u_solid", g.cover ? 1.0f : 0.0f); set(p, "u_heats", g.heats ? 1.0f : 0.0f);
    set(p, "u_empty", g.a ? 0.0f : 1.0f);
    set(p, "u_phase", (float)((g.a ? g.a->time : 0) / std::max(g.lapse, 1e-300) * 0.05 + 0.05 * g.part - std::floor((g.a ? g.a->time : 0) / std::max(g.lapse, 1e-300) * 0.05)));
    set(p, "u_ink", glm::vec3(0.62f, 0.66f, 0.72f));
    glBindVertexArray(quadVao_);
    GLCall(glDrawArrays(GL_TRIANGLE_STRIP, 0, 4));
}

// The space is black inside, as the one of the plane. The parts and the smoke are drawn over it
void Renderer::darkBox(const View3D& view, const glm::mat4& mvp) {
    const glm::vec3 low = glm::vec3(gas->low / view.range), high = glm::vec3(gas->high / view.range);
    std::vector<float> all;
    for (int k = 0; k < 3; k++) for (const glm::vec3& at : {low, high}) for (const int m : {0, 1, 2, 1, 3, 2}) {
        glm::vec3 p = at;
        p[(k + 1) % 3] = (m & 1 ? high : low)[(k + 1) % 3]; p[(k + 2) % 3] = (m & 2 ? high : low)[(k + 2) % 3];
        all.insert(all.end(), {p.x, p.y, p.z, 0, 0, 0, 1});
    }
    glUseProgram(basic_);
    set(basic_, "u_MVP", mvp);
    glBindVertexArray(lineVao_);
    glBindBuffer(GL_ARRAY_BUFFER, lineVbo_);
    glBufferData(GL_ARRAY_BUFFER, all.size() * sizeof(float), all.data(), GL_STREAM_DRAW);
    glDisable(GL_DEPTH_TEST);
    GLCall(glDrawArrays(GL_TRIANGLES, 0, (int)(all.size() / 7)));
    glEnable(GL_DEPTH_TEST);
}

void Renderer::drawCloud(const View3D& view, const glm::mat4& mvp) {
    const GasView& g = *gas;
    gasKind(false);
    const glm::vec3 low = glm::vec3(g.low / view.range), high = glm::vec3(g.high / view.range), eye = view.eye();
    const auto edges = [&](bool front) {
        std::vector<float> lines;
        for (int k = 0; k < 3; k++) for (int m = 0; m < 4; m++) {
            glm::vec3 a = low, b;
            const int u = (k + 1) % 3, w = (k + 2) % 3;
            if (m & 1) a[u] = high[u];
            if (m & 2) a[w] = high[w];
            b = a; b[k] = high[k];
            // An edge is in front when one of its two faces is seen from outside
            const bool seen = (m & 1 ? eye[u] > high[u] : eye[u] < low[u]) || (m & 2 ? eye[w] > high[w] : eye[w] < low[w]);
            if (seen != front) continue;
            for (const glm::vec3& p : {a, b}) lines.insert(lines.end(), {p.x, p.y, p.z, 0.62f, 0.66f, 0.72f, front ? 0.45f : 0.3f});
        }
        glUseProgram(basic_);
        set(basic_, "u_MVP", mvp);
        glBindVertexArray(lineVao_);
        glBindBuffer(GL_ARRAY_BUFFER, lineVbo_);
        glBufferData(GL_ARRAY_BUFFER, lines.size() * sizeof(float), lines.data(), GL_STREAM_DRAW);
        GLCall(glDrawArrays(GL_LINES, 0, (int)(lines.size() / 7)));
    };
    edges(false);
    if (!g.a && !(g.cover && (g.walls || g.cut))) { edges(true); return; }
    int a = 0, b = 0;
    if (g.a) { a = gasOf(g, g.a, g.b && gasFrames_[0] == g.b ? 0 : g.b && gasFrames_[1] == g.b ? 1 : -1); b = g.b && g.b != g.a ? gasOf(g, g.b, a) : a; }
    static const GasFrame none;
    copyCover(g);
    const unsigned int p = gasCloud_;
    glUseProgram(p);
    bind(p, "u_smokeA", 0, GL_TEXTURE_3D, gasTextures_[a][0]); bind(p, "u_smokeB", 1, GL_TEXTURE_3D, gasTextures_[b][0]);
    bind(p, "u_valueA", 2, GL_TEXTURE_3D, gasTextures_[a][1]); bind(p, "u_valueB", 3, GL_TEXTURE_3D, gasTextures_[b][1]);
    bind(p, "u_cover", 4, GL_TEXTURE_3D, gasCover_);
    glActiveTexture(GL_TEXTURE0);
    set(p, "u_inverse", glm::inverse(mvp)); set(p, "u_eye", eye); set(p, "u_low", low); set(p, "u_high", high); set(p, "u_size", glm::vec3(g.c[0], g.c[1], g.c[2]));
    set(p, "u_solid", g.cover ? 1.0f : 0.0f); set(p, "u_heats", g.heats ? 1.0f : 0.0f);
    const GasFrame &fa = g.a ? *g.a : none, &fb = g.b ? *g.b : fa;
    set(p, "u_empty", g.a ? 0.0f : 1.0f); set(p, "u_walls", g.walls ? 1.0f : 0.0f); set(p, "u_ink", g.ink);
    set(p, "u_look", g.cut ? 1.0f : 0.0f); set(p, "u_axis", g.axis); set(p, "u_at", (float)(g.place / view.range)); set(p, "u_open", g.open ? 1.0f : 0.0f);
    set(p, "u_scaleA", glm::vec3(fa.high[Smoke1], fa.high[Smoke2], fa.high[Smoke3])); set(p, "u_scaleB", glm::vec3(fb.high[Smoke1], fb.high[Smoke2], fb.high[Smoke3]));
    const int channel = channelOf(g.show);
    set(p, "u_scale", glm::vec2(fa.high[channel], fb.high[channel]));
    set(p, "u_signed", GasFrame::both(channel) && channel != SpeedX ? 1.0f : 0.0f);
    set(p, "u_part", g.b ? g.part : 0.0f);
    set(p, "u_rest", g.show == GasView::Speed ? g.rest / g.most : 0.0f);
    set(p, "u_show", g.show); set(p, "u_most", g.most); set(p, "u_light", g.light); set(p, "u_kelvin", g.kelvin);
    glm::vec3 colors[9];
    for (int i = 0; i < 9; i++) colors[i] = gasColor(g.show, i / 8.0);
    glUniform3fv(glGetUniformLocation(p, "u_colors"), 9, &colors[0].x);
    glDisable(GL_DEPTH_TEST);
    glBlendFuncSeparate(GL_ONE, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE_MINUS_SRC_ALPHA);
    glBindVertexArray(quadVao_);
    GLCall(glDrawArrays(GL_TRIANGLE_STRIP, 0, 4));
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    edges(true);
    glEnable(GL_DEPTH_TEST);
}
