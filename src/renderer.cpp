#include "renderer.h"
#include "gl_debug.h"
#include "shader.h"
#include "shaders_embedded.h"

#include <algorithm>
#include <cmath>
#include <glm/gtc/matrix_transform.hpp>
#include <glm/gtc/type_ptr.hpp>
#include <vector>

const Theme& theme(bool dark) {
    static const Theme light = {
        {1.00f, 1.00f, 1.00f}, {0.92f, 0.92f, 0.93f}, {0.78f, 0.78f, 0.80f}, {0.25f, 0.25f, 0.27f}, {0.25f, 0.25f, 0.27f},
        {{0.145f, 0.490f, 0.878f}, {0.780f, 0.267f, 0.251f}, {0.000f, 0.541f, 0.200f}, {0.416f, 0.298f, 0.886f},
         {0.957f, 0.447f, 0.188f}, {0.000f, 0.560f, 0.600f}, {0.180f, 0.180f, 0.200f}}};
    static const Theme night = {
        {0.09f, 0.10f, 0.12f}, {0.14f, 0.15f, 0.18f}, {0.25f, 0.27f, 0.31f}, {0.75f, 0.77f, 0.80f}, {0.78f, 0.80f, 0.83f},
        {{0.330f, 0.620f, 0.960f}, {0.940f, 0.420f, 0.400f}, {0.260f, 0.760f, 0.420f}, {0.640f, 0.560f, 0.980f},
         {0.980f, 0.580f, 0.300f}, {0.200f, 0.780f, 0.800f}, {0.900f, 0.900f, 0.920f}}};
    return dark ? night : light;
}

double niceStep(double minimum, int* minorDivisions) {
    const double power = std::pow(10.0, std::floor(std::log10(minimum)));
    const double m = minimum / power;
    const double digit = m <= 1.000001 ? 1 : m <= 2.000001 ? 2 : m <= 5.000001 ? 5 : 10;
    if (minorDivisions) *minorDivisions = digit == 2 ? 4 : 5;
    return digit * power;
}

void View2D::zoom(double factor, glm::dvec2 around) {
    // The GPU uses numbers with 7 digits, so the smallest pixel depends on the distance to the origin
    const double smallest = 1e-6 * std::max({1.0, std::fabs(center.x), std::fabs(center.y)});
    const double next = std::clamp(unitsPerPixel * factor, smallest, 1e12);
    center = around + (center - around) * (next / unitsPerPixel);
    unitsPerPixel = next;
}
glm::dvec2 View2D::toGraph(glm::dvec2 p, const Viewport& v) const {
    return {center.x + (p.x - v.x - v.width * 0.5) * unitsPerPixel, center.y - (p.y - v.y - v.height * 0.5) * unitsPerPixel};
}
glm::dvec2 View2D::toPixel(glm::dvec2 g, const Viewport& v) const {
    return {(g.x - center.x) / unitsPerPixel + v.x + v.width * 0.5, (center.y - g.y) / unitsPerPixel + v.y + v.height * 0.5};
}

glm::vec3 View3D::eye() const {
    const double a = glm::radians(yaw), b = glm::radians(pitch);
    return glm::vec3(glm::dvec3(std::cos(b) * std::cos(a), std::cos(b) * std::sin(a), std::sin(b)) * 5.0);
}
glm::mat4 View3D::matrix(const Viewport& v) const {
    const float aspect = (float)v.width / (float)std::max(v.height, 1);
    // In a narrow window the angle grows, so the cube always fits
    const float fov = 2 * std::atan(std::tan(glm::radians(23.0f)) / std::min(aspect, 1.0f));
    return glm::perspective(fov, aspect, 0.5f, 20.0f) * glm::lookAt(eye(), glm::vec3(0), glm::vec3(0, 0, 1));
}

bool Renderer::create(std::string& error) {
    grid_ = CreateShader(ParseShader(SHADER_Grid), error);
    if (!grid_) return false;
    basic_ = CreateShader(ParseShader(SHADER_Basic), error);
    if (!basic_) return false;

    const float quad[] = {-1, -1, 1, -1, -1, 1, 1, 1};
    glGenVertexArrays(1, &quadVao_); glGenBuffers(1, &quadVbo_);
    glBindVertexArray(quadVao_);
    glBindBuffer(GL_ARRAY_BUFFER, quadVbo_);
    glBufferData(GL_ARRAY_BUFFER, sizeof quad, quad, GL_STATIC_DRAW);
    glVertexAttribPointer(0, 2, GL_FLOAT, GL_FALSE, 0, nullptr);
    glEnableVertexAttribArray(0);

    // Flat mesh. The vertex shader gives it the height of each function
    const int N = 240;
    std::vector<float> points;
    std::vector<unsigned int> indices;
    for (int i = 0; i <= N; i++)
        for (int j = 0; j <= N; j++) {
            points.push_back(-1 + 2.0f * j / N);
            points.push_back(-1 + 2.0f * i / N);
            if (i < N && j < N) {
                const unsigned int a = i * (N + 1) + j, b = a + N + 1;
                indices.insert(indices.end(), {a, a + 1, b, b, a + 1, b + 1});
            }
        }
    meshIndices_ = (int)indices.size();
    glGenVertexArrays(1, &meshVao_); glGenBuffers(1, &meshVbo_); glGenBuffers(1, &meshEbo_);
    glBindVertexArray(meshVao_);
    glBindBuffer(GL_ARRAY_BUFFER, meshVbo_);
    glBufferData(GL_ARRAY_BUFFER, points.size() * sizeof(float), points.data(), GL_STATIC_DRAW);
    glVertexAttribPointer(0, 2, GL_FLOAT, GL_FALSE, 0, nullptr);
    glEnableVertexAttribArray(0);
    glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, meshEbo_);
    glBufferData(GL_ELEMENT_ARRAY_BUFFER, indices.size() * sizeof(unsigned int), indices.data(), GL_STATIC_DRAW);

    glGenVertexArrays(1, &lineVao_); glGenBuffers(1, &lineVbo_);
    glBindVertexArray(lineVao_);
    glBindBuffer(GL_ARRAY_BUFFER, lineVbo_);
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, 7 * sizeof(float), nullptr);
    glVertexAttribPointer(1, 4, GL_FLOAT, GL_FALSE, 7 * sizeof(float), (void*)(3 * sizeof(float)));
    glEnableVertexAttribArray(0);
    glEnableVertexAttribArray(1);
    glBindVertexArray(0);
    return true;
}

void Renderer::destroy() {
    for (auto& [source, p] : programs_) glDeleteProgram(p.id);
    programs_.clear();
    glDeleteProgram(grid_); glDeleteProgram(basic_);
    for (unsigned int* b : {&quadVbo_, &meshVbo_, &meshEbo_, &lineVbo_}) glDeleteBuffers(1, b);
    for (unsigned int* a : {&quadVao_, &meshVao_, &lineVao_}) glDeleteVertexArrays(1, a);
}

const Renderer::Program* Renderer::program(const Expression*& e, std::string& error) {
    auto source = [](const Expression& x) {
        const char* base = x.kind == Kind::Surface ? SHADER_Surface : x.kind == Kind::Implicit3D ? SHADER_Implicit : SHADER_Curve;
        return base + ("//" + x.glsl);
    };
    auto found = programs_.find(source(*e));
    if (found == programs_.end() && (typing || compiled_)) {
        pending_ = true;
        const auto last = shown_.find(e->id);
        if (last == shown_.end()) return nullptr;
        const auto old = programs_.find(source(last->second));
        const bool same3D = (last->second.kind >= Kind::Surface) == (e->kind >= Kind::Surface);
        if (old == programs_.end() || !old->second.id || !same3D) return nullptr;
        old->second.used = true;
        e = &last->second;
        return &old->second;
    }
    if (found == programs_.end()) {
        Program p;
        const std::string base = source(*e).substr(0, source(*e).size() - e->glsl.size() - 2);
        const std::string text = InsertCode(base, "//FUNCTIONS", GLSL_LIBRARY + e->glsl);
        p.id = CreateShader(ParseShader(InsertCode(text, "//LIGHTING", SHADER_Lighting)), p.error);
        if (!p.id) std::cerr << e->text << ": " << p.error << std::endl;
        found = programs_.emplace(source(*e), p).first;
        compiled_ = true;
    }
    found->second.used = true;
    shown_[e->id] = *e;
    if (found->second.id) return &found->second;
    if (error.empty()) error = e->text + ": " + found->second.error;
    return nullptr;
}

void Renderer::removeUnused() {
    for (auto it = programs_.begin(); it != programs_.end();) {
        if (it->second.used) { it->second.used = false; ++it; }
        else { glDeleteProgram(it->second.id); it = programs_.erase(it); }
    }
    if (shown_.size() > 200) shown_.clear();
}

namespace {

int at(unsigned int program, const char* name) { return glGetUniformLocation(program, name); }
void set(unsigned int p, const char* name, float v) { glUniform1f(at(p, name), v); }
void set(unsigned int p, const char* name, int v) { glUniform1i(at(p, name), v); }
void set(unsigned int p, const char* name, glm::vec2 v) { glUniform2f(at(p, name), v.x, v.y); }
void set(unsigned int p, const char* name, glm::vec3 v) { glUniform3f(at(p, name), v.x, v.y, v.z); }
void set(unsigned int p, const char* name, const glm::mat4& v) { glUniformMatrix4fv(at(p, name), 1, GL_FALSE, glm::value_ptr(v)); }

void setConstants(unsigned int program, const Graph& graph, const Expression& e) {
    for (const std::string& name : e.uniforms) {
        const auto it = graph.constants.find(name);
        if (it != graph.constants.end()) set(program, ("u_" + name).c_str(), (float)it->second);
    }
}

void begin(const Viewport& v, int windowHeight, glm::vec3 background) {
    glViewport(v.x, windowHeight - v.y - v.height, v.width, v.height);
    glEnable(GL_SCISSOR_TEST);
    glScissor(v.x, windowHeight - v.y - v.height, v.width, v.height);
    glClearColor(background.r, background.g, background.b, 1);
    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
}

} // namespace

std::string Renderer::draw(const Graph& graph, const View2D& view, const Viewport& v, int windowHeight, float scale, bool dark) {
    const Theme& t = theme(dark);
    begin(v, windowHeight, t.background);
    startFrame();
    glDisable(GL_DEPTH_TEST);
    glEnable(GL_BLEND);
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    glBindVertexArray(quadVao_);

    const glm::vec2 halfSize = glm::dvec2(v.width, v.height) * 0.5 * view.unitsPerPixel;
    const float pixel = (float)view.unitsPerPixel;
    int divisions = 5;
    const double step = niceStep(90.0 * scale * view.unitsPerPixel, &divisions);

    glUseProgram(grid_);
    set(grid_, "u_halfSize", halfSize);
    set(grid_, "u_center", glm::vec2(view.center));
    set(grid_, "u_pixel", pixel);
    set(grid_, "u_step", (float)step);
    set(grid_, "u_minorStep", (float)(step / divisions));
    set(grid_, "u_scale", scale);
    set(grid_, "u_background", t.background);
    set(grid_, "u_minorColor", t.minorGrid);
    set(grid_, "u_majorColor", t.majorGrid);
    set(grid_, "u_axisColor", t.axis);
    GLCall(glDrawArrays(GL_TRIANGLE_STRIP, 0, 4));

    std::string error;
    for (const Expression& item : graph.expressions) {
        const bool curve = item.kind == Kind::CurveY || item.kind == Kind::CurveX || item.kind == Kind::Implicit;
        if (!curve || !item.visible) continue;
        const Expression* ready = &item;
        const Program* found = program(ready, error);
        if (!found) continue;
        const Program& p = *found;
        const Expression& e = *ready;
        glUseProgram(p.id);
        set(p.id, "u_halfSize", halfSize);
        set(p.id, "u_center", glm::vec2(view.center));
        set(p.id, "u_pixel", pixel);
        set(p.id, "u_width", 2.6f * scale);
        set(p.id, "u_color", t.palette[item.color]);
        set(p.id, "u_kind", e.kind == Kind::CurveY ? 0 : e.kind == Kind::CurveX ? 1 : 2);
        set(p.id, "u_inequality", e.inequality);
        setConstants(p.id, graph, e);
        GLCall(glDrawArrays(GL_TRIANGLE_STRIP, 0, 4));
    }
    glDisable(GL_SCISSOR_TEST);
    removeUnused();
    return error;
}

std::string Renderer::draw(const Graph& graph, const View3D& view, const Viewport& v, int windowHeight, float scale, bool dark) {
    const Theme& t = theme(dark);
    begin(v, windowHeight, t.background);
    startFrame();
    glEnable(GL_DEPTH_TEST);
    glEnable(GL_BLEND);
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    const glm::mat4 mvp = view.matrix(v);
    const float range = (float)view.range;
    const float step = (float)niceStep(view.range / 5);

    std::string error;
    for (const Expression& item : graph.expressions) {
        if ((item.kind != Kind::Surface && item.kind != Kind::Implicit3D) || !item.visible) continue;
        const Expression* ready = &item;
        const Program* found = program(ready, error);
        if (!found) continue;
        const Program& p = *found;
        const Expression& e = *ready;
        const bool surface = e.kind == Kind::Surface;
        glUseProgram(p.id);
        set(p.id, "u_MVP", mvp);
        set(p.id, "u_range", range);
        set(p.id, "u_step", step);
        set(p.id, "u_color", t.palette[item.color]);
        set(p.id, "u_eye", view.eye());
        setConstants(p.id, graph, e);
        if (surface) {
            glBindVertexArray(meshVao_);
            GLCall(glDrawElements(GL_TRIANGLES, meshIndices_, GL_UNSIGNED_INT, nullptr));
        } else {
            set(p.id, "u_inverse", glm::inverse(mvp));
            set(p.id, "u_pixelAngle", 0.85f / (float)std::max(std::min(v.width, v.height), 1));
            glBindVertexArray(quadVao_);
            GLCall(glDrawArrays(GL_TRIANGLE_STRIP, 0, 4));
        }
    }

    // Grid on the plane z = 0, box and axes, after the surfaces because they are transparent
    std::vector<float> lines;
    auto line = [&](glm::vec3 a, glm::vec3 b, glm::vec3 color, float alpha) {
        for (const glm::vec3& p : {a, b})
            lines.insert(lines.end(), {p.x, p.y, p.z, color.r, color.g, color.b, alpha});
    };
    for (int i = -(int)(range / step * 1.0001f); i * step <= range * 1.0001f; i++) {
        const float c = i * step / range;
        if (i == 0) continue;
        line({c, -1, 0}, {c, 1, 0}, t.majorGrid, 0.8f);
        line({-1, c, 0}, {1, c, 0}, t.majorGrid, 0.8f);
    }
    for (int a = -1; a <= 1; a += 2)
        for (int b = -1; b <= 1; b += 2) {
            line({-1, a, b}, {1, a, b}, t.majorGrid, 0.6f);
            line({a, -1, b}, {a, 1, b}, t.majorGrid, 0.6f);
            line({a, b, -1}, {a, b, 1}, t.majorGrid, 0.6f);
        }
    const size_t thin = lines.size() / 7;
    line({-1, 0, 0}, {1, 0, 0}, t.axis, 1); line({0, -1, 0}, {0, 1, 0}, t.axis, 1); line({0, 0, -1}, {0, 0, 1}, t.axis, 1);

    glUseProgram(basic_);
    set(basic_, "u_MVP", mvp);
    glBindVertexArray(lineVao_);
    glBindBuffer(GL_ARRAY_BUFFER, lineVbo_);
    glBufferData(GL_ARRAY_BUFFER, lines.size() * sizeof(float), lines.data(), GL_STREAM_DRAW);
    GLCall(glDrawArrays(GL_LINES, 0, (int)thin));
    GLCall(glDrawArrays(GL_LINES, (int)thin, (int)(lines.size() / 7 - thin)));
    (void)scale;
    glDisable(GL_DEPTH_TEST);
    glDisable(GL_SCISSOR_TEST);
    removeUnused();
    return error;
}
