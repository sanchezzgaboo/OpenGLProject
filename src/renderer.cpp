#include "renderer.h"
#include "gl_debug.h"
#include "shader.h"
#include "shaders_embedded.h"

#include <algorithm>
#include <cmath>
#include <glm/gtc/matrix_transform.hpp>
#include <glm/gtc/type_ptr.hpp>
#include <vector>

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
glm::mat4 View3D::matrix(const Viewport& v, float fieldOfView) const {
    const float aspect = (float)v.width / (float)std::max(v.height, 1);
    // In a narrow window the angle grows, so the cube always fits
    const float fov = 2 * std::atan(std::tan(glm::radians(fieldOfView * 0.5f)) / std::min(aspect, 1.0f));
    return glm::perspective(fov, aspect, 0.5f, 40.0f) * glm::lookAt(eye(), glm::vec3(0), glm::vec3(0, 0, 1));
}

bool Renderer::create(std::string& error) {
    grid_ = CreateShader(ParseShader(SHADER_Grid), error);
    if (!grid_) return false;
    basic_ = CreateShader(ParseShader(SHADER_Basic), error);
    if (!basic_) return false;
    curve_ = CreateShader(ParseShader(SHADER_Curve), error);
    if (!curve_) return false;
    for (unsigned int* t : {&samples_, &tables_}) {
        glGenTextures(1, t);
        glBindTexture(GL_TEXTURE_2D, *t);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    }
    glGenFramebuffers(1, &samplesTarget_);

    const float quad[] = {-1, -1, 1, -1, -1, 1, 1, 1};
    glGenVertexArrays(1, &quadVao_); glGenBuffers(1, &quadVbo_);
    glBindVertexArray(quadVao_);
    glBindBuffer(GL_ARRAY_BUFFER, quadVbo_);
    glBufferData(GL_ARRAY_BUFFER, sizeof quad, quad, GL_STATIC_DRAW);
    glVertexAttribPointer(0, 2, GL_FLOAT, GL_FALSE, 0, nullptr);
    glEnableVertexAttribArray(0);

    glGenVertexArrays(1, &meshVao_); glGenBuffers(1, &meshVbo_); glGenBuffers(1, &meshEbo_);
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

void Renderer::createMesh(int N) {
    // Flat mesh. The vertex shader gives it the height of each function
    if (meshSize_ == N) return;
    meshSize_ = N;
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
    glBindVertexArray(meshVao_);
    glBindBuffer(GL_ARRAY_BUFFER, meshVbo_);
    glBufferData(GL_ARRAY_BUFFER, points.size() * sizeof(float), points.data(), GL_STATIC_DRAW);
    glVertexAttribPointer(0, 2, GL_FLOAT, GL_FALSE, 0, nullptr);
    glEnableVertexAttribArray(0);
    glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, meshEbo_);
    glBufferData(GL_ELEMENT_ARRAY_BUFFER, indices.size() * sizeof(unsigned int), indices.data(), GL_STATIC_DRAW);
}

void Renderer::destroy() {
    for (auto& [source, p] : programs_) glDeleteProgram(p.id);
    programs_.clear();
    glDeleteProgram(grid_); glDeleteProgram(basic_); glDeleteProgram(curve_);
    glDeleteTextures(1, &samples_); glDeleteTextures(1, &tables_); glDeleteFramebuffers(1, &samplesTarget_);
    for (unsigned int* b : {&quadVbo_, &meshVbo_, &meshEbo_, &lineVbo_}) glDeleteBuffers(1, b);
    for (unsigned int* a : {&quadVao_, &meshVao_, &lineVao_}) glDeleteVertexArrays(1, a);
}

const Renderer::Program* Renderer::program(const Expression*& e, std::string& error) {
    auto source = [](const Expression& x) {
        const char* base = x.kind == Kind::Surface ? SHADER_Surface : x.kind == Kind::Implicit3D ? SHADER_Implicit
                         : x.kind == Kind::Implicit ? SHADER_Contour : SHADER_Samples;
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

void begin(const Viewport& v, int windowHeight, glm::vec3 background) {
    glViewport(v.x, windowHeight - v.y - v.height, v.width, v.height);
    glEnable(GL_SCISSOR_TEST);
    glScissor(v.x, windowHeight - v.y - v.height, v.width, v.height);
    glClearColor(background.r, background.g, background.b, 1);
    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
}

} // namespace

// Constants and tables of an expression. The tables use the texture unit 1
void Renderer::setValues(unsigned int program, const Graph& graph, const Expression& e) {
    for (const std::string& name : e.uniforms) {
        const auto it = graph.constants.find(name);
        if (it == graph.constants.end()) continue;
        if (it->second.complex) set(program, ("u_" + name).c_str(), glm::vec2(it->second.re, it->second.im));
        else set(program, ("u_" + name).c_str(), (float)it->second.re);
    }
    if (e.tables.empty()) return;
    size_t width = 0;
    for (const auto& row : e.tables) width = std::max(width, row.size() / 2);
    std::vector<float> texels(width * 2 * e.tables.size());
    for (size_t i = 0; i < e.tables.size(); i++) std::copy(e.tables[i].begin(), e.tables[i].end(), texels.begin() + i * width * 2);
    glActiveTexture(GL_TEXTURE1);
    glBindTexture(GL_TEXTURE_2D, tables_);
    GLCall(glTexImage2D(GL_TEXTURE_2D, 0, GL_RG32F, (int)width, (int)e.tables.size(), 0, GL_RG, GL_FLOAT, texels.data()));
    glActiveTexture(GL_TEXTURE0);
    set(program, "u_tables", 1);
}

std::string Renderer::draw(const Graph& graph, const View2D& view, const Viewport& v, int windowHeight, float scale, const Settings& settings) {
    const Theme t = currentTheme(settings);
    begin(v, windowHeight, t.background());
    startFrame();
    glDisable(GL_DEPTH_TEST);
    glEnable(GL_BLEND);
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    glBindVertexArray(quadVao_);

    const glm::vec2 halfSize = glm::dvec2(v.width, v.height) * 0.5 * view.unitsPerPixel;
    const float pixel = (float)view.unitsPerPixel;
    int divisions = 5;
    const double step = niceStep(settings.gridSpacing * scale * view.unitsPerPixel, &divisions);

    glUseProgram(grid_);
    set(grid_, "u_halfSize", halfSize);
    set(grid_, "u_center", glm::vec2(view.center));
    set(grid_, "u_pixel", pixel);
    set(grid_, "u_step", (float)step);
    set(grid_, "u_minorStep", (float)(step / divisions));
    set(grid_, "u_scale", scale);
    set(grid_, "u_show", glm::vec3(settings.minorGrid, settings.majorGrid, settings.axes));
    set(grid_, "u_background", t.background());
    set(grid_, "u_minorColor", t.minorGrid());
    set(grid_, "u_majorColor", t.majorGrid());
    set(grid_, "u_axisColor", t.axis());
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
        unsigned int painter = p.id;
        if (e.kind != Kind::Implicit) {
            // First the values of the curve, four for each pixel along its axis, and then the drawing
            const int length = e.kind == Kind::CurveY ? v.width : v.height;
            const double perPixel = std::min(4.0, 16000.0 / (length + 32.0));
            const int count = (int)((length + 32) * perPixel);
            const float sampleStep = (float)(view.unitsPerPixel / perPixel);
            glBindTexture(GL_TEXTURE_2D, samples_);
            glBindFramebuffer(GL_FRAMEBUFFER, samplesTarget_);
            if (count > samplesSize_) {
                samplesSize_ = count;
                GLCall(glTexImage2D(GL_TEXTURE_2D, 0, GL_RG32F, count, 1, 0, GL_RG, GL_FLOAT, nullptr));
                GLCall(glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, samples_, 0));
            }
            glDisable(GL_SCISSOR_TEST);
            glDisable(GL_BLEND);
            glViewport(0, 0, count, 1);
            glUseProgram(p.id);
            set(p.id, "u_center", (float)(e.kind == Kind::CurveY ? view.center.x : view.center.y));
            set(p.id, "u_step", sampleStep);
            set(p.id, "u_pixel", pixel);
            set(p.id, "u_count", count);
            set(p.id, "u_kind", e.kind == Kind::CurveY ? 0 : 1);
            setValues(p.id, graph, e);
            GLCall(glDrawArrays(GL_TRIANGLE_STRIP, 0, 4));
            glBindFramebuffer(GL_FRAMEBUFFER, 0);
            glEnable(GL_SCISSOR_TEST);
            glEnable(GL_BLEND);
            glViewport(v.x, windowHeight - v.y - v.height, v.width, v.height);

            painter = curve_;
            glUseProgram(painter);
            set(painter, "u_samples", 0);
            set(painter, "u_step", sampleStep);
            set(painter, "u_count", count);
            set(painter, "u_kind", e.kind == Kind::CurveY ? 0 : 1);
        } else {
            glUseProgram(painter);
            setValues(painter, graph, e);
        }
        set(painter, "u_halfSize", halfSize);
        set(painter, "u_center", glm::vec2(view.center));
        set(painter, "u_pixel", pixel);
        set(painter, "u_width", settings.lineWidth * scale);
        set(painter, "u_opacity", settings.regionOpacity);
        set(painter, "u_color", t.palette[item.color]);
        set(painter, "u_inequality", e.inequality);
        GLCall(glDrawArrays(GL_TRIANGLE_STRIP, 0, 4));
    }
    glDisable(GL_SCISSOR_TEST);
    removeUnused();
    return error;
}

std::string Renderer::draw(const Graph& graph, const View3D& view, const Viewport& v, int windowHeight, float scale, const Settings& settings) {
    const Theme t = currentTheme(settings);
    begin(v, windowHeight, t.background());
    startFrame();
    glEnable(GL_DEPTH_TEST);
    glEnable(GL_BLEND);
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    createMesh(settings.meshSize);
    const glm::mat4 mvp = view.matrix(v, settings.fieldOfView);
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
        set(p.id, "u_lines", settings.surfaceLines ? 1.0f : 0.0f);
        setValues(p.id, graph, e);
        if (surface) {
            glBindVertexArray(meshVao_);
            GLCall(glDrawElements(GL_TRIANGLES, meshIndices_, GL_UNSIGNED_INT, nullptr));
        } else {
            set(p.id, "u_inverse", glm::inverse(mvp));
            set(p.id, "u_pixelAngle", 2.0f * std::tan(glm::radians(settings.fieldOfView * 0.5f)) / (float)std::max(std::min(v.width, v.height), 1));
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
    if (settings.floorGrid) for (int i = -(int)(range / step * 1.0001f); i * step <= range * 1.0001f; i++) {
        const float c = i * step / range;
        if (i == 0) continue;
        line({c, -1, 0}, {c, 1, 0}, t.majorGrid(), 0.8f);
        line({-1, c, 0}, {1, c, 0}, t.majorGrid(), 0.8f);
    }
    if (settings.box) for (int a = -1; a <= 1; a += 2)
        for (int b = -1; b <= 1; b += 2) {
            line({-1, a, b}, {1, a, b}, t.majorGrid(), 0.6f);
            line({a, -1, b}, {a, 1, b}, t.majorGrid(), 0.6f);
            line({a, b, -1}, {a, b, 1}, t.majorGrid(), 0.6f);
        }
    const size_t thin = lines.size() / 7;
    if (settings.axes3D) {
        line({-1, 0, 0}, {1, 0, 0}, t.axis(), 1); line({0, -1, 0}, {0, 1, 0}, t.axis(), 1); line({0, 0, -1}, {0, 0, 1}, t.axis(), 1);
    }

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
