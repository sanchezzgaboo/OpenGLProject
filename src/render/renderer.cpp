#include "render/renderer.h"
#include "drawing/intersections.h"
#include "render/gl_debug.h"
#include "drawing/regions.h"
#include "render/shader.h"
#include "shaders_embedded.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <sstream>
#include <glm/gtc/matrix_transform.hpp>
#include <glm/gtc/type_ptr.hpp>
#include <type_traits>
#include <vector>

double niceStep(double minimum, int* minorDivisions) {
    const double power = std::pow(10.0, std::floor(std::log10(minimum)));
    const double m = minimum / power;
    const double digit = m <= 1.000001 ? 1 : m <= 2.000001 ? 2 : m <= 5.000001 ? 5 : 10;
    if (minorDivisions) *minorDivisions = digit == 2 ? 4 : 5;
    return digit * power;
}

void View2D::zoom(double factor, glm::dvec2 around) {
    // The same factor in both axes, so their proportion does not change
    const double smallest = precision * std::max({1.0, std::fabs(center.x), std::fabs(center.y)});
    const double low = std::min(unitsPerPixel.x, unitsPerPixel.y), high = std::max(unitsPerPixel.x, unitsPerPixel.y);
    if (factor < 1) factor = std::min(1.0, std::max(factor, smallest / low));
    else factor = std::max(1.0, std::min(factor, 1e12 / high));
    center = around + (center - around) * factor;
    unitsPerPixel *= factor;
}
glm::dvec2 View2D::toGraph(glm::dvec2 p, const Viewport& v) const {
    return {center.x + (p.x - v.x - v.width * 0.5) * unitsPerPixel.x, center.y - (p.y - v.y - v.height * 0.5) * unitsPerPixel.y};
}
glm::dvec2 View2D::toPixel(glm::dvec2 g, const Viewport& v) const {
    return {(g.x - center.x) / unitsPerPixel.x + v.x + v.width * 0.5, (center.y - g.y) / unitsPerPixel.y + v.y + v.height * 0.5};
}

static glm::vec3 turnedEye(const View3D& v) {
    const double a = glm::radians(v.yaw), b = glm::radians(v.pitch);
    return glm::vec3(glm::dvec3(std::cos(b) * std::cos(a), std::cos(b) * std::sin(a), std::sin(b)) * 5.0);
}

glm::vec3 View3D::eye() const {
    const glm::vec3 e = turnedEye(*this);
    return (upright ? glm::vec3(e.x, e.z, -e.y) : e) / (float)nearer + glm::vec3(center / range);
}
glm::mat4 View3D::matrix(const Viewport& v, float fieldOfView) const {
    const float aspect = (float)v.width / (float)std::max(v.height, 1);
    // In a narrow window the angle grows, so the cube always fits
    const float fov = 2 * std::atan(std::tan(glm::radians(fieldOfView * 0.5f)) / std::min(aspect, 1.0f));
    const glm::mat4 turn = upright ? glm::mat4(glm::vec4(1, 0, 0, 0), glm::vec4(0, 0, 1, 0), glm::vec4(0, -1, 0, 0), glm::vec4(0, 0, 0, 1)) : glm::mat4(1);
    return glm::perspective(fov, aspect, 0.5f, 40.0f) * glm::lookAt(turnedEye(*this), glm::vec3(0), glm::vec3(0, 0, 1)) * turn * glm::translate(glm::scale(glm::mat4(1), glm::vec3((float)nearer)), glm::vec3(-center / range));
}

// The shader with its functions, and with the color of the expression: one, or a map
static std::string complete(const char* base, const std::string& functions, const std::string& paint) {
    std::string color = "vec3 paint(vec3 p) { return u_color; }\n";
    if (!paint.empty()) {
        color = SHADER_Colors;
        std::istringstream lines(paint);
        for (std::string line; std::getline(lines, line);) if (line.rfind("uniform", 0) != 0 || functions.find(line) == std::string::npos) color += line + "\n";
    }
    std::string text = InsertCode(base, "//LIGHTING", SHADER_Lighting);
    const std::string library = glslLibrary(text + functions + paint);
    if (text.find("//FUNCTIONS") != std::string::npos) text = InsertCode(text, "//FUNCTIONS", library + functions);
    else color = library + color;
    return InsertCode(text, "//PAINT", color);
}

static const char* const NOTHING = "float F(float x, float y, float z) { return 0.0; }\n";

glm::vec3 signedColor(double part);        // in ui_simulation.cpp

static int at(unsigned int program, const char* name) { return glGetUniformLocation(program, name); }
void set(unsigned int p, const char* name, float v) { glUniform1f(at(p, name), v); }
void set(unsigned int p, const char* name, int v) { glUniform1i(at(p, name), v); }
void set(unsigned int p, const char* name, glm::vec2 v) { glUniform2f(at(p, name), v.x, v.y); }
void set(unsigned int p, const char* name, glm::vec3 v) { glUniform3f(at(p, name), v.x, v.y, v.z); }
void set(unsigned int p, const char* name, const glm::mat4& v) { glUniformMatrix4fv(at(p, name), 1, GL_FALSE, glm::value_ptr(v)); }

// The regions of air where the smoke comes from would hide it
static bool smokes(const Graph& graph, const Expression& e) { return graph.materials && graph.mat.study == FemProblem::Gas && graph.mat.stage != MaterialOptions::Build && e.piece && e.piece->material == "air"; }

struct PathVertex { glm::vec4 place; glm::vec3 point, side; };    // see Path.shader

bool Renderer::create(std::string& error) {
    grid_ = CreateShader(ParseShader(SHADER_Grid), error);
    if (!grid_) return false;
    basic_ = CreateShader(ParseShader(SHADER_Basic), error);
    if (!basic_) return false;
    curve_ = CreateShader(ParseShader(complete(SHADER_Curve, "", "")), error);
    if (!curve_) return false;
    surface_ = CreateShader(ParseShader(complete(SHADER_Surface, "", "")), error);
    if (!surface_) return false;
    contour_ = CreateShader(ParseShader(complete(SHADER_Contour, NOTHING, "")), error);
    if (!contour_) return false;
    dash_ = CreateShader(ParseShader(SHADER_Dash), error);
    if (!dash_) return false;
    mask_ = CreateShader(ParseShader(complete(SHADER_Mask, "", "")), error);
    if (!mask_) return false;
    patch_ = CreateShader(ParseShader(complete(SHADER_Patch, "", "")), error);
    if (!patch_) return false;
    path_ = CreateShader(ParseShader(complete(SHADER_Path, "", "")), error);
    if (!path_) return false;
    colored_ = CreateShader(ParseShader(InsertCode(SHADER_Path, "//PAINT", "vec3 paint(vec3 p) { return p; }\n")), error);
    if (!colored_) return false;
    slice_ = CreateShader(ParseShader(SHADER_Slice), error);
    if (!slice_) return false;
    volume_ = CreateShader(ParseShader(SHADER_Volume), error);
    if (!volume_) return false;
    gasFlat_ = CreateShader(ParseShader(SHADER_Gas), error);
    if (!gasFlat_) return false;
    gasCloud_ = CreateShader(ParseShader(SHADER_Cloud), error);
    if (!gasCloud_) return false;
    model_ = CreateShader(ParseShader(SHADER_Model), error);
    if (!model_) return false;
    glGenVertexArrays(1, &modelVao_); glGenBuffers(1, &modelVbo_); glGenBuffers(1, &modelEbo_);
    glBindVertexArray(modelVao_);
    glBindBuffer(GL_ARRAY_BUFFER, modelVbo_);
    glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, modelEbo_);
    for (int i = 0; i < 3; i++) { glVertexAttribPointer(i, 3, GL_FLOAT, GL_FALSE, sizeof(Model::Vertex), (void*)(i * sizeof(glm::vec3))); glEnableVertexAttribArray(i); }
    painting_ = CreateShader(ParseShader(SHADER_Painting), error);
    if (!painting_) return false;
    glGenVertexArrays(1, &paintingVao_); glGenBuffers(1, &paintingVbo_);
    glBindVertexArray(paintingVao_);
    glBindBuffer(GL_ARRAY_BUFFER, paintingVbo_);
    static_assert(sizeof(Painting::Vertex) == 16 * sizeof(float), "it is copied to the graphics card");
    for (int i = 0, from = 0; i < 6; i++) { const int n = i < 2 ? 2 : 3; glVertexAttribPointer(i, n, GL_FLOAT, GL_FALSE, sizeof(Painting::Vertex), (void*)(from * sizeof(float))); glEnableVertexAttribArray(i); from += n; }
    glGenVertexArrays(1, &paintingLines_); glGenBuffers(1, &paintingMesh_);
    glBindVertexArray(paintingLines_);
    glBindBuffer(GL_ARRAY_BUFFER, paintingMesh_);
    glVertexAttribPointer(0, 2, GL_FLOAT, GL_FALSE, 0, nullptr);
    glEnableVertexAttribArray(0);
    glGenTextures(1, &paintingColors_);
    glBindTexture(GL_TEXTURE_2D, paintingColors_);
    for (const unsigned int side : {GL_TEXTURE_WRAP_S, GL_TEXTURE_WRAP_T}) glTexParameteri(GL_TEXTURE_2D, side, GL_CLAMP_TO_EDGE);
    for (const unsigned int filter : {GL_TEXTURE_MIN_FILTER, GL_TEXTURE_MAG_FILTER}) glTexParameteri(GL_TEXTURE_2D, filter, GL_LINEAR);
    // With this extension the driver compiles in other threads, and the program can ask if it finished
    int extensions = 0;
    glGetIntegerv(GL_NUM_EXTENSIONS, &extensions);
    for (int i = 0; i < extensions; i++) {
        const char* name = (const char*)glGetStringi(GL_EXTENSIONS, i);
        if (!std::strcmp(name, "GL_KHR_parallel_shader_compile") || !std::strcmp(name, "GL_ARB_parallel_shader_compile")) parallel_ = true;
    }
    for (unsigned int* t : {&samples_, &tables_, &maskTexture_, &grid2D_}) {
        glGenTextures(1, t);
        glBindTexture(GL_TEXTURE_2D, *t);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    }
    glGenTextures(1, &sliceTexture_);
    glGenTextures(1, &blockTexture_);
    glBindTexture(GL_TEXTURE_3D, blockTexture_);
    for (const unsigned int side : {GL_TEXTURE_WRAP_S, GL_TEXTURE_WRAP_T, GL_TEXTURE_WRAP_R}) glTexParameteri(GL_TEXTURE_3D, side, GL_CLAMP_TO_EDGE);
    for (const unsigned int filter : {GL_TEXTURE_MIN_FILTER, GL_TEXTURE_MAG_FILTER}) glTexParameteri(GL_TEXTURE_3D, filter, GL_LINEAR);
    glGenVertexArrays(1, &meshLinesVao_); glGenBuffers(1, &meshLinesVbo_); glGenBuffers(1, &meshLinesEbo_);
    glBindVertexArray(meshLinesVao_);
    glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, meshLinesEbo_);
    glBindBuffer(GL_ARRAY_BUFFER, meshLinesVbo_);
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, 0, nullptr);
    glEnableVertexAttribArray(0);                  // its color is one for all, see drawSheetMesh
    glBindVertexArray(0);
    glGenTextures(1, &values_);
    glBindTexture(GL_TEXTURE_2D, values_);
    for (const unsigned int side : {GL_TEXTURE_WRAP_S, GL_TEXTURE_WRAP_T}) glTexParameteri(GL_TEXTURE_2D, side, GL_CLAMP_TO_EDGE);
    for (const unsigned int filter : {GL_TEXTURE_MIN_FILTER, GL_TEXTURE_MAG_FILTER}) glTexParameteri(GL_TEXTURE_2D, filter, GL_LINEAR);
    glGenFramebuffers(1, &samplesTarget_);
    glGenFramebuffers(1, &heightsTarget_);

    const float quad[] = {-1, -1, 1, -1, -1, 1, 1, 1};
    glGenVertexArrays(1, &quadVao_); glGenBuffers(1, &quadVbo_);
    glBindVertexArray(quadVao_);
    glBindBuffer(GL_ARRAY_BUFFER, quadVbo_);
    glBufferData(GL_ARRAY_BUFFER, sizeof quad, quad, GL_STATIC_DRAW);
    glVertexAttribPointer(0, 2, GL_FLOAT, GL_FALSE, 0, nullptr);
    glEnableVertexAttribArray(0);

    glGenVertexArrays(1, &tilesVao_); glGenBuffers(1, &tilesVbo_);
    glBindVertexArray(tilesVao_);
    glVertexAttribPointer(0, 2, GL_FLOAT, GL_FALSE, 0, nullptr);
    glEnableVertexAttribArray(0);
    glBindBuffer(GL_ARRAY_BUFFER, tilesVbo_);
    glVertexAttribPointer(1, 4, GL_FLOAT, GL_FALSE, 0, nullptr);
    glEnableVertexAttribArray(1);
    glVertexAttribDivisor(1, 1);

    glGenVertexArrays(1, &dashVao_); glGenBuffers(1, &dashVbo_);
    glBindVertexArray(dashVao_);
    glBindBuffer(GL_ARRAY_BUFFER, quadVbo_);
    glVertexAttribPointer(0, 2, GL_FLOAT, GL_FALSE, 0, nullptr);
    glEnableVertexAttribArray(0);
    glBindBuffer(GL_ARRAY_BUFFER, dashVbo_);
    static_assert(sizeof(DashPiece) == 6 * sizeof(float), "it is copied to the graphics card");
    glVertexAttribPointer(1, 4, GL_FLOAT, GL_FALSE, sizeof(DashPiece), nullptr);
    glVertexAttribPointer(2, 2, GL_FLOAT, GL_FALSE, sizeof(DashPiece), (void*)(4 * sizeof(float)));
    for (const int i : {1, 2}) { glEnableVertexAttribArray(i); glVertexAttribDivisor(i, 1); }

    glGenVertexArrays(1, &meshVao_); glGenBuffers(1, &meshVbo_); glGenBuffers(1, &meshEbo_);
    glGenVertexArrays(1, &lineVao_); glGenBuffers(1, &lineVbo_);
    glBindVertexArray(lineVao_);
    glBindBuffer(GL_ARRAY_BUFFER, lineVbo_);
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, 7 * sizeof(float), nullptr);
    glVertexAttribPointer(1, 4, GL_FLOAT, GL_FALSE, 7 * sizeof(float), (void*)(3 * sizeof(float)));
    glEnableVertexAttribArray(0);
    glEnableVertexAttribArray(1);
    glGenVertexArrays(1, &pathVao_); glGenBuffers(1, &pathVbo_);
    glBindVertexArray(pathVao_);
    glBindBuffer(GL_ARRAY_BUFFER, pathVbo_);
    static_assert(sizeof(PathVertex) == 10 * sizeof(float), "it is copied to the graphics card");
    glVertexAttribPointer(0, 4, GL_FLOAT, GL_FALSE, sizeof(PathVertex), nullptr);
    glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, sizeof(PathVertex), (void*)(4 * sizeof(float)));
    glVertexAttribPointer(2, 3, GL_FLOAT, GL_FALSE, sizeof(PathVertex), (void*)(7 * sizeof(float)));
    for (const int i : {0, 1, 2}) glEnableVertexAttribArray(i);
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
    gasKind(!gasPlane_);
    glDeleteProgram(gasFlat_); glDeleteProgram(gasCloud_); glDeleteTextures(1, &gasNoise_);
    glDeleteProgram(painting_); glDeleteTextures(1, &paintingColors_);
    for (unsigned int* b : {&paintingVbo_, &paintingMesh_}) glDeleteBuffers(1, b);
    for (unsigned int* a : {&paintingVao_, &paintingLines_}) glDeleteVertexArrays(1, a);
    for (auto& [source, p] : programs_) glDeleteProgram(p.id);
    programs_.clear();
    for (auto& [id, s] : slow_) { if (s.job) s.job->cancel(); glDeleteTextures(1, &s.texture); }
    slow_.clear();
    for (auto& [id, s] : traced_) { if (s.job) s.job->cancel(); glDeleteVertexArrays(1, &s.vao); glDeleteBuffers(2, s.buffers); }
    traced_.clear();
    glDeleteProgram(grid_); glDeleteProgram(basic_); glDeleteProgram(curve_); glDeleteProgram(surface_); glDeleteProgram(contour_); glDeleteProgram(dash_); glDeleteProgram(mask_); glDeleteProgram(patch_); glDeleteProgram(path_); glDeleteProgram(colored_); glDeleteProgram(slice_);
    glDeleteTextures(1, &sliceTexture_);
    glDeleteTextures(1, &samples_); glDeleteTextures(1, &values_); glDeleteTextures(1, &tables_); glDeleteTextures(1, &maskTexture_); glDeleteTextures(1, &grid2D_); glDeleteFramebuffers(1, &samplesTarget_); glDeleteFramebuffers(1, &heightsTarget_);
    for (auto* stored : {&heights_, &cells_}) { for (auto& [id, x] : *stored) glDeleteTextures(1, &x.texture); stored->clear(); }
    for (Image* i : {&image_, &smooth_}) { glDeleteFramebuffers(1, &i->target); glDeleteRenderbuffers(1, &i->color); glDeleteRenderbuffers(1, &i->depth); }
    for (unsigned int* b : {&quadVbo_, &tilesVbo_, &dashVbo_, &meshVbo_, &meshEbo_, &lineVbo_, &pathVbo_}) glDeleteBuffers(1, b);
    for (unsigned int* a : {&quadVao_, &tilesVao_, &dashVao_, &meshVao_, &lineVao_, &pathVao_, &meshLinesVao_}) glDeleteVertexArrays(1, a);
}

// Equations where calculating F once for each pixel, and not six times, is worth another step
static bool manyTerms(const Expression& e) { return e.kind == Kind::Implicit && e.terms > 15; }
// Surfaces that are worth a texture with the heights
static bool storedHeights(const Expression& e) {
    return e.kind == Kind::Surface && (e.terms > 10 || e.glsl.find("m_ellip") != std::string::npos || (e.tape && e.tape->size() > 60));
}

// While an expression is Loading, its last version
const Expression* Renderer::last(const Expression& e) const {
    if (e.kind != Kind::Loading) return &e;
    const auto it = shown_.find(e.id);
    return it == shown_.end() ? nullptr : &it->second;
}

Renderer::Program* Renderer::compile(const std::string& key, const std::function<std::string()>& text) {
    auto found = programs_.find(key);
    if (found == programs_.end()) {
        if (typing || (!parallel_ && compiled_)) return nullptr;
        Program p;
        p.id = StartShader(ParseShader(text()));
        p.compiling = compiled_ = true;
        found = programs_.emplace(key, p).first;
    }
    Program& p = found->second;
    p.used = true;
    if (p.compiling) {
        int finished = GL_TRUE;
        if (parallel_) glGetProgramiv(p.id, 0x91B1 /* GL_COMPLETION_STATUS_KHR */, &finished);
        if (!finished) return nullptr;
        p.compiling = false;
        if (!FinishShader(p.id, p.error)) std::cerr << p.error << std::endl;
    }
    return &p;
}

unsigned int Renderer::painted(unsigned int general, const char* shader, const Expression& e) {
    if (e.paint.empty()) return general;
    const Program* p = compile(shader + ("//" + e.paint), [&] { return complete(shader, shader == SHADER_Contour ? NOTHING : "", e.paint); });
    if (!p) pending_ = true;
    return p && p->id ? p->id : general;
}

const Renderer::Program* Renderer::program(const Expression*& e, std::string& error) {
    auto shader = [](const Expression& x) {
        return x.kind == Kind::Surface ? (storedHeights(x) ? SHADER_Heights : SHADER_Direct) : x.kind == Kind::Implicit3D ? SHADER_Implicit
             : x.kind == Kind::Implicit ? (manyTerms(x) ? SHADER_Values : SHADER_Contour) : SHADER_Samples;
    };
    // The shaders that only calculate values do not need the color
    auto paint = [&](const Expression& x) { return std::strstr(shader(x), "//PAINT") ? x.paint : std::string(); };
    auto source = [&](const Expression& x) { return shader(x) + ("//" + x.glsl) + "//" + paint(x); };
    const Program* ready = compile(source(*e), [&] { return complete(shader(*e), e->glsl, paint(*e)); });
    if (!ready) {
        pending_ = true;
        const auto last = shown_.find(e->id);
        if (last == shown_.end()) return nullptr;
        const auto old = programs_.find(source(last->second));
        const bool same3D = (last->second.kind >= Kind::Surface) == (e->kind >= Kind::Surface);
        if (old == programs_.end() || !old->second.id || old->second.compiling || !same3D) return nullptr;
        old->second.used = true;
        e = &last->second;
        return &old->second;
    }
    shown_[e->id] = *e;
    if (ready->id) return ready;
    if (error.empty()) error = e->text + ": " + ready->error;
    return nullptr;
}

std::map<int, JobPtr> Renderer::jobs() const {
    std::map<int, JobPtr> running;
    for (const auto& [id, s] : slow_) if (s.job && !s.job->done()) running[id] = s.job;
    for (const auto& [id, s] : traced_) if (s.job && !s.job->done()) running[id] = s.job;
    return running;
}

void Renderer::upload(Slow& s, std::shared_ptr<Values> v) {
    const bool curve = v->kind == Kind::CurveY || v->kind == Kind::CurveX;
    if (!s.texture) glGenTextures(1, &s.texture);
    glBindTexture(GL_TEXTURE_2D, s.texture);
    for (const unsigned int side : {GL_TEXTURE_WRAP_S, GL_TEXTURE_WRAP_T}) glTexParameteri(GL_TEXTURE_2D, side, GL_CLAMP_TO_EDGE);
    for (const unsigned int filter : {GL_TEXTURE_MIN_FILTER, GL_TEXTURE_MAG_FILTER}) glTexParameteri(GL_TEXTURE_2D, filter, curve ? GL_NEAREST : GL_LINEAR);
    GLCall(glTexImage2D(GL_TEXTURE_2D, 0, curve ? GL_RG32F : GL_R32F, v->width, v->height, 0, curve ? GL_RG : GL_RED, GL_FLOAT, v->data.data()));
    std::vector<float> data = std::move(v->data);
    v->data.clear();
    s.shown = *v;
    s.kept = nullptr;
    if (curve) { v->data = std::move(data); s.kept = std::move(v); }
}

bool Renderer::receive() {
    bool some = false;
    for (auto& [id, s] : slow_) {
        if (!s.channel) continue;
        std::shared_ptr<Values> next;
        { std::lock_guard<std::mutex> lock(s.channel->mutex); next.swap(s.channel->next); }
        if (s.job && s.job->done()) { some = true; s.job = nullptr; }      // another one can start
        if (!next) continue;
        some = true;
        upload(s, std::move(next));
    }
    for (auto& [id, s] : traced_) {
        if (!s.channel) continue;
        std::shared_ptr<Drawing> next;
        { std::lock_guard<std::mutex> lock(s.channel->mutex); next.swap(s.channel->next); }
        if (s.job && s.job->done()) { some = true; s.job = nullptr; }
        if (!next) continue;
        some = true;
        s.now = next;
        s.copied = false;
    }
    return some;
}

const Renderer::Slow* Renderer::slow(const Expression& e, const std::string& wanted, std::function<void(const std::function<void(Values)>&)> work) {
    Slow& s = slow_[e.id];
    s.used = true;
    if (s.wanted != wanted && s.job && !s.job->done()) {
        // The old values are still useful when they are almost ready. So the graph also moves while a slider plays
        const double p = s.job->progress(), left = p > 0 ? s.job->seconds() * (1 - p) / p : 1.5 - s.job->seconds();
        if (left > 1.5 || (p <= 0 && left < 0)) { s.job->cancel(); s.job = nullptr; }
    }
    if (s.wanted != wanted && !s.job) {
        s.wanted = wanted;
        s.channel = std::make_shared<Channel>();
        s.job = Background::start([work = std::move(work), channel = s.channel] {
            work([&](Values v) {
                { std::lock_guard<std::mutex> lock(channel->mutex); channel->next = std::make_shared<Values>(std::move(v)); }
                Background::changed();
            });
        });
    }
    return s.texture && s.shown.kind == e.kind ? &s : nullptr;
}

Renderer::Traced* Renderer::trace(const Expression& e, const std::string& key, std::function<void(const std::function<void(Drawing)>&)> work) {
    Traced& s = traced_[e.id];
    s.used = true;
    if (s.wanted != key && s.job && !s.job->done()) {
        const double p = s.job->progress(), left = p > 0 ? s.job->seconds() * (1 - p) / p : 1.5 - s.job->seconds();     // see slow
        if (left > 1.5 || (p <= 0 && left < 0)) { s.job->cancel(); s.job = nullptr; }
    }
    if (s.wanted != key && !s.job) {
        s.wanted = key;
        s.channel = nullptr;
        bool ready = false;
        if (s.content != e.shape->content) try {
            Budget budget(3000000);
            std::shared_ptr<Drawing> last;
            work([&](Drawing d) { last = std::make_shared<Drawing>(std::move(d)); });
            s.now = last;
            s.copied = false;
            ready = true;
        } catch (const TooHeavy&) {}
        if (!ready) {
            s.content = e.shape->content;
            s.channel = std::make_shared<Shared<Drawing>>();
            s.job = Background::start([work = std::move(work), channel = s.channel] {
                work([&](Drawing d) {
                    { std::lock_guard<std::mutex> lock(channel->mutex); channel->next = std::make_shared<Drawing>(std::move(d)); }
                    Background::changed();
                });
            });
        }
    }
    return s.now ? &s : nullptr;
}

static std::string placeText(std::initializer_list<double> numbers) {
    std::string text;
    char n[40];
    for (const double x : numbers) { std::snprintf(n, sizeof n, " %.17g", x); text += n; }
    return text;
}

Renderer::Traced* Renderer::tracePaths(const Expression& e, const Sight& sight) {
    std::string key = e.shape->content + placeText({sight.low.x, sight.low.y, sight.high.x, sight.high.y, sight.pixel.x, sight.pixel.y});
    if (e.shape->follows()) key += placeText({sight.reach});
    return trace(e, key, [shape = e.shape, sight](const std::function<void(Drawing)>& send) {
        for (const bool sketch : {true, false}) { Drawing d; d.paths = followShape(*shape, sight, sketch); send(std::move(d)); }
    });
}

Renderer::Traced* Renderer::traceArrows(const Expression& e, const Sight& sight, glm::dvec3 spacing) {
    const std::string key = e.shape->content + placeText({sight.low.x, sight.low.y, sight.high.x, sight.high.y, spacing.x, spacing.y});
    return trace(e, key, [shape = e.shape, sight, spacing](const std::function<void(Drawing)>& send) { Drawing d; d.arrows = arrowsOf(*shape, sight, spacing); send(std::move(d)); });
}

const Renderer::Slow* Renderer::slowCurve(const Expression& e, const View2D& view, const Viewport& v) {
    const int along = e.kind == Kind::CurveY ? 0 : 1, across = 1 - along, length = along ? v.height : v.width;
    const double pixel = view.unitsPerPixel[along], tall = view.unitsPerPixel[across];
    // Two samples for each pixel, in multiples of the step. So after moving the view they are the same places, and only the new ones are calculated
    const double perPixel = std::min(2.0, 16000.0 / (length + 32.0)), step = pixel / perPixel;
    const int count = (int)((length + 32) * perPixel) / 2 * 2;
    const double middle = std::round(view.center[along] / step), center = middle * step;
    Slow& s = slow_[e.id];
    const std::shared_ptr<const Values> old = s.kept && s.kept->kind == e.kind && s.kept->content == e.content && s.kept->step[along] == step && s.kept->width == count ? s.kept : nullptr;
    // The values are stored without the place of the view, which would remove digits
    const double origin = old && std::fabs(view.center[across] - old->origin) < 4000 * tall ? old->origin : view.center[across];
    int first = count, last = count;                               // the ones of the old values that are inside
    double moved = 0;
    if (old && old->origin == origin) {
        moved = middle - std::round(old->center[along] / step);
        first = (int)std::clamp(-moved, 0.0, (double)count); last = (int)std::clamp(count - moved, 0.0, (double)count);
        if (first >= last) first = last = count;
    }
    const std::string wanted = e.content + placeText({center, pixel, origin, tall, (double)length});
    if (s.wanted == wanted) { s.used = true; return s.texture && s.shown.kind == e.kind ? &s : nullptr; }
    const auto whole = [=, f = e.slow, kind = e.kind, content = e.content](double from) {
        Values r;
        r.content = content; r.kind = kind; r.origin = origin; r.width = count; r.height = 1;
        r.center[along] = center; r.step[along] = step;
        r.data.resize(2 * (size_t)count);
        if (first < last) std::copy_n(old->data.begin() + 2 * (size_t)(first + moved), 2 * (size_t)(last - first), r.data.begin() + 2 * (size_t)first);
        const double all = count - (last - first);
        for (const auto& [a, b] : {std::pair{0, first}, std::pair{last, count}}) {
            if (a >= b) continue;
            const double part = (1 - from) * (b - a) / all;
            const std::vector<float> values = sampleCurve(*f, (middle - 0.5 * count + a + 0.5 * (b - a)) * step, step, b - a, origin, tall, from, part);
            std::copy(values.begin(), values.end(), r.data.begin() + 2 * (size_t)a);
            from += part;
        }
        return r;
    };
    // A short calculation is done now. The curve would arrive one frame later than the axes, and with a sketch before it
    if (s.heavy != e.content && (count - (last - first)) * e.slow->steps() < 500000) try {
        Budget budget(3000000);
        auto values = std::make_shared<Values>(whole(0));
        if (s.job) s.job->cancel();
        s.job = nullptr; s.channel = nullptr;
        s.wanted = wanted;
        s.used = true;
        upload(s, std::move(values));
        return &s;
    } catch (const TooHeavy&) { s.heavy = e.content; }
    // The curve of the last view is better than a sketch when it covers most of this one
    const double zoom = s.shown.step[along] / step, covered = std::min(center + 0.5 * count * step, s.shown.center[along] + 0.5 * s.shown.width * s.shown.step[along]) -
                                                             std::max(center - 0.5 * count * step, s.shown.center[along] - 0.5 * s.shown.width * s.shown.step[along]);
    const bool sketch = !s.texture || s.shown.content != e.content || s.shown.kind != e.kind || zoom > 6 || zoom < 0.2 || covered < 0.7 * count * step;
    return slow(e, wanted, [=, f = e.slow, kind = e.kind, content = e.content](const std::function<void(Values)>& send) {
        if (sketch) {                                              // with one sample for every 8 pixels
            Values r;
            r.kind = kind; r.origin = origin; r.width = length / 8 + 4; r.height = 1;
            r.center[along] = center; r.step[along] = 8 * pixel;
            r.data = sampleCurve(*f, center, 8 * pixel, r.width, origin, tall, 0, 0.06);
            send(std::move(r));
        }
        send(whole(sketch ? 0.06 : 0));
    });
}

const Renderer::Slow* Renderer::slowEquation(const Expression& e, const View2D& view, const Viewport& v) {
    return slow(e, e.content + placeText({view.center.x, view.center.y, view.unitsPerPixel.x, view.unitsPerPixel.y, (double)v.width, (double)v.height}),
                [=, f = e.slow, kind = e.kind, width = v.width, height = v.height](const std::function<void(Values)>& send) {
        double from = 0;
        for (const int side : {16, 8, 4, 2}) {             // pixels between the points
            Values r;
            r.kind = kind; r.center = view.center; r.step = view.unitsPerPixel * (double)side;
            r.width = width / side + 2; r.height = height / side + 2;
            const size_t count = (size_t)r.width * r.height;
            std::vector<double> x(count), y(count), values(count);
            for (size_t i = 0; i < count; i++) {
                x[i] = r.center.x + ((double)(i % r.width) - 0.5 * (r.width - 1)) * r.step.x;
                y[i] = r.center.y + ((double)(i / r.width) - 0.5 * (r.height - 1)) * r.step.y;
            }
            const double* const inputs[] = {x.data(), y.data()};
            const double part = 0.75 * 4 / (side * side);
            f->run(inputs, count, values.data(), from, side == 2 ? 1 - from : part);
            from += part;
            r.data.resize(count);
            for (size_t i = 0; i < count; i++) r.data[i] = (float)values[i];
            send(std::move(r));
        }
    });
}

const Renderer::Slow* Renderer::slowSurface(const Expression& e, double range) {
    return slow(e, e.content + placeText({range}), [=, f = e.slow](const std::function<void(Values)>& send) {
        double from = 0;
        for (const int size : {33, 65, 129, 257}) {
            Values r;
            r.kind = Kind::Surface; r.width = r.height = size;
            r.step = glm::dvec2(range);
            const size_t count = (size_t)size * size;
            std::vector<double> x(count), y(count), values(count);
            for (size_t i = 0; i < count; i++) {
                x[i] = (2.0 * (i % size) / (size - 1) - 1) * range;
                y[i] = (2.0 * (i / size) / (size - 1) - 1) * range;
            }
            const double* const inputs[] = {x.data(), y.data()};
            const double part = 0.75 * count / (257.0 * 257.0);
            f->run(inputs, count, values.data(), from, size == 257 ? 1 - from : part);
            from += part;
            r.data.resize(count);
            for (size_t i = 0; i < count; i++) r.data[i] = (float)values[i];
            send(std::move(r));
        }
    });
}

void Renderer::removeUnused() {
    for (auto it = slow_.begin(); it != slow_.end();) {
        if (it->second.used) { it->second.used = false; ++it; continue; }
        if (it->second.job) it->second.job->cancel();
        glDeleteTextures(1, &it->second.texture);
        it = slow_.erase(it);
    }
    for (auto it = traced_.begin(); it != traced_.end();) {
        Traced& s = it->second;
        if (s.used) { s.used = false; ++it; continue; }
        if (s.job) s.job->cancel();
        glDeleteVertexArrays(1, &s.vao);
        glDeleteBuffers(2, s.buffers);
        it = traced_.erase(it);
    }
    for (auto it = programs_.begin(); it != programs_.end();) {
        if (it->second.used) { it->second.used = false; ++it; }
        else { glDeleteProgram(it->second.id); it = programs_.erase(it); }
    }
    if (shown_.size() > 200) shown_.clear();
    for (auto* stored : {&heights_, &cells_})
        for (auto it = stored->begin(); it != stored->end();) {
            if (it->second.used) { it->second.used = false; ++it; }
            else { glDeleteTextures(1, &it->second.texture); it = stored->erase(it); }
        }
}

namespace {


void begin(const Viewport& v, glm::vec3 background) {
    glViewport(0, 0, v.width, v.height);
    glClearColor(background.r, background.g, background.b, 1);
    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
}

// Number that changes with everything that the function of an expression depends on
unsigned long long contentKey(const Graph& graph, const Expression& e, double range) {
    unsigned long long h = 1469598103934665603ull;
    auto mix = [&](const void* data, size_t bytes) {
        const unsigned char* p = (const unsigned char*)data;
        for (; bytes >= 8; bytes -= 8, p += 8) { unsigned long long w; std::memcpy(&w, p, 8); h = (h ^ w) * 1099511628211ull; h ^= h >> 32; }
        for (; bytes > 0; bytes--, p++) h = (h ^ *p) * 1099511628211ull;
    };
    mix(&range, sizeof range);
    mix(e.glsl.data(), e.glsl.size());
    for (const std::string& name : e.uniforms) {
        const auto it = graph.constants.find(name);
        if (it == graph.constants.end()) continue;
        const double v[2] = {it->second.re, it->second.im};
        mix(v, sizeof v);
    }
    for (const auto& row : e.tables) mix(row.data(), row.size() * sizeof(float));
    return h;
}

} // namespace

// True when the image already shows this
bool Renderer::same(const Shown& now) {
    static_assert(std::is_trivially_copyable_v<Settings>, "Settings are compared by their bytes");
    const bool equal = ready_ && now.version == last_.version && now.is3D == last_.is3D && now.width == last_.width && now.height == last_.height &&
                       now.scale == last_.scale && now.field == last_.field && now.low == last_.low && now.high == last_.high && now.sheet == last_.sheet && now.block == last_.block && now.model == last_.model && now.painting == last_.painting && now.gas == last_.gas && now.turn == last_.turn && std::equal(now.view, now.view + 4, last_.view) && !std::memcmp(&now.settings, &last_.settings, sizeof(Settings));
    if (!equal) { last_ = now; std::memcpy(&last_.settings, &now.settings, sizeof(Settings)); }
    return equal;
}

void Renderer::prepare(Image& i, int width, int height, int samples) {
    if (!i.target) { glGenFramebuffers(1, &i.target); glGenRenderbuffers(1, &i.color); glGenRenderbuffers(1, &i.depth); }
    glBindFramebuffer(GL_FRAMEBUFFER, i.target);
    if (i.width == width && i.height == height) return;
    i.width = width; i.height = height;
    glBindRenderbuffer(GL_RENDERBUFFER, i.color);
    glRenderbufferStorageMultisample(GL_RENDERBUFFER, samples, GL_RGBA8, width, height);
    glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_RENDERBUFFER, i.color);
    if (samples == 0) return;                      // only the image of 3D needs depth
    glBindRenderbuffer(GL_RENDERBUFFER, i.depth);
    glRenderbufferStorageMultisample(GL_RENDERBUFFER, samples, GL_DEPTH_COMPONENT24, width, height);
    glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_DEPTH_ATTACHMENT, GL_RENDERBUFFER, i.depth);
}

void Renderer::show(const Viewport& v, int windowHeight) {
    glBindFramebuffer(GL_READ_FRAMEBUFFER, image_.target);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, 0);
    const int y = windowHeight - v.y - v.height;
    GLCall(glBlitFramebuffer(0, 0, v.width, v.height, v.x, y, v.x + v.width, y + v.height, GL_COLOR_BUFFER_BIT, GL_NEAREST));
    glBindFramebuffer(GL_FRAMEBUFFER, 0);
}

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
    if (receive()) ready_ = false;
    if (!same({graph.version(), false, {view.center.x, view.center.y, view.unitsPerPixel.x, view.unitsPerPixel.y}, v.width, v.height, scale, settings, nullptr, 0, 0, nullptr, nullptr, painting, painting && painting->turns && (!painting->mean || painting->sum) ? paintingTurn : glm::dvec2(1, 0), nullptr, gas})) {
        pending_ = compiled_ = false;
        error_.clear();
        prepare(image_, v.width, v.height, 0);
        draw2D(graph, view, v, scale, settings);
        removeUnused();
        ready_ = !pending_;
    }
    show(v, windowHeight);
    return error_;
}

std::string Renderer::draw(const Graph& graph, const View3D& view, const Viewport& v, int windowHeight, float scale, const Settings& settings) {
    if (receive()) ready_ = false;
    if (!same({graph.version(), true, {view.yaw, view.pitch, view.range, view.nearer + view.center.x + 1.7 * view.center.y + 2.3 * view.center.z}, v.width, v.height, scale, settings, field, field ? fieldScale.low : 0, field ? fieldScale.high : 0, sheet, block, nullptr, {1, 0}, model, gas})) {
        pending_ = compiled_ = false;
        error_.clear();
        prepare(smooth_, v.width, v.height, 4);
        draw3D(graph, view, v, scale, settings);
        removeUnused();
        prepare(image_, v.width, v.height, 0);
        glBindFramebuffer(GL_READ_FRAMEBUFFER, smooth_.target);
        GLCall(glBlitFramebuffer(0, 0, v.width, v.height, 0, 0, v.width, v.height, GL_COLOR_BUFFER_BIT, GL_NEAREST));
        ready_ = !pending_;
    }
    show(v, windowHeight);
    return error_;
}

// The finite elements, their lines and their mesh
void Renderer::drawPainting(const View2D& view, const Viewport& v, float scale, const Settings& settings, const Theme& t) {
    const Painting& p = *painting;
    if (paintingShown_ != painting) {
        if (!paintingShown_ || paintingShown_->both != p.both) {
            unsigned char colors[256 * 4];
            for (int i = 0; i < 256; i++) { const glm::vec3 c = p.both ? signedColor(i / 255.0) : strengthColor(i / 255.0); for (int k = 0; k < 4; k++) colors[i * 4 + k] = k < 3 ? (unsigned char)std::lround(c[k] * 255) : 255; }
            glBindTexture(GL_TEXTURE_2D, paintingColors_);
            glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA8, 256, 1, 0, GL_RGBA, GL_UNSIGNED_BYTE, colors);
        }
        glBindBuffer(GL_ARRAY_BUFFER, paintingVbo_);
        glBufferData(GL_ARRAY_BUFFER, p.vertices.size() * sizeof(Painting::Vertex), p.vertices.data(), GL_DYNAMIC_DRAW);
        glBindBuffer(GL_ARRAY_BUFFER, paintingMesh_);
        glBufferData(GL_ARRAY_BUFFER, p.mesh.size() * sizeof(glm::vec2), p.mesh.data(), GL_DYNAMIC_DRAW);
        paintingShown_ = painting;
    }
    const glm::vec2 half = glm::dvec2(v.width, v.height) * 0.5 * view.unitsPerPixel;
    glUseProgram(painting_);
    glBindTexture(GL_TEXTURE_2D, paintingColors_);
    set(painting_, "u_offset", glm::vec2(p.center - view.center));
    set(painting_, "u_halfSize", half);
    set(painting_, "u_colors", 0);
    set(painting_, "u_low", (float)p.low);
    set(painting_, "u_high", (float)p.high);
    set(painting_, "u_mean", (int)p.mean);
    set(painting_, "u_spacing", (float)p.spacing);
    set(painting_, "u_wave", !p.turns ? 0 : p.mean && !p.sum ? 2 : 1);
    set(painting_, "u_turn", glm::vec2(paintingTurn));
    set(painting_, "u_width", 1.1f * scale);
    set(painting_, "u_opacity", 0.92f);
    set(painting_, "u_line", t.dark ? glm::vec3(1) : glm::vec3(0.05f, 0.05f, 0.1f));
    glBindVertexArray(paintingVao_);
    GLCall(glDrawArrays(GL_TRIANGLES, 0, (int)p.vertices.size()));
    if (!(settings.mesh || p.wire) || p.mesh.empty()) return;
    glUseProgram(basic_);
    glm::mat4 m(1);
    const glm::vec2 offset = glm::vec2(p.center - view.center) / half;
    m[0][0] = 1 / half.x; m[1][1] = 1 / half.y; m[3][0] = offset.x; m[3][1] = offset.y;
    set(basic_, "u_MVP", m);
    const glm::vec3 c = t.dark ? glm::vec3(1) : glm::vec3(0);
    glVertexAttrib4f(1, c.r, c.g, c.b, 0.28f);
    glBindVertexArray(paintingLines_);
    GLCall(glDrawArrays(GL_LINES, 0, (int)p.mesh.size()));
}

void Renderer::draw2D(const Graph& graph, const View2D& view, const Viewport& v, float scale, const Settings& settings) {
    const Theme t = currentTheme(settings);
    begin(v, t.background());
    glDisable(GL_DEPTH_TEST);
    glEnable(GL_BLEND);
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    glBindVertexArray(quadVao_);

    const glm::vec2 halfSize = glm::dvec2(v.width, v.height) * 0.5 * view.unitsPerPixel;
    const glm::vec2 pixel = view.unitsPerPixel;
    glm::dvec2 step, minorStep;
    for (int k = 0; k < 2; k++) {
        int divisions = 5;
        step[k] = niceStep(settings.gridSpacing * scale * view.unitsPerPixel[k], &divisions);
        minorStep[k] = step[k] / divisions;
    }

    glUseProgram(grid_);
    set(grid_, "u_halfSize", halfSize);
    set(grid_, "u_center", glm::vec2(view.center));
    set(grid_, "u_pixel", pixel);
    set(grid_, "u_phase", glm::vec2(view.center - glm::round(view.center / step) * step));
    set(grid_, "u_step", glm::vec2(step));
    set(grid_, "u_minorStep", glm::vec2(minorStep));
    set(grid_, "u_scale", scale);
    set(grid_, "u_show", graph.motor ? glm::vec3(0) : glm::vec3(settings.minorGrid, settings.majorGrid, settings.axes));
    set(grid_, "u_background", t.background());
    set(grid_, "u_minorColor", t.minorGrid());
    set(grid_, "u_majorColor", t.majorGrid());
    set(grid_, "u_axisColor", t.axis());
    GLCall(glDrawArrays(GL_TRIANGLE_STRIP, 0, 4));
    if (graph.motor) return;                         // all its drawing is of the interface
    if (painting) drawPainting(view, v, scale, settings, t);
    if (gas && gas->c[2] == 1) drawGas(view, v);
    glBindVertexArray(quadVao_);

    for (const Expression& item : graph.expressions) {
        const Expression* ready = last(item);
        if (ready && ready->kind == Kind::Field) {
            const float width = (item.lineWidth < 0 ? settings.lineWidth : item.lineWidth) * scale;
            if (!item.visible || item.opacity <= 0 || width <= 0 || (ready->shape && !ready->shape->flat())) continue;
            shown_[item.id] = *ready;
            glm::mat4 matrix(1);
            for (int k = 0; k < 2; k++) { matrix[k][k] = (float)(2 / (view.unitsPerPixel[k] * (k ? v.height : v.width))); matrix[3][k] = (float)-view.center[k] * matrix[k][k]; }
            if (!ready->shape) { drawArrows(graph, item, {{ready->arrows[0].first, ready->arrows[0].second, 1}}, matrix, v, width, colorOf(item, t)); glBindVertexArray(quadVao_); continue; }
            // The places do not move with the view, only between a few distances
            Sight sight{};
            glm::dvec3 spacing(1);
            for (int k = 0; k < 2; k++) {
                spacing[k] = std::pow(2.0, std::ceil(std::log2(view.unitsPerPixel[k] * 26 * scale)));
                const double h = (k ? v.height : v.width) * 0.5 * view.unitsPerPixel[k], side = 8 * spacing[k];
                sight.low[k] = std::floor((view.center[k] - h) / side) * side;
                sight.high[k] = std::ceil((view.center[k] + h) / side) * side;
            }
            const Traced* found = traceArrows(*ready, sight, spacing);
            if (found) drawArrows(graph, item, found->now->arrows, matrix, v, width * 0.6f, colorOf(item, t));
            glBindVertexArray(quadVao_);
            continue;
        }
        if (ready && ready->kind == Kind::Curve && ready->shape->flat() && item.visible) {
            const float width = (item.lineWidth < 0 ? settings.lineWidth : item.lineWidth) * scale;
            if (!item.style.lines || item.opacity <= 0 || width <= 0) continue;
            shown_[item.id] = *ready;
            // The points are for a larger part of the graph than the screen, and they are useful until it moves out of it
            Sight sight;
            for (int k = 0; k < 2; k++) {
                sight.pixel[k] = std::pow(2.0, std::floor(std::log2(view.unitsPerPixel[k])));
                const double side = 512 * sight.pixel[k], half = (k ? v.height : v.width) * 0.5 * view.unitsPerPixel[k];
                sight.low[k] = std::floor((view.center[k] - half) / side - 0.1) * side;
                sight.high[k] = std::ceil((view.center[k] + half) / side + 0.1) * side;
            }
            sight.low.z = -1; sight.high.z = sight.pixel.z = 1;
            sight.reach = std::hypot(std::max(std::fabs(sight.low.x), std::fabs(sight.high.x)), std::max(std::fabs(sight.low.y), std::fabs(sight.high.y)));
            const Traced* found = tracePaths(*ready, sight);
            if (!found) continue;
            const glm::dvec2 corner = view.center - glm::dvec2(v.width, v.height) * 0.5 * view.unitsPerPixel, margin = 40.0 * view.unitsPerPixel;
            std::vector<Line> lines;
            for (const Path& path : clipPaths(found->now->paths, glm::dvec3(corner - margin, -1), glm::dvec3(corner + glm::dvec2(v.width, v.height) * view.unitsPerPixel + margin, 1))) {
                Line line;
                for (const glm::dvec3& p : path) {
                    const glm::vec2 q((glm::dvec2(p) - corner) / view.unitsPerPixel);
                    if (line.size() < 2 || &p == &path.back() || glm::length(q - line.back()) > 0.5f) line.push_back(q);
                }
                lines.push_back(std::move(line));
            }
            drawDashes(graph, item, lines, view, v, width, colorOf(item, t));
            glBindVertexArray(quadVao_);
            continue;
        }
        const bool curve = ready && (ready->kind == Kind::CurveY || ready->kind == Kind::CurveX || ready->kind == Kind::Implicit);
        if (!curve || !item.visible || ((painting || gas) && item.piece)) continue;
        const float width = (item.lineWidth < 0 ? settings.lineWidth : item.lineWidth) * scale;
        const float fill = !item.style.fill ? 0 : item.fillOpacity < 0 ? settings.regionOpacity : item.fillOpacity;
        const bool line = item.style.lines && item.opacity > 0 && width > 0, dashed = line && dashOf(item) != Style::Solid;
        if (!line && !(ready->inequality && fill > 0)) continue;
        const Slow* slow = nullptr;
        Program none;
        const Program* found = &none;
        if (ready->slow) {
            slow = ready->kind == Kind::Implicit ? slowEquation(*ready, view, v) : slowCurve(*ready, view, v);
            shown_[item.id] = *ready;
            if (!slow) continue;
        } else found = program(ready, error_);
        if (!found) continue;
        const Program& p = *found;
        const Expression& e = *ready;
        unsigned int painter = p.id;
        int instances = 1;
        std::vector<Line> lines;                       // when it has dashes
        double shift = 0;                              // already subtracted from the values of the curve
        glm::dvec2 center = view.center;
        if (slow && e.kind != Kind::Implicit) {
            const int along = e.kind == Kind::CurveY ? 0 : 1, across = 1 - along, length = along ? v.height : v.width;
            const Values& s = slow->shown;
            const double spacing = s.step[along] / view.unitsPerPixel[along];
            if (spacing < 1.0 / 16) continue;          // from another zoom, and there are too many in each pixel
            shift = s.origin;
            glBindTexture(GL_TEXTURE_2D, slow->texture);
            painter = painted(curve_, SHADER_Curve, item);
            instances = (length + 7) / 8;
            glUseProgram(painter);
            set(painter, "u_samples", 0);
            set(painter, "u_step", (float)s.step[along]);
            set(painter, "u_count", s.width);
            set(painter, "u_first", (float)std::clamp(0.5 * s.width + (view.center[along] - s.center[along]) / s.step[along], -1e6, 1e6));
            set(painter, "u_kind", along);
            center[across] = view.center[across] - s.origin;
            if (dashed) {
                std::vector<float> values(2 * (size_t)s.width);
                GLCall(glGetTexImage(GL_TEXTURE_2D, 0, GL_RG, GL_FLOAT, values.data()));
                lines = followCurve(values, 0.5 * length + (s.center[along] - view.center[along]) / view.unitsPerPixel[along] - 0.5 * s.width * spacing, spacing,
                                    0.5 * (along ? v.width : v.height) - center[across] / view.unitsPerPixel[across], 1 / view.unitsPerPixel[across], along == 1, {v.width, v.height});
            }
        } else if (e.kind != Kind::Implicit) {
            // First the values of the curve, four for each pixel along its axis, and then the drawing
            const int length = e.kind == Kind::CurveY ? v.width : v.height;
            const double perPixel = std::min(4.0, 16000.0 / (length + 32.0));
            const int count = (int)((length + 32) * perPixel);
            const int along = e.kind == Kind::CurveY ? 0 : 1, across = 1 - along;
            const double sampleStep = view.unitsPerPixel[along] / perPixel;
            // All the periods are equal, so the one near 0 is calculated
            double middle = view.center[along];
            const double farthest = std::fabs(middle) + 0.5 * count * sampleStep;
            if (farthest > count * sampleStep || std::fabs(view.center[across]) > 1000 * view.unitsPerPixel[across]) graph.prepareExact(e);
            if (e.period > 0) middle -= std::round(middle / e.period) * e.period;
            // Far from 0 two samples can be the same number for the graphics card. Then the processor does it
            const double most = e.exact && e.exact->size() > 300 ? 60000 : 16000;
            const bool exact = e.exact && (std::fabs(middle) + 0.5 * count * sampleStep > most * sampleStep ||
                                           std::fabs(view.center[across]) > most * view.unitsPerPixel[across]);
            shift = exact ? view.center[across] : 0;
            glBindTexture(GL_TEXTURE_2D, samples_);
            glBindFramebuffer(GL_FRAMEBUFFER, samplesTarget_);
            if (count > samplesSize_) {
                samplesSize_ = count;
                GLCall(glTexImage2D(GL_TEXTURE_2D, 0, GL_RG32F, count, 1, 0, GL_RG, GL_FLOAT, nullptr));
                GLCall(glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, samples_, 0));
            }
            std::vector<float> samples;
            if (exact) {
                samples = sampleCurve(*e.exact, middle, sampleStep, count, shift, view.unitsPerPixel[across]);
                GLCall(glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, count, 1, GL_RG, GL_FLOAT, samples.data()));
            } else {
            glDisable(GL_BLEND);
            glViewport(0, 0, count, 1);
            glUseProgram(p.id);
            set(p.id, "u_center", (float)middle);
            set(p.id, "u_step", (float)sampleStep);
            set(p.id, "u_pixel", pixel[across]);
            set(p.id, "u_count", count);
            set(p.id, "u_kind", e.kind == Kind::CurveY ? 0 : 1);
            setValues(p.id, graph, e);
            glBindVertexArray(quadVao_);
            GLCall(glDrawArrays(GL_TRIANGLE_STRIP, 0, 4));
            if (dashed) { samples.resize(2 * (size_t)count); GLCall(glReadPixels(0, 0, count, 1, GL_RG, GL_FLOAT, samples.data())); }
            glEnable(GL_BLEND);
            glViewport(0, 0, v.width, v.height);
            }
            if (dashed) lines = followCurve(samples, 0.5 * length - 0.5 * count / perPixel, 1 / perPixel, 0.5 * (along ? v.width : v.height) - (view.center[across] - shift) / view.unitsPerPixel[across],
                                            1 / view.unitsPerPixel[across], along == 1, {v.width, v.height});
            glBindFramebuffer(GL_FRAMEBUFFER, image_.target);
            instances = (length + 7) / 8;          // see Curve.shader

            painter = painted(curve_, SHADER_Curve, item);
            glUseProgram(painter);
            set(painter, "u_samples", 0);
            set(painter, "u_step", (float)sampleStep);
            set(painter, "u_count", count);
            set(painter, "u_first", 0.5f * count);
            set(painter, "u_kind", e.kind == Kind::CurveY ? 0 : 1);
        } else {
            std::vector<Tile> tiles;
            const float side = (float)std::max(v.width, v.height);
            if (e.tape) tiles = findTiles(*e.tape, view.center.x - halfSize.x, view.center.y - halfSize.y, view.unitsPerPixel.x, view.unitsPerPixel.y, v.width, v.height,
                                          width * 0.5 + 2, e.inequality);
            else tiles.push_back({0, 0, side, 0});
            if (tiles.empty()) continue;
            instances = (int)tiles.size();
            const bool stored = slow || manyTerms(e);
            if (slow) {
                glBindTexture(GL_TEXTURE_2D, slow->texture);
                painter = painted(contour_, SHADER_Contour, item);
            } else if (stored) {
                glBindTexture(GL_TEXTURE_2D, values_);
                glBindFramebuffer(GL_FRAMEBUFFER, heightsTarget_);
                if (valuesWidth_ != v.width || valuesHeight_ != v.height) {
                    valuesWidth_ = v.width; valuesHeight_ = v.height;
                    glTexImage2D(GL_TEXTURE_2D, 0, GL_R32F, v.width, v.height, 0, GL_RED, GL_FLOAT, nullptr);
                }
                glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, values_, 0);
                glDisable(GL_BLEND);
                glUseProgram(p.id);
                set(p.id, "u_center", glm::vec2(view.center));
                set(p.id, "u_halfSize", halfSize);
                set(p.id, "u_pixels", glm::vec2(v.width, v.height));
                setValues(p.id, graph, e);
                glBindVertexArray(quadVao_);
                GLCall(glDrawArrays(GL_TRIANGLE_STRIP, 0, 4));
                glBindFramebuffer(GL_FRAMEBUFFER, image_.target);
                glEnable(GL_BLEND);
                painter = painted(contour_, SHADER_Contour, item);
            }
            glBindVertexArray(tilesVao_);
            glBindBuffer(GL_ARRAY_BUFFER, tilesVbo_);
            glBufferData(GL_ARRAY_BUFFER, tiles.size() * sizeof(Tile), tiles.data(), GL_STREAM_DRAW);
            glUseProgram(painter);
            set(painter, "u_pixels", glm::vec2(v.width, v.height));
            set(painter, "u_stored", stored ? 1 : 0);
            set(painter, "u_values", 0);
            const Values* s = slow ? &slow->shown : nullptr;
            set(painter, "u_storedCenter", s ? glm::vec2(s->center - view.center) : glm::vec2(0));
            set(painter, "u_storedHalf", s ? glm::vec2(glm::dvec2(s->width, s->height) * 0.5 * s->step) : halfSize);
            if (!stored) setValues(painter, graph, e);
            if (dashed) {                              // the values of F in a grid, to follow the line
                const float cell = std::max(std::round(2.5f * scale), 2.0f);
                const int columns = (int)std::ceil(v.width / cell) + 3, rows = (int)std::ceil(v.height / cell) + 3;
                const glm::dvec2 middle = view.center + ((glm::dvec2(columns, rows) * 0.5 - 1.5) * (double)cell - glm::dvec2(v.width, v.height) * 0.5) * view.unitsPerPixel;
                glActiveTexture(GL_TEXTURE2);
                glBindTexture(GL_TEXTURE_2D, grid2D_);
                glTexImage2D(GL_TEXTURE_2D, 0, GL_R32F, columns, rows, 0, GL_RED, GL_FLOAT, nullptr);
                glActiveTexture(GL_TEXTURE0);
                glBindFramebuffer(GL_FRAMEBUFFER, heightsTarget_);
                glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, grid2D_, 0);
                glViewport(0, 0, columns, rows);
                glDisable(GL_BLEND);
                const glm::dvec2 storedCenter = view.center + (s ? s->center - view.center : glm::dvec2(0));
                set(painter, "u_raw", 1);
                set(painter, "u_pixels", glm::vec2(columns, rows));
                set(painter, "u_halfSize", glm::vec2(glm::dvec2(columns, rows) * 0.5 * (double)cell * view.unitsPerPixel));
                set(painter, "u_center", glm::vec2(middle));
                set(painter, "u_storedCenter", glm::vec2(storedCenter - middle));
                const Tile all = {0, 0, (float)std::max(columns, rows), 0};
                glBufferData(GL_ARRAY_BUFFER, sizeof all, &all, GL_STREAM_DRAW);
                GLCall(glDrawArraysInstanced(GL_TRIANGLE_STRIP, 0, 4, 1));
                std::vector<float> values((size_t)columns * rows);
                glPixelStorei(GL_PACK_ALIGNMENT, 4);
                GLCall(glReadPixels(0, 0, columns, rows, GL_RED, GL_FLOAT, values.data()));
                lines = followEquation(values, columns, rows, cell);
                for (Line& l : lines) for (glm::vec2& p : l) p -= glm::vec2(cell);      // the first ones are outside of the screen
                glBufferData(GL_ARRAY_BUFFER, tiles.size() * sizeof(Tile), tiles.data(), GL_STREAM_DRAW);
                glBindFramebuffer(GL_FRAMEBUFFER, image_.target);
                glViewport(0, 0, v.width, v.height);
                glEnable(GL_BLEND);
                set(painter, "u_pixels", glm::vec2(v.width, v.height));
                set(painter, "u_storedCenter", s ? glm::vec2(s->center - view.center) : glm::vec2(0));
            }
            set(painter, "u_raw", 0);
        }
        set(painter, "u_halfSize", halfSize);
        if (shift != 0 && !slow) center = glm::dvec2(0);
        set(painter, "u_center", glm::vec2(center));
        set(painter, "u_pixel", pixel);
        set(painter, "u_width", width);
        set(painter, "u_line", line && !dashed ? item.opacity : 0.0f);
        set(painter, "u_opacity", fill);
        set(painter, "u_color", colorOf(item, t));
        set(painter, "u_inequality", fill > 0 ? e.inequality : 0);
        if (!item.paint.empty()) setValues(painter, graph, item);
        if ((line && !dashed) || (e.inequality && fill > 0)) { GLCall(glDrawArraysInstanced(GL_TRIANGLE_STRIP, 0, 4, instances)); }
        if (dashed) drawDashes(graph, item, lines, view, v, width, colorOf(item, t));
    }
    anchors_.swap(newAnchors_);
    newAnchors_.clear();
}

// First where there is a dash, and then the color. So the opacity is the same where two pieces meet
void Renderer::drawDashes(const Graph& graph, const Expression& e, const std::vector<Line>& lines, const View2D& view, const Viewport& v, float width, glm::vec3 color) {
    const bool dots = dashOf(e) == Style::Dotted, solid = dashOf(e) == Style::Solid;
    const float size = std::max(width, 1.5f), dash = solid ? 1e9f : dots ? 0 : 3 * size, period = dots ? 2.2f * size : 6.2f * size;
    std::vector<DashPiece> pieces;
    if (solid) for (const Line& l : lines) for (size_t i = 1; i < l.size(); i++) pieces.push_back({l[i - 1], l[i], 0, 1});
    std::vector<DashAnchor>& anchors = newAnchors_[e.id] = anchors_[e.id];
    if (!solid) pieces = dashes(lines, period, anchors, view.center - glm::dvec2(v.width, v.height) * 0.5 * view.unitsPerPixel, view.unitsPerPixel, {v.width, v.height});
    if (pieces.empty()) return;
    // Only the part of the screen that has the line
    glm::vec2 low(v.width, v.height), high(0);
    for (const DashPiece& p : pieces) { low = glm::min(low, glm::min(p.a, p.b)); high = glm::max(high, glm::max(p.a, p.b)); }
    const glm::ivec2 first = glm::max(glm::ivec2(glm::floor(low - width - 2.0f)), glm::ivec2(0)), last = glm::min(glm::ivec2(glm::ceil(glm::min(high, 1e6f) + width + 2.0f)), glm::ivec2(v.width, v.height));
    if (last.x <= first.x || last.y <= first.y) return;
    glBindTexture(GL_TEXTURE_2D, maskTexture_);
    glBindFramebuffer(GL_FRAMEBUFFER, heightsTarget_);
    if (maskWidth_ != v.width || maskHeight_ != v.height) {
        maskWidth_ = v.width; maskHeight_ = v.height;
        glTexImage2D(GL_TEXTURE_2D, 0, GL_R8, v.width, v.height, 0, GL_RED, GL_UNSIGNED_BYTE, nullptr);
    }
    glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, maskTexture_, 0);
    glEnable(GL_SCISSOR_TEST);
    glScissor(first.x, first.y, last.x - first.x, last.y - first.y);
    glClearColor(0, 0, 0, 0);
    glClear(GL_COLOR_BUFFER_BIT);
    glBlendEquation(GL_MAX);
    glUseProgram(dash_);
    set(dash_, "u_pixels", glm::vec2(v.width, v.height));
    set(dash_, "u_radius", width * 0.5f);
    set(dash_, "u_dash", dash);
    glBindVertexArray(dashVao_);
    glBindBuffer(GL_ARRAY_BUFFER, dashVbo_);
    glBufferData(GL_ARRAY_BUFFER, pieces.size() * sizeof(DashPiece), pieces.data(), GL_STREAM_DRAW);
    GLCall(glDrawArraysInstanced(GL_TRIANGLE_STRIP, 0, 4, (int)pieces.size()));
    glBlendEquation(GL_FUNC_ADD);
    glBindFramebuffer(GL_FRAMEBUFFER, image_.target);
    const unsigned int painter = painted(mask_, SHADER_Mask, e);
    glUseProgram(painter);
    set(painter, "u_mask", 0);
    set(painter, "u_center", glm::vec2(view.center));
    set(painter, "u_halfSize", glm::vec2(glm::dvec2(v.width, v.height) * 0.5 * view.unitsPerPixel));
    set(painter, "u_line", e.opacity);
    set(painter, "u_color", color);
    if (!e.paint.empty()) setValues(painter, graph, e);
    glBindVertexArray(quadVao_);
    GLCall(glDrawArrays(GL_TRIANGLE_STRIP, 0, 4));
    glDisable(GL_SCISSOR_TEST);
}

// Heights of a surface. They are calculated again only when the function or the range change
const Renderer::Stored& Renderer::heights(const Program& p, const Graph& graph, const Expression& e, double range) {
    Stored& h = heights_[e.id];
    h.used = true;
    const unsigned long long key = contentKey(graph, e, range);
    // A function with many terms is calculated with less detail while it changes, and later with all
    const bool changed = h.key != key;
    const int most = 1024, size = changed && e.terms > 40 ? most / 2 : most;
    if (!changed && h.size == most) return h;
    if (!h.texture) {
        glGenTextures(1, &h.texture);
        glBindTexture(GL_TEXTURE_2D, h.texture);
        for (const unsigned int side : {GL_TEXTURE_WRAP_S, GL_TEXTURE_WRAP_T}) glTexParameteri(GL_TEXTURE_2D, side, GL_CLAMP_TO_EDGE);
        for (const unsigned int filter : {GL_TEXTURE_MIN_FILTER, GL_TEXTURE_MAG_FILTER}) glTexParameteri(GL_TEXTURE_2D, filter, GL_LINEAR);
    }
    glBindTexture(GL_TEXTURE_2D, h.texture);
    if (h.size != size) glTexImage2D(GL_TEXTURE_2D, 0, GL_R32F, size, size, 0, GL_RED, GL_FLOAT, nullptr);
    glBindFramebuffer(GL_FRAMEBUFFER, heightsTarget_);
    glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, h.texture, 0);
    glViewport(0, 0, size, size);
    glDisable(GL_BLEND);
    glDisable(GL_DEPTH_TEST);
    glBindVertexArray(quadVao_);
    glUseProgram(p.id);
    set(p.id, "u_range", (float)range);
    set(p.id, "u_size", (float)size);
    setValues(p.id, graph, e);
    GLCall(glDrawArrays(GL_TRIANGLE_STRIP, 0, 4));
    glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, 0, 0);
    glBindFramebuffer(GL_FRAMEBUFFER, smooth_.target);
    glViewport(0, 0, smooth_.width, smooth_.height);
    glEnable(GL_BLEND);
    glEnable(GL_DEPTH_TEST);
    h.size = size;
    h.key = key;
    if (size != most) pending_ = true;
    return h;
}

const Renderer::Stored& Renderer::cells(const Graph& graph, const Expression& e, double range) {
    Stored& c = cells_[e.id];
    c.used = true;
    const unsigned long long key = contentKey(graph, e, range);
    if (c.texture && c.key == key) return c;
    c.key = key;
    const int size = e.tape ? CELLS : 32;
    const std::vector<unsigned char> data = e.tape ? findCells(*e.tape, range) : std::vector<unsigned char>((size_t)size * size * size, 0);
    if (!c.texture) glGenTextures(1, &c.texture);
    glBindTexture(GL_TEXTURE_3D, c.texture);
    glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
    if (c.size == size) { GLCall(glTexSubImage3D(GL_TEXTURE_3D, 0, 0, 0, 0, size, size, size, GL_RED, GL_UNSIGNED_BYTE, data.data())); }
    else { GLCall(glTexImage3D(GL_TEXTURE_3D, 0, GL_R8, size, size, size, 0, GL_RED, GL_UNSIGNED_BYTE, data.data())); }
    c.size = size;
    glPixelStorei(GL_UNPACK_ALIGNMENT, 4);
    return c;
}

// Curves and points as flat pieces that look at the camera, with their width in pixels
void Renderer::drawPaths3D(const Graph& graph, const Expression& e, const std::vector<Path>& paths, const glm::mat4& mvp, float range, const Viewport& v, float width, glm::vec3 color) {
    std::vector<PathVertex> vertices;
    const glm::vec2 half = glm::vec2(v.width, v.height) * 0.5f;
    const float before = 0.0015f;                       // so a line on a surface is in front of it
    const auto place = [&](const glm::dvec3& p) { glm::vec4 c = mvp * glm::vec4(glm::vec3(p / (double)range), 1); c.z -= before * c.w; return c; };
    const auto shifted = [&](glm::vec4 c, glm::vec2 pixels) { return glm::vec4(glm::vec2(c) + pixels / half * c.w, c.z, c.w); };
    if (e.kind == Kind::Point) {
        for (const Path& path : paths) {
            const glm::vec4 c = place(path[0]);
            const float r = std::max(width * 1.8f, 1.0f);
            const auto corner = [&](float x, float y) { vertices.push_back({shifted(c, {x * r, y * r}), glm::vec3(path[0]), {x, y, 1}}); };
            corner(-1, -1); corner(1, -1); corner(1, 1); corner(-1, -1); corner(1, 1); corner(-1, 1);
        }
    } else for (const Path& path : paths) {
        std::vector<glm::vec4> c;
        std::vector<glm::vec2> s;                       // on the screen, in pixels
        std::vector<glm::vec3> points;
        for (const glm::dvec3& p : path) {
            const glm::vec4 q = place(p);
            const glm::vec2 pixel = glm::vec2(q) / q.w * half;
            if (!s.empty() && glm::length(pixel - s.back()) < 0.3f && &p != &path.back()) continue;
            c.push_back(q); s.push_back(pixel); points.push_back(glm::vec3(p));
        }
        float length = 0;
        PathVertex last[2];
        glm::vec2 direction(1, 0);
        for (size_t i = 0; i < s.size(); i++) {
            const glm::vec2 a = i > 0 ? s[i] - s[i - 1] : glm::vec2(0), b = i + 1 < s.size() ? s[i + 1] - s[i] : glm::vec2(0);
            const float la = glm::length(a), lb = glm::length(b);
            const glm::vec2 u = la > 0 ? a / la : lb > 0 ? b / lb : direction, w = lb > 0 ? b / lb : u, sum = u + w;
            // At a corner the side is in the middle of both directions. A very sharp one stays straight
            const float l = glm::length(sum);
            glm::vec2 n(-w.y, w.x);
            if (l > 0.6f) { const glm::vec2 m = sum / l; n = glm::vec2(-m.y, m.x) / std::max(glm::dot(m, u), 0.3f); }
            direction = w;
            length += la;
            const PathVertex now[] = {{shifted(c[i], n * width * 0.5f), points[i], {1, length, 0}}, {shifted(c[i], -n * width * 0.5f), points[i], {-1, length, 0}}};
            if (i > 0) for (const PathVertex& q : {last[0], last[1], now[0], last[1], now[1], now[0]}) vertices.push_back(q);
            last[0] = now[0]; last[1] = now[1];
        }
    }
    drawVertices(graph, e, vertices.data(), vertices.size(), width, color, true);
}

// vertices: some PathVertex
void Renderer::drawVertices(const Graph& graph, const Expression& e, const void* vertices, size_t count, float width, glm::vec3 color, bool dashes) {
    if (!count) return;
    const unsigned int painter = painted(path_, SHADER_Path, e);
    glUseProgram(painter);
    set(painter, "u_opacity", e.opacity);
    set(painter, "u_color", color);
    const float size = std::max(width, 1.5f);
    set(painter, "u_dash", !dashes ? 0 : dashOf(e) == Style::Dashed ? 4 * size : dashOf(e) == Style::Dotted ? size : 0);
    set(painter, "u_period", dashOf(e) == Style::Dotted ? 2.2f * size : 6.5f * size);
    if (!e.paint.empty()) setValues(painter, graph, e);
    glBindVertexArray(pathVao_);
    glBindBuffer(GL_ARRAY_BUFFER, pathVbo_);
    glBufferData(GL_ARRAY_BUFFER, count * sizeof(PathVertex), vertices, GL_STREAM_DRAW);
    GLCall(glDrawArrays(GL_TRIANGLES, 0, (int)count));
}

// matrix: from the graph to the screen
void Renderer::drawArrows(const Graph& graph, const Expression& e, const std::vector<Arrow>& arrows, const glm::mat4& matrix, const Viewport& v, float width, glm::vec3 color) {
    std::vector<PathVertex> vertices;
    const glm::vec2 half = glm::vec2(v.width, v.height) * 0.5f;
    for (const Arrow& arrow : arrows) {
        const glm::vec4 a = matrix * glm::vec4(glm::vec3(arrow.from), 1), b = matrix * glm::vec4(glm::vec3(arrow.to), 1);
        if (a.w <= 0 || b.w <= 0) continue;
        const glm::vec2 p = glm::vec2(a) / a.w * half, q = glm::vec2(b) / b.w * half;
        const float length = glm::length(q - p);
        if (length < 0.5f) continue;
        const glm::vec2 u = (q - p) / length, n(-u.y, u.x);
        const float head = std::min(length * 0.45f, 2 + 3.2f * width), wide = head * 0.42f, line = std::min(width, wide) * 0.5f;
        const float alpha = -(0.35f + 0.65f * arrow.strength);
        const glm::vec4 neck = a + (b - a) * (1 - head / length);
        const auto put = [&](const glm::vec4& c, glm::vec2 pixels, const glm::dvec3& point) { vertices.push_back({glm::vec4(glm::vec2(c) + pixels / half * c.w, c.z, c.w), glm::vec3(point), {0, 0, alpha}}); };
        put(a, n * line, arrow.from); put(a, -n * line, arrow.from); put(neck, n * line, arrow.to);
        put(a, -n * line, arrow.from); put(neck, -n * line, arrow.to); put(neck, n * line, arrow.to);
        put(neck, n * wide, arrow.to); put(neck, -n * wide, arrow.to); put(b, {0, 0}, arrow.to);
    }
    drawVertices(graph, e, vertices.data(), vertices.size(), width, color, false);
}

// Triangles where each point has its color
static void drawColored(unsigned int program, unsigned int vao, unsigned int vbo, const std::vector<PathVertex>& vertices, float opacity) {
    if (vertices.empty()) return;
    glUseProgram(program);
    set(program, "u_opacity", opacity);
    set(program, "u_dash", 0.0f);
    glBindVertexArray(vao);
    glBindBuffer(GL_ARRAY_BUFFER, vbo);
    glBufferData(GL_ARRAY_BUFFER, vertices.size() * sizeof(PathVertex), vertices.data(), GL_STREAM_DRAW);
    GLCall(glDrawArrays(GL_TRIANGLES, 0, (int)vertices.size()));
}

// The curves where the visible surfaces cross. The part that is behind something is weaker
void Renderer::drawCrossings(const Graph& graph, const glm::mat4& mvp, double range, const Viewport& v, float scale, const Settings& settings, bool search) {
    struct Side { Kind kind; NodePtr function; std::shared_ptr<const Shape> shape; std::shared_ptr<const LongFunction> slow; };
    const auto describe = [&](const Side& s) { return std::to_string((int)s.kind) + (s.kind == Kind::Patch ? s.shape->content : contentOf(s.function, graph.constants, graph.functions)); };
    // line: with the id of the result
    const auto find = [&](Expression& line, const Side& a, const Side& b, const std::string& name) {
        Shape shape;
        shape.content = "crossing";                      // the same for all, so after a slow one it always uses a Job
        line.shape = std::make_shared<Shape>(shape);
        trace(line, name + placeText({range}), [first = a, second = b, range, constants = graph.constants, functions = graph.functions](const std::function<void(Drawing)>& send) {
            const auto prepare = [&](const Side& s) {
                CrossingSurface c;
                if (s.kind == Kind::Patch) c.shape = s.shape;
                else if (s.kind == Kind::Surface) c.height = s.slow ? s.slow : LongFunction::build(s.function, constants, functions, {"x", "y"}, 0);
                else c.level = s.slow ? s.slow : LongFunction::build(s.function, constants, functions, {"x", "y", "z"}, -1);
                return c;
            };
            Drawing d;
            try { d.paths = crossingCurves(prepare(first), prepare(second), range); } catch (const ExpressionError&) {}
            send(std::move(d));
        });
    };
    const auto draw = [&](Expression& line, float width, glm::vec3 color) {
        const auto found = traced_.find(line.id);
        if (found == traced_.end() || !found->second.now || found->second.now->paths.empty()) return;
        glDepthMask(GL_FALSE);
        const float opacity = line.opacity;
        for (const bool behind : {true, false}) {
            line.opacity = behind ? 0.28f * opacity : opacity;
            glDepthFunc(behind ? GL_GREATER : GL_LESS);
            drawPaths3D(graph, line, found->second.now->paths, mvp, (float)range, v, width, color);
        }
        glDepthFunc(GL_LESS);
        glDepthMask(GL_TRUE);
    };

    std::vector<const Expression*> surfaces;
    if (settings.crossings) for (const Expression& item : graph.expressions) {
        const Expression* e = last(item);
        if (!e || !item.visible || smokes(graph, item) || (item.piece && brickWalls()) || item.opacity <= 0 || !(e->kind == Kind::Surface || e->kind == Kind::Implicit3D || e->kind == Kind::Patch)) continue;
        if ((e->slow && e->kind == Kind::Implicit3D && e->slow->terms() > 200) || e->solid) continue;
        surfaces.push_back(e);
        if (surfaces.size() == 8) break;
    }
    std::vector<Side> sides;
    std::vector<std::string> names;
    for (const Expression* e : surfaces) { sides.push_back({e->kind, e->function, e->shape, e->slow}); if (search) names.push_back(describe(sides.back())); }
    for (size_t i = 0; i < surfaces.size(); i++) for (size_t j = i + 1; j < surfaces.size(); j++) {
        const Expression &a = *surfaces[i], &b = *surfaces[j];
        Expression line;
        line.id = -(std::min(a.id, b.id) * 30011 + std::max(a.id, b.id));
        if (search) find(line, sides[i], sides[j], names[i] + "&" + names[j]);
        else draw(line, settings.lineWidth * 1.15f * scale, currentTheme(settings).text);
    }
    // The ones of the list, such as 2x = x^2 - y^2. They are over the others, that can be in the same place
    for (const Expression& item : graph.expressions) {
        const Expression* e = last(item);
        const float width = (item.lineWidth < 0 ? settings.lineWidth : item.lineWidth) * scale;
        if (!e || e->kind != Kind::Crossing || !item.visible || item.opacity <= 0 || !item.style.lines || width <= 0) continue;
        Expression line = item;
        if (search) {
            shown_[item.id] = *e;
            const Side a = {Kind::Surface, e->sides.first, nullptr, nullptr}, b = {Kind::Surface, e->sides.second, nullptr, nullptr};
            find(line, a, b, describe(a) + "=" + describe(b));
        } else draw(line, 1.4f * width, colorOf(item, currentTheme(settings)));
    }
}

void Renderer::copyMesh(Traced& t, const PatchMesh& mesh) {
    using Vertex = PatchMesh::Vertex;
    if (!t.vao) { glGenVertexArrays(1, &t.vao); glGenBuffers(2, t.buffers); }
    glBindVertexArray(t.vao);
    glBindBuffer(GL_ARRAY_BUFFER, t.buffers[0]);
    glBufferData(GL_ARRAY_BUFFER, mesh.vertices.size() * sizeof(Vertex), mesh.vertices.data(), GL_DYNAMIC_DRAW);
    glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, t.buffers[1]);
    glBufferData(GL_ELEMENT_ARRAY_BUFFER, mesh.indices.size() * sizeof(unsigned int), mesh.indices.data(), GL_DYNAMIC_DRAW);
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, sizeof(Vertex), (void*)offsetof(Vertex, point));
    glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, sizeof(Vertex), (void*)offsetof(Vertex, normal));
    glVertexAttribPointer(2, 2, GL_FLOAT, GL_FALSE, sizeof(Vertex), (void*)offsetof(Vertex, lines));
    for (const int i : {0, 1, 2}) glEnableVertexAttribArray(i);
    t.indices = (int)mesh.indices.size();
    t.copied = true;
}

// Triangles along the wire that show where the current goes
void Renderer::drawCurrent(const Expression& e, const std::vector<Path>& paths, const glm::mat4& mvp, float range, const Viewport& v, float width, glm::vec3 color, const View3D& view, double radius) {
    double all = 0;
    for (const Path& p : paths) for (size_t i = 1; i < p.size(); i++) all += glm::length(p[i] - p[i - 1]);
    if (!(all > 0)) return;
    const double apart = std::max(all / std::ceil(all / (0.9 * range)), all / 60);
    const glm::vec2 half = glm::vec2(v.width, v.height) * 0.5f;
    std::vector<PathVertex> vertices;
    // Pixels of a length of 1 at a distance of 1
    const float mvpScale = glm::length(glm::vec3(mvp[0][1], mvp[1][1], mvp[2][1])) * half.y;
    // On a thick wire they are inside of it, with another color. The camera is at a distance near 5
    const bool on = radius / range * mvpScale / 5 > 4 * width;
    double next = apart / 2, travelled = 0;
    for (const Path& path : paths) for (size_t i = 1; i < path.size(); i++) {
        const glm::dvec3 a = path[i - 1], d = path[i] - a;
        const double length = glm::length(d);
        for (; length > 0 && next <= travelled + length; next += apart) {
            glm::dvec3 p = a + d * ((next - travelled) / length);
            p += glm::normalize(glm::dvec3(view.eye()) * (double)range - p) * (1.02 * radius);          // in front of the wire
            const glm::dvec3 along = d / length * (0.02 * range * (e.amperes < 0 ? -1 : 1));
            const glm::vec4 c = mvp * glm::vec4(glm::vec3(p / (double)range), 1), q = mvp * glm::vec4(glm::vec3((p + along) / (double)range), 1);
            const glm::vec2 u = (glm::vec2(q) / q.w - glm::vec2(c) / c.w) * half;
            const float l = glm::length(u), thick = (float)(radius / range) * mvpScale / c.w;
            const float size = on ? 0.62f * thick : std::max(3 + 1.6f * width, 2.1f * thick);
            const glm::vec3 ink = !on ? color : glm::dot(color, glm::vec3(0.3f, 0.6f, 0.1f)) > 0.5f ? color * 0.25f : glm::mix(color, glm::vec3(1), 0.8f);
            if (c.w <= 0 || l < 1e-3f) continue;
            // Seen from the front it is shorter
            const float seen = std::min(l / (glm::length(half) * 0.02f / c.w), 1.0f);
            const glm::vec2 t = u / l * std::max(seen, 0.35f), n(-u.y / l, u.x / l);
            const auto put = [&](glm::vec2 pixels) { vertices.push_back({glm::vec4(glm::vec2(c) + pixels / half * c.w, c.z - 0.004f * c.w, c.w), ink, {0, 0, -1}}); };
            put(t * size * 1.1f); put(-t * size * 0.9f + n * size); put(-t * size * 0.9f - n * size);
        }
        travelled += length;
    }
    drawColored(colored_, pathVao_, pathVbo_, vertices, e.opacity);
}

// Lines and arrows, and then the plane with the strength
void Renderer::drawField(const View3D& view, const glm::mat4& mvp, const Viewport& v, float scale, const Settings& settings, bool plane) {
    const FieldPicture& f = *field;
    const Theme t = currentTheme(settings);
    if (fieldScale.high <= 0 || (f.range != view.range && !f.linear)) return;
    const float range = (float)view.range;
    if (plane) {
        if (!f.options.slice || !f.slice || std::fabs(f.options.offset) > view.range) return;
        glBindTexture(GL_TEXTURE_2D, sliceTexture_);
        if (sliceShown_ != f.slice) {
            for (const unsigned int side : {GL_TEXTURE_WRAP_S, GL_TEXTURE_WRAP_T}) glTexParameteri(GL_TEXTURE_2D, side, GL_CLAMP_TO_EDGE);
            for (const unsigned int filter : {GL_TEXTURE_MIN_FILTER, GL_TEXTURE_MAG_FILTER}) glTexParameteri(GL_TEXTURE_2D, filter, GL_LINEAR);
            GLCall(glTexImage2D(GL_TEXTURE_2D, 0, GL_R32F, f.size, f.size, 0, GL_RED, GL_FLOAT, f.slice->data()));
            sliceShown_ = f.slice;
        }
        glUseProgram(slice_);
        set(slice_, "u_MVP", mvp);
        const glm::dvec3 o = f.options.place(0, 0), a = (f.options.place(1, 0) - o) * (f.range / view.range), b = (f.options.place(0, 1) - o) * (f.range / view.range);
        set(slice_, "u_center", glm::vec3(o / view.range));
        set(slice_, "u_right", glm::vec3(a));
        set(slice_, "u_up", glm::vec3(b));
        set(slice_, "u_values", 0);
        set(slice_, "u_size", (float)f.size);
        set(slice_, "u_limits", f.linear ? glm::vec2(fieldScale.low, fieldScale.high) : glm::vec2(std::log10(fieldScale.low), std::log10(fieldScale.high)));
        const bool film = fieldScale.colors >= 0;            // black is a color of them, so nothing is seen through it
        set(slice_, "u_opacity", film ? 0.98f : f.linear ? 0.94f : 0.8f);
        set(slice_, "u_weak", film ? 0.98f : f.linear ? 0.22f : 0.8f);
        glm::vec3 colors[9];
        for (int i = 0; i < 9; i++) colors[i] = scaleColor(fieldScale, i / 8.0);
        glUniform3fv(glGetUniformLocation(slice_, "u_colors"), 9, &colors[0].x);
        glBindVertexArray(quadVao_);
        GLCall(glDrawArrays(GL_TRIANGLE_STRIP, 0, 4));
        return;
    }
    const glm::vec2 half = glm::vec2(v.width, v.height) * 0.5f;
    const auto place = [&](const glm::dvec3& p) { glm::vec4 c = mvp * glm::vec4(glm::vec3(p / (double)range), 1); c.z -= 0.0015f * c.w; return c; };
    std::vector<PathVertex> vertices;
    const auto colorAt = [&](double strength) { return !f.options.slice ? scaleColor(fieldScale, fieldScale.part(strength)) : fieldScale.colors >= 0 ? glm::vec3(t.dark ? 0.9f : 0.55f) : glm::mix(t.text, t.background(), 0.1f); };
    const auto triangle = [&](const glm::vec4& c, glm::vec2 u, float size, glm::vec3 color, float alpha) {
        const glm::vec2 n(-u.y, u.x);
        for (const glm::vec2 q : {u * size * 1.2f, -u * size * 0.8f + n * size * 0.75f, -u * size * 0.8f - n * size * 0.75f})
            vertices.push_back({glm::vec4(glm::vec2(c) + q / half * c.w, c.z, c.w), color, {0, 0, -alpha}});
    };
    const float width = 1.5f * scale;
    if (f.options.lines && f.lines) for (const FieldLine& line : *f.lines) {
        std::vector<glm::vec4> c;
        for (const glm::dvec3& p : line.points) c.push_back(place(p));
        double length = 0;
        for (size_t i = 1; i < c.size(); i++) length += glm::length(line.points[i] - line.points[i - 1]);
        const double apart = length / std::max(1.0, std::round(length / (2.2 * range)));
        double next = apart / 2, travelled = 0;
        PathVertex last[2];
        glm::vec2 before(0);
        for (size_t i = 0; i < c.size(); i++) {
            const glm::vec2 s = glm::vec2(c[i]) / c[i].w * half;
            const auto to = [&](size_t k) { return glm::vec2(c[k]) / c[k].w * half; };
            glm::vec2 u = to(std::min(i + 1, c.size() - 1)) - to(i ? i - 1 : 0);
            const float l = glm::length(u);
            u = l > 1e-4f ? u / l : before;
            before = u;
            const glm::vec2 n(-u.y, u.x);
            const glm::vec3 color = colorAt(line.strength[i]);
            const auto at = [&](float side) { return PathVertex{glm::vec4(glm::vec2(c[i]) + n * (side * width * 0.5f) / half * c[i].w, c[i].z, c[i].w), color, {side, 0, 0}}; };
            const PathVertex now[] = {at(1), at(-1)};
            if (i) for (const PathVertex& q : {last[0], last[1], now[0], last[1], now[1], now[0]}) vertices.push_back(q);
            last[0] = now[0]; last[1] = now[1];
            if (!i) continue;
            const double step = glm::length(line.points[i] - line.points[i - 1]);
            for (; step > 0 && next <= travelled + step && next < length; next += apart) {
                const glm::vec4 m = place(line.points[i - 1] + (line.points[i] - line.points[i - 1]) * ((next - travelled) / step));
                const glm::vec2 w = s - glm::vec2(c[i - 1]) / c[i - 1].w * half;
                if (glm::length(w) > 1e-3f) triangle(m, glm::normalize(w), 4.2f * scale, color, 1);
            }
            travelled += step;
        }
    }
    if (f.options.arrows) for (const auto& arrow : f.arrows) {
        const glm::vec4 a = place(arrow.from), b = place(arrow.to);
        const glm::vec2 p = glm::vec2(a) / a.w * half, q = glm::vec2(b) / b.w * half;
        const float length = glm::length(q - p);
        if (length < 1) continue;
        const glm::vec2 u = (q - p) / length, n(-u.y, u.x);
        const glm::vec3 color = colorAt(arrow.strength);
        // On the plane they have only one color, so the weak ones are more transparent
        const float alpha = f.options.slice ? 0.35f + 0.65f * (float)fieldScale.part(arrow.strength) : 1, head = std::min(4.6f * scale, 0.4f * length), wide = 0.5f * std::min(1.6f * scale, head);
        const glm::vec4 neck = a + (b - a) * (1 - 1.6f * head / length);
        const auto put = [&](const glm::vec4& c, glm::vec2 s) { vertices.push_back({glm::vec4(glm::vec2(c) + s / half * c.w, c.z, c.w), color, {0, 0, -alpha}}); };
        put(a, n * wide); put(a, -n * wide); put(neck, n * wide); put(a, -n * wide); put(neck, -n * wide); put(neck, n * wide);
        put(neck, n * head * 0.75f); put(neck, -n * head * 0.75f); put(b, {0, 0});
    }
    drawColored(colored_, pathVao_, pathVbo_, vertices, 1);
}

void Renderer::draw3D(const Graph& graph, const View3D& view, const Viewport& v, float scale, const Settings& settings) {
    const Theme t = currentTheme(settings);
    begin(v, t.background());
    glEnable(GL_DEPTH_TEST);
    glEnable(GL_BLEND);
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    createMesh(settings.meshSize);
    const glm::mat4 mvp = view.matrix(v, settings.fieldOfView);
    const float range = (float)view.range;
    const float step = (float)niceStep(view.range / 5);
    if (gas && gas->c[2] > 1) darkBox(view, mvp);

    const auto drawMesh = [&](const Traced& mesh, const Expression& item, glm::vec3 color) {
        const unsigned int painter = painted(patch_, SHADER_Patch, item);
        glUseProgram(painter);
        set(painter, "u_MVP", mvp);
        set(painter, "u_range", range);
        set(painter, "u_step", step);
        set(painter, "u_color", color);
        set(painter, "u_opacity", item.opacity);
        if (!item.paint.empty()) setValues(painter, graph, item);
        set(painter, "u_eye", view.eye());
        set(painter, "u_lines", settings.surfaceLines && item.style.lines && item.kind == Kind::Patch ? 1.0f : 0.0f);
        glBindVertexArray(mesh.vao);
        GLCall(glDrawElements(GL_TRIANGLES, mesh.indices, GL_UNSIGNED_INT, nullptr));
    };
    drawCrossings(graph, mvp, view.range, v, scale, settings, true);
    // The transparent ones at the end, to see the others behind them
    for (const bool transparent : {false, true}) for (const Expression& item : graph.expressions) {
        const Expression* ready = last(item);
        // Of a transparent surface only the nearest layer is drawn, so its color does not depend on the order of the triangles
        const auto layers = [&](const auto& draw) {
            if (!transparent) { draw(); return; }
            glColorMask(GL_FALSE, GL_FALSE, GL_FALSE, GL_FALSE);
            draw();
            glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE);
            glDepthFunc(GL_LEQUAL);
            draw();
            glDepthFunc(GL_LESS);
        };
        if (ready && ready->kind == Kind::Field) {
            const float width = (item.lineWidth < 0 ? settings.lineWidth : item.lineWidth) * scale;
            if (!item.visible || item.opacity <= 0 || width <= 0 || !transparent || (ready->shape && ready->shape->flat())) continue;
            shown_[item.id] = *ready;
            const glm::mat4 matrix = glm::scale(mvp, glm::vec3(1 / range));
            if (!ready->shape) { drawArrows(graph, item, {{ready->arrows[0].first, ready->arrows[0].second, 1}}, matrix, v, width, colorOf(item, t)); continue; }
            const glm::dvec3 spacing(view.range / 3);
            const Traced* found = traceArrows(*ready, {glm::dvec3(-view.range), glm::dvec3(view.range), glm::dvec3(1), view.range}, spacing);
            if (found) drawArrows(graph, item, found->now->arrows, matrix, v, width * 0.6f, colorOf(item, t));
            continue;
        }
        if (ready && (ready->kind == Kind::Extremes || ready->kind == Kind::Answers)) {
            const float width = (item.lineWidth < 0 ? settings.lineWidth : item.lineWidth) * scale;
            if (!item.visible || item.opacity <= 0 || width <= 0 || (item.opacity < 1) != transparent) continue;
            shown_[item.id] = *ready;
            Expression point = item;
            point.kind = Kind::Point;
            std::vector<glm::dvec3> places = ready->places;
            for (const Expression::Found& x : ready->extremes) places.push_back(x.place);
            std::vector<Path> near;
            for (const glm::dvec3& p : places) {
                const glm::dvec3 far = glm::abs(p);
                if (std::max(far.x, std::max(far.y, far.z)) <= view.range) near.push_back({p});
            }
            if (!near.empty()) layers([&] { drawPaths3D(graph, point, near, mvp, range, v, width, colorOf(item, t)); });
            continue;
        }
        if (ready && ready->kind == Kind::Stem) {
            const float width = (item.lineWidth < 0 ? settings.lineWidth : item.lineWidth) * scale;
            if (!item.visible || item.opacity <= 0 || width <= 0 || (item.opacity < 1) != transparent) continue;
            shown_[item.id] = *ready;
            Expression point = item;
            point.kind = Kind::Point;
            std::vector<Path> sticks, tips;
            const glm::dvec3 box(view.range);
            for (const auto& [from, to] : ready->stems) {
                if (!std::isfinite(to.x + to.y + to.z)) continue;
                if (glm::all(glm::lessThanEqual(glm::abs(to), box))) tips.push_back({to});
                if (item.style.lines) sticks.push_back({from, to});
            }
            sticks = clipPaths(sticks, -box, box);
            layers([&] {
                if (!sticks.empty()) drawPaths3D(graph, item, sticks, mvp, range, v, 0.8f * width, colorOf(item, t));
                if (!tips.empty()) drawPaths3D(graph, point, tips, mvp, range, v, 0.9f * width, colorOf(item, t));
            });
            continue;
        }
        if (ready && ready->kind != Kind::Error && ready->shape && !ready->shape->flat() && item.visible && item.opacity > 0 && (item.opacity < 1) == transparent) {
            shown_[item.id] = *ready;
            const Sight sight = {glm::dvec3(-view.range), glm::dvec3(view.range), glm::dvec3(view.range / 400), view.range * (ready->kind == Kind::Curve ? 1 : std::sqrt(2.0))};
            const float width = (item.lineWidth < 0 ? settings.lineWidth : item.lineWidth) * scale;
            const glm::vec3 color = colorOf(item, t);
            if (ready->kind == Kind::Point) {
                const glm::dvec3 far = glm::abs(ready->place);
                if (width > 0 && std::max(far.x, std::max(far.y, far.z)) <= view.range) layers([&] { drawPaths3D(graph, item, {{ready->place}}, mvp, range, v, width, color); });
                continue;
            }
            if (ready->kind == Kind::Curve) {
                if (!item.style.lines || width <= 0) continue;
                const Traced* found = tracePaths(*ready, sight);
                if (!found) continue;
                const std::vector<Path> paths = clipPaths(found->now->paths, sight.low, sight.high);
                const bool wire = graph.antenna || (graph.magnetic && !item.probe);
                if (!wire) { layers([&] { drawPaths3D(graph, item, paths, mvp, range, v, width, color); }); continue; }
                // A tube with the radius that the field uses. The line is only seen when the tube is thinner than it
                const double radius = graph.antenna ? graph.ant.thickness : graph.field.thickness;
                Traced& tube = traced_[item.id];
                if (!tube.copied || tube.radius != radius) {
                    // A little more than the box, whose border the shader cuts
                    copyMesh(tube, tubeOf(clipPaths(tube.now->paths, sight.low * 1.001 - radius, sight.high * 1.001 + radius), radius));
                    tube.radius = radius;
                }
                layers([&] {
                    drawPaths3D(graph, item, paths, mvp, range, v, graph.antenna ? width : 1.5f * scale, color);
                    if (tube.indices) drawMesh(tube, item, color);
                });
                if (graph.magnetic && std::isfinite(item.amperes) && item.amperes != 0) drawCurrent(item, paths, mvp, range, v, std::min(width, 2.6f * scale), color, view, radius);
                continue;
            }
            Traced* found = trace(*ready, ready->shape->content + placeText({view.range}), [shape = ready->shape, sight](const std::function<void(Drawing)>& send) {
                double from = 0;
                for (const int size : {33, 97, 257}) {
                    const double part = size == 257 ? 1 - from : 0.9 * size * size / (257.0 * 257.0);
                    Drawing d;
                    d.mesh = meshOf(*shape, sight, size, from, part);
                    from += part;
                    send(std::move(d));
                }
            });
            if (!found) continue;
            if (!found->vao || !found->copied) copyMesh(*found, found->now->mesh);
            if (!found->indices) continue;
            layers([&] { drawMesh(*found, item, color); });
            continue;
        }
        if (!ready || (ready->kind != Kind::Surface && ready->kind != Kind::Implicit3D) || !item.visible || smokes(graph, item) || (item.piece && brickWalls()) || item.opacity <= 0 || (item.opacity < 1) != transparent) continue;
        const Slow* slow = nullptr;
        Program none;
        const Program* found = &none;
        if (ready->slow) {
            slow = slowSurface(*ready, view.range);
            shown_[item.id] = *ready;
            // With another zoom the old heights do not have the same place
            if (!slow || slow->shown.step.x != view.range) continue;
        } else found = program(ready, error_);
        if (!found) continue;
        const Program& p = *found;
        const Expression& e = *ready;
        const bool surface = e.kind == Kind::Surface, direct = surface && !slow && !storedHeights(e);
        const Stored* stored = direct || slow ? nullptr : surface ? &heights(p, graph, e, view.range) : &cells(graph, e, view.range);
        const unsigned int painter = surface && !direct ? painted(surface_, SHADER_Surface, item) : p.id;
        glUseProgram(painter);
        set(painter, "u_MVP", mvp);
        set(painter, "u_range", range);
        set(painter, "u_step", step);
        set(painter, "u_color", colorOf(item, t));
        set(painter, "u_opacity", item.opacity);
        if (!item.paint.empty()) setValues(painter, graph, item);
        set(painter, "u_eye", view.eye());
        set(painter, "u_lines", settings.surfaceLines && item.style.lines ? 1.0f : 0.0f);
        if (surface) {
            if (direct) setValues(painter, graph, e);
            else {
                glBindTexture(GL_TEXTURE_2D, slow ? slow->texture : stored->texture);
                set(painter, "u_heights", 0);
                set(painter, "u_size", (float)(slow ? slow->shown.width : stored->size));
            }
            glBindVertexArray(meshVao_);
            layers([&] { GLCall(glDrawElements(GL_TRIANGLES, meshIndices_, GL_UNSIGNED_INT, nullptr)); });
        } else {
            setValues(painter, graph, e);
            glBindTexture(GL_TEXTURE_3D, stored->texture);
            set(painter, "u_cells", 0);
            set(painter, "u_solid", e.solid ? 1.0f : 0.0f);
            glm::vec4 open(0);
            if (item.openAxis >= 0 && std::isfinite(item.openAt)) {      // the half that is nearer to the eye goes away
                const float place = (float)(item.openAt / view.range), side = view.eye()[item.openAxis] > place ? 1.0f : -1.0f;
                open[item.openAxis] = side;
                open.w = side * place;
            }
            glUniform4f(at(painter, "u_cut"), open.x, open.y, open.z, open.w);
            set(painter, "u_inverse", glm::inverse(mvp));
            set(painter, "u_pixelAngle", 2.0f * std::tan(glm::radians(settings.fieldOfView * 0.5f)) / (float)std::max(std::min(v.width, v.height), 1));
            glBindVertexArray(quadVao_);
            layers([&] { GLCall(glDrawArrays(GL_TRIANGLE_STRIP, 0, 4)); });
        }
    }

    drawCrossings(graph, mvp, view.range, v, scale, settings, false);
    if (model) drawModel(view, mvp, t);
    if (field) for (const bool plane : {false, true}) drawField(view, mvp, v, scale, settings, plane);

    for (const Sheet* part = sheet.get(); part; part = part->next.get()) {
        const int n = part->size, rows = part->rows ? part->rows : n;
        std::vector<glm::vec4> places(part->points.size());
        std::vector<glm::vec3> colors(part->colors);
        for (size_t i = 0; i < places.size(); i++) places[i] = mvp * glm::vec4(part->points[i], 1);
        if (part->light) for (int j = 0; j < rows; j++) for (int i = 0; i < n; i++) {
            const auto at = [&](int x, int y) { return part->points[(size_t)std::clamp(y, 0, rows - 1) * n + std::clamp(x, 0, n - 1)]; };
            const glm::vec3 up = glm::cross(at(i + 1, j) - at(i - 1, j), at(i, j + 1) - at(i, j - 1));
            const float size = glm::length(up);
            if (size > 0) colors[(size_t)j * n + i] *= 0.62f + 0.4f * std::fabs(glm::dot(up / size, glm::normalize(glm::vec3(0.35f, -0.45f, 0.82f))));
        }
        std::vector<PathVertex> vertices;
        vertices.reserve((size_t)n * rows * 6);
        for (int j = 0; j + 1 < rows; j++) for (int i = 0; i + 1 < n; i++) {
            const size_t a = (size_t)j * n + i;
            const size_t corners[] = {a, a + 1, a + n, a + 1, a + n + 1, a + n};
            bool finite = true;
            for (const size_t k : corners) finite = finite && std::isfinite(places[k].x + places[k].y + places[k].z);
            if (finite) for (const size_t k : corners) vertices.push_back({places[k], colors[k], {0, 0, -part->opacity}});
        }
        if (part->opacity < 1) {
            // Only its nearest side is seen, whatever the order of the triangles is
            glColorMask(GL_FALSE, GL_FALSE, GL_FALSE, GL_FALSE);
            drawColored(colored_, pathVao_, pathVbo_, vertices, 1);
            glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE);
            glDepthFunc(GL_LEQUAL);
            drawColored(colored_, pathVao_, pathVbo_, vertices, 1);
            glDepthFunc(GL_LESS);
        } else drawColored(colored_, pathVao_, pathVbo_, vertices, 1);
        if (part->mesh) drawSheetMesh(*part, mvp, t);
    }

    // Grid on the plane z = 0, box and axes, after the surfaces because they are transparent
    std::vector<float> lines;
    auto line = [&](glm::vec3 a, glm::vec3 b, glm::vec3 color, float alpha) {
        for (const glm::vec3& p : {a, b})
            lines.insert(lines.end(), {p.x, p.y, p.z, color.r, color.g, color.b, alpha});
    };
    // They would go through the colors
    const bool smoke = gas && gas->c[2] > 1;               // it has its own box
    if (settings.floorGrid && !block && !model && !smoke && (!sheet || sheet->floor)) for (int i = -(int)(range / step * 1.0001f); i * step <= range * 1.0001f; i++) {
        const float c = i * step / range;
        if (i == 0) continue;
        line({c, -1, 0}, {c, 1, 0}, t.majorGrid(), 0.8f);
        line({-1, c, 0}, {1, c, 0}, t.majorGrid(), 0.8f);
    }
    if (settings.box && !smoke) for (int a = -1; a <= 1; a += 2)
        for (int b = -1; b <= 1; b += 2) {
            line({-1, a, b}, {1, a, b}, t.majorGrid(), 0.6f);
            line({a, -1, b}, {a, 1, b}, t.majorGrid(), 0.6f);
            line({a, b, -1}, {a, b, 1}, t.majorGrid(), 0.6f);
        }
    const size_t thin = lines.size() / 7;
    if (settings.axes3D && !smoke) {
        if (!block && (!sheet || sheet->floor)) { line({-1, 0, 0}, {1, 0, 0}, t.axis(), 1); line({0, -1, 0}, {0, 1, 0}, t.axis(), 1); }
        if (!block) line({0, 0, -1}, {0, 0, 1}, t.axis(), 1);
    }

    glUseProgram(basic_);
    set(basic_, "u_MVP", mvp);
    glBindVertexArray(lineVao_);
    glBindBuffer(GL_ARRAY_BUFFER, lineVbo_);
    glBufferData(GL_ARRAY_BUFFER, lines.size() * sizeof(float), lines.data(), GL_STREAM_DRAW);
    GLCall(glDrawArrays(GL_LINES, 0, (int)thin));
    GLCall(glDrawArrays(GL_LINES, (int)thin, (int)(lines.size() / 7 - thin)));
    if (block) drawBlock(view, mvp, settings, t);
    if (gas && gas->c[2] > 1) drawCloud(view, mvp);
    glDisable(GL_DEPTH_TEST);
}

// The parts, without the side of the plane that is nearer to the eye when they are cut
void Renderer::drawModel(const View3D& view, const glm::mat4& mvp, const Theme& t) {
    const Model& m = *model;
    glBindVertexArray(modelVao_);
    if (modelShown_ != model) {
        std::vector<Model::Vertex> all = m.vertices;
        for (const glm::vec3& p : m.edges) all.push_back({p, glm::vec3(0), t.dark ? glm::vec3(0.06f) : glm::vec3(0.12f)});
        glBindBuffer(GL_ARRAY_BUFFER, modelVbo_);
        glBufferData(GL_ARRAY_BUFFER, all.size() * sizeof(Model::Vertex), all.data(), GL_DYNAMIC_DRAW);
        glBufferData(GL_ELEMENT_ARRAY_BUFFER, m.indices.size() * sizeof(unsigned int), m.indices.data(), GL_DYNAMIC_DRAW);
        modelShown_ = model;
    }
    glUseProgram(model_);
    set(model_, "u_MVP", mvp);
    set(model_, "u_scale", (float)(1 / view.range));
    set(model_, "u_eye", view.eye());
    glm::vec4 clip = m.clip;
    clip.w /= (float)view.range;
    if (glm::dot(glm::vec3(clip), view.eye()) < clip.w) clip = -clip;
    glUniform4fv(glGetUniformLocation(model_, "u_clip"), 1, &clip.x);
    const auto faces = [&] { GLCall(glDrawElements(GL_TRIANGLES, (int)m.indices.size(), GL_UNSIGNED_INT, nullptr)); };
    set(model_, "u_nearer", 0.0f);
    set(model_, "u_opacity", m.opacity);
    if (m.opacity < 1) {
        glColorMask(GL_FALSE, GL_FALSE, GL_FALSE, GL_FALSE);
        faces();
        glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE);
        glDepthFunc(GL_LEQUAL);
        faces();
        glDepthFunc(GL_LESS);
    } else faces();
    set(model_, "u_nearer", 0.0008f);
    set(model_, "u_opacity", 0.75f);
    GLCall(glDrawArrays(GL_LINES, (int)m.vertices.size(), (int)m.edges.size()));
}

// The lines between the points of a sheet, a little nearer than it
void Renderer::drawSheetMesh(const Sheet& sheet, const glm::mat4& mvp, const Theme& t) {
    const int n = sheet.size, rows = sheet.rows ? sheet.rows : n;
    glm::mat4 nearer = mvp;
    for (int i = 0; i < 4; i++) nearer[i][2] -= 0.0012f * nearer[i][3];
    glUseProgram(basic_);
    set(basic_, "u_MVP", nearer);
    glBindVertexArray(meshLinesVao_);
    glBindBuffer(GL_ARRAY_BUFFER, meshLinesVbo_);
    glBufferData(GL_ARRAY_BUFFER, sheet.points.size() * sizeof(glm::vec3), sheet.points.data(), GL_STREAM_DRAW);
    if (meshColumns_ != n || meshRows_ != rows) {
        std::vector<unsigned int> ends;
        for (int j = 0; j < rows; j++) for (int i = 0; i < n; i++) {
            const unsigned int a = (unsigned int)(j * n + i);
            if (i + 1 < n) { ends.push_back(a); ends.push_back(a + 1); }
            if (j + 1 < rows) { ends.push_back(a); ends.push_back(a + n); }
        }
        glBufferData(GL_ELEMENT_ARRAY_BUFFER, ends.size() * sizeof(unsigned int), ends.data(), GL_STATIC_DRAW);
        meshColumns_ = n; meshRows_ = rows;
    }
    const glm::vec3 c = t.dark ? glm::vec3(1) : glm::vec3(0);
    glVertexAttrib4f(1, c.r, c.g, c.b, 0.28f);
    GLCall(glDrawElements(GL_LINES, 2 * (rows * (n - 1) + n * (rows - 1)), GL_UNSIGNED_INT, nullptr));
}

// Its back edges, the colors and its front edges. With the mesh, also the lines of its points on the faces
void Renderer::drawBlock(const View3D& view, const glm::mat4& mvp, const Settings& settings, const Theme& t) {
    const Block& b = *block;
    const glm::vec3 eye = view.eye();
    const auto edges = [&](bool front) {
        std::vector<float> lines;
        const auto line = [&](glm::vec3 from, glm::vec3 to, float alpha) {
            for (const glm::vec3& p : {from, to}) lines.insert(lines.end(), {p.x, p.y, p.z, t.text.r, t.text.g, t.text.b, alpha});
        };
        for (int k = 0; k < 3; k++) for (const float side : {b.low, b.high}) {
            if ((side == b.high ? eye[k] > side : eye[k] < side) != front) continue;
            const int u = (k + 1) % 3, v = (k + 2) % 3;
            for (int i = 0; i < b.size; i += settings.mesh && b.grid ? 1 : b.size - 1) for (const auto& [x, y] : {std::pair<int, int>{u, v}, {v, u}}) {
                glm::vec3 from(side), to(side);
                from[x] = to[x] = b.low + (b.high - b.low) * i / (b.size - 1);
                from[y] = b.low; to[y] = b.high;
                line(from, to, i == 0 || i == b.size - 1 ? 0.55f : front ? 0.16f : 0.09f);
            }
        }
        glUseProgram(basic_);
        set(basic_, "u_MVP", mvp);
        glBindVertexArray(lineVao_);
        glBindBuffer(GL_ARRAY_BUFFER, lineVbo_);
        glBufferData(GL_ARRAY_BUFFER, lines.size() * sizeof(float), lines.data(), GL_STREAM_DRAW);
        GLCall(glDrawArrays(GL_LINES, 0, (int)(lines.size() / 7)));
    };
    edges(false);

    glBindTexture(GL_TEXTURE_3D, blockTexture_);
    if (blockShown_ != block) {
        glPixelStorei(GL_UNPACK_ALIGNMENT, 4);
        if (blockShown_ && blockShown_->size == b.size) { GLCall(glTexSubImage3D(GL_TEXTURE_3D, 0, 0, 0, 0, b.size, b.size, b.size, GL_RED, GL_FLOAT, b.values.data())); }
        else { GLCall(glTexImage3D(GL_TEXTURE_3D, 0, GL_R32F, b.size, b.size, b.size, 0, GL_RED, GL_FLOAT, b.values.data())); }
        blockShown_ = block;
    }
    glUseProgram(volume_);
    set(volume_, "u_inverse", glm::inverse(mvp));
    set(volume_, "u_eye", eye);
    set(volume_, "u_low", glm::vec3(b.low));
    set(volume_, "u_high", glm::vec3(b.high));
    set(volume_, "u_values", 0);
    set(volume_, "u_size", (float)b.size);
    set(volume_, "u_signed", b.both ? 1.0f : 0.0f);
    set(volume_, "u_density", b.density);
    set(volume_, "u_haze", b.haze);
    glUniform3fv(glGetUniformLocation(volume_, "u_colors"), 9, &b.colors[0].x);
    glm::vec4 plane(0);
    if (b.normal >= 0) { plane[b.normal] = 1; plane.w = b.at; }
    glUniform4fv(glGetUniformLocation(volume_, "u_plane"), 1, &plane.x);
    glDisable(GL_DEPTH_TEST);
    glBlendFuncSeparate(GL_ONE, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE_MINUS_SRC_ALPHA);
    glBindVertexArray(quadVao_);
    GLCall(glDrawArrays(GL_TRIANGLE_STRIP, 0, 4));
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    edges(true);
    glEnable(GL_DEPTH_TEST);
}
