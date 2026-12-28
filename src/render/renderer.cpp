// The programs of the graphics card, what the processor calculates for them, and the image that is kept while nothing changes
#include "render/renderer_parts.h"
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

using namespace painting;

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

void set(unsigned int p, const char* name, float v) { glUniform1f(at(p, name), v); }
void set(unsigned int p, const char* name, int v) { glUniform1i(at(p, name), v); }
void set(unsigned int p, const char* name, glm::vec2 v) { glUniform2f(at(p, name), v.x, v.y); }
void set(unsigned int p, const char* name, glm::vec3 v) { glUniform3f(at(p, name), v.x, v.y, v.z); }
void set(unsigned int p, const char* name, const glm::mat4& v) { glUniformMatrix4fv(at(p, name), 1, GL_FALSE, glm::value_ptr(v)); }

// The regions of air where the smoke comes from would hide it
bool painting::smokes(const Graph& graph, const Expression& e) { return graph.materials && graph.mat.study == FemProblem::Gas && graph.mat.stage != MaterialOptions::Build && e.piece && e.piece->material == "air"; }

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
bool painting::manyTerms(const Expression& e) { return e.kind == Kind::Implicit && e.terms > 15; }
// Surfaces that are worth a texture with the heights
bool painting::storedHeights(const Expression& e) {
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

std::string painting::placeText(std::initializer_list<double> numbers) {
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

void painting::begin(const Viewport& v, glm::vec3 background) {
    glViewport(0, 0, v.width, v.height);
    glClearColor(background.r, background.g, background.b, 1);
    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
}

// Number that changes with everything that the function of an expression depends on
unsigned long long painting::contentKey(const Graph& graph, const Expression& e, double range) {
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

// Over white and over black: the difference between both says how transparent each point is
std::shared_ptr<const figure::Image> Renderer::twice(int width, int height, const std::function<unsigned int()>& draw) {
    static const glm::vec3 colors[2] = {glm::vec3(1), glm::vec3(0)};
    std::vector<unsigned char> seen[2];
    receive();
    for (int k = 0; k < 2; k++) {
        paper_ = &colors[k];
        pending_ = compiled_ = false;
        error_.clear();
        const unsigned int target = draw();
        paper_ = nullptr;
        ready_ = false;
        if (pending_ || !jobs().empty()) { glBindFramebuffer(GL_FRAMEBUFFER, 0); return nullptr; }
        seen[k].resize((size_t)width * height * 4);
        glBindFramebuffer(GL_READ_FRAMEBUFFER, target);
        glPixelStorei(GL_PACK_ALIGNMENT, 1);
        GLCall(glReadPixels(0, 0, width, height, GL_RGBA, GL_UNSIGNED_BYTE, seen[k].data()));
    }
    glBindFramebuffer(GL_FRAMEBUFFER, 0);
    auto image = std::make_shared<figure::Image>();
    image->width = width; image->height = height;
    image->pixels.resize(seen[0].size());
    for (int y = 0; y < height; y++) for (int x = 0; x < width; x++) {
        const unsigned char *white = &seen[0][((size_t)(height - 1 - y) * width + x) * 4], *black = &seen[1][((size_t)(height - 1 - y) * width + x) * 4];
        unsigned char* out = &image->pixels[((size_t)y * width + x) * 4];
        int least = 255;
        for (int c = 0; c < 3; c++) least = std::min(least, white[c] - black[c]);
        const int opacity = std::clamp(255 - least, 0, 255);
        for (int c = 0; c < 3; c++) out[c] = opacity ? (unsigned char)std::min(255, (black[c] * 255 + opacity / 2) / opacity) : 0;
        out[3] = (unsigned char)opacity;
    }
    return image;
}

std::shared_ptr<const figure::Image> Renderer::picture(const Graph& graph, const View2D& view, int width, int height, float scale, const Settings& settings) {
    return twice(width, height, [&] { prepare(image_, width, height, 0); draw2D(graph, view, {0, 0, width, height}, scale, settings); removeUnused(); return image_.target; });
}

std::shared_ptr<const figure::Image> Renderer::picture(const Graph& graph, const View3D& view, int width, int height, float scale, const Settings& settings) {
    return twice(width, height, [&] {
        prepare(smooth_, width, height, 4);
        draw3D(graph, view, {0, 0, width, height}, scale, settings);
        removeUnused();
        prepare(image_, width, height, 0);
        glBindFramebuffer(GL_READ_FRAMEBUFFER, smooth_.target);
        GLCall(glBlitFramebuffer(0, 0, width, height, 0, 0, width, height, GL_COLOR_BUFFER_BIT, GL_NEAREST));
        return image_.target;
    });
}
