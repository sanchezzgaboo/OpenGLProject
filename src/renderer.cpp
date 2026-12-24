#include "renderer.h"
#include "gl_debug.h"
#include "regions.h"
#include "shader.h"
#include "shaders_embedded.h"

#include <algorithm>
#include <cmath>
#include <cstring>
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
    surface_ = CreateShader(ParseShader(InsertCode(SHADER_Surface, "//LIGHTING", SHADER_Lighting)), error);
    if (!surface_) return false;
    contour_ = CreateShader(ParseShader(InsertCode(SHADER_Contour, "//FUNCTIONS",
                            glslLibrary("") + "float F(float x, float y, float z) { return 0.0; }")), error);
    if (!contour_) return false;
    // With this extension the driver compiles in other threads, and the program can ask if it finished
    int extensions = 0;
    glGetIntegerv(GL_NUM_EXTENSIONS, &extensions);
    for (int i = 0; i < extensions; i++) {
        const char* name = (const char*)glGetStringi(GL_EXTENSIONS, i);
        if (!std::strcmp(name, "GL_KHR_parallel_shader_compile") || !std::strcmp(name, "GL_ARB_parallel_shader_compile")) parallel_ = true;
    }
    for (unsigned int* t : {&samples_, &tables_}) {
        glGenTextures(1, t);
        glBindTexture(GL_TEXTURE_2D, *t);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    }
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
    for (auto& [id, s] : slow_) { if (s.job) s.job->cancel(); glDeleteTextures(1, &s.texture); }
    slow_.clear();
    glDeleteProgram(grid_); glDeleteProgram(basic_); glDeleteProgram(curve_); glDeleteProgram(surface_); glDeleteProgram(contour_);
    glDeleteTextures(1, &samples_); glDeleteTextures(1, &values_); glDeleteTextures(1, &tables_); glDeleteFramebuffers(1, &samplesTarget_); glDeleteFramebuffers(1, &heightsTarget_);
    for (auto* stored : {&heights_, &cells_}) { for (auto& [id, x] : *stored) glDeleteTextures(1, &x.texture); stored->clear(); }
    for (Image* i : {&image_, &smooth_}) { glDeleteFramebuffers(1, &i->target); glDeleteRenderbuffers(1, &i->color); glDeleteRenderbuffers(1, &i->depth); }
    for (unsigned int* b : {&quadVbo_, &tilesVbo_, &meshVbo_, &meshEbo_, &lineVbo_}) glDeleteBuffers(1, b);
    for (unsigned int* a : {&quadVao_, &tilesVao_, &meshVao_, &lineVao_}) glDeleteVertexArrays(1, a);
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

const Renderer::Program* Renderer::program(const Expression*& e, std::string& error) {
    auto source = [](const Expression& x) {
        const char* base = x.kind == Kind::Surface ? (storedHeights(x) ? SHADER_Heights : SHADER_Direct) : x.kind == Kind::Implicit3D ? SHADER_Implicit
                         : x.kind == Kind::Implicit ? (manyTerms(x) ? SHADER_Values : SHADER_Contour) : SHADER_Samples;
        return base + ("//" + x.glsl);
    };
    const std::string key = source(*e);
    auto found = programs_.find(key);
    if (found == programs_.end() && !typing && (parallel_ || !compiled_)) {
        Program p;
        const std::string base = key.substr(0, key.size() - e->glsl.size() - 2);
        const std::string text = InsertCode(base, "//FUNCTIONS", glslLibrary(base + e->glsl) + e->glsl);
        p.id = StartShader(ParseShader(InsertCode(text, "//LIGHTING", SHADER_Lighting)));
        p.compiling = compiled_ = true;
        found = programs_.emplace(key, p).first;
    }
    if (found != programs_.end() && found->second.compiling) {
        Program& p = found->second;
        p.used = true;
        int finished = GL_TRUE;
        if (parallel_) glGetProgramiv(p.id, 0x91B1 /* GL_COMPLETION_STATUS_KHR */, &finished);
        if (finished) {
            p.compiling = false;
            if (!FinishShader(p.id, p.error)) std::cerr << e->text << ": " << p.error << std::endl;
        }
    }
    if (found == programs_.end() || found->second.compiling) {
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
    found->second.used = true;
    shown_[e->id] = *e;
    if (found->second.id) return &found->second;
    if (error.empty()) error = e->text + ": " + found->second.error;
    return nullptr;
}

std::map<int, JobPtr> Renderer::jobs() const {
    std::map<int, JobPtr> running;
    for (const auto& [id, s] : slow_) if (s.job && !s.job->done()) running[id] = s.job;
    return running;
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
        const bool curve = next->kind == Kind::CurveY || next->kind == Kind::CurveX;
        if (!s.texture) glGenTextures(1, &s.texture);
        glBindTexture(GL_TEXTURE_2D, s.texture);
        for (const unsigned int side : {GL_TEXTURE_WRAP_S, GL_TEXTURE_WRAP_T}) glTexParameteri(GL_TEXTURE_2D, side, GL_CLAMP_TO_EDGE);
        for (const unsigned int filter : {GL_TEXTURE_MIN_FILTER, GL_TEXTURE_MAG_FILTER}) glTexParameteri(GL_TEXTURE_2D, filter, curve ? GL_NEAREST : GL_LINEAR);
        GLCall(glTexImage2D(GL_TEXTURE_2D, 0, curve ? GL_RG32F : GL_R32F, next->width, next->height, 0, curve ? GL_RG : GL_RED, GL_FLOAT, next->data.data()));
        next->data.clear();
        s.shown = *next;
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

static std::string placeText(std::initializer_list<double> numbers) {
    std::string text;
    char n[40];
    for (const double x : numbers) { std::snprintf(n, sizeof n, " %.17g", x); text += n; }
    return text;
}

const Renderer::Slow* Renderer::slowCurve(const Expression& e, const View2D& view, const Viewport& v) {
    const int along = e.kind == Kind::CurveY ? 0 : 1, across = 1 - along, length = along ? v.height : v.width;
    const double pixel = view.unitsPerPixel[along], center = view.center[along], origin = view.center[across], tall = view.unitsPerPixel[across];
    return slow(e, e.content + placeText({center, pixel, origin, tall, (double)length}), [=, f = e.slow, kind = e.kind](const std::function<void(Values)>& send) {
        // First a sketch with one sample for every 8 pixels, and then two for each pixel
        const double perPixel = std::min(2.0, 16000.0 / (length + 32.0));
        const int counts[] = {length / 8 + 4, (int)((length + 32) * perPixel)};
        double from = 0;
        for (const int count : counts) {
            const bool last = count == counts[1];
            Values r;
            r.kind = kind; r.origin = origin; r.width = count; r.height = 1;
            r.center[along] = center;
            r.step[along] = last ? pixel / perPixel : 8 * pixel;
            const double part = last ? 1 - from : 0.06;
            r.data = sampleCurve(*f, center, r.step[along], count, origin, tall, from, part);
            from += part;
            send(std::move(r));
        }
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

int at(unsigned int program, const char* name) { return glGetUniformLocation(program, name); }
void set(unsigned int p, const char* name, float v) { glUniform1f(at(p, name), v); }
void set(unsigned int p, const char* name, int v) { glUniform1i(at(p, name), v); }
void set(unsigned int p, const char* name, glm::vec2 v) { glUniform2f(at(p, name), v.x, v.y); }
void set(unsigned int p, const char* name, glm::vec3 v) { glUniform3f(at(p, name), v.x, v.y, v.z); }
void set(unsigned int p, const char* name, const glm::mat4& v) { glUniformMatrix4fv(at(p, name), 1, GL_FALSE, glm::value_ptr(v)); }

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
                       now.scale == last_.scale && std::equal(now.view, now.view + 4, last_.view) && !std::memcmp(&now.settings, &last_.settings, sizeof(Settings));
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
    if (!same({graph.version(), false, {view.center.x, view.center.y, view.unitsPerPixel.x, view.unitsPerPixel.y}, v.width, v.height, scale, settings})) {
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
    if (!same({graph.version(), true, {view.yaw, view.pitch, view.range}, v.width, v.height, scale, settings})) {
        pending_ = compiled_ = false;
        error_.clear();
        prepare(smooth_, v.width, v.height, 4);
        draw3D(graph, view, v, settings);
        removeUnused();
        prepare(image_, v.width, v.height, 0);
        glBindFramebuffer(GL_READ_FRAMEBUFFER, smooth_.target);
        GLCall(glBlitFramebuffer(0, 0, v.width, v.height, 0, 0, v.width, v.height, GL_COLOR_BUFFER_BIT, GL_NEAREST));
        ready_ = !pending_;
    }
    show(v, windowHeight);
    return error_;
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
    set(grid_, "u_show", glm::vec3(settings.minorGrid, settings.majorGrid, settings.axes));
    set(grid_, "u_background", t.background());
    set(grid_, "u_minorColor", t.minorGrid());
    set(grid_, "u_majorColor", t.majorGrid());
    set(grid_, "u_axisColor", t.axis());
    GLCall(glDrawArrays(GL_TRIANGLE_STRIP, 0, 4));

    for (const Expression& item : graph.expressions) {
        const Expression* ready = last(item);
        const bool curve = ready && (ready->kind == Kind::CurveY || ready->kind == Kind::CurveX || ready->kind == Kind::Implicit);
        if (!curve || !item.visible) continue;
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
        double shift = 0;                              // already subtracted from the values of the curve
        glm::dvec2 center = view.center;
        if (slow && e.kind != Kind::Implicit) {
            const int along = e.kind == Kind::CurveY ? 0 : 1, across = 1 - along, length = along ? v.height : v.width;
            const Values& s = slow->shown;
            const double spacing = s.step[along] / view.unitsPerPixel[along];
            if (spacing < 1.0 / 16) continue;          // from another zoom, and there are too many in each pixel
            shift = s.origin;
            glBindTexture(GL_TEXTURE_2D, slow->texture);
            painter = curve_;
            instances = (length + 7) / 8;
            glUseProgram(painter);
            set(painter, "u_samples", 0);
            set(painter, "u_step", (float)s.step[along]);
            set(painter, "u_count", s.width);
            set(painter, "u_first", (float)std::clamp(0.5 * s.width + (view.center[along] - s.center[along]) / s.step[along], -1e6, 1e6));
            set(painter, "u_kind", along);
            center[across] = view.center[across] - s.origin;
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
            if (exact) {
                const std::vector<float> values = sampleCurve(*e.exact, middle, sampleStep, count, shift, view.unitsPerPixel[across]);
                GLCall(glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, count, 1, GL_RG, GL_FLOAT, values.data()));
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
            glEnable(GL_BLEND);
            glViewport(0, 0, v.width, v.height);
            }
            glBindFramebuffer(GL_FRAMEBUFFER, image_.target);
            instances = (length + 7) / 8;          // see Curve.shader

            painter = curve_;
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
                                          settings.lineWidth * scale * 0.5 + 2, e.inequality);
            else tiles.push_back({0, 0, side, 0});
            if (tiles.empty()) continue;
            instances = (int)tiles.size();
            const bool stored = slow || manyTerms(e);
            if (slow) {
                glBindTexture(GL_TEXTURE_2D, slow->texture);
                painter = contour_;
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
                painter = contour_;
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
        }
        set(painter, "u_halfSize", halfSize);
        if (shift != 0 && !slow) center = glm::dvec2(0);
        set(painter, "u_center", glm::vec2(center));
        set(painter, "u_pixel", pixel);
        set(painter, "u_width", settings.lineWidth * scale);
        set(painter, "u_opacity", settings.regionOpacity);
        set(painter, "u_color", t.palette[item.color]);
        set(painter, "u_inequality", e.inequality);
        GLCall(glDrawArraysInstanced(GL_TRIANGLE_STRIP, 0, 4, instances));
    }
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

void Renderer::draw3D(const Graph& graph, const View3D& view, const Viewport& v, const Settings& settings) {
    const Theme t = currentTheme(settings);
    begin(v, t.background());
    glEnable(GL_DEPTH_TEST);
    glEnable(GL_BLEND);
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    createMesh(settings.meshSize);
    const glm::mat4 mvp = view.matrix(v, settings.fieldOfView);
    const float range = (float)view.range;
    const float step = (float)niceStep(view.range / 5);

    for (const Expression& item : graph.expressions) {
        const Expression* ready = last(item);
        if (!ready || (ready->kind != Kind::Surface && ready->kind != Kind::Implicit3D) || !item.visible) continue;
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
        const unsigned int painter = surface && !direct ? surface_ : p.id;
        glUseProgram(painter);
        set(painter, "u_MVP", mvp);
        set(painter, "u_range", range);
        set(painter, "u_step", step);
        set(painter, "u_color", t.palette[item.color]);
        set(painter, "u_eye", view.eye());
        set(painter, "u_lines", settings.surfaceLines ? 1.0f : 0.0f);
        if (surface) {
            if (direct) setValues(painter, graph, e);
            else {
                glBindTexture(GL_TEXTURE_2D, slow ? slow->texture : stored->texture);
                set(painter, "u_heights", 0);
                set(painter, "u_size", (float)(slow ? slow->shown.width : stored->size));
            }
            glBindVertexArray(meshVao_);
            GLCall(glDrawElements(GL_TRIANGLES, meshIndices_, GL_UNSIGNED_INT, nullptr));
        } else {
            setValues(painter, graph, e);
            glBindTexture(GL_TEXTURE_3D, stored->texture);
            set(painter, "u_cells", 0);
            set(painter, "u_inverse", glm::inverse(mvp));
            set(painter, "u_pixelAngle", 2.0f * std::tan(glm::radians(settings.fieldOfView * 0.5f)) / (float)std::max(std::min(v.width, v.height), 1));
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
    glDisable(GL_DEPTH_TEST);
}
