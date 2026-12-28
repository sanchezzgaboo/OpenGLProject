// The drawing of the space: surfaces, solids, curves, arrows, fields and meshes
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
    begin(v, paper_ ? *paper_ : t.background());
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
