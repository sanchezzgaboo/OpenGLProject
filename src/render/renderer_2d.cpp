// The drawing of the plane: grid, regions, curves, dashes and points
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
    begin(v, paper_ ? *paper_ : t.background());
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
    if (paper_) return;                              // the curves of a figure are lines, and not pixels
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
