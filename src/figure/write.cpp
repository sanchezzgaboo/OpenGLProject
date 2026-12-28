// The files of a figure: PDF, SVG, PNG, and the text that LaTeX adds. See write.h
#include "figure/write.h"
#include "base/compress.h"
#include "base/background.h"
#include "figure/letters.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>

namespace figure {

// ------------------------------------------------------------------ The paths

void Path::add(const Path& other, glm::dvec2 at, double degrees) {
    const double a = degrees * 3.14159265358979323846 / 180, c = std::cos(a), s = std::sin(a);
    verbs += other.verbs;
    for (const glm::dvec2& p : other.points) points.push_back(degrees == 0 ? at + p : at + glm::dvec2(c * p.x - s * p.y, s * p.x + c * p.y));
}

Path circle(glm::dvec2 o, double r) {
    const double k = 0.5522847498 * r;         // four curves that differ from the circle in 0.03 %
    Path p;
    p.move({o.x + r, o.y});
    p.curve({o.x + r, o.y + k}, {o.x + k, o.y + r}, {o.x, o.y + r}); p.curve({o.x - k, o.y + r}, {o.x - r, o.y + k}, {o.x - r, o.y});
    p.curve({o.x - r, o.y - k}, {o.x - k, o.y - r}, {o.x, o.y - r}); p.curve({o.x + k, o.y - r}, {o.x + r, o.y - k}, {o.x + r, o.y});
    p.close();
    return p;
}
Path box(glm::dvec2 a, glm::dvec2 b) { Path p; p.move(a); p.line({b.x, a.y}); p.line(b); p.line({a.x, b.y}); p.close(); return p; }

std::vector<Flat> flatten(const Path& path, double error) {
    std::vector<Flat> out;
    size_t k = 0;
    for (const char v : path.verbs) {
        if (v == 'M') { out.push_back({{path.points[k++]}, false}); continue; }
        if (out.empty()) break;
        std::vector<glm::dvec2>& p = out.back().points;
        if (v == 'L') p.push_back(path.points[k++]);
        else if (v == 'Z') out.back().closed = true;
        else {
            const glm::dvec2 a = p.back(), b = path.points[k], c = path.points[k + 1], d = path.points[k + 2];
            k += 3;
            const double bend = std::max(glm::length(a - 2.0 * b + c), glm::length(b - 2.0 * c + d));
            const int n = std::clamp((int)std::ceil(std::sqrt(0.75 * bend / error)), 1, 64);
            for (int i = 1; i <= n; i++) { const double s = (double)i / n, u = 1 - s; p.push_back(a * (u * u * u) + b * (3 * s * u * u) + c * (3 * s * s * u) + d * (s * s * s)); }
        }
    }
    return out;
}

namespace {

// Short numbers: three decimals are 0.0004 mm
std::string number(double v, int places = 3) {
    char t[40];
    std::snprintf(t, sizeof t, "%.*f", places, v);
    std::string s = t;
    if (s.find('.') != std::string::npos) { while (s.back() == '0') s.pop_back(); if (s.back() == '.') s.pop_back(); }
    return s == "-0" ? "0" : s;
}
std::string pair(glm::dvec2 p) { return number(p.x) + ' ' + number(p.y); }

// The text as a path, in its place
Path inkOf(const Item& i) {
    const Written w = write(i.text, i.size);
    const double up = i.side.y < 0 ? 0 : w.descent - i.side.y * (w.ascent + w.descent), a = i.degrees * 3.14159265358979323846 / 180;
    const glm::dvec2 from(-i.side.x * w.width, up);
    Path p;
    p.add(w.ink, i.at + glm::dvec2(std::cos(a) * from.x - std::sin(a) * from.y, std::sin(a) * from.x + std::cos(a) * from.y), i.degrees);
    return p;
}

std::string pdfPath(const Path& path) {
    std::string s;
    size_t k = 0;
    for (const char v : path.verbs) {
        if (v == 'M') s += pair(path.points[k++]) + " m\n";
        else if (v == 'L') s += pair(path.points[k++]) + " l\n";
        else if (v == 'C') { s += pair(path.points[k]) + ' ' + pair(path.points[k + 1]) + ' ' + pair(path.points[k + 2]) + " c\n"; k += 3; }
        else s += "h\n";
    }
    return s;
}

} // namespace

// ------------------------------------------------------------------ PDF

std::string pdf(const Page& page, bool letters) {
    std::string content = "1 j\n";
    std::map<std::string, std::string> looks;  // the opacities, by their name
    std::vector<const Item*> images;
    std::string ink, stroke;                   // the colors that are already chosen
    double wide = -1;
    int clip = -1;
    for (const Item& i : page.items) {
        if (i.type == Item::Text && !letters) continue;
        if (i.clip != clip) {
            if (clip >= 0) content += "Q\n";
            clip = i.clip; ink = stroke = ""; wide = -1;
            if (clip >= 0) { const auto& b = page.clips[(size_t)clip]; content += "q " + pair(b.low) + ' ' + pair(b.high - b.low) + " re W n\n"; }
        }
        std::string look;
        if (i.opacity < 1) { look = "A" + number(std::round(i.opacity * 100), 0); looks[look] = "<</ca " + number(i.opacity, 2) + "/CA " + number(i.opacity, 2) + ">>"; content += "q /" + look + " gs\n"; }
        const std::string color = number(i.color.r) + ' ' + number(i.color.g) + ' ' + number(i.color.b);
        if (i.type == Item::Stroke) {
            if (color != stroke) content += color + " RG\n";
            if (i.width != wide) content += number(i.width) + " w\n";
            stroke = color; wide = i.width;
            if (!i.dash.empty()) { content += "["; for (const double d : i.dash) content += number(d) + ' '; content += "] 0 d\n"; }
            if (i.round) content += "1 J\n";
            content += pdfPath(i.path) + "S\n";
            if (!i.dash.empty()) content += "[] 0 d\n";
            if (i.round) content += "0 J\n";
        } else if (i.type == Item::Picture) {
            content += "q " + number(i.high.x - i.low.x) + " 0 0 " + number(i.high.y - i.low.y) + ' ' + pair(i.low) + " cm /I" + std::to_string(images.size()) + " Do Q\n";
            images.push_back(&i);
        } else {
            if (color != ink) content += color + " rg\n";
            ink = color;
            content += pdfPath(i.type == Item::Text ? inkOf(i) : i.path) + (i.holes ? "f*\n" : "f\n");
        }
        if (!look.empty()) { content += "Q\n"; ink = stroke = ""; wide = -1; }
    }
    if (clip >= 0) content += "Q\n";

    std::string file = "%PDF-1.5\n%\xE2\xE3\xCF\xD3\n";
    std::vector<size_t> places;
    const auto object = [&](const std::string& body) { places.push_back(file.size()); file += std::to_string(places.size()) + " 0 obj\n" + body + "\nendobj\n"; };
    const auto stream = [&](const std::string& about, const std::string& data) { const std::string packed = deflated(data); object("<<" + about + "/Filter/FlateDecode/Length " + std::to_string(packed.size()) + ">>stream\n" + packed + "\nendstream"); };
    object("<</Type/Catalog/Pages 2 0 R>>");
    object("<</Type/Pages/Kids[3 0 R]/Count 1>>");
    std::string resources = "/ProcSet[/PDF/ImageC]";
    if (!looks.empty()) { resources += "/ExtGState<<"; for (const auto& [name, body] : looks) resources += "/" + name + body; resources += ">>"; }
    if (!images.empty()) { resources += "/XObject<<"; for (size_t k = 0; k < images.size(); k++) resources += "/I" + std::to_string(k) + ' ' + std::to_string(6 + 2 * k) + " 0 R"; resources += ">>"; }
    // The transparent pieces are mixed in this space of colors, also when the page of the document has another one
    object("<</Type/Page/Parent 2 0 R/MediaBox[0 0 " + number(page.width) + ' ' + number(page.height) + "]/Contents 4 0 R/Resources<<" + resources + ">>/Group<</S/Transparency/CS/DeviceRGB/I true>>>>");
    stream("", content);
    object("<</Producer(OpenGL Grapher)>>");
    for (const Item* i : images) {
        const Image& m = *i->image;
        std::string color, mask;
        bool seen = false;
        for (size_t k = 0; k + 3 < m.pixels.size(); k += 4) { color.append((const char*)&m.pixels[k], 3); mask += (char)m.pixels[k + 3]; seen |= m.pixels[k + 3] < 255; }
        const std::string size = "/Type/XObject/Subtype/Image/BitsPerComponent 8/Width " + std::to_string(m.width) + "/Height " + std::to_string(m.height);
        const std::string next = std::to_string(places.size() + 2);
        stream(size + "/ColorSpace/DeviceRGB" + (seen ? "/SMask " + next + " 0 R" : ""), color);
        stream(size + "/ColorSpace/DeviceGray", mask);
    }
    const size_t table = file.size();
    file += "xref\n0 " + std::to_string(places.size() + 1) + "\n0000000000 65535 f \n";
    for (const size_t p : places) { char t[32]; std::snprintf(t, sizeof t, "%010zu 00000 n \n", p); file += t; }
    file += "trailer\n<</Size " + std::to_string(places.size() + 1) + "/Root 1 0 R/Info 5 0 R>>\nstartxref\n" + std::to_string(table) + "\n%%EOF\n";
    return file;
}

// ------------------------------------------------------------------ SVG

static std::string base64(const std::string& s) {
    static const char* const letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    std::string out;
    for (size_t i = 0; i < s.size(); i += 3) {
        const unsigned v = (unsigned char)s[i] << 16 | (i + 1 < s.size() ? (unsigned char)s[i + 1] : 0) << 8 | (i + 2 < s.size() ? (unsigned char)s[i + 2] : 0);
        out += letters[v >> 18]; out += letters[v >> 12 & 63];
        out += i + 1 < s.size() ? letters[v >> 6 & 63] : '=';
        out += i + 2 < s.size() ? letters[v & 63] : '=';
    }
    return out;
}

std::string svg(const Page& page) {
    const std::string size = number(page.width) + "pt\" height=\"" + number(page.height) + "pt\" viewBox=\"0 0 " + number(page.width) + ' ' + number(page.height);
    std::string s = "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" + size + "\">\n<g transform=\"matrix(1 0 0 -1 0 " + number(page.height) + ")\" stroke-linejoin=\"round\">\n";
    for (size_t k = 0; k < page.clips.size(); k++) { const auto& b = page.clips[k]; s += "<clipPath id=\"c" + std::to_string(k) + "\"><rect x=\"" + number(b.low.x) + "\" y=\"" + number(b.low.y) + "\" width=\"" + number(b.high.x - b.low.x) + "\" height=\"" + number(b.high.y - b.low.y) + "\"/></clipPath>\n"; }
    for (const Item& i : page.items) {
        char color[16];
        std::snprintf(color, sizeof color, "#%02X%02X%02X", (int)std::lround(i.color.r * 255), (int)std::lround(i.color.g * 255), (int)std::lround(i.color.b * 255));
        std::string look = i.opacity < 1 ? " opacity=\"" + number(i.opacity) + "\"" : "";
        if (i.clip >= 0) look += " clip-path=\"url(#c" + std::to_string(i.clip) + ")\"";
        if (i.type == Item::Picture) {
            // The image has its first row at the top
            s += "<g" + look + "><image transform=\"matrix(1 0 0 -1 0 " + number(i.low.y + i.high.y) + ")\" x=\"" + number(i.low.x) + "\" y=\"" + number(i.low.y) + "\" width=\"" + number(i.high.x - i.low.x) + "\" height=\"" + number(i.high.y - i.low.y) +
                 "\" preserveAspectRatio=\"none\" href=\"data:image/png;base64," + base64(pngFile(i.image->pixels, i.image->width, i.image->height, 4)) + "\"/></g>\n";
            continue;
        }
        const Path path = i.type == Item::Text ? inkOf(i) : i.path;
        std::string d;
        size_t k = 0;
        for (const char v : path.verbs) { d += v; for (int n = v == 'C' ? 3 : v == 'Z' ? 0 : 1; n > 0; n--) d += pair(path.points[k++]) + (n > 1 ? " " : ""); }
        s += "<path" + look + " d=\"" + d + "\"";
        if (i.type == Item::Stroke) {
            s += " fill=\"none\" stroke=\"" + std::string(color) + "\" stroke-width=\"" + number(i.width) + "\"";
            if (i.round) s += " stroke-linecap=\"round\"";
            if (!i.dash.empty()) { s += " stroke-dasharray=\""; for (size_t n = 0; n < i.dash.size(); n++) s += (n ? " " : "") + number(i.dash[n]); s += "\""; }
        } else s += " fill=\"" + std::string(color) + "\"" + (i.holes ? " fill-rule=\"evenodd\"" : "");
        s += "/>\n";
    }
    return s + "</g>\n</svg>\n";
}

// ------------------------------------------------------------------ The points of an image

namespace {

struct Edge { double x0, y0, x1, y1; int turn; };

// How much of each point is inside of the edges. Each row is measured at some heights, and along each one exactly
class Cover {
public:
    Cover(int width, int height) : width_(width), height_(height) {}
    template <class F> void fill(const std::vector<Edge>& edges, bool holes, int x0, int y0, int x1, int y1, const F& paint) const {
        const int PARTS = 5;
        double low = 1e300, high = -1e300;
        for (const Edge& e : edges) { low = std::min(low, e.y0); high = std::max(high, e.y1); }
        const int first = std::max({y0, 0, (int)std::floor(std::max(low, -1e6))}), last = std::min({y1, height_, (int)std::ceil(std::min(high, 1e6))});
        if (last <= first) return;
        std::vector<std::vector<int>> starts((size_t)(last - first));
        for (size_t i = 0; i < edges.size(); i++) if (edges[i].y1 > first && edges[i].y0 < last) starts[(size_t)(std::max((int)std::floor(edges[i].y0), first) - first)].push_back((int)i);
        std::vector<int> active;
        std::vector<float> row((size_t)width_ + 2);
        std::vector<std::pair<double, int>> cuts;
        for (int y = first; y < last; y++) {
            active.insert(active.end(), starts[(size_t)(y - first)].begin(), starts[(size_t)(y - first)].end());
            active.erase(std::remove_if(active.begin(), active.end(), [&](int i) { return edges[(size_t)i].y1 <= y; }), active.end());
            if (active.empty()) continue;
            int left = width_, right = 0;
            for (int part = 0; part < PARTS; part++) {
                const double at = y + (part + 0.5) / PARTS;
                cuts.clear();
                for (const int i : active) { const Edge& e = edges[(size_t)i]; if (e.y0 <= at && e.y1 > at) cuts.push_back({e.x0 + (at - e.y0) * (e.x1 - e.x0) / (e.y1 - e.y0), e.turn}); }
                std::sort(cuts.begin(), cuts.end());
                int turns = 0;
                for (size_t i = 0; i + 1 < cuts.size(); i++) {
                    turns += cuts[i].second;
                    if (holes ? i % 2 : turns == 0) continue;
                    const double a = std::clamp(cuts[i].first, (double)std::max(x0, 0), (double)std::min(x1, width_)), b = std::clamp(cuts[i + 1].first, (double)std::max(x0, 0), (double)std::min(x1, width_));
                    if (!(b > a)) continue;
                    const int p = (int)a, q = std::min((int)b, width_ - 1);
                    left = std::min(left, p); right = std::max(right, q + 1);
                    if (p == q) row[(size_t)p] += (float)((b - a) / PARTS);
                    else { row[(size_t)p] += (float)((p + 1 - a) / PARTS); for (int x = p + 1; x < q; x++) row[(size_t)x] += 1.0f / PARTS; row[(size_t)q] += (float)((b - q) / PARTS); }
                }
            }
            for (int x = left; x < right; x++) if (row[(size_t)x] > 0) { paint(x, y, std::min(row[(size_t)x], 1.0f)); row[(size_t)x] = 0; }
        }
    }
private:
    int width_, height_;
};

void polygon(std::vector<Edge>& edges, const std::vector<glm::dvec2>& p) {
    for (size_t i = 0; i < p.size(); i++) {
        const glm::dvec2 a = p[i], b = p[(i + 1) % p.size()];
        if (a.y < b.y) edges.push_back({a.x, a.y, b.x, b.y, 1}); else if (a.y > b.y) edges.push_back({b.x, b.y, a.x, a.y, -1});
    }
}

// The pieces of a line that has dashes
std::vector<Flat> dashed(const std::vector<Flat>& lines, const std::vector<double>& dash) {
    std::vector<Flat> out;
    for (const Flat& l : lines) {
        std::vector<glm::dvec2> p = l.points;
        if (l.closed) p.push_back(p[0]);
        size_t k = 0;
        double left = dash[0];
        if (!p.empty()) out.push_back({{p[0]}, false});
        for (size_t i = 1; i < p.size(); i++) {
            glm::dvec2 a = p[i - 1];
            double length = glm::distance(a, p[i]);
            while (length > left) {
                a += (p[i] - a) * (left / length);
                length -= left;
                if (k % 2 == 0) out.back().points.push_back(a); else out.push_back({{a}, false});
                k = (k + 1) % dash.size(); left = std::max(dash[k], 1e-3);
            }
            left -= length;
            if (k % 2 == 0) out.back().points.push_back(p[i]);
        }
    }
    return out;
}

} // namespace

Image paint(const Page& page, double scale, bool paper) {
    Image out;
    out.width = std::max(1, (int)std::lround(page.width * scale)); out.height = std::max(1, (int)std::lround(page.height * scale));
    // With the colors already multiplied by their opacity
    std::vector<glm::vec4> points((size_t)out.width * out.height, paper ? glm::vec4(1) : glm::vec4(0));
    const auto to = [&](glm::dvec2 p) { return glm::dvec2(p.x * scale, out.height - p.y * scale); };
    const Cover cover(out.width, out.height);
    std::vector<Edge> edges;
    for (const Item& i : page.items) {
        int x0 = 0, y0 = 0, x1 = out.width, y1 = out.height;
        if (i.clip >= 0) { const auto& b = page.clips[(size_t)i.clip]; const glm::dvec2 p = to(b.low), q = to(b.high); x0 = (int)std::floor(p.x); x1 = (int)std::ceil(q.x); y0 = (int)std::floor(q.y); y1 = (int)std::ceil(p.y); }
        const auto mix = [&](int x, int y, float part) { glm::vec4& c = points[(size_t)y * out.width + x]; const float a = part * (float)i.opacity; c = glm::vec4(i.color * a, a) + c * (1 - a); };
        edges.clear();
        if (i.type == Item::Picture) {
            const glm::dvec2 p = to({i.low.x, i.high.y}), q = to({i.high.x, i.low.y});
            const Image& m = *i.image;
            const auto at = [&](int x, int y) { const unsigned char* c = &m.pixels[4 * ((size_t)std::clamp(y, 0, m.height - 1) * m.width + std::clamp(x, 0, m.width - 1))]; const float a = c[3] / 255.0f; return glm::vec4(c[0] / 255.0f * a, c[1] / 255.0f * a, c[2] / 255.0f * a, a); };
            // The mean of the points of the image that fall in each one, or between them when it is larger
            const double sx = m.width / (q.x - p.x), sy = m.height / (q.y - p.y);
            const int nx = std::clamp((int)std::ceil(sx), 1, 8), ny = std::clamp((int)std::ceil(sy), 1, 8);
            for (int y = std::max({0, y0, (int)std::floor(p.y)}); y < std::min({out.height, y1, (int)std::ceil(q.y)}); y++) for (int x = std::max({0, x0, (int)std::floor(p.x)}); x < std::min({out.width, x1, (int)std::ceil(q.x)}); x++) {
                glm::vec4 sum(0);
                for (int b = 0; b < ny; b++) for (int a = 0; a < nx; a++) {
                    const double u = (x + (a + 0.5) / nx - p.x) * sx - 0.5, v = (y + (b + 0.5) / ny - p.y) * sy - 0.5;
                    if (u < -0.5 || v < -0.5 || u > m.width - 0.5 || v > m.height - 0.5) continue;
                    const int cx = (int)std::floor(u), cy = (int)std::floor(v);
                    const float fx = (float)(u - cx), fy = (float)(v - cy);
                    sum += glm::mix(glm::mix(at(cx, cy), at(cx + 1, cy), fx), glm::mix(at(cx, cy + 1), at(cx + 1, cy + 1), fx), fy);
                }
                sum *= (float)i.opacity / (nx * ny);
                glm::vec4& c = points[(size_t)y * out.width + x];
                c = sum + c * (1 - sum.a);
            }
            continue;
        }
        Path path = i.type == Item::Text ? inkOf(i) : i.path;
        for (glm::dvec2& p : path.points) p = to(p);
        std::vector<Flat> flat = flatten(path, 0.08);
        if (i.type != Item::Stroke) for (const Flat& f : flat) polygon(edges, f.points);
        else {
            if (!i.dash.empty()) { std::vector<double> d; for (const double v : i.dash) d.push_back(v * scale); flat = dashed(flat, d); }
            // A thin line keeps its width and loses opacity, so it is not lost between two points
            const double half = std::max(i.width * scale, 0.7) / 2;
            const auto disc = [&](glm::dvec2 c) { std::vector<glm::dvec2> p; const int n = std::clamp((int)(5 * half) + 6, 8, 40); for (int k = 0; k < n; k++) p.push_back(c + half * glm::dvec2(std::cos(6.283185307 * k / n), std::sin(6.283185307 * k / n))); polygon(edges, p); };
            for (const Flat& f : flat) {
                std::vector<glm::dvec2> p = f.points;
                if (f.closed) p.push_back(p[0]);
                for (size_t k = 1; k < p.size(); k++) {
                    const double length = glm::distance(p[k - 1], p[k]);
                    if (length < 1e-9) continue;
                    const glm::dvec2 along = (p[k] - p[k - 1]) / length, n(-along.y * half, along.x * half);
                    std::vector<glm::dvec2> quad = {p[k - 1] - n, p[k] - n, p[k] + n, p[k - 1] + n};     // turning as the discs do
                    polygon(edges, quad);
                }
                if (half > 0.45) for (size_t k = 0; k < p.size(); k++) if (i.round || f.closed || (k && k + 1 < p.size())) disc(p[k]);
            }
        }
        cover.fill(edges, i.holes, x0, y0, x1, y1, mix);
    }
    out.pixels.resize(points.size() * 4);
    for (size_t k = 0; k < points.size(); k++) {
        const glm::vec4 c = points[k];
        const glm::vec3 color = c.a > 0 ? glm::vec3(c) / c.a : glm::vec3(1);
        for (int n = 0; n < 3; n++) out.pixels[4 * k + n] = (unsigned char)std::lround(std::clamp(color[n], 0.0f, 1.0f) * 255);
        out.pixels[4 * k + 3] = (unsigned char)std::lround(std::clamp(c.a, 0.0f, 1.0f) * 255);
    }
    return out;
}

std::string png(const Page& page, double dpi, bool transparent) {
    const Image m = paint(page, dpi / 72, !transparent);
    if (transparent) return pngFile(m.pixels, m.width, m.height, 4, dpi);
    std::vector<unsigned char> colors;
    for (size_t k = 0; k < m.pixels.size(); k++) if (k % 4 < 3) colors.push_back(m.pixels[k]);
    return pngFile(colors, m.width, m.height, 3, dpi);
}

// ------------------------------------------------------------------ The text that LaTeX writes

std::string latexText(const Page& page, const std::string& picture) {
    // The unit is the width of the figure, so \def\figurewidth{0.8\linewidth} before \input changes the size and not the letters
    std::string s = "% Made by OpenGL Grapher. The lines are in " + picture + ".pdf and LaTeX writes the texts, with the letters of the document.\n"
                    "% It needs \\usepackage{graphicx} and \\usepackage{xcolor}. Use it with \\input. For another width, write before it\n"
                    "%   \\def\\figurewidth{0.8\\linewidth}\n"
                    "\\begingroup\\ifx\\figurewidth\\undefined\\def\\figurewidth{" + number(page.width) + "bp}\\fi\\setlength{\\unitlength}{\\figurewidth}%\n"
                    "\\begin{picture}(1," + number(page.height / page.width, 5) + ")%\n"
                    "\\put(0,0){\\includegraphics[width=\\unitlength]{" + picture + "}}%\n";
    for (const Item& i : page.items) if (i.type == Item::Text) {
        const std::string across = i.side.x < 0.25 ? "l" : i.side.x > 0.75 ? "r" : "", up = i.side.y < 0 ? "B" : i.side.y < 0.25 ? "b" : i.side.y > 0.75 ? "t" : "";
        // A box without size, so the side of the text that is at its place is always the right one
        std::string body = forLatex(i.text);
        if (i.color != glm::vec3(0)) { char c[80]; std::snprintf(c, sizeof c, "\\textcolor[rgb]{%.3g,%.3g,%.3g}{", i.color.r, i.color.g, i.color.b); body = c + body + "}"; }
        body = "{\\fontsize{" + number(i.size, 2) + "}{" + number(1.2 * i.size, 2) + "}\\selectfont " + body + "}";
        std::string put = up == "B" ? "\\makebox(0,0)[" + (across.empty() ? std::string("b") : across + "b") + "]{\\smash{" + body + "}}" : "\\makebox(0,0)[" + across + up + "]{" + body + "}";
        if (i.degrees != 0) put = "\\rotatebox{" + number(i.degrees, 2) + "}{" + put + "}";
        s += "\\put(" + number(i.at.x / page.width, 5) + "," + number(i.at.y / page.width, 5) + "){" + put + "}%\n";
    }
    return s + "\\end{picture}\\endgroup\n";
}

} // namespace figure
