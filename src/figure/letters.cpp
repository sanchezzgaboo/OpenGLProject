// The letters of a figure: they come from the fonts of LaTeX as curves. See letters.h
#include "figure/letters.h"
#include "document/math_layout.h"
#include "figure/fonts.h"

#include <cmath>
#include <cstring>
#include <map>
#include <mutex>

#ifdef _MSC_VER
#pragma warning(push, 0)
#endif
#define STB_TRUETYPE_IMPLEMENTATION
#define STBTT_STATIC
#include "imstb_truetype.h"
#ifdef _MSC_VER
#pragma warning(pop)
#endif

namespace figure {

namespace {

struct Glyph { int number = 0; double advance = 0; Path ink; glm::dvec2 low{0}, high{0}; };      // of a letter with size 1

class Font {
public:
    explicit Font(const unsigned char* data) { stbtt_InitFont(&info_, data, stbtt_GetFontOffsetForIndex(data, 0)); scale_ = stbtt_ScaleForMappingEmToPixels(&info_, 1); }
    bool has(unsigned code) const { return stbtt_FindGlyphIndex(&info_, (int)code) != 0; }
    const Glyph& of(unsigned code) {
        const auto found = all_.find(code);
        if (found != all_.end()) return found->second;
        Glyph& g = all_[code];
        g.number = stbtt_FindGlyphIndex(&info_, (int)code);
        int advance, bearing;
        stbtt_GetGlyphHMetrics(&info_, g.number, &advance, &bearing);
        g.advance = advance * scale_;
        stbtt_vertex* v = nullptr;
        const int n = stbtt_GetGlyphShape(&info_, g.number, &v);
        glm::dvec2 at(0);
        const auto place = [&](int x, int y) { return glm::dvec2(x, y) * (double)scale_; };
        for (int i = 0; i < n; i++) {
            const glm::dvec2 p = place(v[i].x, v[i].y), c = place(v[i].cx, v[i].cy);
            if (v[i].type == STBTT_vmove) { if (!g.ink.empty()) g.ink.close(); g.ink.move(p); }
            else if (v[i].type == STBTT_vline) g.ink.line(p);
            else if (v[i].type == STBTT_vcurve) g.ink.curve(at + (c - at) * (2 / 3.0), p + (c - p) * (2 / 3.0), p);
            else g.ink.curve(c, place(v[i].cx1, v[i].cy1), p);
            at = p;
        }
        if (n) g.ink.close();
        stbtt_FreeShape(&info_, v);
        int x0 = 0, y0 = 0, x1 = 0, y1 = 0;
        stbtt_GetGlyphBox(&info_, g.number, &x0, &y0, &x1, &y1);
        g.low = place(x0, y0); g.high = place(x1, y1);
        return g;
    }
    double between(const Glyph& a, const Glyph& b) const { return stbtt_GetGlyphKernAdvance(&info_, a.number, b.number) * scale_; }

private:
    stbtt_fontinfo info_;
    float scale_ = 0;
    std::map<unsigned, Glyph> all_;
};
Font& roman() { static Font f(fonts::roman); return f; }
Font& math() { static Font f(fonts::math); return f; }
std::recursive_mutex lock;                     // the letters are read once, from any thread

std::vector<unsigned> codes(const std::string& s) {
    std::vector<unsigned> out;
    for (size_t i = 0; i < s.size();) {
        const unsigned char c = (unsigned char)s[i];
        const int more = c < 0x80 ? 0 : c < 0xE0 ? 1 : c < 0xF0 ? 2 : 3;
        unsigned v = more == 0 ? c : c & (0x3F >> more);
        for (int k = 1; k <= more && i + k < s.size(); k++) v = v << 6 | ((unsigned char)s[i + k] & 0x3F);
        out.push_back(v);
        i += (size_t)more + 1;
    }
    return out;
}
// The letters of a formula have their own places in the font
unsigned leaning(unsigned c) {
    if (c == 'h') return 0x210E;
    if (c >= 'A' && c <= 'Z') return 0x1D434 + c - 'A';
    if (c >= 'a' && c <= 'z') return 0x1D44E + c - 'a';
    if (c == 0x3C6) return 0x1D719;            // the phi and the epsilon of LaTeX
    if (c == 0x3B5) return 0x1D716;
    if (c >= 0x3B1 && c <= 0x3C9) return 0x1D6FC + c - 0x3B1;
    return c;
}
bool greek(unsigned c) { return c >= 0x3B1 && c <= 0x3C9; }

struct PaperLetters : formula::Letters {
    PaperLetters() { fraction = 0.72f; thinnest = 0; thick = 0.04f; }          // as TeX does inside of a text
    float width(bool italic, float size, const std::string& text) const override {
        double x = 0;
        for (const unsigned c : codes(text)) x += math().of(italic || greek(c) ? leaning(c) : c).advance;
        return (float)(x * size);
    }
    glm::vec2 extent(float size, const std::string& symbol) const override { const Glyph& g = math().of(codes(symbol)[0]); return {-g.high.y * size, -g.low.y * size}; }
};
struct PaperPen : formula::Pen {
    Path ink;
    void text(bool italic, float size, glm::vec2 at, Piece, const std::string& s) override {
        double x = at.x;
        for (const unsigned c : codes(s)) {
            const Glyph& g = math().of(italic || greek(c) ? leaning(c) : c);
            for (size_t i = 0, k = 0; i < g.ink.verbs.size(); i++) {
                ink.verbs += g.ink.verbs[i];
                for (int n = g.ink.verbs[i] == 'C' ? 3 : g.ink.verbs[i] == 'Z' ? 0 : 1; n > 0; n--, k++) ink.points.push_back({x + g.ink.points[k].x * size, -at.y + g.ink.points[k].y * size});
            }
            x += g.advance * size;
        }
    }
    // The one of the font, and taller when it is needed
    bool bracket(glm::vec2 at, float top, float bottom, float size, bool right) override {
        const Glyph& g = math().of(right ? ')' : '(');
        const double natural = (g.high.y - g.low.y) * size, needed = bottom - top, tall = needed > 1.1 * natural ? needed / natural : 1, wide = std::sqrt(tall);
        const double middle = -(top + bottom) / 2, own = (g.high.y + g.low.y) / 2 * size, side = at.x;
        const double x = right ? side - 0.05 * size - g.high.x * size * wide : side + 0.05 * size - g.low.x * size * wide, y = tall > 1 ? middle : own - at.y;
        ink.verbs += g.ink.verbs;
        for (const glm::dvec2& p : g.ink.points) ink.points.push_back({x + p.x * size * wide, y + (p.y * size - own) * tall});
        return true;
    }
    // A thin region around the line, so all the ink is filled in the same way
    void line(const std::vector<glm::vec2>& p, Piece, float width, bool) override {
        std::vector<glm::dvec2> left, right;
        for (size_t i = 0; i < p.size(); i++) {
            glm::dvec2 a(0), b(0);
            if (i) a = glm::normalize(glm::dvec2(p[i] - p[i - 1]));
            if (i + 1 < p.size()) b = glm::normalize(glm::dvec2(p[i + 1] - p[i]));
            if (!i) a = b; else if (i + 1 == p.size()) b = a;
            const glm::dvec2 n(-a.y, a.x), m(-b.y, b.x);
            const glm::dvec2 side = (n + m) / std::max(0.35, 1 + glm::dot(n, m)) * (width * 0.5);
            left.push_back(glm::dvec2(p[i]) + side); right.push_back(glm::dvec2(p[i]) - side);
        }
        left.insert(left.end(), right.rbegin(), right.rend());
        for (size_t i = 0; i < left.size(); i++) i ? ink.line({left[i].x, -left[i].y}) : ink.move({left[i].x, -left[i].y});
        ink.close();
    }
};

void replaceAll(std::string& s, const std::string& from, const std::string& to) { for (size_t i = 0; (i = s.find(from, i)) != std::string::npos; i += to.size()) s.replace(i, from.size(), to); }

} // namespace

Written write(const std::string& text, double size) {
    std::lock_guard<std::recursive_mutex> guard(lock);
    Written out;
    const float s = (float)size;
    for (size_t i = 0; i < text.size();) {
        const size_t end = text.find('$', i + (text[i] == '$'));
        if (text[i] == '$') {
            std::string inside = text.substr(i + 1, end == std::string::npos ? std::string::npos : end - i - 1);
            for (const char* name : {"\\text{", "\\mathit{", "\\textrm{"}) replaceAll(inside, name, "\\mathrm{");
            for (const char* name : {"\\displaystyle", "\\,", "\\;", "\\!"}) replaceAll(inside, name, " ");
            replaceAll(inside, "/", "\\mathrm{/}");                    // as in LaTeX, it is not a fraction
            MathField field(inside);
            PaperLetters letters;
            PaperPen pen;
            formula::layout(field, s, letters);
            formula::paint(field, letters, pen);
            out.ink.add(pen.ink, {out.width, 0});
            out.width += field.root().width;
            out.ascent = std::max(out.ascent, (double)field.root().ascent); out.descent = std::max(out.descent, (double)field.root().descent);
            i = end == std::string::npos ? text.size() : end + 1;
            continue;
        }
        std::string plain = text.substr(i, end == std::string::npos ? std::string::npos : end - i);
        for (const auto& [from, to] : {std::pair<const char*, const char*>{"---", "\xE2\x80\x94"}, {"--", "\xE2\x80\x93"}, {"~", " "}, {"\\%", "%"}, {"\\&", "&"}, {"\\#", "#"}, {"\\_", "_"}, {"\\,", " "}, {"\\ ", " "}}) replaceAll(plain, from, to);
        const Glyph* last = nullptr;
        for (const unsigned c : codes(plain)) {
            const bool known = roman().has(c);
            const Glyph& g = known ? roman().of(c) : math().of(c);
            if (known && last) out.width += roman().between(*last, g) * size;
            for (size_t v = 0, k = 0; v < g.ink.verbs.size(); v++) {
                out.ink.verbs += g.ink.verbs[v];
                for (int n = g.ink.verbs[v] == 'C' ? 3 : g.ink.verbs[v] == 'Z' ? 0 : 1; n > 0; n--, k++) out.ink.points.push_back(g.ink.points[k] * size + glm::dvec2(out.width, 0));
            }
            out.width += g.advance * size;
            last = known ? &g : nullptr;
        }
        if (!plain.empty()) { out.ascent = std::max(out.ascent, 0.70 * size); out.descent = std::max(out.descent, 0.21 * size); }
        i = end == std::string::npos ? text.size() : end;
    }
    return out;
}

std::string forLatex(const std::string& text) {
    std::string out;
    bool formula = false;
    for (size_t i = 0; i < text.size(); i++) {
        const char c = text[i];
        if (c == '$') formula = !formula;
        if (!formula && c == '\\' && i + 1 < text.size()) { out += c; out += text[++i]; continue; }
        if (!formula && std::strchr("%&#_", c) && c) out += '\\';
        if (!formula && (c == '|' || c == '<' || c == '>')) { out += c == '|' ? "\\textbar{}" : c == '<' ? "\\textless{}" : "\\textgreater{}"; continue; }      // the usual letters of LaTeX have other signs there
        out += c;
    }
    const std::pair<const char*, const char*> signs[] = {{"\xCE\xA9", "\\ensuremath{\\Omega}"}, {"\xE2\x84\xA6", "\\ensuremath{\\Omega}"}, {"\xC2\xB5", "\\ensuremath{\\mu}"}, {"\xCE\xBC", "\\ensuremath{\\mu}"}, {"\xC2\xB0", "\\ensuremath{^\\circ}"},
        {"\xCF\x80", "\\ensuremath{\\pi}"}, {"\xCE\xB8", "\\ensuremath{\\theta}"}, {"\xCF\x89", "\\ensuremath{\\omega}"}, {"\xCF\x86", "\\ensuremath{\\phi}"}, {"\xE2\x88\x92", "\\ensuremath{-}"}, {"\xC2\xB2", "\\ensuremath{^2}"}, {"\xC2\xB3", "\\ensuremath{^3}"}, {"\xC2\xB7", "\\ensuremath{\\cdot}"}};
    for (const auto& [from, to] : signs) replaceAll(out, from, to);
    replaceAll(out, "\\left(", "\\mathopen{}\\left(");          // sin(x) without a space before the bracket
    return out;
}

} // namespace figure
