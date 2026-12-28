// The size and the place of each piece of a formula. See math_layout.h
#include "document/math_layout.h"

#include <algorithm>
#include <cmath>

using Type = MathItem::Type;

namespace formula {

namespace {

// All these are multiples of the size of the letters
const float GAP = 0.11f;                       // around the bar of a fraction
const float EMPTY = 0.42f;                     // width of an empty place

bool isLetter(const std::string& s) { return s.size() == 1 && ((s[0] >= 'a' && s[0] <= 'z') || (s[0] >= 'A' && s[0] <= 'Z')); }

// Characters of the font for each command
std::string glyph(const MathItem& i) {
    static const std::pair<const char*, const char*> table[] = {
        {"\\pi", "\xCF\x80"}, {"\\theta", "\xCE\xB8"}, {"\\alpha", "\xCE\xB1"}, {"\\beta", "\xCE\xB2"}, {"\\gamma", "\xCE\xB3"}, {"\\delta", "\xCE\xB4"},
        {"\\epsilon", "\xCE\xB5"}, {"\\zeta", "\xCE\xB6"}, {"\\lambda", "\xCE\xBB"}, {"\\mu", "\xCE\xBC"}, {"\\rho", "\xCF\x81"}, {"\\sigma", "\xCF\x83"}, {"\\tau", "\xCF\x84"},
        {"\\phi", "\xCF\x86"}, {"\\psi", "\xCF\x88"}, {"\\kappa", "\xCE\xBA"}, {"\\omega", "\xCF\x89"}, {"\\Delta", "\xCE\x94"}, {"\\Omega", "\xCE\xA9"}, {"\\infty", "\xE2\x88\x9E"},
        {"\\cdot", "\xC2\xB7"}, {"\\le", "\xE2\x89\xA4"}, {"\\ge", "\xE2\x89\xA5"}, {"-", "\xE2\x88\x92"}, {"\\ ", " "},
        {"sum", "\xE2\x88\x91"}, {"prod", "\xE2\x88\x8F"}, {"int", "\xE2\x88\xAB"},
        {"iint", "\xE2\x88\xAC"}, {"iiint", "\xE2\x88\xAD"}, {"oint", "\xE2\x88\xAE"}, {"oiint", "\xE2\x88\xAF"},
        {"\\nabla", "\xE2\x88\x87"}, {"\\partial", "\xE2\x88\x82"}, {"\\times", "\xC3\x97"}, {"\\pm", " \xC2\xB1 "}, {"\\approx", "\xE2\x89\x88"}, {"\\to", "\xE2\x86\x92"},
    };
    for (const auto& [name, text] : table) if (i.text == name) return text;
    return i.text;
}

bool isRelation(const MathItem& i) { return i.type == Type::Symbol && (i.text == "=" || i.text == "<" || i.text == ">" || i.text == "\\le" || i.text == "\\ge" || i.text == "\\approx"); }

// Space at both sides of a sign. A minus at the start, or after another sign, has none
float signSpace(const MathBlock& b, int i) {
    const MathItem& item = *b.items[i];
    if (isRelation(item)) return 0.24f;
    if (!isOperator(item) || item.text == "," || item.text == ":") return 0;
    if ((item.text == "+" || item.text == "-") && (i == 0 || isOperator(*b.items[i - 1]) || isRelation(*b.items[i - 1]) || b.items[i - 1]->type == Type::Big)) return 0;
    return item.text == "\\cdot" ? 0.1f : item.text == "\\times" ? 0.12f : 0.17f;
}

bool isTall(const std::string& name) { return name != "stem" && name != "lim"; }
bool isInt(const std::string& name) { return name.size() >= 3 && name.compare(name.size() - 3, 3, "int") == 0; }
float bigSize(const std::string& name) { return isInt(name) ? 1.75f : name == "stem" || name == "lim" ? 1.0f : 1.45f; }

// Of a matrix
struct Grid { std::vector<float> widths, ascents, descents; };
Grid gridOf(const MathItem& m, float size) {
    const int cols = m.cols, rows = (int)m.cells.size() / cols;
    Grid g{std::vector<float>(cols), std::vector<float>(rows, ASCENT * size), std::vector<float>(rows, DESCENT * size)};
    for (int i = 0; i < (int)m.cells.size(); i++) {
        const MathBlock& b = *m.cells[i];
        g.widths[i % cols] = std::max(g.widths[i % cols], b.width);
        g.ascents[i / cols] = std::max(g.ascents[i / cols], b.ascent);
        g.descents[i / cols] = std::max(g.descents[i / cols], b.descent);
    }
    return g;
}

void measure(MathBlock& b, float size, const Letters& letters) {
    b.size = size;
    b.width = 0; b.ascent = ASCENT * size; b.descent = DESCENT * size;
    if (b.items.empty() && b.parent) b.width = EMPTY * size;
    const float smaller = std::max(size * 0.7f, letters.smallest);
    for (int i = 0; i < (int)b.items.size(); i++) {
        MathItem& item = *b.items[i];
        const MathItem* previous = i ? b.items[i - 1].get() : nullptr;
        const MathItem* next = i + 1 < (int)b.items.size() ? b.items[i + 1].get() : nullptr;
        item.ascent = ASCENT * size; item.descent = DESCENT * size;
        MathBlock *first = item.parts[0].get(), *second = item.parts[1].get();
        switch (item.type) {
        case Type::Symbol:
            item.width = letters.width(isLetter(item.text), size, glyph(item)) + 2 * signSpace(b, i) * size;
            if (isLetter(item.text)) item.width += 0.03f * size;
            if (item.text == "," || item.text == ":") item.width += 0.18f * size;
            break;
        case Type::Word: {
            const bool space = next && next->type != Type::Bracket && next->type != Type::Script && !isOperator(*next);
            item.width = letters.width(false, size, item.text) + (space ? 0.17f : 0.03f) * size + (previous && !isOperator(*previous) ? 0.12f : 0) * size;
            break;
        }
        case Type::Fraction:
            measure(*first, size * letters.fraction, letters);
            measure(*second, size * letters.fraction, letters);
            item.width = std::max(first->width, second->width) + 0.34f * size;
            item.ascent = AXIS * size + GAP * size + first->descent + first->ascent;
            item.descent = -AXIS * size + GAP * size + second->ascent + second->descent;
            break;
        case Type::Root:
            measure(*second, size, letters);
            if (first) measure(*first, size * 0.6f, letters);
            item.width = (first ? std::max(first->width - 0.1f * size, 0.0f) : 0) + 0.6f * size + second->width + 0.12f * size;
            item.ascent = std::max(second->ascent + 0.16f * size, first ? second->ascent * 0.45f + first->ascent + first->descent : 0);
            item.descent = second->descent;
            break;
        case Type::Script: {
            const float top = previous ? previous->ascent : ASCENT * size, bottom = previous ? previous->descent : DESCENT * size;
            item.width = 0;
            if (second) {
                measure(*second, smaller, letters);
                item.ascent = std::max(top - 0.27f * size, 0.22f * size + second->descent) + second->ascent;
            }
            if (first) {
                measure(*first, smaller, letters);
                item.descent = std::max(bottom - 0.05f * size, first->ascent - 0.4f * size) + first->descent;
            }
            for (const MathBlock* part : {first, second}) if (part) item.width = std::max(item.width, part->width);
            item.width += 0.07f * size;
            break;
        }
        case Type::Big: {
            measure(*first, size * 0.62f, letters);
            measure(*second, size * 0.62f, letters);
            const float symbol = letters.width(false, size * bigSize(item.text), isTall(item.text) ? glyph(item) : item.text);
            const float half = isTall(item.text) ? 0.62f * size * (isInt(item.text) ? 1.1f : 1) : 0.42f * size;
            if (isInt(item.text)) {
                item.width = symbol + 0.1f * size + std::max(first->width, second->width) + 0.12f * size;
                item.ascent = AXIS * size + half + second->ascent * 0.6f + second->descent;
                item.descent = -AXIS * size + half + first->ascent * 0.4f + first->descent;
            } else {
                const bool below = item.text == "lim";                       // with nothing above
                item.width = std::max({symbol, first->width, below ? 0 : second->width}) + 0.24f * size;
                item.ascent = AXIS * size + half + (below ? 0 : 0.06f * size + second->ascent + second->descent);
                item.descent = -AXIS * size + half + 0.06f * size + first->ascent + first->descent;
            }
            break;
        }
        case Type::Matrix: {
            const int cols = item.cols, rows = (int)item.cells.size() / cols;
            for (const auto& c : item.cells) measure(*c, size * 0.95f, letters);
            const Grid g = gridOf(item, size);
            item.width = 0.62f * size + 0.75f * size * (cols - 1);
            for (const float w : g.widths) item.width += w;
            float height = 0.24f * size * (rows - 1);
            for (int r = 0; r < rows; r++) height += g.ascents[r] + g.descents[r];
            // One row stays on the line, and the others around the height of the fraction bars
            item.ascent = (rows == 1 ? g.ascents[0] : height / 2 + AXIS * size) + 0.08f * size;
            item.descent = height + 0.16f * size - item.ascent;
            break;
        }
        case Type::Bracket:
            measure(*first, size, letters);
            item.width = first->width + (item.text == "|" ? 0.5f : item.text == "{" ? 0.86f : 0.66f) * size;
            item.ascent = first->ascent + 0.05f * size;
            item.descent = first->descent + 0.05f * size;
            break;
        }
        b.width += item.width;
        b.ascent = std::max(b.ascent, item.ascent);
        b.descent = std::max(b.descent, item.descent);
    }
}

void place(MathBlock& b, float x, float y) {
    b.x = x; b.y = y;
    const float size = b.size;
    for (const auto& pointer : b.items) {
        MathItem& item = *pointer;
        item.x = x;
        MathBlock *first = item.parts[0].get(), *second = item.parts[1].get();
        const float middle = x + item.width / 2, axis = y - AXIS * size;
        switch (item.type) {
        case Type::Fraction:
            place(*first, middle - first->width / 2, axis - GAP * size - first->descent);
            place(*second, middle - second->width / 2, axis + GAP * size + second->ascent);
            break;
        case Type::Root:
            place(*second, x + item.width - 0.12f * size - second->width, y);
            if (first) place(*first, x, y - second->ascent * 0.45f - first->descent);
            break;
        case Type::Script:
            if (second) place(*second, x + 0.03f * size, y - item.ascent + second->ascent);
            if (first) place(*first, x, y + item.descent - first->descent);
            break;
        case Type::Big:
            if (isInt(item.text)) {
                const float right = x + item.width - 0.12f * size - std::max(first->width, second->width);
                place(*second, right, y - item.ascent + second->ascent);
                place(*first, right - 0.12f * size, y + item.descent - first->descent);
            } else {
                place(*second, middle - 0.06f * size - second->width / 2, y - item.ascent + second->ascent);
                place(*first, middle - 0.06f * size - first->width / 2, y + item.descent - first->descent);
            }
            break;
        case Type::Matrix: {
            const Grid g = gridOf(item, size);
            const int cols = item.cols, rows = (int)item.cells.size() / cols;
            float top = y - item.ascent + 0.08f * size;
            for (int r = 0; r < rows; r++) {
                float left = x + 0.31f * size;
                for (int c = 0; c < cols; c++) {
                    MathBlock& b2 = *item.cells[(size_t)r * cols + c];
                    place(b2, left + (g.widths[c] - b2.width) / 2, top + g.ascents[r]);
                    left += g.widths[c] + 0.75f * size;
                }
                top += g.ascents[r] + g.descents[r] + 0.24f * size;
            }
            break;
        }
        case Type::Bracket: place(*first, middle - first->width / 2, y); break;
        default: break;
        }
        x += item.width;
    }
}

void paint(const MathBlock& b, const Letters& letters, Pen& pen, bool limits) {
    const float size = b.size, line = std::max(letters.thinnest, size * letters.thick);
    const float y = b.y, axis = y - AXIS * size;
    const bool above = b.parent && b.parent->type == Type::Big && b.parent->text != "int" && (isInt(b.parent->text) || b.parent->text == "lim") && b.parent->parts[1].get() == &b;    // of an integral over a region, or a limit
    if (b.items.empty() && b.parent && !above && (limits || b.parent->text != "int")) {         // a place to fill
        pen.empty({b.x + 1, y - b.ascent * 0.95f}, {b.x + b.width - 1, y + b.descent * 0.4f});
    }
    for (int i = 0; i < (int)b.items.size(); i++) {
        const MathItem& item = *b.items[i];
        const MathItem* previous = i ? b.items[i - 1].get() : nullptr;
        const float x = item.x;
        for (const auto& part : item.parts) if (part) paint(*part, letters, pen, limits);
        for (const auto& c : item.cells) paint(*c, letters, pen, limits);
        switch (item.type) {
        case Type::Symbol: {
            const std::string& t = item.text;
            const bool letter = isLetter(t);
            Piece piece = Piece::Text;
            if ((t[0] >= '0' && t[0] <= '9') || t == ".") piece = Piece::Number;
            else if (t == "\\pi" || t == "e" || t == "j") piece = Piece::Constant;
            else if (t == "x" || t == "y" || t == "z") piece = Piece::Variable;
            else if (isOperator(item) && t != "," && t != ":") piece = Piece::Operator;
            const bool subscript = b.parent && b.parent->type == Type::Script && b.parent->parts[0].get() == &b;
            pen.text(letter, size, {x + signSpace(b, i) * size, y}, subscript && letter ? Piece::Text : piece, glyph(item));
            break;
        }
        case Type::Word:
            pen.text(false, size, {x + (previous && !isOperator(*previous) ? 0.12f * size : 0), y}, Piece::Function, item.text);
            break;
        case Type::Fraction:
            pen.line({{x + 0.06f * size, axis}, {x + item.width - 0.06f * size, axis}}, Piece::Operator, line, false);
            break;
        case Type::Root: {
            const MathBlock& inside = *item.parts[1];
            const float start = inside.x - 0.56f * size, top = y - inside.ascent - 0.08f * size, bottom = y + inside.descent * 0.7f;
            pen.line({{start, y - 0.2f * size}, {start + 0.13f * size, y - 0.27f * size}, {start + 0.28f * size, bottom},
                                     {start + 0.5f * size, top}, {inside.x + inside.width + 0.06f * size, top}}, Piece::Function, line, false);
            break;
        }
        case Type::Big: {
            const float big = size * bigSize(item.text);
            const std::string s = isTall(item.text) ? glyph(item) : item.text;
            const float width = letters.width(false, big, s);
            const float left = isInt(item.text) ? x + 0.04f * size : x + (item.width - 0.12f * size - width) / 2;
            float baseline = y;
            if (isTall(item.text)) { const glm::vec2 e = letters.extent(big, s); baseline = axis - (e.x + e.y) / 2; }        // the middle of the symbol at the height of the fraction bars
            pen.text(false, big, {left, baseline}, Piece::Keyword, s);
            break;
        }
        case Type::Matrix: {
            const float top = y - item.ascent + 0.02f * size, bottom = y + item.descent - 0.02f * size, arm = 0.13f * size, edge = 0.1f * size;
            for (const auto& [outside, inner] : {std::pair{x + edge, x + edge + arm}, std::pair{x + item.width - edge, x + item.width - edge - arm}}) {
                pen.line({{inner, top}, {outside, top}, {outside, bottom}, {inner, bottom}}, Piece::Text, line, false);
            }
            break;
        }
        case Type::Bracket: {
            const MathBlock& inside = *item.parts[0];
            const float top = y - inside.ascent - 0.03f * size, bottom = y + inside.descent + 0.03f * size;
            const float edge = (item.text == "|" ? 0.17f : 0.1f) * size, bend = 0.17f * size, right = x + item.width;
            if (item.text == "|") {
                pen.line({{x + edge, top}, {x + edge, bottom}}, Piece::Text, line, false);
                pen.line({{right - edge, top}, {right - edge, bottom}}, Piece::Text, line, item.open);
            } else if (item.text == "{") {
                const auto brace = [&](float outside, float inner, bool faded) {
                    const float spine = outside + 0.45f * (inner - outside), middle = (top + bottom) / 2, r = std::min(0.2f * size, (bottom - top) / 4);
                    std::vector<glm::vec2> points;
                    const auto bend = [&](glm::vec2 a, glm::vec2 b, glm::vec2 c) { for (int k = 0; k <= 8; k++) { const float s = k / 8.0f; points.push_back(a * ((1 - s) * (1 - s)) + b * (2 * s * (1 - s)) + c * (s * s)); } };
                    bend({inner, top}, {spine, top}, {spine, top + r});
                    bend({spine, middle - r}, {spine, middle}, {outside, middle});
                    bend({outside, middle}, {spine, middle}, {spine, middle + r});
                    bend({spine, bottom - r}, {spine, bottom}, {inner, bottom});
                    pen.line(points, Piece::Text, line * 1.15f, faded);
                };
                brace(x + 0.17f * size, x + 0.37f * size, false);
                brace(right - 0.17f * size, right - 0.37f * size, item.open);
            } else {
                const auto curve = [&](float outside, float inner, bool faded) {
                    const float third = (bottom - top) * 0.3f;
                    const glm::vec2 p[] = {{inner, top}, {outside, top + third}, {outside, bottom - third}, {inner, bottom}};
                    std::vector<glm::vec2> points;
                    for (int k = 0; k <= 16; k++) { const float s = k / 16.0f, u = 1 - s; points.push_back(p[0] * (u * u * u) + p[1] * (3 * s * u * u) + p[2] * (3 * s * s * u) + p[3] * (s * s * s)); }
                    pen.line(points, Piece::Text, line * 1.15f, faded);
                };
                if (!pen.bracket({x, y}, top, bottom, size, false)) curve(x + edge - 0.04f * size, x + edge + bend, false);
                if (!pen.bracket({right, y}, top, bottom, size, true)) curve(right - edge + 0.04f * size, right - edge - bend, item.open);
            }
            break;
        }
        case Type::Script: break;
        }
    }
}

} // namespace

void layout(MathField& field, float size, const Letters& letters) {
    measure(field.root(), size, letters);
    place(field.root(), 0, 0);
}

void paint(const MathField& field, const Letters& letters, Pen& pen, bool limits) {
    paint(const_cast<MathField&>(field).root(), letters, pen, limits);
}

} // namespace formula
