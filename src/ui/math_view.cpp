#include "ui/math_view.h"
#include "language/expression.h"
#include "imgui_internal.h"

#include <algorithm>
#include <cmath>

using Type = MathItem::Type;

namespace {

// All these are multiples of the size of the letters
const float AXIS = 0.24f;                      // height of the minus sign and of the fraction bars
const float ASCENT = 0.66f, DESCENT = 0.2f;    // of a row with only letters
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

float textWidth(ImFont* font, float size, const std::string& text) { return font->CalcTextSizeA(size, FLT_MAX, 0, text.c_str()).x; }
// AddText receives the top of the line, not the baseline
void text(ImDrawList* list, ImFont* font, float size, float x, float baseline, ImU32 color, const std::string& s) {
    list->AddText(font, size, {x, std::round(baseline - font->GetFontBaked(size)->Ascent)}, color, s.c_str());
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

} // namespace

void MathView::measure(MathBlock& b, float size) const {
    b.size = size;
    b.width = 0; b.ascent = ASCENT * size; b.descent = DESCENT * size;
    if (b.items.empty() && b.parent) b.width = EMPTY * size;
    const float smaller = std::max(size * 0.7f, 9.0f);
    for (int i = 0; i < (int)b.items.size(); i++) {
        MathItem& item = *b.items[i];
        const MathItem* previous = i ? b.items[i - 1].get() : nullptr;
        const MathItem* next = i + 1 < (int)b.items.size() ? b.items[i + 1].get() : nullptr;
        item.ascent = ASCENT * size; item.descent = DESCENT * size;
        MathBlock *first = item.parts[0].get(), *second = item.parts[1].get();
        switch (item.type) {
        case Type::Symbol:
            item.width = textWidth(isLetter(item.text) ? italic : regular, size, glyph(item)) + 2 * signSpace(b, i) * size;
            if (isLetter(item.text)) item.width += 0.03f * size;
            if (item.text == "," || item.text == ":") item.width += 0.18f * size;
            break;
        case Type::Word: {
            const bool space = next && next->type != Type::Bracket && next->type != Type::Script && !isOperator(*next);
            item.width = textWidth(regular, size, item.text) + (space ? 0.17f : 0.03f) * size + (previous && !isOperator(*previous) ? 0.12f : 0) * size;
            break;
        }
        case Type::Fraction:
            measure(*first, size * 0.88f);
            measure(*second, size * 0.88f);
            item.width = std::max(first->width, second->width) + 0.34f * size;
            item.ascent = AXIS * size + GAP * size + first->descent + first->ascent;
            item.descent = -AXIS * size + GAP * size + second->ascent + second->descent;
            break;
        case Type::Root:
            measure(*second, size);
            if (first) measure(*first, size * 0.6f);
            item.width = (first ? std::max(first->width - 0.1f * size, 0.0f) : 0) + 0.6f * size + second->width + 0.12f * size;
            item.ascent = std::max(second->ascent + 0.16f * size, first ? second->ascent * 0.45f + first->ascent + first->descent : 0);
            item.descent = second->descent;
            break;
        case Type::Script: {
            const float top = previous ? previous->ascent : ASCENT * size, bottom = previous ? previous->descent : DESCENT * size;
            item.width = 0;
            if (second) {
                measure(*second, smaller);
                item.ascent = std::max(top - 0.27f * size, 0.22f * size + second->descent) + second->ascent;
            }
            if (first) {
                measure(*first, smaller);
                item.descent = std::max(bottom - 0.05f * size, first->ascent - 0.4f * size) + first->descent;
            }
            for (const MathBlock* part : {first, second}) if (part) item.width = std::max(item.width, part->width);
            item.width += 0.07f * size;
            break;
        }
        case Type::Big: {
            measure(*first, size * 0.62f);
            measure(*second, size * 0.62f);
            const float symbol = textWidth(regular, size * bigSize(item.text), isTall(item.text) ? glyph(item) : item.text);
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
            for (const auto& c : item.cells) measure(*c, size * 0.95f);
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
            measure(*first, size);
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

void MathView::place(MathBlock& b, float x, float y) const {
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

void MathView::layout(MathField& field, float size) const {
    measure(field.root(), size);
    place(field.root(), 0, 0);
}

void MathView::paint(ImDrawList* list, const MathBlock& b, ImVec2 o, float alpha) const {
    const float size = b.size, line = std::max(1.0f, size * 0.055f);
    auto color = [&](Piece piece) {
        const glm::vec3 c = colored ? theme->syntax[(int)piece] : theme->text;
        return ImGui::GetColorU32(ImVec4(c.r, c.g, c.b, alpha));
    };
    const float y = o.y + b.y, axis = y - AXIS * size;
    const bool above = b.parent && b.parent->type == Type::Big && b.parent->text != "int" && (isInt(b.parent->text) || b.parent->text == "lim") && b.parent->parts[1].get() == &b;    // of an integral over a region, or a limit
    if (b.items.empty() && b.parent && !above && (limits || b.parent->text != "int")) {         // a place to fill
        const glm::vec3 c = theme->dimText;
        list->AddRect({o.x + b.x + 1, y - b.ascent * 0.95f}, {o.x + b.x + b.width - 1, y + b.descent * 0.4f},
                      ImGui::GetColorU32(ImVec4(c.r, c.g, c.b, 0.6f * alpha)), 2);
    }
    for (int i = 0; i < (int)b.items.size(); i++) {
        const MathItem& item = *b.items[i];
        const MathItem* previous = i ? b.items[i - 1].get() : nullptr;
        const float x = o.x + item.x;
        for (const auto& part : item.parts) if (part) paint(list, *part, o, alpha);
        for (const auto& c : item.cells) paint(list, *c, o, alpha);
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
            text(list, letter ? italic : regular, size, x + signSpace(b, i) * size, y, color(subscript && letter ? Piece::Text : piece), glyph(item));
            break;
        }
        case Type::Word:
            text(list, regular, size, x + (previous && !isOperator(*previous) ? 0.12f * size : 0), y, color(Piece::Function), item.text);
            break;
        case Type::Fraction:
            list->AddLine({x + 0.06f * size, axis}, {x + item.width - 0.06f * size, axis}, color(Piece::Operator), line);
            break;
        case Type::Root: {
            const MathBlock& inside = *item.parts[1];
            const float start = o.x + inside.x - 0.56f * size, top = y - inside.ascent - 0.08f * size, bottom = y + inside.descent * 0.7f;
            const ImVec2 points[] = {{start, y - 0.2f * size}, {start + 0.13f * size, y - 0.27f * size}, {start + 0.28f * size, bottom},
                                     {start + 0.5f * size, top}, {o.x + inside.x + inside.width + 0.06f * size, top}};
            list->AddPolyline(points, 5, color(Piece::Function), 0, line);
            break;
        }
        case Type::Big: {
            const float big = size * bigSize(item.text);
            const std::string s = isTall(item.text) ? glyph(item) : item.text;
            const float width = textWidth(regular, big, s);
            const float left = isInt(item.text) ? x + 0.04f * size : x + (item.width - 0.12f * size - width) / 2;
            float baseline = y;
            if (isTall(item.text)) {           // the middle of the symbol at the height of the fraction bars
                unsigned character = 0;
                ImTextCharFromUtf8(&character, s.c_str(), nullptr);
                const ImFontBaked* baked = regular->GetFontBaked(big);
                const ImFontGlyph* g = const_cast<ImFontBaked*>(baked)->FindGlyph((ImWchar)character);
                baseline = axis - (g->Y0 + g->Y1) / 2 + baked->Ascent;
            }
            text(list, regular, big, left, baseline, color(Piece::Keyword), s);
            break;
        }
        case Type::Matrix: {
            const float top = y - item.ascent + 0.02f * size, bottom = y + item.descent - 0.02f * size, arm = 0.13f * size, edge = 0.1f * size;
            for (const auto& [outside, inner] : {std::pair{x + edge, x + edge + arm}, std::pair{x + item.width - edge, x + item.width - edge - arm}}) {
                const ImVec2 points[] = {{inner, top}, {outside, top}, {outside, bottom}, {inner, bottom}};
                list->AddPolyline(points, 4, color(Piece::Text), 0, line);
            }
            break;
        }
        case Type::Bracket: {
            const MathBlock& inside = *item.parts[0];
            const float top = y - inside.ascent - 0.03f * size, bottom = y + inside.descent + 0.03f * size;
            const float edge = (item.text == "|" ? 0.17f : 0.1f) * size, bend = 0.17f * size, right = x + item.width;
            const ImU32 c = color(Piece::Text), closing = item.open ? ImGui::GetColorU32(ImVec4(theme->text.r, theme->text.g, theme->text.b, 0.35f * alpha)) : c;
            if (item.text == "|") {
                list->AddLine({x + edge, top}, {x + edge, bottom}, c, line);
                list->AddLine({right - edge, top}, {right - edge, bottom}, closing, line);
            } else if (item.text == "{") {
                auto brace = [&](float outside, float inner, ImU32 k) {
                    const float spine = outside + 0.45f * (inner - outside), middle = (top + bottom) / 2, r = std::min(0.2f * size, (bottom - top) / 4);
                    list->PathLineTo({inner, top});
                    list->PathBezierQuadraticCurveTo({spine, top}, {spine, top + r});
                    list->PathLineTo({spine, middle - r});
                    list->PathBezierQuadraticCurveTo({spine, middle}, {outside, middle});
                    list->PathBezierQuadraticCurveTo({spine, middle}, {spine, middle + r});
                    list->PathLineTo({spine, bottom - r});
                    list->PathBezierQuadraticCurveTo({spine, bottom}, {inner, bottom});
                    list->PathStroke(k, 0, line * 1.15f);
                };
                brace(x + 0.17f * size, x + 0.37f * size, c);
                brace(right - 0.17f * size, right - 0.37f * size, closing);
            } else {
                auto curve = [&](float outside, float inner, ImU32 k) {
                    const float third = (bottom - top) * 0.3f;
                    list->AddBezierCubic({inner, top}, {outside, top + third}, {outside, bottom - third}, {inner, bottom}, k, line * 1.15f);
                };
                curve(x + edge - 0.04f * size, x + edge + bend, c);
                curve(right - edge + 0.04f * size, right - edge - bend, closing);
            }
            break;
        }
        case Type::Script: break;
        }
    }
}

void MathView::draw(ImDrawList* list, const MathField& field, ImVec2 position, float alpha) const {
    paint(list, const_cast<MathField&>(field).root(), position, alpha);
}

float MathView::cursorX(const MathCursor& c) {
    const MathBlock& b = *c.block;
    if (b.items.empty()) return b.parent ? b.x + b.width / 2 : b.x;
    if (c.at < (int)b.items.size()) return b.items[c.at]->x;
    return b.items.back()->x + b.items.back()->width;
}

void MathView::drawCursor(ImDrawList* list, const MathField& field, ImVec2 o, ImU32 color, float width) const {
    const MathCursor c = field.cursor();
    const float x = std::round(o.x + cursorX(c)), y = o.y + c.block->y, size = c.block->size;
    list->AddRectFilled({x - width / 2, y - ASCENT * 1.12f * size}, {x + width / 2, y + DESCENT * 1.1f * size}, color);
}

void MathView::drawSelection(ImDrawList* list, const MathField& field, ImVec2 o, ImU32 color) const {
    MathBlock* b; int first, last;
    if (!field.selection(b, first, last)) return;
    const float x = b->items[first]->x, end = b->items[last - 1]->x + b->items[last - 1]->width;
    list->AddRectFilled({o.x + x, o.y + b->y - b->ascent * 1.05f}, {o.x + end, o.y + b->y + b->descent * 1.05f}, color, 2);
}

MathCursor MathView::hit(MathField& field, ImVec2 p) {
    MathBlock* b = &field.root();
    for (;;) {
        MathBlock* inside = nullptr;
        for (const auto& item : b->items) {
            if (p.x < item->x || p.x >= item->x + item->width) continue;
            float nearest = FLT_MAX;
            if (item->type == Type::Matrix && p.x > item->x + 0.2f * b->size && p.x < item->x + item->width - 0.2f * b->size) for (const auto& c : item->cells) {
                const float dx = p.x < c->x ? c->x - p.x : std::max(p.x - c->x - c->width, 0.0f), top = c->y - c->ascent, bottom = c->y + c->descent;
                const float distance = std::hypot(dx, p.y < top ? top - p.y : p.y > bottom ? p.y - bottom : 0);
                if (distance < nearest) { nearest = distance; inside = c.get(); }
            }
            for (const auto& part : item->parts) {
                if (!part) continue;
                // A click beside a fraction or a bracket leaves the cursor out of it
                const float margin = item->type == Type::Big || item->type == Type::Script ? item->width : 0.1f * b->size;
                if (p.x < part->x - margin && item->type != Type::Fraction) continue;
                if (p.x > part->x + part->width + margin && item->type != Type::Fraction) continue;
                const float top = part->y - part->ascent, bottom = part->y + part->descent;
                const float distance = p.y < top ? top - p.y : p.y > bottom ? p.y - bottom : 0;
                if (distance < nearest) { nearest = distance; inside = part.get(); }
            }
        }
        if (!inside) break;
        b = inside;
    }
    int at = 0;
    while (at < (int)b->items.size() && p.x > b->items[at]->x + b->items[at]->width / 2) at++;
    return {b, at};
}
