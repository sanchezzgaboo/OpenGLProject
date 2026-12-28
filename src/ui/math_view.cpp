// The formulas in the window: their letters are the ones of Dear ImGui, and also the cursor and the clicks. The places are of
// document/math_layout.h
#include "ui/math_view.h"
#include "document/math_layout.h"
#include "imgui_internal.h"

#include <algorithm>
#include <cmath>

using Type = MathItem::Type;
using formula::ASCENT, formula::DESCENT;

namespace {

struct WindowLetters : formula::Letters {
    ImFont *regular, *italic;
    WindowLetters(ImFont* r, ImFont* i) : regular(r), italic(i) { smallest = 9; }
    float width(bool leaning, float size, const std::string& text) const override { return (leaning ? italic : regular)->CalcTextSizeA(size, FLT_MAX, 0, text.c_str()).x; }
    glm::vec2 extent(float size, const std::string& symbol) const override {
        unsigned character = 0;
        ImTextCharFromUtf8(&character, symbol.c_str(), nullptr);
        ImFontBaked* baked = regular->GetFontBaked(size);
        const ImFontGlyph* g = baked->FindGlyph((ImWchar)character);
        return {g->Y0 - baked->Ascent, g->Y1 - baked->Ascent};
    }
};

struct WindowPen : formula::Pen {
    ImDrawList* list;
    const MathView& view;
    ImVec2 origin;
    float alpha;
    WindowPen(ImDrawList* l, const MathView& v, ImVec2 o, float a) : list(l), view(v), origin(o), alpha(a) {}
    ImU32 ink(glm::vec3 c, float part = 1) const { return ImGui::GetColorU32(ImVec4(c.r, c.g, c.b, alpha * part)); }
    ImU32 ink(Piece p) const { return ink(view.colored ? view.theme->syntax[(int)p] : view.theme->text); }
    void text(bool leaning, float size, glm::vec2 at, Piece piece, const std::string& s) override {
        ImFont* font = leaning ? view.italic : view.regular;
        // AddText receives the top of the line, not the baseline
        list->AddText(font, size, {origin.x + at.x, std::round(origin.y + at.y - font->GetFontBaked(size)->Ascent)}, ink(piece), s.c_str());
    }
    void line(const std::vector<glm::vec2>& points, Piece piece, float width, bool faded) override {
        for (const glm::vec2& p : points) list->PathLineTo({origin.x + p.x, origin.y + p.y});
        list->PathStroke(faded ? ink(view.theme->text, 0.35f) : ink(piece), 0, width);
    }
    void empty(glm::vec2 a, glm::vec2 b) override { if (view.limits) list->AddRect({origin.x + a.x, origin.y + a.y}, {origin.x + b.x, origin.y + b.y}, ink(view.theme->dimText, 0.6f), 2); }
};

} // namespace

void MathView::layout(MathField& field, float size) const { formula::layout(field, size, WindowLetters(regular, italic)); }

void MathView::draw(ImDrawList* list, const MathField& field, ImVec2 position, float alpha) const {
    WindowPen pen(list, *this, position, alpha);
    formula::paint(field, WindowLetters(regular, italic), pen, limits);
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
