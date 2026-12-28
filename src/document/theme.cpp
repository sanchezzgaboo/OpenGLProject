// The colors of each theme
#include "document/theme.h"

#include <algorithm>

const char* const THEME_NAMES[THEME_COUNT] = {"One Dark", "One Light", "White", "Black"};

glm::vec3 fromHex(int c) { return glm::vec3((c >> 16) & 255, (c >> 8) & 255, c & 255) / 255.0f; }
int toHex(glm::vec3 c) {
    const glm::ivec3 v = glm::ivec3(glm::clamp(c, 0.0f, 1.0f) * 255.0f + 0.5f);
    return v.r << 16 | v.g << 8 | v.b;
}

static Theme make(bool dark, std::initializer_list<int> graph, std::initializer_list<int> palette,
                  std::initializer_list<int> interface_, std::initializer_list<int> syntax) {
    Theme t{};
    std::transform(graph.begin(), graph.end(), t.graph, fromHex);
    std::transform(palette.begin(), palette.end(), t.palette, fromHex);
    std::transform(syntax.begin(), syntax.end(), t.syntax, fromHex);
    glm::vec3* const targets[] = {&t.panel, &t.window, &t.field, &t.fieldHovered, &t.border, &t.title, &t.text, &t.dimText, &t.error};
    size_t i = 0;
    for (const int c : interface_) *targets[i++] = fromHex(c);
    t.dark = dark;
    return t;
}

// One Dark and One Light use the colors of the themes of the Atom editor
const Theme& baseTheme(int index) {
    static const Theme themes[THEME_COUNT] = {
        make(true, {0x282C34, 0x2E333D, 0x3E4451, 0x828997, 0xABB2BF},
             {0x61AFEF, 0xE06C75, 0x98C379, 0xC678DD, 0xD19A66, 0x56B6C2, 0xE5C07B},
             {0x21252B, 0x282C34, 0x1B1D23, 0x323842, 0x181A1F, 0xD7DAE0, 0xABB2BF, 0x828997, 0xE06C75},
             {0xABB2BF, 0xD19A66, 0x61AFEF, 0xC678DD, 0xE5C07B, 0xE06C75, 0x56B6C2}),
        make(false, {0xFAFAFA, 0xEFEFF0, 0xD4D4D6, 0x696C77, 0x505259},
             {0x4078F2, 0xE45649, 0x50A14F, 0xA626A4, 0xB76B01, 0x0184BC, 0x383A42},
             {0xEAEAEB, 0xF4F4F4, 0xFFFFFF, 0xDFDFE1, 0xDBDBDC, 0x232324, 0x383A42, 0x696C77, 0xCA3B2E},
             {0x383A42, 0x986801, 0x4078F2, 0xA626A4, 0x986801, 0xCA3B2E, 0x0184BC}),
        make(false, {0xFFFFFF, 0xEBEBED, 0xC7C7CC, 0x404045, 0x404045},
             {0x257DE0, 0xC74440, 0x008A33, 0x6A4CE2, 0xF47230, 0x008F99, 0x2E2E33},
             {0xFAFAFB, 0xFFFFFF, 0xEBECF0, 0xE0E3EB, 0xC7C7CC, 0x212429, 0x212429, 0x6A6D75, 0xC74440},
             {0x212429, 0x9A5B00, 0x1A62B8, 0x6A4CE2, 0x9A5B00, 0xC74440, 0x00737B}),
        make(true, {0x000000, 0x161616, 0x363636, 0xC8C8C8, 0xE0E0E0},
             {0x549EF5, 0xF06B66, 0x42C26B, 0xA38FFA, 0xFA944D, 0x33C7CC, 0xF0F0F0},
             {0x0C0C0C, 0x141414, 0x222222, 0x303030, 0x3A3A3A, 0xFFFFFF, 0xE8E8E8, 0xA0A0A0, 0xF06B66},
             {0xE8E8E8, 0xFA944D, 0x549EF5, 0xA38FFA, 0xF0C050, 0xF06B66, 0x33C7CC}),
    };
    return themes[index];
}

Theme currentTheme(const Settings& s) {
    Theme t = baseTheme(s.theme);
    for (int i = 0; i < THEME_COLORS; i++) if (s.colors[i] >= 0) t.graph[i] = fromHex(s.colors[i]);
    for (int i = 0; i < PALETTE_SIZE; i++) if (s.colors[THEME_COLORS + i] >= 0) t.palette[i] = fromHex(s.colors[THEME_COLORS + i]);
    return t;
}
