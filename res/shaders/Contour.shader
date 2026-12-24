#shader vertex
#version 330 core
layout (location = 0) in vec2 aPos;
layout (location = 1) in vec4 aTile;   // corner and size in pixels, and 1 when all of it is filled

uniform vec2 u_halfSize;
uniform vec2 u_pixels;                 // size of the graph
out vec2 vOffset;
flat out float vFilled;

// Only the tiles that can have part of the graph, see Regions
void main() {
    vec2 p = 2.0 * min(aTile.xy + (aPos * 0.5 + 0.5) * aTile.z, u_pixels) / u_pixels - 1.0;
    vOffset = p * u_halfSize;
    vFilled = aTile.w;
    gl_Position = vec4(p, 0.0, 1.0);
}

#shader fragment
#version 330 core
in vec2 vOffset;
flat in float vFilled;
out vec4 FragColor;

uniform vec2 u_center;
uniform vec2 u_pixel;
uniform float u_width;     // of the line, in pixels
uniform vec3 u_color;
uniform float u_line;      // opacity of the line
uniform int u_raw;         // 1: only the values of F, see dashes.h
uniform float u_opacity;   // of the filled region
uniform int u_inequality;  // -1: fill where F < 0, 1: where F > 0

//FUNCTIONS
//PAINT

// With many terms, u_stored is 1 and Values.shader calculated F once for each pixel
uniform int u_stored;
uniform sampler2D u_values;
uniform vec2 u_storedCenter;           // of the texture, from the center of the graph
uniform vec2 u_storedHalf;
float implicitF(vec2 p) {
    if (u_stored == 1) {
        vec2 place = (p - u_center - u_storedCenter) / u_storedHalf * 0.5;
        if (max(abs(place.x), abs(place.y)) > 0.505) return m_nan();     // not calculated yet
        return textureLod(u_values, place + 0.5, 0.0).x;
    }
    return F(p.x, p.y, 0.0);
}

// Distance in pixels to F = 0, estimated with the slope of F
float distanceToImplicit(vec2 p, float value) {
    if (m_bad(value)) return 1e6;
    vec2 h = 0.5 * u_pixel;
    vec2 g = vec2(implicitF(p + vec2(h.x, 0.0)) - implicitF(p - vec2(h.x, 0.0)),
                  implicitF(p + vec2(0.0, h.y)) - implicitF(p - vec2(0.0, h.y)));  // change in one pixel
    float slope = dot(g, g);
    if (value == 0.0) return 0.0;
    if (m_bad(slope) || slope == 0.0) return 1e6;
    float d = abs(value) / sqrt(slope);
    if (d > u_width + 2.0) return d;
    // At a pole, such as y = 1/x written as x = 1/y, F does not decrease when moving to the estimated point
    float next = implicitF(p - value * g / slope * u_pixel);
    if (m_bad(next) || abs(next) > 0.35 * abs(value) + 0.1 * sqrt(slope)) return 1e6;
    // Where F touches zero without crossing it the estimate is 2 or 3 times too short
    float ratio = min(abs(next / value), 0.35);
    return d * (1.0 + 24.0 * ratio * ratio);
}

void main() {
    vec2 p = u_center + vOffset;
    if (u_raw == 1) { FragColor = vec4(implicitF(p)); return; }
    if (vFilled > 0.5) { FragColor = vec4(paint(vec3(p, 0.0)), u_opacity); return; }
    float value = implicitF(p), d = distanceToImplicit(p, value);
    float half_ = u_width * 0.5;
    float alpha = (1.0 - smoothstep(half_ - 0.6, half_ + 0.6, d)) * u_line;
    if (u_inequality != 0 && !m_isnan(value) && value * float(u_inequality) > 0.0) alpha = max(alpha, u_opacity);
    if (alpha <= 0.0) discard;
    FragColor = vec4(paint(vec3(p, 0.0)), alpha);
}
