#shader vertex
#version 330 core
// The curve is drawn in strips of 8 pixels along its axis, each one only as tall as the
// curve inside it. So the empty part of the screen costs nothing.
uniform sampler2D u_samples;   // see Samples.shader
uniform vec2 u_halfSize;
uniform vec2 u_center;
uniform float u_step;
uniform vec2 u_pixel;
uniform int u_count;
uniform float u_first;         // sample at the center of the screen
uniform float u_width;
uniform int u_kind;
uniform int u_inequality;
out vec2 vOffset;

const float STRIP = 8.0;

void main() {
    vec2 size = u_kind == 0 ? u_halfSize : u_halfSize.yx;          // along the axis, and across
    vec2 pixel = u_kind == 0 ? u_pixel : u_pixel.yx;
    float half_ = size.x / pixel.x, tall = size.y / pixel.y;
    float start = float(gl_InstanceID) * STRIP - half_, end = min(start + STRIP, half_);
    float low = -tall, high = tall;
    if (u_inequality == 0) {
        float reach = u_width * 0.5 + 1.0, spacing = u_step / pixel.x, across = u_kind == 0 ? u_center.y : u_center.x;
        int first = max(int(floor((start - reach) / spacing + u_first)), 0);
        int last = min(int(ceil((end + reach) / spacing + u_first)), u_count - 1);
        low = 1e6; high = -1e6;
        vec2 a = texelFetch(u_samples, ivec2(first, 0), 0).xy;
        for (int i = first; i < last; i++) {
            vec2 b = texelFetch(u_samples, ivec2(i + 1, 0), 0).xy;
            if (a.y < 0.5) {
                vec2 v = clamp((vec2(a.x, b.x) - across) / pixel.y, -1e5, 1e5);
                low = min(low, min(v.x, v.y)); high = max(high, max(v.x, v.y));
            }
            a = b;
        }
        low = max(low - reach - 1.0, -tall); high = min(high + reach + 1.0, tall);
    }
    vec2 p = vec2((gl_VertexID & 1) == 0 ? start : end, (gl_VertexID & 2) == 0 ? low : high);
    if (low >= high) p = vec2(0.0);                                 // nothing in this strip
    if (u_kind != 0) p = p.yx;
    vOffset = p * u_pixel;
    gl_Position = vec4(vOffset / u_halfSize, 0.0, 1.0);
}

#shader fragment
#version 330 core
in vec2 vOffset;
out vec4 FragColor;

uniform sampler2D u_samples;   // see Samples.shader
uniform vec2 u_center;
uniform float u_step;          // between samples, in units of the graph
uniform vec2 u_pixel;
uniform int u_count;
uniform float u_first;
uniform float u_width;         // of the line, in pixels
uniform float u_opacity;       // of the filled region
uniform float u_line;          // opacity of the line
uniform vec3 u_color;
uniform int u_kind;            // 0: y = f(x), 1: x = f(y)
uniform int u_inequality;      // -1: fill where F < 0, 1: where F > 0

//PAINT

bool bad(float a) { return (floatBitsToUint(a) & 0x7f800000u) == 0x7f800000u; }
bool isNaN(float a) { return (floatBitsToUint(a) & 0x7fffffffu) > 0x7f800000u; }

void main() {
    float along = u_kind == 0 ? vOffset.x : vOffset.y;
    float across = u_kind == 0 ? u_center.y + vOffset.y : u_center.x + vOffset.x;
    vec2 pixel = u_kind == 0 ? u_pixel : u_pixel.yx;   // along the axis, and across
    float s = along / u_step + u_first;
    if (s < -1.0 || s > float(u_count)) discard;       // not calculated yet
    float spacing = u_step / pixel.x;                  // pixels between samples
    float reach = u_width * 0.5 + 1.0;

    // Distance in pixels to the segments between samples. It does not depend on
    // the slope, so steep curves are continuous.
    float d = 1e6;
    int first = max(int(floor(s - reach / spacing)), 0), last = min(int(ceil(s + reach / spacing)), u_count - 1);
    vec2 a = texelFetch(u_samples, ivec2(first, 0), 0).xy;
    for (int i = first; i < last; i++) {
        vec2 b = texelFetch(u_samples, ivec2(i + 1, 0), 0).xy;
        if (a.y < 0.5) {
            vec2 A = clamp(vec2((float(i) - s) * spacing, (a.x - across) / pixel.y), -1e5, 1e5);
            vec2 B = clamp(vec2((float(i + 1) - s) * spacing, (b.x - across) / pixel.y), -1e5, 1e5);
            vec2 D = B - A;
            d = min(d, length(A + clamp(-dot(A, D) / max(dot(D, D), 1e-12), 0.0, 1.0) * D));
        }
        a = b;
    }
    float alpha = (1.0 - smoothstep(reach - 1.6, reach - 0.4, d)) * u_line;

    if (u_inequality != 0) {
        int i = clamp(int(floor(s)), 0, u_count - 2);
        vec2 p = texelFetch(u_samples, ivec2(i, 0), 0).xy;
        float next = texelFetch(u_samples, ivec2(i + 1, 0), 0).x, t = s - float(i);
        float f = p.y > 0.5 ? (t < 0.5 ? p.x : next) : mix(p.x, next, t);
        float value = across - f;
        if (!isNaN(value) && value * float(u_inequality) > 0.0) alpha = max(alpha, u_opacity);
    }
    if (alpha <= 0.0) discard;
    FragColor = vec4(paint(vec3(u_kind == 0 ? vec2(u_center.x + vOffset.x, across) : vec2(across, u_center.y + vOffset.y), 0.0)), alpha);
}
