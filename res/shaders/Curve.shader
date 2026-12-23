#shader vertex
#version 330 core
layout (location = 0) in vec2 aPos;

uniform vec2 u_halfSize;
out vec2 vOffset;

void main() {
    vOffset = aPos * u_halfSize;
    gl_Position = vec4(aPos, 0.0, 1.0);
}

#shader fragment
#version 330 core
in vec2 vOffset;
out vec4 FragColor;

uniform sampler2D u_samples;   // see Samples.shader
uniform vec2 u_center;
uniform float u_step;          // between samples, in units of the graph
uniform float u_pixel;
uniform int u_count;
uniform float u_width;         // of the line, in pixels
uniform float u_opacity;       // of the filled region
uniform vec3 u_color;
uniform int u_kind;            // 0: y = f(x), 1: x = f(y)
uniform int u_inequality;      // -1: fill where F < 0, 1: where F > 0

bool bad(float a) { return (floatBitsToUint(a) & 0x7f800000u) == 0x7f800000u; }
bool isNaN(float a) { return (floatBitsToUint(a) & 0x7fffffffu) > 0x7f800000u; }

void main() {
    float along = u_kind == 0 ? vOffset.x : vOffset.y;
    float across = u_kind == 0 ? u_center.y + vOffset.y : u_center.x + vOffset.x;
    float s = along / u_step + 0.5 * float(u_count);
    float spacing = u_step / u_pixel;                  // pixels between samples
    float reach = u_width * 0.5 + 1.0;

    // Distance in pixels to the segments between samples. It does not depend on
    // the slope, so steep curves are continuous.
    float d = 1e6;
    int first = max(int(floor(s - reach / spacing)), 0), last = min(int(ceil(s + reach / spacing)), u_count - 1);
    vec2 a = texelFetch(u_samples, ivec2(first, 0), 0).xy;
    for (int i = first; i < last; i++) {
        vec2 b = texelFetch(u_samples, ivec2(i + 1, 0), 0).xy;
        if (a.y < 0.5) {
            vec2 A = clamp(vec2((float(i) - s) * spacing, (a.x - across) / u_pixel), -1e5, 1e5);
            vec2 B = clamp(vec2((float(i + 1) - s) * spacing, (b.x - across) / u_pixel), -1e5, 1e5);
            vec2 D = B - A;
            d = min(d, length(A + clamp(-dot(A, D) / max(dot(D, D), 1e-12), 0.0, 1.0) * D));
        }
        a = b;
    }
    float alpha = 1.0 - smoothstep(reach - 1.6, reach - 0.4, d);

    if (u_inequality != 0) {
        int i = clamp(int(floor(s)), 0, u_count - 2);
        vec2 p = texelFetch(u_samples, ivec2(i, 0), 0).xy;
        float next = texelFetch(u_samples, ivec2(i + 1, 0), 0).x, t = s - float(i);
        float f = p.y > 0.5 ? (t < 0.5 ? p.x : next) : mix(p.x, next, t);
        float value = across - f;
        if (!isNaN(value) && value * float(u_inequality) > 0.0) alpha = max(alpha, u_opacity);
    }
    if (alpha <= 0.0) discard;
    FragColor = vec4(u_color, alpha);
}
