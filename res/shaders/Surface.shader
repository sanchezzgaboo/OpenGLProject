#shader vertex
#version 330 core
layout (location = 0) in vec2 aPos;   // from -1 to 1

uniform sampler2D u_heights;          // see Heights.shader
uniform float u_size;
uniform mat4 u_MVP;                   // from the cube [-1, 1] to the screen
uniform float u_range;                // the cube shows from -range to range
out vec3 vPoint;

bool bad(float a) { return (floatBitsToUint(a) & 0x7f800000u) == 0x7f800000u; }

void main() {
    float h = textureLod(u_heights, ((aPos * 0.5 + 0.5) * (u_size - 1.0) + 0.5) / u_size, 0.0).x;
    if (bad(h)) h = 0.0;              // the fragment shader discards it
    h = clamp(h, -4.0 * u_range, 4.0 * u_range);
    vPoint = vec3(aPos * u_range, h);
    gl_Position = u_MVP * vec4(vPoint / u_range, 1.0);
}

#shader fragment
#version 330 core
in vec3 vPoint;
out vec4 FragColor;

uniform sampler2D u_heights;
uniform float u_size;
uniform float u_range;
uniform float u_step;
uniform vec3 u_color;
uniform float u_opacity;
uniform vec3 u_eye;                   // camera, in the coordinates of the cube

//PAINT
//LIGHTING

bool bad(float a) { return (floatBitsToUint(a) & 0x7f800000u) == 0x7f800000u; }
float height(vec2 texel) { return textureLod(u_heights, (texel + 0.5) / u_size, 0.0).x; }
// Change to both sides. In a jump only the side without it counts
float change(float before, float h, float after) {
    float a = h - before, b = after - h;
    if (bad(a)) return bad(b) ? 0.0 : 2.0 * b;
    if (bad(b)) return 2.0 * a;
    return abs(a - b) > 0.01 * u_range ? 2.0 * (abs(a) < abs(b) ? a : b) : a + b;
}

void main() {
    vec2 width = fwidth(vPoint.xy), p = (vPoint.xy / u_range * 0.5 + 0.5) * (u_size - 1.0);
    float h = height(p), between = h;
    // Beside a jump the texture mixes both sides, so the nearest value is used
    vec2 near_ = floor(p + 0.5);
    float n = height(near_);
    if (bad(h) || abs(h - n) > 0.02 * u_range) { h = n; p = near_; }
    if (bad(h) || abs(vPoint.z) > u_range) discard;
    // In the middle of a pole there is no surface where a line could be
    if (abs(between) < u_range && abs(h) > 2.0 * u_range) width = vec2(0.0);
    vec2 slope = vec2(change(height(p - vec2(1.0, 0.0)), h, height(p + vec2(1.0, 0.0))),
                      change(height(p - vec2(0.0, 1.0)), h, height(p + vec2(0.0, 1.0)))) * (u_size - 1.0) / (4.0 * u_range);
    // The mesh joins the two sides of a jump, such as 1/x: that part is not in the function
    if (abs(h - vPoint.z) > u_range * (0.04 + 0.02 * length(slope))) discard;
    FragColor = vec4(shade(vPoint, vec3(-slope, 1.0), width), u_opacity);
}
