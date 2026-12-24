#shader vertex
#version 330 core
layout (location = 0) in vec2 aPos;
void main() { gl_Position = vec4(aPos, 0.0, 1.0); }

#shader fragment
#version 330 core
// Calculates a curve once for each step along its axis, into a texture with one row.
// Curve.shader draws it. So a sum with many terms is not repeated for every pixel.
out vec2 FragColor;        // value, and 1 when the curve jumps before the next sample

uniform float u_center;
uniform float u_step;      // between samples, in units of the graph
uniform float u_pixel;     // across the axis
uniform int u_count;       // samples
uniform int u_kind;        // 0: y = f(x), 1: x = f(y)

//FUNCTIONS

float curve(float t) { return u_kind == 0 ? F(t, 0.0, 0.0) : F(0.0, t, 0.0); }

float place(float i) { return u_center + (i - 0.5 * float(u_count)) * u_step; }

// The curve is called from one place only, because the driver copies its code for each call.
// First the two ends. If they are far, there can be a jump between them, such as tan(x) at pi/2:
// each step keeps the half with the larger change, which in a continuous curve tends to zero.
void main() {
    float i = floor(gl_FragCoord.x), a = place(i), b = place(i + 1.0);
    float fa = 0.0, fb = 0.0, value = 0.0, first = 0.0, jump = 0.0;
    for (int k = 0; k < 12; k++) {
        float t = k == 0 ? a : k == 1 ? b : 0.5 * (a + b), f = curve(t);
        if (k == 0) value = fa = f;
        if (m_bad(f)) { jump = 1.0; break; }
        if (k == 1) {
            fb = f;
            first = abs(fb - fa);
            if (first < 4.0 * u_pixel) break;
        } else if (k > 1) {
            if (abs(f - fa) > abs(fb - f)) { b = t; fb = f; }
            else { a = t; fa = f; }
            if (k == 11 && abs(fb - fa) > 0.4 * first) jump = 1.0;
        }
    }
    FragColor = vec2(value, jump);
}
