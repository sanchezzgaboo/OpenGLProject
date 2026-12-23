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
uniform float u_pixel;
uniform int u_count;       // samples
uniform int u_kind;        // 0: y = f(x), 1: x = f(y)

//FUNCTIONS

float curve(float t) { return u_kind == 0 ? F(t, 0.0, 0.0) : F(0.0, t, 0.0); }

// True when the curve jumps between a and b, such as tan(x) at pi/2. Each step
// keeps the half with the larger change: in a continuous curve it tends to zero.
bool jumps(float a, float fa, float b, float fb) {
    float first = abs(fb - fa);
    if (first < 4.0 * u_pixel) return false;
    for (int i = 0; i < 10; i++) {
        float m = 0.5 * (a + b), fm = curve(m);
        if (m_bad(fm)) return true;
        if (abs(fm - fa) > abs(fb - fm)) { b = m; fb = fm; }
        else { a = m; fa = fm; }
    }
    return abs(fb - fa) > 0.4 * first;
}

float place(float i) { return u_center + (i - 0.5 * float(u_count)) * u_step; }

void main() {
    float i = floor(gl_FragCoord.x);
    float a = place(i), b = place(i + 1.0);
    float fa = curve(a), fb = curve(b);
    FragColor = vec2(fa, m_bad(fa) || m_bad(fb) || jumps(a, fa, b, fb) ? 1.0 : 0.0);
}
