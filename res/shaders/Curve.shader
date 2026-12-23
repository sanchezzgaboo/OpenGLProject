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

uniform vec2 u_center;
uniform float u_pixel;
uniform float u_width;     // of the line, in pixels
uniform vec3 u_color;
uniform int u_kind;        // 0: y = f(x), 1: x = f(y), 2: F(x, y) = 0
uniform int u_inequality;  // -1: fill where F < 0, 1: where F > 0

//FUNCTIONS

// Value of an explicit curve at t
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

// Distance in pixels to the curve, drawn as short segments around the pixel.
// It does not depend on the slope, so steep curves are continuous.
float distanceToCurve(vec2 p) {
    const int STEPS = 6;   // on each side
    float reach = u_width * 0.5 + 1.0;
    float h = reach / float(STEPS) * u_pixel;
    float best = 1e6;
    float a = p.x - reach * u_pixel, fa = curve(a);
    for (int i = 0; i < 2 * STEPS; i++) {
        float b = p.x + float(i + 1 - STEPS) * h, fb = curve(b);
        if (!m_bad(fa) && !m_bad(fb)) {
            vec2 A = clamp((vec2(a, fa) - p) / u_pixel, -1e5, 1e5);
            vec2 B = clamp((vec2(b, fb) - p) / u_pixel, -1e5, 1e5);
            vec2 d = B - A;
            float t = clamp(-dot(A, d) / max(dot(d, d), 1e-12), 0.0, 1.0);
            float distance = length(A + t * d);
            if (distance < best && distance < reach && !jumps(a, fa, b, fb)) best = distance;
        }
        a = b; fa = fb;
    }
    return best;
}

float implicitF(vec2 p) { return F(p.x, p.y, 0.0); }

// Distance in pixels to F = 0, estimated with the slope of F
float distanceToImplicit(vec2 p, float value) {
    if (m_bad(value)) return 1e6;
    float h = 0.5 * u_pixel;
    vec2 g = vec2(implicitF(p + vec2(h, 0.0)) - implicitF(p - vec2(h, 0.0)),
                  implicitF(p + vec2(0.0, h)) - implicitF(p - vec2(0.0, h)));  // change in one pixel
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
    float value, d;
    if (u_kind == 2) {
        value = implicitF(p);
        d = distanceToImplicit(p, value);
    } else {
        vec2 q = u_kind == 0 ? p : p.yx;
        value = q.y - curve(q.x);
        d = distanceToCurve(q);
    }
    float half_ = u_width * 0.5;
    float alpha = 1.0 - smoothstep(half_ - 0.6, half_ + 0.6, d);
    if (u_inequality != 0 && !m_isnan(value) && value * float(u_inequality) > 0.0) alpha = max(alpha, 0.22);
    if (alpha <= 0.0) discard;
    FragColor = vec4(u_color, alpha);
}
