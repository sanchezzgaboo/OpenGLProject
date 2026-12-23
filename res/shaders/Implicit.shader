#shader vertex
#version 330 core
layout (location = 0) in vec2 aPos;
out vec2 vScreen;

void main() {
    vScreen = aPos;
    gl_Position = vec4(aPos, 0.0, 1.0);
}

#shader fragment
#version 330 core
in vec2 vScreen;
out vec4 FragColor;

uniform mat4 u_MVP;
uniform mat4 u_inverse;
uniform float u_range;
uniform float u_step;
uniform vec3 u_color;
uniform vec3 u_eye;
uniform float u_pixelAngle;           // angle covered by a pixel, in radians

//FUNCTIONS
//LIGHTING

float value(vec3 p) { return F(p.x, p.y, p.z); }

// Walks along the ray of the pixel until F changes its sign
void main() {
    vec4 far = u_inverse * vec4(vScreen, 1.0, 1.0);
    vec3 origin = u_eye;
    vec3 direction = normalize(far.xyz / far.w - origin);
    vec3 a = (-1.0 - origin) / direction, b = (1.0 - origin) / direction;
    vec3 near3 = min(a, b), far3 = max(a, b);
    float start = max(max(near3.x, near3.y), max(near3.z, 0.0));
    float end = min(far3.x, min(far3.y, far3.z));
    if (start >= end) discard;
    origin *= u_range; direction *= u_range;

    const int STEPS = 180;
    float h = (end - start) / float(STEPS);
    float t0 = start, f0 = value(origin + t0 * direction);
    for (int i = 1; i <= STEPS; i++) {
        float t1 = start + float(i) * h, f1 = value(origin + t1 * direction);
        if (!m_bad(f0) && !m_bad(f1) && (f0 < 0.0) != (f1 < 0.0)) {
            float lo = t0, hi = t1, fl = f0, fm = f0;
            for (int k = 0; k < 14; k++) {
                float m = 0.5 * (lo + hi);
                fm = value(origin + m * direction);
                if ((fm < 0.0) == (fl < 0.0)) { lo = m; fl = fm; } else hi = m;
            }
            // At a pole the sign also changes, but F grows
            if (!m_bad(fm) && abs(fm) <= max(abs(f0), abs(f1)) * 0.5) {
                vec3 p = origin + lo * direction;
                float e = u_range * 1e-3;
                vec3 n = vec3(value(p + vec3(e, 0, 0)) - value(p - vec3(e, 0, 0)),
                              value(p + vec3(0, e, 0)) - value(p - vec3(0, e, 0)),
                              value(p + vec3(0, 0, e)) - value(p - vec3(0, 0, e)));
                vec4 clip = u_MVP * vec4(p / u_range, 1.0);
                gl_FragDepth = clip.z / clip.w * 0.5 + 0.5;
                float facing = abs(dot(normalize(n + vec3(1e-20)), direction)) / u_range;
                FragColor = vec4(shade(p, n, vec2(lo * u_range * u_pixelAngle / max(facing, 0.15))), 1.0);
                return;
            }
        }
        t0 = t1; f0 = f1;
    }
    discard;
}
