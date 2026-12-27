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
uniform float u_opacity;
uniform vec3 u_eye;
uniform sampler3D u_cells;             // see Regions
uniform float u_pixelAngle;           // angle covered by a pixel, in radians
uniform float u_solid;                // 1: where F < 0 is full, so the faces of the box and of the cut are also seen
uniform vec4 u_cut;                   // only where dot(xyz, p) < w, in units of the box. 0 when there is no cut

//FUNCTIONS
//PAINT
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
    vec3 face = near3.x >= start ? vec3(1.0, 0.0, 0.0) : near3.y >= start ? vec3(0.0, 1.0, 0.0) : near3.z >= start ? vec3(0.0, 0.0, 1.0) : vec3(0.0);
    if (dot(u_cut.xyz, u_cut.xyz) > 0.0) {
        float speed_ = dot(u_cut.xyz, direction), left = u_cut.w - dot(u_cut.xyz, origin);
        if (abs(speed_) < 1e-9) { if (left < 0.0) discard; }
        else if (speed_ > 0.0) end = min(end, left / speed_);
        else if (left / speed_ > start) { start = left / speed_; face = abs(u_cut.xyz); }
    }
    if (start >= end) discard;
    origin *= u_range; direction *= u_range;

    if (u_solid > 0.5 && dot(face, face) > 0.0) {
        vec3 p = origin + start * direction;
        float inside = value(p);
        if (!m_bad(inside) && inside < 0.0) {
            vec4 clip = u_MVP * vec4(p / u_range, 1.0);
            gl_FragDepth = clip.z / clip.w * 0.5 + 0.5;
            vec2 q = face.z > 0.5 ? p.xy : face.x > 0.5 ? p.yz : p.xz;
            float facing = abs(dot(face, direction)) / u_range;
            vec3 color = shadeLines(p, face, q / u_step, vec2(start * u_range * u_pixelAngle / max(facing, 0.15)) / u_step);
            FragColor = vec4(mix(color, vec3(1.0), 0.18), u_opacity);       // lighter, so it is not mistaken for the surface
            return;
        }
    }

    // The cube is divided in cells. The processor marked the ones that cannot have a solution, in
    // blocks of 1, 2, 4... cells, so the ray jumps over them and only calculates F near the surface
    float cells = float(textureSize(u_cells, 0).x);
    vec3 from = (u_eye * 0.5 + 0.5) * cells, speed = direction / u_range * 0.5 * cells;
    vec3 inverse_ = 1.0 / (speed + vec3(equal(speed, vec3(0.0))) * 1e-20);
    float small = 1e-3 / max(max(abs(speed.x), abs(speed.y)), abs(speed.z));
    float t0 = start, f0 = 0.0;
    bool known = false;
    for (int i = 0; i < 400 && t0 < end; i++) {
        vec3 cell = clamp(floor(from + (t0 + small) * speed), 0.0, cells - 1.0);
        float empty = texelFetch(u_cells, ivec3(cell), 0).x * 255.0;
        float block = empty > 0.5 ? exp2(empty - 1.0) : 1.0;
        vec3 corner = floor(cell / block) * block;
        vec3 exits = (corner + step(0.0, speed) * block - from) * inverse_;
        float out_ = min(max(min(exits.x, min(exits.y, exits.z)), t0 + small), end);
        if (empty > 0.5) { t0 = out_; known = false; continue; }
        if (!known) f0 = value(origin + t0 * direction);
        known = true;
        const int PARTS = 4;
        float h = (out_ - t0) / float(PARTS), begin = t0;
        for (int k = 1; k <= PARTS; k++) {
            float t1 = begin + float(k) * h, f1 = value(origin + t1 * direction);
            if (!m_bad(f0) && !m_bad(f1) && (f0 < 0.0) != (f1 < 0.0)) {
                // Illinois method: a secant that never leaves the interval, faster than halving it
                float lo = t0, hi = t1, fl = f0, fh = f1, m = lo, fm = f0;
                for (int j = 0; j < 7; j++) {
                    m = clamp(lo + (hi - lo) * fl / (fl - fh), min(lo, hi), max(lo, hi));
                    fm = value(origin + m * direction);
                    if ((fm < 0.0) == (fh < 0.0)) { hi = m; fh = fm; fl *= 0.5; }
                    else { lo = hi; fl = fh; hi = m; fh = fm; }
                }
                // At a pole the sign also changes, but F grows
                if (!m_bad(fm) && abs(fm) <= max(abs(f0), abs(f1)) * 0.5) {
                    vec3 p = origin + m * direction;
                    float e = u_range * 1e-3;
                    vec3 n = vec3(0.0);
                    for (int j = 0; j < 6; j++) {
                        vec3 axis = vec3(equal(ivec3(j / 2), ivec3(0, 1, 2)));
                        float side = j % 2 == 0 ? 1.0 : -1.0;
                        n += axis * side * value(p + axis * side * e);
                    }
                    vec4 clip = u_MVP * vec4(p / u_range, 1.0);
                    gl_FragDepth = clip.z / clip.w * 0.5 + 0.5;
                    float facing = abs(dot(normalize(n + vec3(1e-20)), direction)) / u_range;
                    FragColor = vec4(shade(p, n, vec2(m * u_range * u_pixelAngle / max(facing, 0.15))), u_opacity);
                    return;
                }
            }
            t0 = t1; f0 = f1;
        }
    }
    discard;
}
