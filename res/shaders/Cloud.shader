#shader vertex
#version 330 core
// A moment of a gas in the space, between two pictures of its film
layout (location = 0) in vec2 aPosition;
out vec2 vScreen;

void main() {
    vScreen = aPosition;
    gl_Position = vec4(aPosition, 0.0, 1.0);
}

#shader fragment
#version 330 core
in vec2 vScreen;
out vec4 FragColor;

uniform mat4 u_inverse;                  // from the screen to the graph
uniform vec3 u_eye;
uniform vec3 u_low;                      // corners of the gas
uniform vec3 u_high;
uniform vec3 u_size;                     // bricks
uniform sampler3D u_smokeA, u_smokeB;    // three colors, and the light that arrives
uniform sampler3D u_valueA, u_valueB;    // what is seen: heat, speed...
uniform sampler3D u_cover;
uniform float u_solid;
uniform float u_heats;                   // 1: the solids also have a temperature
uniform vec3 u_scaleA, u_scaleB;         // of the smoke
uniform vec2 u_scale;                    // of the values of A and B
uniform float u_signed;
uniform float u_rest;                    // value of the air that nothing touches, part of u_most
uniform float u_part;
uniform int u_show;
uniform float u_most;
uniform float u_light;
uniform float u_kelvin;
uniform vec3 u_colors[9];
uniform float u_empty;                   // 1: there is no film yet, only the solids
uniform float u_walls;                   // 1: the solids are painted here. If not, they were already drawn
uniform vec3 u_ink;                      // color of them
uniform float u_look;                    // 0: a cloud. 1: only a plane, with the same colors as in Gas.shader
uniform int u_axis;                      // that is constant in the plane
uniform float u_at;
uniform float u_open;                    // 1: what is in front of the plane is not there

vec3 paint(float part) {
    float x = 8.0 * clamp(part, 0.0, 1.0);
    int i = min(int(x), 7);
    return mix(u_colors[i], u_colors[i + 1], x - float(i));
}
vec3 glow(float kelvin) {
    float x = max(kelvin - 750.0, 0.0) / 1000.0;
    return vec3(1.7, 0.62, 0.16) * x * x * vec3(1.0, min(0.45 + 0.5 * x, 1.6), min(0.3 + 0.75 * x * x, 5.0)) * 1.2;
}
// The same cubic as in Gas.shader, along the two directions of the plane
vec4 smooth4(sampler3D t, vec3 place) {
    int a = (u_axis + 1) % 3, b = (u_axis + 2) % 3;
    vec2 size = vec2(u_size[a], u_size[b]), x = vec2(place[a], place[b]) * size - 0.5, i = floor(x), f = x - i;
    vec2 w0 = f * (-0.5 + f * (1.0 - 0.5 * f)), w1 = 1.0 + f * f * (-2.5 + 1.5 * f), w2 = f * (0.5 + f * (2.0 - 1.5 * f)), w3 = f * f * (-0.5 + 0.5 * f);
    vec2 w = w1 + w2, middle = (i + 0.5 + w2 / w) / size, before = (i - 0.5) / size, after = (i + 2.5) / size;
    vec3 p = place;
    p[a] = middle.x; p[b] = middle.y; vec4 sum = texture(t, p) * (w.x * w.y);
    p[b] = before.y; sum += texture(t, p) * (w.x * w0.y);
    p[b] = after.y;  sum += texture(t, p) * (w.x * w3.y);
    p[b] = middle.y; p[a] = before.x; sum += texture(t, p) * (w0.x * w.y);
    p[a] = after.x;  sum += texture(t, p) * (w3.x * w.y);
    return clamp(sum / (w.x * w0.y + w0.x * w.y + w.x * w.y + w3.x * w.y + w.x * w3.y), 0.0, 1.0);
}
float valueOf(float t, float scale) { float q = u_signed > 0.5 ? (t * 255.0 - 128.0) / 127.0 : t; return q * abs(q) * scale; }

// What Gas.shader paints at this place
vec3 cutColor(vec3 at) {
    vec3 color = vec3(0.0), body = vec3(0.085, 0.09, 0.105);
    if (u_empty < 0.5) {
        float v = mix(valueOf(smooth4(u_valueA, at).r, u_scale.x), valueOf(smooth4(u_valueB, at).r, u_scale.y), u_part);
        if (u_show <= 1) {
            vec3 smoke = mix(smooth4(u_smokeA, at).rgb * u_scaleA, smooth4(u_smokeB, at).rgb * u_scaleB, u_part);
            if (u_show == 0) {
                float most = max(max(smoke.r, smoke.g), smoke.b) * u_light;
                vec3 light = smoke * u_light / max(most, 1e-4) * (1.0 - exp(-1.9 * most * (0.35 + 0.65 * min(most, 1.0))));
                color = 1.0 - (1.0 - clamp(light * 1.08, 0.0, 1.0)) * exp(-1.9 * glow(u_kelvin + v));
            } else color = paint(0.5 + 0.5 * v / u_most) + 0.10 * u_light * vec3(dot(smoke, vec3(0.333)));
            if (u_show == 1 && u_heats > 0.5) body = paint(0.5 + 0.5 * v / u_most);
        } else if (u_show == 5) color = paint(1.0 - exp(-3.2 * v / u_most));
        else color = paint(u_signed > 0.5 ? 0.5 + 0.5 * v / u_most : v / u_most);
    }
    if (u_solid > 0.5) {
        float in3 = smooth4(u_cover, at).r, sharp = max(fwidth(in3), 1e-4), over = clamp((in3 - 0.5) / sharp + 0.5, 0.0, 1.0);
        color = mix(color, body, over);
        color = mix(color, vec3(0.62, 0.66, 0.72), 0.75 * (1.0 - clamp(abs(in3 - 0.5) / sharp - 0.6, 0.0, 1.0)));
    }
    return color;
}

void main() {
    vec4 far = u_inverse * vec4(vScreen, 1.0, 1.0);
    vec3 direction = normalize(far.xyz / far.w - u_eye);
    vec3 a = (u_low - u_eye) / direction, b = (u_high - u_eye) / direction;
    vec3 near3 = min(a, b), far3 = max(a, b);
    float reach = (u_at - u_eye[u_axis]) / (abs(direction[u_axis]) > 1e-6 ? direction[u_axis] : 1e-6);
    vec3 onCut = cutColor(clamp((u_eye + reach * direction - u_low) / (u_high - u_low), 0.0, 1.0));
    float start = max(max(near3.x, near3.y), max(near3.z, 0.0)), end = min(far3.x, min(far3.y, far3.z));
    if (start >= end) { FragColor = vec4(0.0); return; }
    bool cut = u_look > 0.5, meets = cut && reach >= start && reach <= end, solidHere = false, done = false;
    vec3 whole = u_high - u_low;
    float brick = whole.x / u_size.x, longest = max(whole.x, max(whole.y, whole.z));
    // A step is a brick, but not more than 200 of them. Each pixel starts at another place, so they are not seen as layers
    float size = max(brick, (end - start) / 200.0);
    float place = start + size * fract(52.9829189 * fract(dot(gl_FragCoord.xy, vec2(0.06711056, 0.00583715))));
    vec3 color = vec3(0.0);
    float open = 1.0;                    // light that still goes through
    float ahead = dot(direction, normalize(vec3(-0.35, 0.85, 0.4)));
    float toward = 0.75 + 0.6 * pow(0.5 + 0.5 * ahead, 3.0);       // the smoke sends more light forward
    for (int i = 0; i < 220 && place < end && open > 0.015; i++, place += size) {
        if (meets && place >= reach) break;
        // What is between the eye and the plane
        if (cut && u_open > 0.5 && (place < reach) == (reach > 0.0)) continue;
        vec3 at = (u_eye + place * direction - u_low) / whole;
        float wall = u_solid > 0.5 ? texture(u_cover, at).r : 0.0;
        if (wall > 0.55) {
            bool hot = u_empty < 0.5 && u_heats > 0.5 && u_show == 1;
            solidHere = true;
            if (!hot && u_walls < 0.5) break;
            // The surface is between this step and the one before
            float out1 = max(place - size, start), in1 = place;
            for (int k = 0; k < 6; k++) { float m = 0.5 * (out1 + in1); if (texture(u_cover, (u_eye + m * direction - u_low) / whole).r > 0.5) in1 = m; else out1 = m; }
            if (out1 <= start) in1 = start;
            at = (u_eye + in1 * direction - u_low) / whole;
            vec3 e = 1.0 / u_size, n = vec3(0.0);
            for (int k = 0; k < 3; k++) { vec3 d = vec3(0.0); d[k] = e[k]; n[k] = texture(u_cover, at - d).r - texture(u_cover, at + d).r; }
            n = length(n) > 1e-3 ? normalize(n) : -direction;
            if (in1 <= start) n = -vec3(a.x == start || b.x == start, a.y == start || b.y == start, a.z == start || b.z == start) * sign(direction);      // where the space cuts it
            vec3 ink = u_ink;
            if (hot) {
                vec3 deeper = at - 0.75 * n * e;
                ink = paint(0.5 + 0.5 * mix(valueOf(texture(u_valueA, deeper).r, u_scale.x), valueOf(texture(u_valueB, deeper).r, u_scale.y), u_part) / u_most);
            }
            done = true;
            color += open * ink * (0.55 + 0.5 * max(dot(n, normalize(vec3(0.35, 0.85, 0.45))), 0.0) + 0.2 * max(-dot(n, direction), 0.0));
            open = 0.0;
            break;
        }
        if (cut || u_empty > 0.5) continue;
        // What is half inside of a solid is not air, and it would be seen as dots over it
        float length1 = size / longest * (1.0 - smoothstep(0.0, 0.4, wall));
        if (u_show == 0) {
            vec4 sa = texture(u_smokeA, at), sb = texture(u_smokeB, at);
            vec3 smoke = mix(sa.rgb * u_scaleA, sb.rgb * u_scaleB, u_part);
            float warm = mix(valueOf(texture(u_valueA, at).r, u_scale.x), valueOf(texture(u_valueB, at).r, u_scale.y), u_part);
            float thick = max(smoke.r, max(smoke.g, smoke.b));
            if (thick < 0.004 && warm < 400.0) continue;
            float part = 1.0 - exp(-46.0 * u_light * thick * length1);
            vec3 own = smoke / max(thick, 1e-4);
            float shade = mix(sa.a, sb.a, u_part);
            color += open * part * own * (0.16 + 1.05 * shade * toward);
            color += open * glow(u_kelvin + warm) * length1 * 26.0;
            open *= 1.0 - part;
        } else {
            float v = mix(valueOf(texture(u_valueA, at).r, u_scale.x), valueOf(texture(u_valueB, at).r, u_scale.y), u_part) / u_most;
            float strength = clamp(abs(v - u_rest) * (1.0 + u_rest), 0.0, 1.0);
            float part = 1.0 - exp(-34.0 * u_light * strength * strength * length1);
            color += open * part * paint(u_signed > 0.5 ? 0.5 + 0.5 * v : v);
            open *= 1.0 - part;
        }
    }
    if (cut || u_empty > 0.5) FragColor = done ? vec4(color, 1.0) : meets && !solidHere ? vec4(onCut, 1.0) : vec4(0.0);
    else FragColor = vec4(mix(1.0 - exp(-1.35 * color), color, 0.2), 1.0 - open); // the color is already multiplied by its opacity
}
