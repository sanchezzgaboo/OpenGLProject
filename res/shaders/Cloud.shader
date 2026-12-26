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

vec3 paint(float part) {
    float x = 8.0 * clamp(part, 0.0, 1.0);
    int i = min(int(x), 7);
    return mix(u_colors[i], u_colors[i + 1], x - float(i));
}
vec3 glow(float kelvin) {
    float x = max(kelvin - 750.0, 0.0) / 1000.0;
    return vec3(1.7, 0.62, 0.16) * x * x * vec3(1.0, min(0.45 + 0.5 * x, 1.6), min(0.3 + 0.75 * x * x, 5.0)) * 1.2;
}
float valueOf(float t, float scale) { float q = u_signed > 0.5 ? (t * 255.0 - 128.0) / 127.0 : t; return q * abs(q) * scale; }

void main() {
    vec4 far = u_inverse * vec4(vScreen, 1.0, 1.0);
    vec3 direction = normalize(far.xyz / far.w - u_eye);
    vec3 a = (u_low - u_eye) / direction, b = (u_high - u_eye) / direction;
    vec3 near3 = min(a, b), far3 = max(a, b);
    float start = max(max(near3.x, near3.y), max(near3.z, 0.0)), end = min(far3.x, min(far3.y, far3.z));
    if (start >= end) discard;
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
        vec3 at = (u_eye + place * direction - u_low) / whole;
        float wall = u_solid > 0.5 ? texture(u_cover, at).r : 0.0;
        if (wall > 0.55) {
            if (u_heats < 0.5 || u_show != 1) break;
            // The surface is between this step and the one before
            float out1 = max(place - size, start), in1 = place;
            for (int k = 0; k < 6; k++) { float m = 0.5 * (out1 + in1); if (texture(u_cover, (u_eye + m * direction - u_low) / whole).r > 0.5) in1 = m; else out1 = m; }
            at = (u_eye + in1 * direction - u_low) / whole;
            vec3 e = 1.0 / u_size, n = vec3(0.0);
            for (int k = 0; k < 3; k++) { vec3 d = vec3(0.0); d[k] = e[k]; n[k] = texture(u_cover, at - d).r - texture(u_cover, at + d).r; }
            n = length(n) > 1e-3 ? normalize(n) : -direction;
            vec3 deeper = at - 0.75 * n * e;
            float t = mix(valueOf(texture(u_valueA, deeper).r, u_scale.x), valueOf(texture(u_valueB, deeper).r, u_scale.y), u_part) / u_most;
            color += open * paint(0.5 + 0.5 * t) * (0.55 + 0.5 * max(dot(n, normalize(vec3(0.35, 0.85, 0.45))), 0.0) + 0.2 * max(-dot(n, direction), 0.0));
            open = 0.0;
            break;
        }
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
    color = mix(1.0 - exp(-1.35 * color), color, 0.2);
    FragColor = vec4(color, 1.0 - open); // the color is already multiplied by its opacity
}
