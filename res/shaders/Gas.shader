#shader vertex
#version 330 core
// A moment of a gas in the plane, between two pictures of its film
layout (location = 0) in vec2 aPosition;
out vec2 vGraph;                         // from the center of the view

uniform vec2 u_halfSize;

void main() {
    vGraph = aPosition * u_halfSize;
    gl_Position = vec4(aPosition, 0.0, 1.0);
}

#shader fragment
#version 330 core
in vec2 vGraph;
out vec4 FragColor;

uniform vec2 u_low;                      // corners of the gas, from the center of the view
uniform vec2 u_high;
uniform vec2 u_size;                     // bricks
uniform vec2 u_pixel;                    // size of a pixel in the graph
uniform sampler2D u_smokeA, u_flowA, u_moreA, u_smokeB, u_flowB, u_moreB;       // smoke and heat, velocity with pressure and swirl, and the change of density
uniform sampler2D u_cover;               // how much of each brick is solid
uniform sampler2D u_noise;
uniform vec4 u_scaleA[3], u_scaleB[3];   // of the values
uniform float u_part;                    // of the time between both
uniform vec2 u_move;                     // bricks that 1 m/s goes in that time, divided by the ones of the whole
uniform int u_show;                      // see GasView::Show
uniform float u_most;                    // value of the last color
uniform float u_light;
uniform float u_kelvin;
uniform vec3 u_colors[9];
uniform float u_solid;                   // 0: there are no solids
uniform float u_phase;                   // the lines of the speed move with it
uniform float u_heats;                   // 1: they also have a temperature
uniform float u_empty;                   // 1: there is no film yet
uniform vec3 u_ink;                      // border of the solids

// Four reads that give a cubic between 16 bricks, so they are not seen
vec4 smooth4(sampler2D t, vec2 place) {
    vec2 x = place * u_size - 0.5, i = floor(x), f = x - i;
    vec2 w0 = f * (-0.5 + f * (1.0 - 0.5 * f)), w1 = 1.0 + f * f * (-2.5 + 1.5 * f), w2 = f * (0.5 + f * (2.0 - 1.5 * f)), w3 = f * f * (-0.5 + 0.5 * f);
    vec2 w = w1 + w2, middle = (i + 0.5 + w2 / w) / u_size, before = (i - 0.5) / u_size, after = (i + 2.5) / u_size;
    vec4 sum = texture(t, vec2(middle.x, before.y)) * (w.x * w0.y) + texture(t, vec2(before.x, middle.y)) * (w0.x * w.y) + texture(t, middle) * (w.x * w.y)
             + texture(t, vec2(after.x, middle.y)) * (w3.x * w.y) + texture(t, vec2(middle.x, after.y)) * (w.x * w3.y);
    float all = w.x * w0.y + w0.x * w.y + w.x * w.y + w3.x * w.y + w.x * w3.y;
    return clamp(sum / all, 0.0, 1.0);
}
// Small values have more levels
vec4 both(vec4 t, vec4 scale) { vec4 q = (t * 255.0 - 128.0) / 127.0; return q * abs(q) * scale; }
vec2 speedAt(vec2 at) { return mix(both(texture(u_flowA, at), u_scaleA[1]).xy, both(texture(u_flowB, at), u_scaleB[1]).xy, u_part); }

vec3 paint(float part) {
    float x = 8.0 * clamp(part, 0.0, 1.0);
    int i = min(int(x), 7);
    return mix(u_colors[i], u_colors[i + 1], x - float(i));
}
// Light of something that is so hot, about as our eyes see it
vec3 glow(float kelvin) {
    float x = max(kelvin - 750.0, 0.0) / 1000.0;
    return vec3(1.7, 0.62, 0.16) * x * x * vec3(1.0, min(0.45 + 0.5 * x, 1.6), min(0.3 + 0.75 * x * x, 5.0)) * 1.2;
}

void main() {
    vec2 at = (vGraph - u_low) / (u_high - u_low);
    vec2 edge = min(vGraph - u_low, u_high - vGraph) / u_pixel;
    float inside = clamp(min(edge.x, edge.y) + 0.5, 0.0, 1.0);
    if (inside <= 0.0) discard;
    vec3 color = vec3(0.0), body = vec3(0.085, 0.09, 0.105);
    if (u_empty < 0.5) {
        // Each picture is moved with the air to the moment that is seen, and only then they are mixed
        vec2 go = speedAt(at) * u_move;
        go = speedAt(at - 0.5 * u_part * go) * u_move;
        float far = length(go * u_size);
        go *= min(1.0, 24.0 / max(far, 1e-6));
        vec2 pa = clamp(at - u_part * go, vec2(0.0), vec2(1.0)), pb = clamp(at + (1.0 - u_part) * go, vec2(0.0), vec2(1.0));
        if (u_show <= 1) {
            vec4 a = smooth4(u_smokeA, pa), b = smooth4(u_smokeB, pb);
            vec3 smoke = mix(a.rgb * u_scaleA[0].rgb, b.rgb * u_scaleB[0].rgb, u_part);
            float warm = mix(both(a, u_scaleA[0]).a, both(b, u_scaleB[0]).a, u_part);
            if (u_show == 0) {
                // Thin smoke is dark, and a lot of it does not burn its color
                float most = max(max(smoke.r, smoke.g), smoke.b) * u_light;
                vec3 light = smoke * u_light / max(most, 1e-4) * (1.0 - exp(-1.9 * most * (0.35 + 0.65 * min(most, 1.0))));
                color = 1.0 - (1.0 - clamp(light * 1.08, 0.0, 1.0)) * exp(-1.9 * glow(u_kelvin + warm));
            } else color = paint(0.5 + 0.5 * warm / u_most) + 0.10 * u_light * vec3(dot(smoke, vec3(0.333)));
            if (u_show == 1 && u_heats > 0.5) body = paint(0.5 + 0.5 * warm / u_most);
        } else if (u_show == 2) {
            vec2 v = speedAt(at);
            float size = length(v);
            // Lines that follow the air: the mean of a noise along them
            vec2 grain = vec2(textureSize(u_noise, 0)) * 1.6;
            float sum = 0.0, weight = 0.0;
            for (int way = -1; way <= 1; way += 2) {
                vec2 p = at;
                for (int k = 0; k < 14; k++) {
                    vec2 q = speedAt(p);
                    p += float(way) * q / max(length(q), 1e-6) * 0.9 / u_size * (u_size.x / 640.0);
                    float s = float(way * (k + 1)) / 14.0, w = (1.0 + cos(3.14159 * s)) * (1.0 + 0.6 * cos(6.28318 * (1.5 * s - u_phase)));
                    sum += w * texture(u_noise, p * u_size / u_size.x * 640.0 / grain).r; weight += w;
                }
            }
            float line = clamp((sum / weight - 0.5) * 4.2 + 0.5, 0.0, 1.0);
            color = paint(size / u_most) * (0.45 + 0.85 * line);
        } else if (u_show == 5) {
            float a = smooth4(u_moreA, pa).r, b = smooth4(u_moreB, pb).r;
            float v = mix(a * a * u_scaleA[2].r, b * b * u_scaleB[2].r, u_part);
            color = paint(1.0 - exp(-3.2 * v / u_most));
        } else {
            // The pressure goes through the air as sound, so it does not move with it
            vec4 a = both(smooth4(u_flowA, u_show == 4 ? at : pa), u_scaleA[1]), b = both(smooth4(u_flowB, u_show == 4 ? at : pb), u_scaleB[1]);
            vec4 v = mix(a, b, u_part);
            color = paint(0.5 + 0.5 * (u_show == 4 ? v.b : v.a) / u_most);
        }
    }
    if (u_solid > 0.5) {
        float in3 = smooth4(u_cover, at).r, sharp = max(fwidth(in3), 1e-4), over = clamp((in3 - 0.5) / sharp + 0.5, 0.0, 1.0);
        float rim = 1.0 - clamp(abs(in3 - 0.5) / sharp - 0.6, 0.0, 1.0);
        color = mix(color, body, over);
        color = mix(color, u_ink, 0.75 * rim);
    }
    // Less than one level of noise, or the dark parts have steps
    color += (fract(52.9829189 * fract(dot(gl_FragCoord.xy, vec2(0.06711056, 0.00583715)))) - 0.5) / 255.0;
    FragColor = vec4(color, inside);
}
