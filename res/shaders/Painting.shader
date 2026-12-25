#shader vertex
#version 330 core
// Values of the finite elements. Each triangle has six of them, and the curve between them is calculated for each pixel
layout (location = 0) in vec2 aPlace;
layout (location = 1) in vec2 aInside;   // place inside of the triangle: the weights of its first two corners
layout (location = 2) in vec3 aValue0;   // of the corners
layout (location = 3) in vec3 aValue1;   // of the middles of the sides
layout (location = 4) in vec3 aLine0;
layout (location = 5) in vec3 aLine1;

uniform vec2 u_offset, u_halfSize;

out vec2 vInside;
flat out vec3 vValue0, vValue1, vLine0, vLine1;

void main() {
    vInside = aInside;
    vValue0 = aValue0; vValue1 = aValue1; vLine0 = aLine0; vLine1 = aLine1;
    gl_Position = vec4((aPlace + u_offset) / u_halfSize, 0.0, 1.0);
}

#shader fragment
#version 330 core
in vec2 vInside;
flat in vec3 vValue0, vValue1, vLine0, vLine1;
out vec4 FragColor;

uniform sampler2D u_colors;
uniform float u_low, u_high, u_spacing, u_width, u_opacity;
uniform int u_wave;                      // 1: the lines are the imaginary part of the values, at one moment. 2: its strength
uniform vec2 u_turn;                     // that moment
uniform bool u_mean;                     // it cannot be negative
uniform vec3 u_line;

float curve(vec3 a, vec3 b) {
    vec3 c = vec3(vInside, 1.0 - vInside.x - vInside.y);
    return dot(c * (2.0 * c - 1.0), a) + 4.0 * dot(vec3(c.y * c.z, c.x * c.z, c.x * c.y), b);
}

void main() {
    vec4 color = vec4(u_line, 0.0);
    if (vValue0.x > -1e29) {
        float v = curve(vValue0, vValue1);
        if (u_wave > 0) {
            vec2 both = vec2(v, curve(vLine0, vLine1));
            v = u_wave == 1 ? both.x * u_turn.x - both.y * u_turn.y : length(both);
        }
        if (u_mean) v = max(v, 0.0);
        float x = clamp((v - u_low) / (u_high - u_low), 0.0, 1.0);
        color = vec4(texture(u_colors, vec2((x * 255.0 + 0.5) / 256.0, 0.5)).rgb, u_opacity);
    }
    if (u_spacing > 0.0) {
        float f = curve(vLine0, vLine1) / u_spacing;
        float grow = length(vec2(dFdx(f), dFdy(f)));
        float d = abs(fract(f) - 0.5) / max(grow, 1e-12);        // pixels to the nearest line
        float a = clamp(0.5 * u_width + 0.5 - d, 0.0, 1.0) * clamp(1.3 - 2.5 * grow, 0.0, 1.0) * 0.75;
        color = vec4(mix(color.rgb, u_line, a / max(a + color.a * (1.0 - a), 1e-6)), a + color.a * (1.0 - a));
    }
    if (color.a <= 0.0) discard;
    FragColor = color;
}
