#shader vertex
#version 330 core
layout (location = 0) in vec2 aPos;

uniform vec2 u_halfSize;   // half of the visible area, in units of the graph
out vec2 vOffset;          // distance to the center of the screen

void main() {
    vOffset = aPos * u_halfSize;
    gl_Position = vec4(aPos, 0.0, 1.0);
}

#shader fragment
#version 330 core
in vec2 vOffset;
out vec4 FragColor;

uniform vec2 u_center;
uniform float u_pixel;     // size of a pixel, in units of the graph
uniform float u_step;      // distance between numbers
uniform float u_minorStep;
uniform vec3 u_show;       // small grid, large grid and axes: 1 or 0
uniform float u_scale;     // larger on screens with a high pixel density
uniform vec3 u_background, u_minorColor, u_majorColor, u_axisColor;

// 1 on the lines separated by step, 0 far from them
float lines(vec2 p, float step, float width) {
    vec2 d = abs(fract(p / step - 0.5) - 0.5) * step / u_pixel;
    return 1.0 - smoothstep(width * 0.5 - 0.5, width * 0.5 + 0.5, min(d.x, d.y));
}

void main() {
    vec2 p = u_center + vOffset;
    vec3 color = u_background;
    color = mix(color, u_minorColor, u_show.x * lines(p, u_minorStep, u_scale));
    color = mix(color, u_majorColor, u_show.y * lines(p, u_step, u_scale));
    vec2 d = abs(p) / u_pixel;
    float width = 1.6 * u_scale;
    color = mix(color, u_axisColor, u_show.z * (1.0 - smoothstep(width * 0.5 - 0.5, width * 0.5 + 0.5, min(d.x, d.y))));
    FragColor = vec4(color, 1.0);
}
