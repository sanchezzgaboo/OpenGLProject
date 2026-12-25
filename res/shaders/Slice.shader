#shader vertex
#version 330 core
// Plane with the strength of the magnetic field
layout (location = 0) in vec2 aPosition;

uniform mat4 u_MVP;
uniform vec3 u_center;
uniform vec3 u_right;
uniform vec3 u_up;
out vec2 vPlace;

void main() {
    vPlace = aPosition;
    gl_Position = u_MVP * vec4(u_center + aPosition.x * u_right + aPosition.y * u_up, 1.0);
}

#shader fragment
#version 330 core
in vec2 vPlace;
out vec4 FragColor;

uniform sampler2D u_values;              // log10 of the strength
uniform float u_size;                    // points of each side. The first and the last are on the edges
uniform vec2 u_limits;                   // the same, of the first and the last color
uniform float u_opacity;
uniform float u_weak;                    // the same where the field is almost 0
uniform vec3 u_colors[9];                // see strengthColor

void main() {
    float value = texture(u_values, (0.5 + (0.5 + 0.5 * vPlace) * (u_size - 1.0)) / u_size).r;
    if (value < -1e6) discard;           // without a value
    float x = 8.0 * clamp((value - u_limits.x) / (u_limits.y - u_limits.x), 0.0, 1.0);
    int i = min(int(x), 7);
    FragColor = vec4(mix(u_colors[i], u_colors[i + 1], x - float(i)), mix(u_weak, u_opacity, smoothstep(0.0, 1.2, x)));
}
