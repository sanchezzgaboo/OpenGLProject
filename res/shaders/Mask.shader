#shader vertex
#version 330 core
layout (location = 0) in vec2 aPos;
out vec2 vPos;

void main() {
    vPos = aPos;
    gl_Position = vec4(aPos, 0.0, 1.0);
}

#shader fragment
#version 330 core
in vec2 vPos;
out vec4 FragColor;

uniform sampler2D u_mask;                // see Dash.shader
uniform vec2 u_center;
uniform vec2 u_halfSize;
uniform float u_line;                    // opacity
uniform vec3 u_color;
//PAINT

void main() {
    float alpha = texelFetch(u_mask, ivec2(gl_FragCoord.xy), 0).x * u_line;
    if (alpha <= 0.0) discard;
    FragColor = vec4(paint(vec3(u_center + vPos * u_halfSize, 0.0)), alpha);
}
