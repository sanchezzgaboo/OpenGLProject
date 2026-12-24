#shader vertex
#version 330 core
// Surface z = f(x, y) that calculates f in the place. For short functions this is faster than
// the texture of Heights.shader
layout (location = 0) in vec2 aPos;   // from -1 to 1

uniform mat4 u_MVP;                   // from the cube [-1, 1] to the screen
uniform float u_range;                // the cube shows from -range to range
out vec3 vPoint;

//FUNCTIONS

void main() {
    vec2 p = aPos * u_range;
    float h = F(p.x, p.y, 0.0);
    if (m_bad(h)) h = 0.0;            // the fragment shader discards it
    h = clamp(h, -4.0 * u_range, 4.0 * u_range);
    vPoint = vec3(p, h);
    gl_Position = u_MVP * vec4(vPoint / u_range, 1.0);
}

#shader fragment
#version 330 core
in vec3 vPoint;
out vec4 FragColor;

uniform float u_range;
uniform float u_step;
uniform vec3 u_color;
uniform float u_opacity;
uniform vec3 u_eye;                   // camera, in the coordinates of the cube

//FUNCTIONS
//PAINT
//LIGHTING

void main() {
    vec2 width = fwidth(vPoint.xy);
    float h = F(vPoint.x, vPoint.y, 0.0);
    if (m_bad(h) || abs(vPoint.z) > u_range) discard;
    float e = u_range * 1e-3;
    vec2 slope = vec2(F(vPoint.x + e, vPoint.y, 0.0) - F(vPoint.x - e, vPoint.y, 0.0),
                      F(vPoint.x, vPoint.y + e, 0.0) - F(vPoint.x, vPoint.y - e, 0.0)) / (2.0 * e);
    if (m_bad(slope.x) || m_bad(slope.y)) slope = vec2(0.0);
    // The mesh joins the two sides of a jump, such as 1/x: that part is not in the function
    if (abs(h - vPoint.z) > u_range * (0.04 + 0.02 * length(slope))) discard;
    FragColor = vec4(shade(vPoint, vec3(-slope, 1.0), width), u_opacity);
}
