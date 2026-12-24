#shader vertex
#version 330 core
layout (location = 0) in vec2 aPos;
void main() { gl_Position = vec4(aPos, 0.0, 1.0); }

#shader fragment
#version 330 core
// F(x, y) once for each pixel, for the equations with many terms. Contour.shader draws it.
out float FragValue;

uniform vec2 u_center;
uniform vec2 u_halfSize;
uniform vec2 u_pixels;                // size of the graph

//FUNCTIONS

void main() {
    vec2 p = u_center + (gl_FragCoord.xy / u_pixels * 2.0 - 1.0) * u_halfSize;
    FragValue = F(p.x, p.y, 0.0);
}
