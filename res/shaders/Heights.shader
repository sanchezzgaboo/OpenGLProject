#shader vertex
#version 330 core
layout (location = 0) in vec2 aPos;
void main() { gl_Position = vec4(aPos, 0.0, 1.0); }

#shader fragment
#version 330 core
// Heights of z = f(x, y) in a square texture. Surface.shader draws it, and turning the
// graph does not calculate them again.
out float FragHeight;

uniform float u_range;
uniform float u_size;                 // of the texture

//FUNCTIONS

void main() {
    vec2 p = ((gl_FragCoord.xy - 0.5) / (u_size - 1.0) * 2.0 - 1.0) * u_range;
    FragHeight = F(p.x, p.y, 0.0);
}
