#shader vertex
#version 330 core
// A surface with parameters, whose points were calculated by the processor
layout (location = 0) in vec3 aPoint;
layout (location = 1) in vec3 aNormal;
layout (location = 2) in vec2 aLines;

uniform mat4 u_MVP;                   // from the cube [-1, 1] to the screen
uniform float u_range;                // the cube shows from -range to range
out vec3 vPoint;
out vec3 vNormal;
out vec2 vLines;

void main() {
    vPoint = aPoint;
    vNormal = aNormal;
    vLines = aLines;
    gl_Position = u_MVP * vec4(aPoint / u_range, 1.0);
}

#shader fragment
#version 330 core
in vec3 vPoint;
in vec3 vNormal;
in vec2 vLines;
out vec4 FragColor;

uniform float u_range;
uniform float u_step;
uniform vec3 u_color;
uniform float u_opacity;
uniform vec3 u_eye;                   // camera, in the coordinates of the cube

//PAINT
//LIGHTING

void main() {
    vec2 width = fwidth(vLines);
    vec3 far = abs(vPoint);
    if (max(far.x, max(far.y, far.z)) > u_range * 1.0001) discard;
    FragColor = vec4(shadeLines(vPoint, vNormal, vLines, width), u_opacity);
}
