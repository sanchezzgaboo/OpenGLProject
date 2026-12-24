#shader vertex
#version 330 core
// Curves and points in 3D. The processor gives them their width on the screen
layout (location = 0) in vec4 aPlace;    // on the screen
layout (location = 1) in vec3 aPoint;    // in the graph
layout (location = 2) in vec3 aSide;     // across the line from -1 to 1, length until here in pixels, and 1 for a point or -opacity for an arrow

out vec3 vPoint;
noperspective out vec3 vSide;

void main() {
    vPoint = aPoint;
    vSide = aSide;
    gl_Position = aPlace;
}

#shader fragment
#version 330 core
in vec3 vPoint;
noperspective in vec3 vSide;
out vec4 FragColor;

uniform float u_opacity;
uniform float u_dash;                    // of each dash, in pixels. 0: a whole line
uniform float u_period;
uniform vec3 u_color;
//PAINT

void main() {
    vec3 color = paint(vPoint);
    if (vSide.z > 0.5) {                 // a small ball
        float r = dot(vSide.xy, vSide.xy);
        if (r > 1.0) discard;
        FragColor = vec4(color * (0.75 + 0.35 * sqrt(1.0 - r)), u_opacity);
        return;
    }
    if (vSide.z < 0.0) { FragColor = vec4(color, u_opacity * -vSide.z); return; }
    if (u_dash > 0.0 && abs(mod(vSide.y, u_period) - 0.5 * u_period) > 0.5 * u_dash) discard;
    FragColor = vec4(color * (1.0 - 0.25 * vSide.x * vSide.x), u_opacity);
}
