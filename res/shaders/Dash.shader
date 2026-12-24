#shader vertex
#version 330 core
// Dashes of a line. Each piece of the line covers all the dashes that touch it, and GL_MAX joins them
layout (location = 0) in vec2 aPos;
layout (location = 1) in vec4 aEnds;     // of the piece, in pixels
layout (location = 2) in vec2 aPhase;    // length of the line before the piece, and length of a dash and its gap

uniform vec2 u_pixels;                   // size of the graph
uniform float u_radius;
out vec2 vPlace;                         // along the piece, and across
flat out float vLength;
flat out vec2 vPhase;

void main() {
    vec2 d = aEnds.zw - aEnds.xy;
    vLength = length(d);
    d = vLength > 0.0 ? d / vLength : vec2(1.0, 0.0);
    float reach = u_radius + 1.0;
    vPlace = vec2(aPos.x < 0.0 ? -reach : vLength + reach, aPos.y * reach);
    vPhase = aPhase;
    gl_Position = vec4(2.0 * (aEnds.xy + d * vPlace.x + vec2(-d.y, d.x) * vPlace.y) / u_pixels - 1.0, 0.0, 1.0);
}

#shader fragment
#version 330 core
in vec2 vPlace;
flat in float vLength;
flat in vec2 vPhase;
out vec4 FragColor;

uniform float u_radius;
uniform float u_dash;                    // of the straight part of each dash. 0: dots

void main() {
    float along = clamp(vPlace.x, 0.0, vLength), s = mod(vPhase.x + along, vPhase.y);
    float gap = max(abs(s - 0.5 * vPhase.y) - 0.5 * u_dash, 0.0);      // to the nearest dash, along the line
    float d = length(vec2(length(vec2(vPlace.x - along, vPlace.y)), gap));
    FragColor = vec4(1.0 - smoothstep(u_radius - 0.6, u_radius + 0.6, d));
}
