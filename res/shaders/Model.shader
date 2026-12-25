#shader vertex
#version 330 core
// The parts that are built: cores, blocks, cylinders and coils
layout (location = 0) in vec3 aPlace;
layout (location = 1) in vec3 aNormal;   // to outside. 0 for the edges
layout (location = 2) in vec3 aColor;

uniform mat4 u_MVP;                      // from the cube [-1, 1] to the screen
uniform float u_scale;                   // from the graph to the cube
uniform float u_nearer;                  // for the edges
out vec3 vPlace;
out vec3 vNormal;
out vec3 vColor;

void main() {
    vPlace = aPlace * u_scale;
    vNormal = aNormal;
    vColor = aColor;
    gl_Position = u_MVP * vec4(vPlace, 1.0);
    gl_Position.z -= u_nearer * gl_Position.w;
}

#shader fragment
#version 330 core
in vec3 vPlace;
in vec3 vNormal;
in vec3 vColor;
out vec4 FragColor;

uniform vec3 u_eye;
uniform float u_opacity;
uniform vec4 u_clip;                     // what is beyond this plane is not seen: normal and distance. Normal 0: there is no plane

void main() {
    if (dot(vPlace, u_clip.xyz) > u_clip.w && dot(u_clip.xyz, u_clip.xyz) > 0.0) discard;
    vec3 far = abs(vPlace);
    if (max(far.x, max(far.y, far.z)) > 1.0001) discard;
    vec3 color = vColor;
    if (dot(vNormal, vNormal) > 0.0) {
        vec3 n = normalize(vNormal), view = normalize(u_eye - vPlace);
        if (dot(n, view) < 0.0) color *= 0.82;        // its inside, that is only seen where it is cut
        else {
            vec3 light = normalize(view + vec3(0.2, 0.3, 0.9));
            color = color * (0.45 + 0.6 * max(dot(n, light), 0.0)) + 0.08 * pow(max(dot(n, normalize(light + view)), 0.0), 40.0);
        }
    }
    FragColor = vec4(color, u_opacity);
}
