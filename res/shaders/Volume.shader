#shader vertex
#version 330 core
// A block with a value in each place, that can be seen through
layout (location = 0) in vec2 aPosition;
out vec2 vScreen;

void main() {
    vScreen = aPosition;
    gl_Position = vec4(aPosition, 0.0, 1.0);
}

#shader fragment
#version 330 core
in vec2 vScreen;
out vec4 FragColor;

uniform mat4 u_inverse;                  // from the screen to the graph
uniform vec3 u_eye;
uniform vec3 u_low;                      // corners of the block
uniform vec3 u_high;
uniform sampler3D u_values;              // from -1 or 0 to 1
uniform float u_size;                    // points of each side. The first and the last are on the faces
uniform float u_signed;                  // 1: also negative values, and 0 is not seen
uniform float u_haze;                    // seen where the value is 0, when there are no negative ones
uniform float u_density;                 // of the strongest value
uniform vec3 u_colors[9];
uniform vec4 u_plane;                    // what is behind it is not seen: normal, and distance. Normal 0: there is no plane

vec3 paint(float part) {
    float x = 8.0 * clamp(part, 0.0, 1.0);
    int i = min(int(x), 7);
    return mix(u_colors[i], u_colors[i + 1], x - float(i));
}

// Adds the light of each part of the ray, from the eye to the back
void main() {
    vec4 far = u_inverse * vec4(vScreen, 1.0, 1.0);
    vec3 direction = normalize(far.xyz / far.w - u_eye);
    vec3 a = (u_low - u_eye) / direction, b = (u_high - u_eye) / direction;
    vec3 near3 = min(a, b), far3 = max(a, b);
    float start = max(max(near3.x, near3.y), max(near3.z, 0.0));
    float end = min(far3.x, min(far3.y, far3.z));
    if (start >= end) discard;
    float toward = dot(u_plane.xyz, direction);
    if (abs(toward) > 1e-6) {
        float at = (u_plane.w - dot(u_plane.xyz, u_eye)) / toward;
        if (at > start && at < end) end = at;
        else if (at > 0.0 && at <= start) discard;
    }

    const int STEPS = 96;
    float whole = length(u_high - u_low), size = whole / float(STEPS);
    // Each pixel starts at another place, so the steps are not seen as layers
    float place = start + size * fract(52.9829189 * fract(dot(gl_FragCoord.xy, vec2(0.06711056, 0.00583715))));
    vec3 color = vec3(0.0);
    float open = 1.0;                    // light that still goes through
    for (int i = 0; i <= STEPS && place < end && open > 0.01; i++, place += size) {
        vec3 inside = (u_eye + place * direction - u_low) / (u_high - u_low);
        float value = texture(u_values, (0.5 + inside * (u_size - 1.0)) / u_size).r;
        float strength = clamp(abs(value), 0.0, 1.0);
        float density = u_signed > 0.5 ? smoothstep(0.01, 0.3, strength) : u_haze + (1.0 - u_haze) * strength;
        float part = 1.0 - exp(-u_density * density * size / whole);
        color += open * part * paint(u_signed > 0.5 ? 0.5 + 0.5 * value : value);
        open *= 1.0 - part;
    }
    FragColor = vec4(color, 1.0 - open); // the color is already multiplied by its opacity
}
