#shader vertex
#version 330 core
layout (location = 0) in vec2 aPos;

out vec2 vUV;

void main() {
    vUV = aPos * 0.5 + 0.5;
    gl_Position = vec4(aPos, 0.0, 1.0);
}


#shader fragment
#version 330 core

in vec2 vUV;
out vec4 FragColor;

uniform vec2 u_resolution;
uniform vec2 u_pan;
uniform float u_zoom;
uniform vec4 u_Color; //Uniform variable to set the color from the application

const float PI = 3.14159265359;

// anti-aliased grid
float grid(vec2 p, float scale) {
    vec2 g = p * scale;

    vec2 d = abs(fract(g - 0.5) - 0.5) / fwidth(g);
    float line = min(d.x, d.y);

    return 1.0 - clamp(line, 0.0, 1.0);
}
float plot(vec2 p) {
    float y = sin(2*PI*p.x - 2*PI/3);

    float d = abs(p.y - y);
    float thickness = fwidth(p.y) * 1.0;

    return 1.0 - smoothstep(thickness, thickness * 2.0, d);
}
float plot2(vec2 p) {
    float y = sin(2*PI*p.x);

    float d = abs(p.y - y);
    float thickness = fwidth(p.y) * 1.0;

    return 1.0 - smoothstep(thickness, thickness * 2.0, d);
}
void main() {
    // --- world coordinates ---
    vec2 p = (vUV * u_resolution - 0.5 * u_resolution) / u_zoom + u_pan;

    // --- log zoom ---
    float logZoom = log(u_zoom) / log(10.0);

    // base scale
    float base = pow(10.0, floor(logZoom));

    // interpolation factor
    float t = fract(logZoom);

    // --- grids ---
    float gMajor1 = grid(p, 1.0 / base);
    float gMajor2 = grid(p, 1.0 / (base * 10.0));
    float gMajor  = mix(gMajor1, gMajor2, t);

    float gMinor = grid(p, 1.0 / (base * 0.1));

    // optional fade
    float fade = smoothstep(0.2, 0.8, t);
    gMinor *= fade;

    // compute axes first
    float axisX = 1.0 - smoothstep(0.0, 1.0, abs(p.y) / fwidth(p.y));
    float axisY = 1.0 - smoothstep(0.0, 1.0, abs(p.x) / fwidth(p.x));

    float axisMask = max(axisX, axisY);
    vec3 color = vec3(0.0);

    // mask grid near axes
    //g1 *= (1.0 - axisMask);
    //g2 *= (1.0 - axisMask);
    //g2 *= smoothstep(0.2, 1.0, u_zoom);
    // layered coloring
    color = mix(color, vec3(0.2), gMinor * 0.5);
    color = mix(color, vec3(0.7), gMajor);

    // axes on top
    color = mix(color, vec3(1.0, 0.2, 0.2), axisX);
    color = mix(color, vec3(0.2, 1.0, 0.2), axisY);

    

    float curve = plot(p);
    color += vec3(1.0, 1.0, 0.0) * curve;

    float curve2 = plot2(p);
    color += vec3(1.0, 0.5, 0.0) * curve2;

    FragColor = vec4(color, 1.0);
}