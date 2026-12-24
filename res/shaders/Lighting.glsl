uniform float u_lines;                // 1 to draw lines on the surface

// Color of a point p of a surface with normal n, with lines every u_step.
// width: size of a pixel at that point, in units of the graph
vec3 shade(vec3 p, vec3 n, vec2 width) {
    n = dot(n, n) > 0.0 ? normalize(n) : vec3(0.0, 0.0, 1.0);
    vec3 view = normalize(u_eye - p / u_range);
    if (dot(n, view) < 0.0) n = -n;
    vec3 light = normalize(view + vec3(0.2, 0.3, 0.9));
    float diffuse = max(dot(n, light), 0.0);
    float shine = pow(max(dot(n, normalize(light + view)), 0.0), 40.0);
    vec3 color = paint(p) * (0.45 + 0.6 * diffuse) + 0.12 * shine;
    vec2 d = abs(fract(p.xy / u_step - 0.5) - 0.5) * u_step / max(width, vec2(1e-6 * u_range));
    return mix(color, color * 0.6, u_lines * 0.6 * (1.0 - smoothstep(0.3, 1.3, min(d.x, d.y))));
}
