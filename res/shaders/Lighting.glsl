uniform float u_lines;                // 1 to draw lines on the surface

// Color of a point p of a surface with normal n, with lines where the parts of q are whole numbers.
// width: how much q changes in a pixel
vec3 shadeLines(vec3 p, vec3 n, vec2 q, vec2 width) {
    n = dot(n, n) > 0.0 ? normalize(n) : vec3(0.0, 0.0, 1.0);
    vec3 view = normalize(u_eye - p / u_range);
    if (dot(n, view) < 0.0) n = -n;
    vec3 light = normalize(view + vec3(0.2, 0.3, 0.9));
    float diffuse = max(dot(n, light), 0.0);
    float shine = pow(max(dot(n, normalize(light + view)), 0.0), 40.0);
    vec3 color = paint(p) * (0.45 + 0.6 * diffuse) + 0.12 * shine;
    vec2 d = abs(fract(q - 0.5) - 0.5) / max(width, vec2(1e-6));
    return mix(color, color * 0.6, u_lines * 0.6 * (1.0 - smoothstep(0.3, 1.3, min(d.x, d.y))));
}

// The same with lines every u_step of x and y
vec3 shade(vec3 p, vec3 n, vec2 width) { return shadeLines(p, n, p.xy / u_step, max(width, vec2(1e-6 * u_range)) / u_step); }
