// Color conversions, from the color spaces of Desmos to sRGB. This file is also compiled as C++, see colors.cpp.
// The Ok spaces are from B. Ottosson, "A perceptual color space for image processing" and "Okhsv and Okhsl", MIT license

float k_gamma(float c) { return c <= 0.0031308f ? 12.92f * max(c, 0.0f) : 1.055f * pow(c, 1.0f / 2.4f) - 0.055f; }
vec3 k_encode(vec3 c) { return clamp(vec3(k_gamma(c.x), k_gamma(c.y), k_gamma(c.z)), vec3(0.0f), vec3(1.0f)); }

vec3 k_oklabToLinear(vec3 c) {
    float l = c.x + 0.3963377774f * c.y + 0.2158037573f * c.z;
    float m = c.x - 0.1055613458f * c.y - 0.0638541728f * c.z;
    float s = c.x - 0.0894841775f * c.y - 1.2914855480f * c.z;
    l = l * l * l; m = m * m * m; s = s * s * s;
    return vec3(4.0767416621f * l - 3.3077115913f * m + 0.2309699292f * s,
                -1.2684380046f * l + 2.6097574011f * m - 0.3413193965f * s,
                -0.0041960863f * l - 0.7034186147f * m + 1.7076147010f * s);
}

vec3 k_rgb(vec3 c) { return clamp(c / 255.0f, vec3(0.0f), vec3(1.0f)); }
vec3 k_hsv(vec3 c) {
    float s = clamp(c.y, 0.0f, 1.0f), v = clamp(c.z, 0.0f, 1.0f);
    vec3 h = abs(fract(vec3(c.x / 360.0f) + vec3(1.0f, 2.0f / 3.0f, 1.0f / 3.0f)) * 6.0f - vec3(3.0f)) - vec3(1.0f);
    return v * (vec3(1.0f) + s * (clamp(h, vec3(0.0f), vec3(1.0f)) - vec3(1.0f)));
}
vec3 k_oklab(vec3 c) { return k_encode(k_oklabToLinear(c)); }
vec3 k_oklch(vec3 c) { float h = c.z * 0.01745329252f; return k_oklab(vec3(c.x, c.y * cos(h), c.y * sin(h))); }

// Largest saturation of a hue inside of sRGB
float k_saturation(float a, float b) {
    float k0 = 1.35733652f, k1 = -0.00915799f, k2 = -1.15130210f, k3 = -0.50559606f, k4 = 0.00692167f;
    vec3 w = vec3(-0.0041960863f, -0.7034186147f, 1.7076147010f);
    if (-1.88170328f * a - 0.80936493f * b > 1.0f) {
        k0 = 1.19086277f; k1 = 1.76576728f; k2 = 0.59662641f; k3 = 0.75515197f; k4 = 0.56771245f;
        w = vec3(4.0767416621f, -3.3077115913f, 0.2309699292f);
    } else if (1.81444104f * a - 1.19445276f * b > 1.0f) {
        k0 = 0.73956515f; k1 = -0.45954404f; k2 = 0.08285427f; k3 = 0.12541070f; k4 = 0.14503204f;
        w = vec3(-1.2684380046f, 2.6097574011f, -0.3413193965f);
    }
    float S = k0 + k1 * a + k2 * b + k3 * a * a + k4 * a * b;
    vec3 k = vec3(0.3963377774f * a + 0.2158037573f * b, -0.1055613458f * a - 0.0638541728f * b, -0.0894841775f * a - 1.2914855480f * b);
    vec3 l = vec3(1.0f) + S * k;                    // one step of Halley
    float f = dot(w, l * l * l), f1 = dot(w, 3.0f * k * l * l), f2 = dot(w, 6.0f * k * k * l);
    return S - f * f1 / (f1 * f1 - 0.5f * f * f2);
}
float k_toeInverse(float x) { return (x * x + 0.206f * x) / (1.206f / 1.03f * (x + 0.03f)); }
vec3 k_okhsv(vec3 c) {
    float h = c.x * 0.01745329252f, s = clamp(c.y, 0.0f, 1.0f), v = clamp(c.z, 0.0f, 1.0f);
    if (v <= 0.0f) return vec3(0.0f);
    float a = cos(h), b = sin(h), S = k_saturation(a, b);
    vec3 most = k_oklabToLinear(vec3(1.0f, S * a, S * b));
    float L = pow(1.0f / max(max(most.x, most.y), most.z), 1.0f / 3.0f), C = L * S;
    float Sm = C / L, Tm = C / (1.0f - L), k = 1.0f - 0.5f / Sm, d = 0.5f + Tm - Tm * k * s;
    float Lv = 1.0f - s * 0.5f / d, Cv = s * Tm * 0.5f / d;
    float Lt = k_toeInverse(Lv), Ct = Cv * Lt / Lv;
    L = k_toeInverse(v * Lv); C = v * Cv * L / (v * Lv);
    vec3 scale = k_oklabToLinear(vec3(Lt, a * Ct, b * Ct));
    float fit = pow(1.0f / max(max(scale.x, scale.y), max(scale.z, 1e-6f)), 1.0f / 3.0f);
    return k_encode(k_oklabToLinear(vec3(L * fit, C * fit * a, C * fit * b)));
}
