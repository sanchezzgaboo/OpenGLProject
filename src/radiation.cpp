#include "radiation.h"
#include "background.h"

#include <algorithm>
#include <cmath>
#include <cstdint>

static const double SIGMA = 5.670374419e-8;      // of Stefan and Boltzmann, W/(m2 K4)
static double fourth(double t) { return t * t * t * t; }

Radiation::Radiation(const std::vector<double> (&lines)[3], const std::vector<short>& body, const std::vector<double>& emits, const Side (&sides)[3][2], int rays) {
    const int c[] = {(int)lines[0].size() - 1, (int)lines[1].size() - 1, (int)lines[2].size() - 1}, along[] = {1, c[0], c[0] * c[1]};
    std::vector<int> index[3][2];                // the face of each solid brick
    for (int d = 0; d < 3; d++) for (auto& v : index[d]) v.assign(body.size(), -1);
    for (int k = 0, q = 0; k < c[2]; k++) for (int j = 0; j < c[1]; j++) for (int i = 0; i < c[0]; i++, q++) if (body[q] >= 0) {
        const int at[] = {i, j, k};
        for (int d = 0; d < 3; d++) for (const int up : {0, 1}) {
            if (up ? at[d] + 1 >= c[d] : at[d] == 0) continue;
            const int o = q + (up ? along[d] : -along[d]);
            if (body[o] >= 0) continue;
            Face f;
            f.solid = q; f.air = o; f.axis = d; f.up = up; f.emits = std::clamp(emits[body[q]], 0.0, 0.999);
            f.area = 1;
            for (int e = 0; e < 3; e++) if (e != d) f.area *= lines[e][at[e] + 1] - lines[e][at[e]];
            index[d][up][q] = (int)faces.size();
            faces.push_back(f);
        }
    }
    const int n = (int)faces.size();
    first.assign(n + 1, 0); outside.assign(n, 0); all.assign(n, 0); leaves.assign(n, 0);
    if (!n) return;
    const int many = std::clamp(rays / n, 24, 512);
    std::vector<int> hits((size_t)n * many, -1);
    parallelFor((n + 255) / 256, [&](int block) { for (int a = block * 256; a < std::min(n, (block + 1) * 256); a++) {
        const Face& f = faces[a];
        const int e = (f.axis + 1) % 3, g = (f.axis + 2) % 3, start[] = {f.air % c[0], f.air / c[0] % c[1], f.air / along[2]};
        // Four numbers for each ray, that fill their box evenly, and other ones for each face
        uint64_t seed = 0x9E3779B97F4A7C15ull * (uint64_t)(a + 1);
        double shift[4];
        for (double& v : shift) { seed ^= seed >> 30; seed *= 0xBF58476D1CE4E5B9ull; seed ^= seed >> 27; seed *= 0x94D049BB133111EBull; seed ^= seed >> 31; v = (seed >> 11) * 0x1.0p-53; }
        static const double steps[] = {0.8566748838545029, 0.7338918566271260, 0.6287067210378087, 0.5385972572236101};
        for (int r = 0; r < many; r++) {
            double u[4];
            for (int i = 0; i < 4; i++) { u[i] = shift[i] + steps[i] * (r + 1); u[i] -= std::floor(u[i]); }
            const double sine = std::sqrt(u[0]), turn = 6.283185307179586 * u[1];
            double way[3], place[3];
            way[f.axis] = (f.up ? 1 : -1) * std::sqrt(std::max(1 - u[0], 1e-12)); way[e] = sine * std::cos(turn); way[g] = sine * std::sin(turn);
            int at[] = {start[0], start[1], start[2]};
            place[f.axis] = lines[f.axis][at[f.axis] + (f.up ? 0 : 1)];
            place[e] = lines[e][at[e]] + u[2] * (lines[e][at[e] + 1] - lines[e][at[e]]); place[g] = lines[g][at[g]] + u[3] * (lines[g][at[g] + 1] - lines[g][at[g]]);
            // From brick to brick
            double next[3], back[3];
            for (int d = 0; d < 3; d++) { back[d] = std::fabs(way[d]) > 1e-12 ? 1 / way[d] : 1e30; next[d] = std::fabs(way[d]) > 1e-12 ? (lines[d][at[d] + (way[d] > 0)] - place[d]) * back[d] : 1e30; }
            for (int s = 0, turns = 0; s < 20000; s++) {
                const int d = next[0] < next[1] ? next[0] < next[2] ? 0 : 2 : next[1] < next[2] ? 1 : 2;
                const bool up = way[d] > 0;
                const double here = next[d];
                if (up ? at[d] + 1 >= c[d] : at[d] == 0) {
                    if (sides[d][up].kind == Shines) { hits[(size_t)a * many + r] = -2 - (2 * d + up); break; }
                    if (++turns > 60) break;
                    way[d] = -way[d]; back[d] = -back[d];
                    next[d] = here + (lines[d][at[d] + 1] - lines[d][at[d]]) * std::fabs(back[d]);
                    continue;
                }
                at[d] += up ? 1 : -1;
                const int q = at[0] + c[0] * at[1] + along[2] * at[2];
                if (body[q] >= 0) { hits[(size_t)a * many + r] = index[d][!up][q]; break; }
                next[d] = here + (lines[d][at[d] + 1] - lines[d][at[d]]) * std::fabs(back[d]);
            }
        }
    } });
    // Half from the rays of one face, and half from the ones of the other
    for (int a = 0; a < n; a++) for (int r = 0; r < many; r++) if (const int b = hits[(size_t)a * many + r]; b >= 0 && b != a) { first[a + 1]++; first[b + 1]++; }
    for (int a = 0; a < n; a++) first[a + 1] += first[a];
    other.resize(first[n]); weight.resize(first[n]);
    std::vector<size_t> at(first.begin(), first.end() - 1);
    for (int a = 0; a < n; a++) {
        const double part = faces[a].area / many;
        for (int r = 0; r < many; r++) {
            const int b = hits[(size_t)a * many + r];
            if (b >= 0 && b != a) {
                other[at[a]] = b; weight[at[a]++] = (float)(part / 2); other[at[b]] = a; weight[at[b]++] = (float)(part / 2);
                all[a] += part / 2; all[b] += part / 2;
            } else if (b <= -2) { const Side& s = sides[(-2 - b) / 2][(-2 - b) % 2]; outside[a] += part * SIGMA * fourth(s.kelvin); all[a] += part; }
        }
    }
}

// What leaves a face is what it emits and what it gives back of the light that arrives
void Radiation::exchange(double tolerance, int most) {
    const int n = (int)faces.size();
    const auto arrives = [&](int a) { double sum = outside[a]; for (size_t i = first[a]; i < first[a + 1]; i++) sum += weight[i] * leaves[other[i]]; return sum; };
    for (int a = 0; a < n; a++) if (leaves[a] == 0) leaves[a] = SIGMA * fourth(faces[a].kelvin);
    for (int k = 0; k < most; k++) {
        double change = 0, large = 0;
        for (int a = 0; a < n; a++) if (all[a] > 0) {
            const Face& f = faces[a];
            const double c = f.area * f.emits / (1 - f.emits), now = (c * SIGMA * fourth(f.kelvin) + arrives(a)) / (c + all[a]);
            change = std::max(change, std::fabs(now - leaves[a])); large = std::max(large, now);
            leaves[a] = now;
        }
        if (change <= tolerance * large) break;
    }
    parallelFor((n + 1023) / 1024, [&](int block) { for (int a = block * 1024; a < std::min(n, (block + 1) * 1024); a++) {
        Face& f = faces[a];
        f.conducts = 0; f.sees = f.kelvin;
        if (!(all[a] > 0) || !(f.emits > 0)) continue;
        const double c = f.area * f.emits / (1 - f.emits);
        f.sees = std::pow(arrives(a) / all[a] / SIGMA, 0.25);
        f.conducts = c * all[a] / (c + all[a]) * SIGMA * (f.kelvin * f.kelvin + f.sees * f.sees) * (f.kelvin + f.sees);
    } });
}
