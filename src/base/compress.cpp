// Packed data, for the figures. See compress.h
#include "base/compress.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <queue>

namespace {

struct Bits {
    std::string out;
    uint64_t hold = 0;
    int count = 0;
    void put(uint32_t value, int bits) { hold |= (uint64_t)value << count; for (count += bits; count >= 8; count -= 8, hold >>= 8) out += (char)(hold & 255); }
    void end() { if (count) out += (char)(hold & 255); hold = 0; count = 0; }
};

// Lengths of the codes of Huffman, of 15 bits at most, or 7 for the table of the tables
std::vector<int> lengthsOf(std::vector<uint32_t> times, int most) {
    const int n = (int)times.size();
    for (;;) {
        std::vector<int> parent(2 * n, -1), length(n, 0);
        using Entry = std::pair<uint64_t, int>;
        std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> heap;
        for (int i = 0; i < n; i++) if (times[i]) heap.push({times[i], i});
        if (heap.empty()) return length;
        if (heap.size() == 1) { length[heap.top().second] = 1; return length; }
        int next = n;
        while (heap.size() > 1) {
            const Entry a = heap.top(); heap.pop();
            const Entry b = heap.top(); heap.pop();
            parent[a.second] = parent[b.second] = next;
            heap.push({a.first + b.first, next++});
        }
        int longest = 0;
        for (int i = 0; i < n; i++) if (times[i]) { for (int k = i; parent[k] >= 0; k = parent[k]) length[i]++; longest = std::max(longest, length[i]); }
        if (longest <= most) return length;
        for (uint32_t& t : times) if (t) t = t / 2 + 1;        // with times that are more alike the codes are shorter
    }
}
std::vector<uint32_t> codesOf(const std::vector<int>& length) {
    std::vector<uint32_t> code(length.size(), 0);
    uint32_t next = 0;
    for (int bits = 1; bits <= 15; bits++, next <<= 1) for (size_t i = 0; i < length.size(); i++) if (length[i] == bits) {
        uint32_t reversed = 0;
        for (int k = 0; k < bits; k++) reversed |= ((next >> k) & 1) << (bits - 1 - k);
        code[i] = reversed; next++;
    }
    return code;
}

const int LENGTH_BASE[] = {3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258};
const int LENGTH_EXTRA[] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0};
const int DISTANCE_BASE[] = {1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577};
const int DISTANCE_EXTRA[] = {0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13};
template <size_t N> int place(const int (&base)[N], int value) { return (int)(std::upper_bound(base, base + N, value) - base) - 1; }

struct Token { uint16_t length, distance; };                    // without a distance, length is the byte

void block(Bits& bits, const std::vector<Token>& tokens, bool last) {
    std::vector<uint32_t> literals(286, 0), distances(30, 0);
    for (const Token& t : tokens) if (t.distance) { literals[257 + place(LENGTH_BASE, t.length)]++; distances[place(DISTANCE_BASE, t.distance)]++; } else literals[t.length]++;
    literals[256] = 1;
    if (std::all_of(distances.begin(), distances.end(), [](uint32_t t) { return t == 0; })) distances[0] = 1;
    const std::vector<int> a = lengthsOf(literals, 15), b = lengthsOf(distances, 15);
    const std::vector<uint32_t> ca = codesOf(a), cb = codesOf(b);
    // Both tables, one after the other. 16: again the last one, 17 and 18: many zeros
    std::vector<int> all(a);
    all.insert(all.end(), b.begin(), b.end());
    std::vector<std::pair<int, int>> table;                     // symbol and its extra bits
    for (size_t i = 0; i < all.size();) {
        size_t run = 1;
        while (i + run < all.size() && all[i + run] == all[i]) run++;
        if (all[i] == 0 && run >= 3) { run = std::min<size_t>(run, 138); table.push_back(run < 11 ? std::pair{17, (int)run - 3} : std::pair{18, (int)run - 11}); }
        else if (run >= 4) { run = std::min<size_t>(run, 7); table.push_back({all[i], 0}); table.push_back({16, (int)run - 4}); }
        else { run = 1; table.push_back({all[i], 0}); }
        i += run;
    }
    std::vector<uint32_t> times(19, 0);
    for (const auto& [symbol, extra] : table) times[symbol]++;
    const std::vector<int> c = lengthsOf(times, 7);
    const std::vector<uint32_t> cc = codesOf(c);
    static const int order[] = {16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15};
    bits.put(last, 1); bits.put(2, 2);
    bits.put(286 - 257, 5); bits.put(30 - 1, 5); bits.put(19 - 4, 4);
    for (const int k : order) bits.put(c[k], 3);
    for (const auto& [symbol, extra] : table) { bits.put(cc[symbol], c[symbol]); if (symbol > 15) bits.put(extra, symbol == 16 ? 2 : symbol == 17 ? 3 : 7); }
    for (const Token& t : tokens) {
        if (!t.distance) { bits.put(ca[t.length], a[t.length]); continue; }
        const int l = place(LENGTH_BASE, t.length), d = place(DISTANCE_BASE, t.distance);
        bits.put(ca[257 + l], a[257 + l]); bits.put(t.length - LENGTH_BASE[l], LENGTH_EXTRA[l]);
        bits.put(cb[d], b[d]); bits.put(t.distance - DISTANCE_BASE[d], DISTANCE_EXTRA[d]);
    }
    bits.put(ca[256], a[256]);
}

} // namespace

std::string deflated(const std::string& data) {
    Bits bits;
    bits.out = "\x78\x9C";
    const unsigned char* p = (const unsigned char*)data.data();
    const int n = (int)data.size();
    std::vector<int> head(1 << 15, -1), before((size_t)n, -1);  // the last places with the same three bytes
    const auto hash = [&](int i) { return ((p[i] << 10) ^ (p[i + 1] << 5) ^ p[i + 2]) & 32767; };
    const auto keep = [&](int i) { if (i + 2 < n) { const int h = hash(i); before[i] = head[h]; head[h] = i; } };
    std::vector<Token> tokens;
    for (int i = 0; i < n;) {
        int best = 0, from = 0;
        if (i + 2 < n) {
            int tries = 48;
            for (int k = head[hash(i)]; k >= 0 && i - k <= 32768 && tries-- > 0; k = before[k]) {
                int length = 0;
                while (length < 258 && i + length < n && p[k + length] == p[i + length]) length++;
                if (length > best) { best = length; from = i - k; if (length == 258) break; }
            }
        }
        if (best >= 4 || (best == 3 && from < 4096)) {
            tokens.push_back({(uint16_t)best, (uint16_t)(from == 32768 ? 0 : from)});
            if (from == 32768) { tokens.back() = {p[i], 0}; best = 1; }
            for (int k = 0; k < best; k++) keep(i + k);
            i += best;
        } else { tokens.push_back({p[i], 0}); keep(i); i++; }
        if (tokens.size() >= 60000 && i < n) { block(bits, tokens, false); tokens.clear(); }
    }
    block(bits, tokens, true);
    bits.end();
    uint32_t a = 1, b = 0;                                      // the sum of Adler, to check the data
    for (int i = 0; i < n; i++) { a = (a + p[i]) % 65521; b = (b + a) % 65521; }
    for (const int shift : {8, 0}) bits.out += (char)((b >> shift) & 255);
    for (const int shift : {8, 0}) bits.out += (char)((a >> shift) & 255);
    return bits.out;
}

std::string pngFile(const std::vector<unsigned char>& pixels, int width, int height, int channels, double dpi) {
    static const std::vector<uint32_t> table = [] {
        std::vector<uint32_t> t(256);
        for (uint32_t i = 0; i < 256; i++) { uint32_t c = i; for (int k = 0; k < 8; k++) c = c & 1 ? 0xEDB88320u ^ (c >> 1) : c >> 1; t[i] = c; }
        return t;
    }();
    const auto whole = [](uint32_t v) { std::string s; for (int shift = 24; shift >= 0; shift -= 8) s += (char)((v >> shift) & 255); return s; };
    std::string file = "\x89PNG\r\n\x1A\n";
    const auto piece = [&](const std::string& name, const std::string& data) {
        const std::string all = name + data;
        uint32_t c = 0xFFFFFFFFu;
        for (const char x : all) c = table[(c ^ (unsigned char)x) & 255] ^ (c >> 8);
        file += whole((uint32_t)data.size()) + all + whole(c ^ 0xFFFFFFFFu);
    };
    piece("IHDR", whole((uint32_t)width) + whole((uint32_t)height) + std::string({8, (char)(channels == 4 ? 6 : 2), 0, 0, 0}));
    if (dpi > 0) { const std::string metre = whole((uint32_t)std::lround(dpi / 0.0254)); piece("pHYs", metre + metre + '\1'); }
    // Each row as its difference with the one above it, or with the point at its left: the one with the smallest numbers
    std::string rows;
    const size_t wide = (size_t)width * channels;
    for (int y = 0; y < height; y++) {
        const unsigned char* now = &pixels[y * wide];
        const unsigned char* above = y ? now - wide : nullptr;
        std::string left(wide, 0), up(wide, 0);
        long sumLeft = 0, sumUp = 0;
        for (size_t i = 0; i < wide; i++) {
            left[i] = (char)(now[i] - (i >= (size_t)channels ? now[i - channels] : 0));
            up[i] = (char)(now[i] - (above ? above[i] : 0));
            sumLeft += std::abs((int)(signed char)left[i]); sumUp += std::abs((int)(signed char)up[i]);
        }
        rows += sumLeft < sumUp ? '\1' + left : '\2' + up;
    }
    piece("IDAT", deflated(rows));
    piece("IEND", "");
    return file;
}
