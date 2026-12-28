// The film of a gas: its numbers with few bits, the file, its folder, and the calculation that adds pictures. See gas_film.h
#include "physics/air/gas_film.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <thread>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#include <io.h>
#else
#include <unistd.h>
#endif

namespace fs = std::filesystem;
using glm::dvec3;

static const char MARK[] = "OpenGL Grapher film 1\n";
static const unsigned FRAME = 0x4d415246;        // "FRAM"

// ------------------------------------------------------------------ The numbers in few bits

// The bits of the differences, in groups of 16. The first four of a group say how: 0 all are zero, 1 to 7 a Rice code whose last part has that many less one, 8 all the bits
namespace {
struct Writer {
    std::vector<unsigned char>& out;
    unsigned long long room = 0;
    int have = 0;
    void put(unsigned value, int bits) { room |= (unsigned long long)value << have; have += bits; while (have >= 8) { out.push_back((unsigned char)room); room >>= 8; have -= 8; } }
    void end() { if (have > 0) { out.push_back((unsigned char)room); room = 0; have = 0; } }
};
struct Reader {
    const unsigned char *at, *end;
    unsigned long long room = 0;
    int have = 0;
    void fill() { while (have <= 56 && at < end) { room |= (unsigned long long)*at++ << have; have += 8; } }
    unsigned take(int bits) { const unsigned v = (unsigned)(room & ((1u << bits) - 1)); room >>= bits; have -= bits; return v; }
};
const int GROUP = 16, LONGEST = 20;
inline int guess(const unsigned char* above, const unsigned char* line, int i) {
    const int a = i ? line[i - 1] : above ? above[0] : 0;
    if (!above) return a;
    const int b = above[i], c = i ? above[i - 1] : b;
    return c >= std::max(a, b) ? std::min(a, b) : c <= std::min(a, b) ? std::max(a, b) : a + b - c;
}
}

std::vector<unsigned char> squeeze(const std::vector<unsigned char>& values, int width) {
    std::vector<unsigned char> out;
    out.reserve(values.size() / 3 + 64);
    Writer w{out};
    unsigned char group[GROUP];
    int many = 0;
    const auto send = [&] {
        for (int i = many; i < GROUP; i++) group[i] = 0;
        int best = 8, least = 8 * GROUP, sum = 0;
        for (int i = 0; i < GROUP; i++) sum += group[i];
        if (sum == 0) { w.put(0, 4); many = 0; return; }
        for (int k = 0; k < 7; k++) {
            int bits = 0;
            for (int i = 0; i < GROUP; i++) { const int high = group[i] >> k; bits += high < LONGEST ? high + 1 + k : 1000; }
            if (bits < least) { least = bits; best = k + 1; }
        }
        w.put(best, 4);
        for (int i = 0; i < GROUP; i++) {
            if (best == 8) { w.put(group[i], 8); continue; }
            const int k = best - 1, high = group[i] >> k;
            w.put(1u << high, high + 1);
            if (k) w.put(group[i] & ((1u << k) - 1), k);
        }
        many = 0;
    };
    const size_t rows = values.size() / width;
    for (size_t r = 0; r < rows; r++) {
        const unsigned char *line = &values[r * width], *above = r ? line - width : nullptr;
        for (int i = 0; i < width; i++) {
            const signed char d = (signed char)(line[i] - guess(above, line, i));
            group[many++] = (unsigned char)(d < 0 ? -2 * d - 1 : 2 * d);
            if (many == GROUP) send();
        }
    }
    if (many) send();
    w.end();
    return out;
}

bool expand(const unsigned char* from, size_t size, int width, std::vector<unsigned char>& values) {
    Reader in{from, from + size};
    unsigned char group[GROUP];
    int at = GROUP;
    const auto next = [&]() -> bool {
        in.fill();
        if (in.have < 4) return false;
        const int kind = (int)in.take(4);
        if (kind == 0) { std::memset(group, 0, GROUP); return true; }
        if (kind > 8) return false;
        for (int i = 0; i < GROUP; i++) {
            in.fill();
            if (kind == 8) { if (in.have < 8) return false; group[i] = (unsigned char)in.take(8); continue; }
            int high = 0;
            while (high < LONGEST && !(in.room >> high & 1)) high++;
            if (high >= LONGEST || in.have < high + kind) return false;
            in.take(high + 1);
            group[i] = (unsigned char)((high << (kind - 1)) + (kind > 1 ? in.take(kind - 1) : 0));
        }
        return true;
    };
    const size_t rows = values.size() / width;
    for (size_t r = 0; r < rows; r++) {
        unsigned char* line = &values[r * width];
        const unsigned char* above = r ? line - width : nullptr;
        for (int i = 0; i < width; i++) {
            if (at == GROUP) { if (!next()) return false; at = 0; }
            const int z = group[at++], d = z & 1 ? -(z + 1) / 2 : z / 2;
            line[i] = (unsigned char)(guess(above, line, i) + d);
        }
    }
    return true;
}

// ------------------------------------------------------------------ A frame

// Small values have more of the 256 levels: v = high * q * |q|
double GasFrame::value(int channel, size_t brick) const {
    if (part[channel].empty()) return 0;
    const int b = part[channel][brick];
    if (channel <= Smoke3) return high[channel] * b / 255.0;
    const double q = both(channel) ? (b - 128) / 127.0 : b / 255.0;
    return high[channel] * q * std::fabs(q);
}
size_t GasFrame::bytes() const { size_t n = light.size(); for (const auto& p : part) n += p.size(); return n; }

GasFrame frameOf(const GasSolver& solver, const GasProblem& p) {
    GasFrame f;
    const GasStatus& s = solver.status();
    f.time = s.time; f.mach = s.mach; f.mass = s.mass; f.thinnest = s.thinnest;
    const bool flat = p.c[2] == 1;
    const int nx = p.c[0], ny = p.c[1], nz = p.c[2];
    // The bricks of the solids next to the air have the values of that air, or there would be a dark line around them
    std::vector<std::pair<int, int>> beside;
    if (!p.body.empty()) for (int k = 0; k < nz; k++) for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
        const int n = i + nx * (j + ny * k);
        if (p.body[n] < 0) continue;
        bool found = false;
        for (int away = 1; away <= 2 && !found; away++) for (int d = 0; d < (flat ? 2 : 3) && !found; d++) for (const int way : {-away, away}) {
            int x[] = {i, j, k}; x[d] += way;
            if (x[d] < 0 || x[d] >= p.c[d]) continue;
            if (const int m = x[0] + nx * (x[1] + ny * x[2]); p.body[m] < 0) { beside.push_back({n, m}); found = true; break; }
        }
    }
    std::vector<float> size;
    for (int c = 0; c < GAS_CHANNELS; c++) {
        if (!flat && (c == SpeedY || c == SpeedZ)) continue;
        if (flat && c == SpeedZ) continue;
        std::vector<float> v = solver.channel((GasChannel)c);
        if (!flat && c == SpeedX) {
            const auto y = solver.channel(SpeedY), z = solver.channel(SpeedZ);
            parallelFor(nz, [&](int k) { for (size_t n = (size_t)nx * ny * k; n < (size_t)nx * ny * (k + 1); n++) v[n] = std::sqrt(v[n] * v[n] + y[n] * y[n] + z[n] * z[n]); });
        }
        if (c == Warm) parallelFor(ny * nz, [&](int r) { for (int i = 0; i < nx; i++) v[(size_t)nx * r + i] -= (float)p.kelvin; });
        if (c != SpeedX && c != SpeedY && c != Swirl && !(c == Warm && p.heats)) for (const auto& [n, m] : beside) v[n] = v[m];
        std::vector<float> most(ny * nz, 0.0f);
        parallelFor(ny * nz, [&](int r) { float h = 0; for (int i = 0; i < nx; i++) { const float a = std::fabs(v[(size_t)nx * r + i]); if (a > h) h = a; } most[r] = h; });
        float high = *std::max_element(most.begin(), most.end());
        // Less than this is only the error of single precision
        const double wind = std::max(1e-6, s.mach * (p.sound > 0 ? p.sound : p.realSound()));
        const double least = c <= Smoke3 ? 1e-3 : c == Warm ? 0.05 : c == Press ? 1e-4 * p.density() * wind * wind : c == Edge ? 1e-7 / p.step : c == Swirl ? 1e-5 * wind / p.step : 1e-6 * wind;
        if (!(high > least) || !std::isfinite(high)) continue;
        if (c <= Smoke3) high = std::max(high, 1.0f);
        f.high[c] = high;
        auto& o = f.part[c];
        o.resize(v.size());
        const bool two = GasFrame::both(c) && !(c == SpeedX && !flat);
        parallelFor(ny * nz, [&](int r) {
            for (size_t n = (size_t)nx * r; n < (size_t)nx * (r + 1); n++) {
                const float a = std::fabs(v[n]) / high, q = c <= Smoke3 ? a : std::sqrt(a);
                o[n] = (unsigned char)(two ? 128 + (int)std::lround(127 * (v[n] < 0 ? -q : q)) : (int)std::lround(255 * std::min(q, 1.0f)));
            }
        });
    }
    return f;
}

// ------------------------------------------------------------------ The file

std::string GasFilmInfo::text() const {
    std::ostringstream o;
    o.precision(17);
    o << "key=" << key << "\nname=" << name << "\nbricks=" << c[0] << ' ' << c[1] << ' ' << c[2] << "\nstep=" << step << "\nlow=" << low.x << ' ' << low.y << ' ' << low.z << "\nunit=" << unit
      << "\nspan=" << span << "\nframes=" << frames << "\nair=" << kelvin << ' ' << density << ' ' << speed << ' ' << sound << ' ' << realSound << ' ' << size << ' ' << viscosity;
    if (heats) o << "\nheats=" << faster << ' ' << depth;
    o << "\nbodies=";
    for (const int b : bodies) o << b << ' ';
    o << "\ngraph=\n" << graph;
    return o.str();
}
bool GasFilmInfo::read(const std::string& text) {
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
        const size_t e = line.find('=');
        if (e == std::string::npos) return false;
        const std::string name_ = line.substr(0, e), v = line.substr(e + 1);
        std::istringstream o(v);
        if (name_ == "key") key = v;
        else if (name_ == "name") name = v;
        else if (name_ == "bricks") o >> c[0] >> c[1] >> c[2];
        else if (name_ == "step") o >> step;
        else if (name_ == "low") o >> low.x >> low.y >> low.z;
        else if (name_ == "unit") o >> unit;
        else if (name_ == "span") o >> span;
        else if (name_ == "frames") o >> frames;
        else if (name_ == "air") o >> kelvin >> density >> speed >> sound >> realSound >> size >> viscosity;
        else if (name_ == "heats") heats = (bool)(o >> faster >> depth);
        else if (name_ == "bodies") { bodies.clear(); for (int b; o >> b;) bodies.push_back(b); }
        else if (name_ == "graph") { graph = text.substr(std::min(text.size(), (size_t)in.tellg() == (size_t)-1 ? text.size() : (size_t)in.tellg())); break; }
    }
    return !key.empty() && c[0] > 0 && c[1] > 0 && c[2] > 0 && bricks() < 100000000 && step > 0 && span > 0 && frames > 0 && frames < 1000000;
}

static std::FILE* openFile(const std::string& path, const char* how) {
#ifdef _WIN32
    return _wfopen(fs::u8path(path).c_str(), std::wstring(how, how + std::strlen(how)).c_str());
#else
    return std::fopen(path.c_str(), how);
#endif
}
static bool go(std::FILE* f, long long at) {
#ifdef _WIN32
    return _fseeki64(f, at, SEEK_SET) == 0;
#else
    return fseeko(f, at, SEEK_SET) == 0;
#endif
}
template <class T> static void put(std::vector<unsigned char>& o, const T& v) { const auto* p = reinterpret_cast<const unsigned char*>(&v); o.insert(o.end(), p, p + sizeof(T)); }
template <class T> static bool get(const std::vector<unsigned char>& o, size_t& at, T& v) { if (at + sizeof(T) > o.size()) return false; std::memcpy(&v, &o[at], sizeof(T)); at += sizeof(T); return true; }

GasFilm::~GasFilm() { if (file_) std::fclose(file_); }
std::shared_ptr<GasFilm> GasFilm::create(const std::string& path, const GasFilmInfo& info, std::string& error) {
    std::FILE* f = path.empty() ? nullptr : openFile(path, "w+b");
    const std::string text = info.text();
    const unsigned size = (unsigned)text.size();
    if (!f || std::fwrite(MARK, 1, sizeof MARK - 1, f) != sizeof MARK - 1 || std::fwrite(&size, 4, 1, f) != 1 || std::fwrite(text.data(), 1, size, f) != size || std::fflush(f)) {
        if (f) std::fclose(f);
        error = "The film cannot be written in " + path;
        return nullptr;
    }
    const auto film = std::shared_ptr<GasFilm>(new GasFilm(info, path, f));
    film->end_ = (long long)(sizeof MARK - 1 + 4 + size);
    return film;
}
std::shared_ptr<GasFilm> GasFilm::open(const std::string& path) {
    std::FILE* f = openFile(path, "r+b");
    if (!f) f = openFile(path, "rb");
    if (!f) return nullptr;
    char mark[sizeof MARK] = {};
    unsigned size = 0;
    GasFilmInfo info;
    std::string text;
    bool good = std::fread(mark, 1, sizeof MARK - 1, f) == sizeof MARK - 1 && !std::memcmp(mark, MARK, sizeof MARK - 1) && std::fread(&size, 4, 1, f) == 1 && size < (1u << 26);
    if (good) { text.resize(size); good = std::fread(text.data(), 1, size, f) == size && info.read(text); }
    if (!good) { std::fclose(f); return nullptr; }
    const auto film = std::shared_ptr<GasFilm>(new GasFilm(info, path, f));
    long long at = (long long)(sizeof MARK - 1 + 4 + size);
    std::error_code e;
    const long long all = (long long)fs::file_size(fs::u8path(path), e);
    // One that was not completely written does not count
    while (at + 16 <= all) {
        unsigned head[2];
        double time;
        if (!go(f, at) || std::fread(head, 4, 2, f) != 2 || std::fread(&time, 8, 1, f) != 1 || head[0] != FRAME || at + 8 + head[1] > all) break;
        Place place{at + 8, head[1], {time, {}, {}}};
        double some[3];
        unsigned forces = 0;
        if (std::fread(some, 8, 3, f) == 3 && std::fread(&forces, 4, 1, f) == 1 && forces < 1000 && 40 + 24ull * forces < head[1]) {
            auto& force = place.is.force;
            force.resize(forces);
            if (forces && std::fread(force.data(), 24, forces, f) != forces) force.clear();
            unsigned solids = 0;
            auto& heat = place.is.heat;
            if (info.heats && std::fread(&solids, 4, 1, f) == 1 && solids < 1000 && 44 + 24ull * forces + sizeof(GasHeat) * solids < head[1]) { heat.resize(solids); if (solids && std::fread(heat.data(), sizeof(GasHeat), solids, f) != solids) heat.clear(); }
        }
        film->places_.push_back(place);
        at += 8 + (long long)head[1];
    }
    film->end_ = at;
    return film;
}
int GasFilm::count() const { std::lock_guard<std::mutex> lock(mutex_); return (int)places_.size(); }
double GasFilm::time(int k) const { std::lock_guard<std::mutex> lock(mutex_); return k >= 0 && k < (int)places_.size() ? places_[k].is.time : 0; }
double GasFilm::bytes() const { std::lock_guard<std::mutex> lock(mutex_); return (double)end_; }

double GasFilm::pace(const std::vector<Moment>& moments, size_t body, const glm::dvec3& way) {
    // Only when the beginning is forgotten
    const size_t from = moments.size() * 2 / 5;
    if (moments.size() < from + 8) return 0;
    double mean = 0, sway = 0, all = 0;
    for (size_t k = from; k < moments.size(); k++) {
        if (moments[k].force.size() <= body) return 0;
        mean += glm::dot(moments[k].force[body], way) / double(moments.size() - from);
        all += glm::length(moments[k].force[body]) / double(moments.size() - from);
    }
    for (size_t k = from; k < moments.size(); k++) sway += std::pow(glm::dot(moments[k].force[body], way) - mean, 2) / double(moments.size() - from);
    sway = std::sqrt(sway);
    if (!(sway > 0.03 * all)) return 0;
    // When it goes up through its mean value, after it was clearly under it
    std::vector<double> ups;
    bool under = false;
    for (size_t k = from + 1; k < moments.size(); k++) {
        const double a = glm::dot(moments[k - 1].force[body], way) - mean, b = glm::dot(moments[k].force[body], way) - mean;
        if (a < -0.4 * sway) under = true;
        if (under && a < 0 && b >= 0) { ups.push_back(moments[k - 1].time + (moments[k].time - moments[k - 1].time) * a / (a - b)); under = false; }
    }
    if (ups.size() < 3) return 0;
    const double period = (ups.back() - ups.front()) / double(ups.size() - 1);
    for (size_t k = 1; k < ups.size(); k++) if (std::fabs(ups[k] - ups[k - 1] - period) > 0.25 * period) return 0;
    return 1 / period;
}

std::vector<GasFilm::Moment> GasFilm::moments() const {
    std::lock_guard<std::mutex> lock(mutex_);
    std::vector<Moment> out;
    for (const Place& p : places_) out.push_back(p.is);
    return out;
}

bool GasFilm::add(const GasFrame& f) {
    std::vector<unsigned char> parts[GAS_CHANNELS];
    parallelFor(GAS_CHANNELS, [&](int c) { if (!f.part[c].empty()) parts[c] = squeeze(f.part[c], info.c[0]); });
    std::vector<unsigned char> o;
    put(o, FRAME); put(o, 0u);
    put(o, f.time); put(o, f.mach); put(o, f.mass); put(o, f.thinnest);
    put(o, (unsigned)f.force.size());
    for (const dvec3& v : f.force) put(o, v);
    if (info.heats) { put(o, (unsigned)f.heat.size()); for (const GasHeat& h : f.heat) put(o, h); }
    for (int c = 0; c < GAS_CHANNELS; c++) { put(o, f.high[c]); put(o, (unsigned)parts[c].size()); }
    for (const auto& p : parts) o.insert(o.end(), p.begin(), p.end());
    const unsigned size = (unsigned)(o.size() - 8);
    std::memcpy(&o[4], &size, 4);
    std::lock_guard<std::mutex> lock(mutex_);
    if (!go(file_, end_) || std::fwrite(o.data(), 1, o.size(), file_) != o.size() || std::fflush(file_)) { std::clearerr(file_); return false; }
    places_.push_back({end_ + 8, size, {f.time, f.force, f.heat}});
    end_ += (long long)o.size();
    return true;
}
std::shared_ptr<GasFrame> GasFilm::read(int k) const {
    std::vector<unsigned char> o;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        if (k < 0 || k >= (int)places_.size()) return nullptr;
        o.resize(places_[k].size);
        if (!go(file_, places_[k].at) || std::fread(o.data(), 1, o.size(), file_) != o.size()) { std::clearerr(file_); return nullptr; }
    }
    auto f = std::make_shared<GasFrame>();
    size_t at = 0, where[GAS_CHANNELS] = {};
    unsigned forces = 0, sizes[GAS_CHANNELS] = {};
    if (!get(o, at, f->time) || !get(o, at, f->mach) || !get(o, at, f->mass) || !get(o, at, f->thinnest) || !get(o, at, forces) || forces > 100000) return nullptr;
    for (unsigned i = 0; i < forces; i++) { dvec3 v; if (!get(o, at, v)) return nullptr; f->force.push_back(v); }
    if (info.heats) { unsigned solids = 0; if (!get(o, at, solids) || solids > 100000) return nullptr; for (unsigned i = 0; i < solids; i++) { GasHeat h; if (!get(o, at, h)) return nullptr; f->heat.push_back(h); } }
    for (int c = 0; c < GAS_CHANNELS; c++) if (!get(o, at, f->high[c]) || !get(o, at, sizes[c])) return nullptr;
    for (int c = 0; c < GAS_CHANNELS; c++) { where[c] = at; at += sizes[c]; }
    if (at > o.size()) return nullptr;
    std::atomic<bool> good{true};
    parallelFor(GAS_CHANNELS, [&](int c) { if (sizes[c]) { f->part[c].resize(info.bricks()); if (!expand(&o[where[c]], sizes[c], info.c[0], f->part[c])) good = false; } });
    return good ? f : nullptr;
}
void GasFilm::cut(double time) {
    std::lock_guard<std::mutex> lock(mutex_);
    // The files are not made shorter: the next pictures are written over the old ones, and what is left behind has to stop being a picture
    bool some = false;
    while (!places_.empty() && places_.back().is.time > time * (1 + 1e-12)) { end_ = places_.back().at - 8; places_.pop_back(); some = true; }
    if (!some) return;
    std::fflush(file_);
#ifdef _WIN32
    if (go(file_, end_)) SetEndOfFile((HANDLE)_get_osfhandle(_fileno(file_)));
#else
    if (ftruncate(fileno(file_), end_)) {}
#endif
}

static std::string statePath(const std::string& path) { return path + ".state"; }
bool GasFilm::hasState() const { std::error_code e; return fs::is_regular_file(fs::u8path(statePath(path)), e); }
bool GasFilm::saveState(const std::vector<float>& state) const {
    // In another file first, so the old one stays if something fails
    const std::string now = statePath(path), next = now + ".new";
    std::FILE* f = openFile(next, "wb");
    if (!f) return false;
    const bool good = std::fwrite(state.data(), sizeof(float), state.size(), f) == state.size();
    const bool closed = std::fclose(f) == 0;
    std::error_code e;
    if (good && closed) fs::rename(fs::u8path(next), fs::u8path(now), e);
    else fs::remove(fs::u8path(next), e);
    return good && closed && !e;
}
bool GasFilm::readState(std::vector<float>& state) const {
    std::error_code e;
    const auto size = fs::file_size(fs::u8path(statePath(path)), e);
    if (e || size == 0 || size % sizeof(float) || size > (1ull << 34)) return false;
    std::FILE* f = openFile(statePath(path), "rb");
    if (!f) return false;
    state.resize((size_t)(size / sizeof(float)));
    const bool good = std::fread(state.data(), sizeof(float), state.size(), f) == state.size();
    std::fclose(f);
    return good;
}

// ------------------------------------------------------------------ The folder of the films

std::string films::folder() {
    fs::path folder;
#ifdef _WIN32
    if (const wchar_t* own = _wgetenv(L"OPENGL_GRAPHER_FILMS")) folder = own;          // for the tests
    else if (const wchar_t* local = _wgetenv(L"LOCALAPPDATA")) folder = fs::path(local) / "OpenGL Grapher" / "Films";
#else
    if (const char* own = std::getenv("OPENGL_GRAPHER_FILMS")) folder = own;
    else if (const char* data = std::getenv("XDG_DATA_HOME")) folder = fs::path(data) / "OpenGL Grapher" / "Films";
    else if (const char* home = std::getenv("HOME")) folder = fs::path(home) / ".local" / "share" / "OpenGL Grapher" / "Films";
#endif
    if (folder.empty()) return "";
    std::error_code error;
    fs::create_directories(folder, error);
    return error ? "" : folder.u8string();
}
std::string films::pathOf(const std::string& key, const std::string& name) {
    const std::string where = folder();
    if (where.empty()) return "";
    std::string clean;
    for (const char ch : name) clean += std::strchr("\\/:*?\"<>|", ch) || (unsigned char)ch < 32 ? ' ' : ch;
    return (fs::u8path(where) / fs::u8path(clean.substr(0, 80) + " " + key + ".film")).u8string();
}
std::string films::find(const std::string& key) {
    const std::string where = folder();
    std::error_code error;
    if (!where.empty()) for (const auto& f : fs::directory_iterator(fs::u8path(where), error)) {
        const std::string name = f.path().filename().u8string();
        if (name.size() > key.size() + 5 && name.compare(name.size() - key.size() - 5, std::string::npos, key + ".film") == 0) return f.path().u8string();
    }
    return "";
}
std::vector<films::Saved> films::all() {
    std::vector<Saved> out;
    const std::string where = folder();
    std::error_code error;
    if (!where.empty()) for (const auto& f : fs::directory_iterator(fs::u8path(where), error)) {
        if (f.path().extension() != ".film") continue;
        const auto film = GasFilm::open(f.path().u8string());
        if (!film) continue;
        Saved s;
        s.path = film->path; s.name = film->info.name; s.bytes = film->bytes(); s.frames = film->count(); s.wanted = film->info.frames + 1;
        std::error_code e;
        if (const auto more = fs::file_size(fs::u8path(statePath(s.path)), e); !e) s.bytes += (double)more;
        s.date = (long long)fs::last_write_time(f.path(), e).time_since_epoch().count();
        out.push_back(s);
    }
    std::sort(out.begin(), out.end(), [](const Saved& a, const Saved& b) { return a.date > b.date; });
    return out;
}
bool films::remove(const std::string& path) {
    std::error_code e;
    if (fs::u8path(path).extension() != ".film") return false;
    fs::remove(fs::u8path(statePath(path)), e);
    return fs::remove(fs::u8path(path), e);
}
double films::freeDisk() {
    std::error_code e;
    const std::string where = folder();
    const auto s = where.empty() ? fs::space_info{0, 0, 0} : fs::space(fs::u8path(where), e);
    return e ? 0 : (double)s.available / 1048576;
}
double films::freeMemory() {
#ifdef _WIN32
    MEMORYSTATUSEX m;
    m.dwLength = sizeof m;
    return GlobalMemoryStatusEx(&m) ? (double)m.ullAvailPhys / 1048576 : 1e6;
#else
    return (double)sysconf(_SC_AVPHYS_PAGES) * sysconf(_SC_PAGESIZE) / 1048576;
#endif
}

// ------------------------------------------------------------------ The calculation

void GasRun::start(std::shared_ptr<GasFilm> film, std::function<GasProblem()> make) {
    if (busy()) return;
    shared_ = std::make_shared<Shared>();
    shared_->film = std::move(film);
    shared_->report.state = Starting;
    // The Job is given to itself, because it asks if the program is closing
    auto own = std::make_shared<std::atomic<JobPtr*>>(nullptr);
    auto place = std::make_shared<JobPtr>();
    job_ = Background::startAlone([shared = shared_, make = std::move(make), own, place] {
        while (!own->load()) std::this_thread::yield();
        const auto fail = [&](const std::string& why) { std::lock_guard<std::mutex> lock(shared->mutex); shared->report.state = Failed; shared->report.message = why; };
        try { work(*shared, make(), *place); }
        catch (const std::bad_alloc&) { fail("There is not enough memory. Use less detail"); }
        catch (const std::exception& e) { fail(e.what()); }
    });
    *place = job_;
    own->store(place.get());
}
void GasRun::wait() { while (busy()) std::this_thread::sleep_for(std::chrono::milliseconds(5)); }
GasRun::Report GasRun::report() const {
    if (!shared_) return {};
    std::lock_guard<std::mutex> lock(shared_->mutex);
    return shared_->report;
}

void GasRun::work(Shared& s, const GasProblem& p, const JobPtr& job) {
    using Clock = std::chrono::steady_clock;
    const auto since = [](Clock::time_point t) { return std::chrono::duration<double>(Clock::now() - t).count(); };
    const auto say = [&](State state, const std::string& message = "") { { std::lock_guard<std::mutex> lock(s.mutex); s.report.state = state; if (!message.empty()) s.report.message = message; } Background::changed(); };
    GasFilm& film = *s.film;
    const int frames = film.info.frames;
    const double span = film.info.span;
    // Nothing is started that the computer cannot finish
    const double kept = p.bricks() * 40.0 / 1048576, needs = GasSolver::memory(p) + 2 * kept + 60, has = films::freeMemory();
    if (needs > 0.85 * has) { say(Failed, "It needs " + std::to_string((int)needs) + " MB of memory, and only " + std::to_string((int)has) + " MB are free. Use less detail, or close other programs"); return; }
    if (films::freeDisk() < 600) { say(Failed, "The disk is almost full. Delete some films first"); return; }

    GasSolver solver(p);
    std::vector<float> good, scratch;
    if (film.count() > 0 && film.readState(good) && solver.resume(good) && solver.status().time <= span * (1 + 1e-9) && solver.status().time >= film.time(0)) film.cut(solver.status().time);
    else {
        film.cut(-1);
        GasFrame first = frameOf(solver, p);
        solver.meanHeat(first.heat);
        if (!film.add(first)) { say(Failed, "The film cannot be written. Is the disk full?"); return; }
    }
    solver.keep(good);
    say(film.finished() ? Finished : Running);
    if (film.finished()) return;
    const auto began = Clock::now();
    auto told = began, saved = began, measured = began;
    double paused = 0, from = solver.status().time, speed = 0, retries = 0, fine = 0;
    long steps = solver.status().steps;
    std::string trouble;
    std::vector<dvec3> force;
    bool ended = false;
    while (!ended) {
        const bool closing = job->cancelled();
        if (closing || s.stop) break;
        if (s.pause) {
            say(Saving); solver.keep(scratch); film.saveState(scratch); saved = Clock::now();
            say(Paused);
            const auto t = Clock::now();
            while (s.pause && !s.stop && !job->cancelled()) std::this_thread::sleep_for(std::chrono::milliseconds(30));
            paused += since(t); measured = Clock::now(); from = solver.status().time; steps = solver.status().steps;
            say(Running);
            continue;
        }
        const double next = span * film.count() / frames;
        solver.step(next - solver.status().time);
        if (solver.status().broken) {
            // Back to the last picture, with shorter steps
            if (++retries > 5) { trouble = "It became unstable, also with very short steps. What was calculated until then is saved. Try more detail, or less speed or pressure"; solver.resume(good); break; }
            const double careful = solver.careful * 0.6;
            solver.resume(good); solver.careful = careful; fine = 0;
            film.cut(solver.status().time);
            std::lock_guard<std::mutex> lock(s.mutex);
            s.report.retries++;
            continue;
        }
        if (solver.status().time >= next * (1 - 1e-10)) {
            GasFrame f = frameOf(solver, p);
            solver.meanForces(force);
            f.force = force; f.time = next;
            solver.meanHeat(f.heat);
            if (!film.add(f)) { trouble = "The film cannot be written. Is the disk full? What was already saved is still there"; solver.resume(good); break; }
            solver.keep(good);
            if (++fine > 5) { retries = 0; solver.careful = std::min(1.0, solver.careful * 1.2); }
            if (film.finished()) ended = true;
            else if (film.count() % 10 == 0 && films::freeDisk() < 300) { trouble = "It stopped because the disk is almost full. Delete some films, and continue"; break; }
            if (since(saved) > 120) { film.saveState(good); saved = Clock::now(); }
            Background::changed();
        }
        if (since(told) > 0.12 || ended) {
            const GasStatus& now = solver.status();
            const double lapse = since(measured);
            if (lapse > 1) { const double v = (now.time - from) / lapse; speed = speed > 0 ? 0.7 * speed + 0.3 * v : v; }
            {
                std::lock_guard<std::mutex> lock(s.mutex);
                GasRun::Report& r = s.report;
                r.time = now.time; r.seconds = since(began) - paused; r.last = now.last; r.mach = now.mach; r.mass = now.mass; r.thinnest = now.thinnest; r.steps = now.steps; r.repaired = now.repaired; r.careful = solver.careful;
                if (lapse > 1) { r.rate = (now.steps - steps) * (double)p.bricks() / lapse; r.left = speed > 0 ? (span - now.time) / speed : NAN; }
            }
            if (lapse > 1) { measured = Clock::now(); from = now.time; steps = now.steps; }
            told = Clock::now();
            Background::changed();
        }
    }
    say(Saving);
    // It continues from the last picture, or from where it was
    if (trouble.empty() && !ended) solver.keep(good);
    film.saveState(good);
    say(ended ? Finished : trouble.empty() ? Stopped : Failed, trouble);
}
