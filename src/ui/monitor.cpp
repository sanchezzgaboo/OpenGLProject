// Reads the use of the processor, the memory and the graphics card. See monitor.h
#include "ui/monitor.h"

#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <functional>
#include <vector>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#include <intrin.h>
#include <pdh.h>
#include <pdhmsg.h>
#include <psapi.h>
#endif

Usage::Usage() { processor = processorAll = memory = memoryAll = memorySize = graphics = graphicsAll = graphicsMemory = temperature = std::nan(""); }

void Monitor::start() {
    if (running()) return;
    stop_ = false;
    thread_ = std::thread([this] { run(); });
}

void Monitor::stop() {
    if (!running()) return;
    { std::lock_guard<std::mutex> lock(mutex_); stop_ = true; }
    wake_.notify_all();
    thread_.join();
    usage_ = {};
}

Usage Monitor::now() const { std::lock_guard<std::mutex> lock(mutex_); return usage_; }

#ifdef _WIN32

namespace {

const double MB = 1024.0 * 1024.0;
double ticks(const FILETIME& t) { return (double)(((unsigned long long)t.dwHighDateTime << 32) | t.dwLowDateTime); }     // of 100 ns

// The counters of Windows that the Task Manager also reads
class Counter {
public:
    Counter(PDH_HQUERY query, const wchar_t* path) { if (PdhAddEnglishCounterW(query, path, 0, &counter_) != ERROR_SUCCESS) counter_ = nullptr; }
    // Calls use(name of the instance, value)
    bool each(const std::function<void(const std::wstring&, double)>& use) {
        DWORD bytes = 0, count = 0;
        if (!counter_ || PdhGetFormattedCounterArrayW(counter_, PDH_FMT_DOUBLE | PDH_FMT_NOCAP100, &bytes, &count, nullptr) != (PDH_STATUS)PDH_MORE_DATA) return false;
        buffer_.resize(bytes);
        auto* items = (PDH_FMT_COUNTERVALUE_ITEM_W*)buffer_.data();
        if (PdhGetFormattedCounterArrayW(counter_, PDH_FMT_DOUBLE | PDH_FMT_NOCAP100, &bytes, &count, items) != ERROR_SUCCESS) return false;
        bool some = false;
        for (DWORD i = 0; i < count; i++) if (items[i].FmtValue.CStatus == PDH_CSTATUS_VALID_DATA || items[i].FmtValue.CStatus == PDH_CSTATUS_NEW_DATA) { use(items[i].szName, items[i].FmtValue.doubleValue); some = true; }
        return some;
    }
private:
    PDH_HCOUNTER counter_ = nullptr;
    std::vector<unsigned char> buffer_;
};

// The driver of AMD gives the temperature of its chip to any program. In a processor with graphics, both are the same chip
class AmdSensor {
public:
    AmdSensor() {
        library_ = LoadLibraryExW(L"atiadlxx.dll", nullptr, LOAD_LIBRARY_SEARCH_SYSTEM32);
        if (!library_) return;
        const auto create = (int(*)(void*(__stdcall*)(int), int, void**))GetProcAddress(library_, "ADL2_Main_Control_Create");
        read_ = (int(*)(void*, int, Log*))GetProcAddress(library_, "ADL2_New_QueryPMLogData_Get");
        if (!create || !read_ || create([](int n) -> void* { return std::malloc((size_t)n); }, 1, &context_) != 0) context_ = nullptr;
    }
    ~AmdSensor() {
        if (context_) if (const auto destroy = (int(*)(void*))GetProcAddress(library_, "ADL2_Main_Control_Destroy")) destroy(context_);
        if (library_) FreeLibrary(library_);
    }
    double celsius() {
        if (!context_) return std::nan("");
        log_ = {};
        if (read_(context_, 0, &log_) != 0 || !log_.sensors[EDGE].supported) return std::nan("");
        const int t = log_.sensors[EDGE].value;
        return t > 0 && t < 150 ? t : std::nan("");
    }
private:
    static constexpr int EDGE = 8;                   // ADL_PMLOG_TEMPERATURE_EDGE
    struct Log { int size; struct { int supported, value; } sensors[256]; };
    HMODULE library_ = nullptr;
    void* context_ = nullptr;
    int (*read_)(void*, int, Log*) = nullptr;
    Log log_{};
};

bool sharedChip() {
    int r[4];
    char name[49] = {};
    for (int i = 0; i < 3; i++) { __cpuid(r, 0x80000002 + i); std::memcpy(name + 16 * i, r, 16); }
    return std::strstr(name, "Radeon") != nullptr;
}

} // namespace

double Monitor::processMemory() {
    PROCESS_MEMORY_COUNTERS_EX m{};
    return GetProcessMemoryInfo(GetCurrentProcess(), (PROCESS_MEMORY_COUNTERS*)&m, sizeof m) ? m.WorkingSetSize / MB : std::nan("");
}

double Monitor::processSeconds() {
    FILETIME a, b, kernel, user;
    return GetProcessTimes(GetCurrentProcess(), &a, &b, &kernel, &user) ? (ticks(kernel) + ticks(user)) * 1e-7 : std::nan("");
}

void Monitor::run() {
    SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
    PDH_HQUERY query = nullptr;
    PdhOpenQueryW(nullptr, 0, &query);
    {
        Counter engines(query, L"\\GPU Engine(*)\\Utilization Percentage"), shared(query, L"\\GPU Process Memory(*)\\Shared Usage"),
                own(query, L"\\GPU Process Memory(*)\\Dedicated Usage"), zones(query, L"\\Thermal Zone Information(*)\\Temperature");
        AmdSensor amd;
        const bool chip = sharedChip();
        const std::wstring mine = L"pid_" + std::to_wstring(GetCurrentProcessId()) + L"_";
        double idle = 0, all = 0, process = processSeconds();
        const auto system = [&](double& idleNow, double& allNow) { FILETIME i, k, u; GetSystemTimes(&i, &k, &u); idleNow = ticks(i); allNow = ticks(k) + ticks(u); };
        system(idle, all);
        PdhCollectQueryData(query);
        for (;;) {
            {
                std::unique_lock<std::mutex> lock(mutex_);
                if (wake_.wait_for(lock, std::chrono::milliseconds(500), [&] { return stop_; })) break;
            }
            Usage u;
            double idleNow, allNow;
            system(idleNow, allNow);
            const double processNow = processSeconds(), total = allNow - all;
            if (total > 0) { u.processorAll = 100 * (1 - (idleNow - idle) / total); u.processor = 100 * (processNow - process) * 1e7 / total; }
            idle = idleNow; all = allNow; process = processNow;
            u.memory = processMemory();
            MEMORYSTATUSEX m{};
            m.dwLength = sizeof m;
            if (GlobalMemoryStatusEx(&m)) { u.memorySize = m.ullTotalPhys / MB; u.memoryAll = (m.ullTotalPhys - m.ullAvailPhys) / MB; }
            if (PdhCollectQueryData(query) == ERROR_SUCCESS) {
                double program = 0, everything = 0, bytes = 0;
                if (engines.each([&](const std::wstring& name, double v) { if (name.find(L"engtype_3D") == std::wstring::npos) return; everything += v; if (name.rfind(mine, 0) == 0) program += v; })) { u.graphics = std::min(program, 100.0); u.graphicsAll = std::min(everything, 100.0); }
                const auto add = [&](const std::wstring& name, double v) { if (name.rfind(mine, 0) == 0) bytes += v; };
                const bool a = shared.each(add), b = own.each(add);
                if (a || b) u.graphicsMemory = bytes / MB;
                u.temperature = amd.celsius();
                if (std::isfinite(u.temperature)) u.sensor = chip ? "The processor and the graphics are the same chip. Read from the AMD driver." : "Of the graphics card. Read from the AMD driver.";
                else zones.each([&](const std::wstring&, double kelvin) { if (kelvin > 283 && kelvin < 400 && !(u.temperature >= kelvin - 273.15)) { u.temperature = kelvin - 273.15; u.sensor = "The warmest thermal zone that Windows reports. It can be another part of the computer."; } });
            }
            std::lock_guard<std::mutex> lock(mutex_);
            usage_ = u;
        }
    }
    PdhCloseQuery(query);
}

#else

double Monitor::processMemory() { return std::nan(""); }
double Monitor::processSeconds() { return std::nan(""); }
void Monitor::run() {}

#endif
