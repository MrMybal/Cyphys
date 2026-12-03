#include "System.h"

#include <cstring>
#include <thread>

#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#include <psapi.h>
#pragma comment(lib, "psapi.lib")
#endif

#if defined(_M_X64) || defined(__x86_64__)
#if defined(_MSC_VER)
#include <intrin.h>
#else
#include <cpuid.h>
#endif
#endif

namespace cmp {

std::string cpuName() {
#if defined(_M_X64) || defined(__x86_64__)
    int regs[12] = {};
#if defined(_MSC_VER)
    int ext[4] = {};
    __cpuid(ext, 0x80000000);
    if (static_cast<unsigned>(ext[0]) < 0x80000004u) return "unknown x64";
    __cpuid(regs + 0, 0x80000002);
    __cpuid(regs + 4, 0x80000003);
    __cpuid(regs + 8, 0x80000004);
#else
    unsigned a, b, c, d;
    if (__get_cpuid_max(0x80000000u, nullptr) < 0x80000004u) return "unknown x64";
    for (unsigned i = 0; i < 3; ++i) {
        __get_cpuid(0x80000002u + i, &a, &b, &c, &d);
        regs[i * 4 + 0] = static_cast<int>(a);
        regs[i * 4 + 1] = static_cast<int>(b);
        regs[i * 4 + 2] = static_cast<int>(c);
        regs[i * 4 + 3] = static_cast<int>(d);
    }
#endif
    char name[49] = {};
    std::memcpy(name, regs, 48);
    std::string s(name);
    const auto first = s.find_first_not_of(' ');
    const auto last = s.find_last_not_of(' ');
    return first == std::string::npos ? "unknown x64" : s.substr(first, last - first + 1);
#else
    return "unknown";
#endif
}

int logicalCpuCount() {
    const unsigned n = std::thread::hardware_concurrency();
    return n ? static_cast<int>(n) : 1;
}

std::string osName() {
#if defined(_WIN32)
    return "Windows";
#elif defined(__ANDROID__)
    return "Android";
#elif defined(__linux__)
    return "Linux";
#elif defined(__APPLE__)
    return "macOS";
#else
    return "unknown";
#endif
}

std::string compilerName() {
#if defined(__clang__)
    return "Clang " + std::to_string(__clang_major__) + "." + std::to_string(__clang_minor__);
#elif defined(_MSC_VER)
    return "MSVC " + std::to_string(_MSC_FULL_VER);
#elif defined(__GNUC__)
    return "GCC " + std::to_string(__GNUC__) + "." + std::to_string(__GNUC_MINOR__);
#else
    return "unknown";
#endif
}

bool setAffinityMask(uint64_t mask, std::string& error) {
#if defined(_WIN32)
    if (!SetProcessAffinityMask(GetCurrentProcess(), static_cast<DWORD_PTR>(mask))) {
        error = "SetProcessAffinityMask failed (" + std::to_string(GetLastError()) + ")";
        return false;
    }
    return true;
#else
    (void)mask;
    error = "--affinity is only implemented on Windows (use taskset on Linux)";
    return false;
#endif
}

bool setHighPriority(std::string& error) {
#if defined(_WIN32)
    if (!SetPriorityClass(GetCurrentProcess(), HIGH_PRIORITY_CLASS)) {
        error = "SetPriorityClass failed (" + std::to_string(GetLastError()) + ")";
        return false;
    }
    return true;
#else
    error = "--high-priority is only implemented on Windows (use nice on Linux)";
    return false;
#endif
}

uint64_t privateBytes() {
#if defined(_WIN32)
    PROCESS_MEMORY_COUNTERS_EX pmc{};
    if (GetProcessMemoryInfo(GetCurrentProcess(), reinterpret_cast<PROCESS_MEMORY_COUNTERS*>(&pmc), sizeof(pmc))) {
        return pmc.PrivateUsage;
    }
#endif
    return 0;
}

} // namespace cmp
