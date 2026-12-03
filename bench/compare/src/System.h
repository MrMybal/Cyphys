// Machine description and process controls for the benchmark (Windows first, portable fallbacks).
#pragma once

#include <cstdint>
#include <string>

namespace cmp {

[[nodiscard]] std::string cpuName();
[[nodiscard]] int logicalCpuCount();
[[nodiscard]] std::string osName();
[[nodiscard]] std::string compilerName();

/// Restricts the process (and every thread it creates) to the logical CPUs of `mask`.
bool setAffinityMask(uint64_t mask, std::string& error);
/// Raises the process priority so other programs disturb the timings less.
bool setHighPriority(std::string& error);
/// Private bytes committed by the process (0 when unknown).
[[nodiscard]] uint64_t privateBytes();

} // namespace cmp
