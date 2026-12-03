// --profile: time per Cyphys phase, read from Cyphys' own CyInsightLib scopes (build with
// COMPARE_TRACE=ON). Scope times are inclusive and wall-clock: "main" sums the scopes of the
// thread that calls step() (wall time of the serial phases), "all" sums every thread (CPU time of
// the parallel ones).
#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace cmp {

struct PhaseTime {
    std::string name;
    double mainMs = 0.0;
    double allMs = 0.0;
    uint64_t calls = 0;
};

class Profiler {
public:
    Profiler();
    ~Profiler();
    [[nodiscard]] static bool available() noexcept;
    bool start(std::string& error);
    /// Stops the capture and returns the phases sorted by "all" time.
    std::vector<PhaseTime> stop(std::string& warning);

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace cmp
