#include "Profile.h"

#include <algorithm>
#include <map>

#if COMPARE_TRACE
#include <CyInsightLib/CyInsight.hpp>
#endif

namespace cmp {

#if COMPARE_TRACE

struct Profiler::Impl {
    cyi::Session session;
    bool running = false;
};

Profiler::Profiler() : impl_(std::make_unique<Impl>()) {}
Profiler::~Profiler() {
    if (impl_ && impl_->running) impl_->session.Stop();
}

bool Profiler::available() noexcept { return true; }

bool Profiler::start(std::string& error) {
    cyi::Config config;
    config.file.clear(); // live only
    config.max_threads = 300;
    config.events_per_thread = 1u << 16;
    config.history_frames = 1;
    config.live_event_capacity = 1u << 20;
    config.collect_interval_ms = 1;
    impl_->running = impl_->session.Start(config, error);
    return impl_->running;
}

std::vector<PhaseTime> Profiler::stop(std::string& warning) {
    std::vector<PhaseTime> out;
    if (!impl_->running) return out;
    impl_->session.Stop();
    impl_->running = false;
    const cyi::Snapshot snap = impl_->session.Read();
    if (snap.dropped || snap.live_dropped || snap.history_misses) {
        warning = "profile: " + std::to_string(snap.dropped + snap.live_dropped) + " events dropped, partial totals";
    }
    if (!snap.error.empty()) warning += (warning.empty() ? "profile: " : "; ") + snap.error;
    uint32_t mainThread = UINT32_MAX;
    for (const auto& s : snap.latest_scopes) {
        if (s.name == "Cyphys/World/step") mainThread = s.thread;
    }
    std::map<std::string, PhaseTime> byName;
    for (const auto& s : snap.latest_scopes) {
        auto& p = byName[s.name];
        p.name = s.name;
        p.allMs += static_cast<double>(s.total_ns) * 1e-6;
        if (s.thread == mainThread) p.mainMs += static_cast<double>(s.total_ns) * 1e-6;
        p.calls += s.count;
    }
    for (auto& [name, p] : byName) out.push_back(p);
    std::sort(out.begin(), out.end(), [](const PhaseTime& a, const PhaseTime& b) { return a.allMs > b.allMs; });
    return out;
}

#else

struct Profiler::Impl {};
Profiler::Profiler() = default;
Profiler::~Profiler() = default;
bool Profiler::available() noexcept { return false; }
bool Profiler::start(std::string& error) {
    error = "--profile needs a build configured with COMPARE_TRACE=ON (preset windows-x64-profile)";
    return false;
}
std::vector<PhaseTime> Profiler::stop(std::string&) { return {}; }

#endif

} // namespace cmp
