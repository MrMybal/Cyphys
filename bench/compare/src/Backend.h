// The interface every engine implements. A backend builds a Scene in its own units, steps it, and
// reports body states back in the scene's units (cm, Cyngine frame) so the harness measures every
// engine with the same code.
#pragma once

#include "Scene.h"

#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace cmp {

struct BodyState {
    Vec3d position; // cm
    Quatf rotation;
    Vec3f linearVelocity;  // cm/s
    Vec3f angularVelocity; // rad/s
    bool sleeping = false;
};

struct RayStats {
    uint64_t hits = 0;
    /// Sum of the hit distances, cm (compared across engines: they cast the same rays).
    double distanceSum = 0.0;
};

/// Engine options given on the command line (--set engine.key=value). A backend rejects any key
/// it does not know.
using EngineOptions = std::map<std::string, std::string>;

class Backend {
public:
    virtual ~Backend() = default;

    /// Short name used in the results ("cyphys", "jolt").
    [[nodiscard]] virtual std::string name() const = 0;
    /// Version and build configuration (precision, SIMD, floating-point model...).
    [[nodiscard]] virtual std::string description() const = 0;
    /// Solver settings in effect, for the report.
    [[nodiscard]] virtual std::string settings() const = 0;

    /// Builds the scene with `threads` threads doing the work (the calling thread included).
    /// Returns false (with a reason) when this backend cannot run the scene.
    virtual bool build(const Scene& scene, int threads, std::string& error) = 0;
    virtual void step(float dt) = 0;
    /// States of all the scene's bodies, in the scene's order.
    virtual void readBodies(std::vector<BodyState>& out) const = 0;
    /// Casts every ray once (closest hit) on the calling thread.
    virtual RayStats castRays(const std::vector<RayDesc>& rays) = 0;
    /// Releases the scene (the backend may be built again).
    virtual void clear() = 0;
};

struct BackendFactory {
    std::string name;
    std::unique_ptr<Backend> (*make)(const EngineOptions& options, std::string& error);
};

[[nodiscard]] const std::vector<BackendFactory>& backendRegistry();

/// Adds a backend built outside this repository (see COMPARE_EXTRA_BACKENDS): declare one at
/// namespace scope in its source file.
struct BackendRegistrar {
    BackendRegistrar(std::string name, std::unique_ptr<Backend> (*make)(const EngineOptions&, std::string&));
};

std::unique_ptr<Backend> makeCyphysBackend(const EngineOptions& options, std::string& error);
#if COMPARE_WITH_JOLT
std::unique_ptr<Backend> makeJoltBackend(const EngineOptions& options, std::string& error);
#endif

} // namespace cmp
