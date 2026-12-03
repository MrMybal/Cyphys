// Quality measurements, computed by the harness from the body states every backend reports, so a
// fast engine that sinks, explodes or tunnels shows it next to its timings.
#pragma once

#include "Backend.h"
#include "Scene.h"

#include <cstdint>
#include <vector>

namespace cmp {

struct Quality {
    int dynamicBodies = 0;
    /// Bodies with a NaN or infinite position or velocity.
    int nonFinite = 0;
    /// Depth of the lowest point of each body below the ground or terrain under it, cm.
    double penetrationMax = 0.0;
    double penetrationMean = 0.0;
    /// Bodies whose centre ended below the ground or terrain (fell through).
    int fellThrough = 0;
    /// Speeds of the dynamic bodies, cm/s.
    double speedMean = 0.0;
    double speedMax = 0.0;
    int sleeping = 0;
    /// Displacement of Checks::trackedBody from its initial position, cm (-1: none).
    double trackedDrift = -1.0;
    /// Bodies farther than Checks::displacedThreshold from their initial position.
    int displaced = 0;
    /// Distance between the two bodies' anchor points of each joint, cm.
    double jointErrorMean = 0.0;
    double jointErrorMax = 0.0;
    /// CCD: bodies past the wall.
    int tunneled = 0;
    /// Hash of every body state (positions, rotations, velocities, sleeping), to compare runs.
    uint64_t stateHash = 0;
};

/// Anchors of each joint in the local frames of its two bodies, from the scene's initial poses.
struct JointAnchors {
    std::vector<Vec3d> localA;
    std::vector<Vec3d> localB;
};

[[nodiscard]] JointAnchors computeJointAnchors(const Scene& scene);

[[nodiscard]] Quality evaluateQuality(const Scene& scene, const JointAnchors& anchors,
                                      const std::vector<BodyState>& states);

/// Keeps the worst penetration and joint error seen over the run (sampled every few frames).
void accumulatePeaks(Quality& peaks, const Quality& sample);

} // namespace cmp
