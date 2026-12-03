// The scenes of the comparison. Every generator is deterministic (integer random numbers, fixed
// seed), so the same name and parameters give the same scene on every backend.
#pragma once

#include "Scene.h"

#include <functional>
#include <string>
#include <vector>

namespace cmp {

struct SceneParams {
    /// Multiplies the body counts of the scaled scenes (pile, ragdolls, convex_vs_mesh, many_pyramids).
    double scale = 1.0;
    /// 0: the scene's own frame count.
    int frames = 0;
    /// Horizontal offset of far_pyramid, cm.
    double farOffset = 1.0e9;
};

struct SceneEntry {
    std::string name;
    std::string summary;
    std::function<Scene(const SceneParams&)> make;
};

[[nodiscard]] const std::vector<SceneEntry>& sceneRegistry();
[[nodiscard]] const SceneEntry* findScene(const std::string& name);

} // namespace cmp
