// Writes a scene as JSON, so harnesses that cannot link this one (Chaos inside Unreal, Box3D in C)
// rebuild exactly the same bodies, joints and rays.
#pragma once

#include "Scene.h"

#include <ostream>

namespace cmp {

void writeSceneJson(std::ostream& out, const Scene& scene);

} // namespace cmp
