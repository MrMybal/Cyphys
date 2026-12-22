#include <CyInsightLib/Macros.hpp>
#include "cyphys/cook/BinaryCodec.h"
#include "cyphys/collision/CompoundShape.h"
#include "cyphys/collision/ConvexHullShape.h"
#include "cyphys/collision/HeightFieldShape.h"
#include "cyphys/collision/Primitives.h"
#include "cyphys/collision/TriangleMeshShape.h"
#include "cyphys/cook/BvhCooker.h"
#include "cyphys/core/Hash.h"

#include <bit>
#include <cstring>
#include <string>
#include <limits>
#include <new>

namespace cyphys::cook {

namespace {

using ShapeResult = Result<std::shared_ptr<Shape>>;

class ByteWriter {
public:
    explicit ByteWriter(std::vector<uint8_t>& buf) : buf_(buf) {}

    void writeU8(uint8_t v) { buf_.push_back(v); }
    void writeU16(uint16_t v) {
        buf_.push_back(static_cast<uint8_t>(v & 0xFFu));
        buf_.push_back(static_cast<uint8_t>((v >> 8) & 0xFFu));
    }
    void writeU32(uint32_t v) {
        for (int i = 0; i < 4; ++i) {
            buf_.push_back(static_cast<uint8_t>((v >> (i * 8)) & 0xFFu));
        }
    }
    void writeU64(uint64_t v) {
        writeU32(static_cast<uint32_t>(v & 0xFFFFFFFFull));
        writeU32(static_cast<uint32_t>(v >> 32));
    }
    void writeFloat(float v) {
        if (v == 0.0f) v = 0.0f;
        writeU32(std::bit_cast<uint32_t>(v));
    }
    void writeVec3(const cyskalyr::Vec3& v) {
        writeFloat(v.x);
        writeFloat(v.y);
        writeFloat(v.z);
    }
    void writeQuat(const cyskalyr::Quat& q) {
        writeFloat(q.x);
        writeFloat(q.y);
        writeFloat(q.z);
        writeFloat(q.w);
    }

private:
    std::vector<uint8_t>& buf_;
};

class ByteReader {
public:
    ByteReader(const uint8_t* data, size_t size) noexcept : data_(data), size_(size) {}

    [[nodiscard]] size_t remaining() const noexcept { return size_ - pos_; }

    bool readU8(uint8_t& out) noexcept {
        if (remaining() < 1) return false;
        out = data_[pos_++];
        return true;
    }
    bool readU16(uint16_t& out) noexcept {
        if (remaining() < 2) return false;
        out = static_cast<uint16_t>(static_cast<uint16_t>(data_[pos_]) | (static_cast<uint16_t>(data_[pos_ + 1]) << 8));
        pos_ += 2;
        return true;
    }
    bool readU32(uint32_t& out) noexcept {
        if (remaining() < 4) return false;
        out = static_cast<uint32_t>(data_[pos_])
            | (static_cast<uint32_t>(data_[pos_ + 1]) << 8)
            | (static_cast<uint32_t>(data_[pos_ + 2]) << 16)
            | (static_cast<uint32_t>(data_[pos_ + 3]) << 24);
        pos_ += 4;
        return true;
    }
    bool readU64(uint64_t& out) noexcept {
        uint32_t lo = 0, hi = 0;
        if (!readU32(lo) || !readU32(hi)) return false;
        out = static_cast<uint64_t>(lo) | (static_cast<uint64_t>(hi) << 32);
        return true;
    }
    bool readFloat(float& out) noexcept {
        uint32_t bits = 0;
        if (!readU32(bits)) return false;
        out = std::bit_cast<float>(bits);
        return true;
    }
    bool readVec3(cyskalyr::Vec3& out) noexcept {
        return readFloat(out.x) && readFloat(out.y) && readFloat(out.z);
    }
    bool readQuat(cyskalyr::Quat& out) noexcept {
        return readFloat(out.x) && readFloat(out.y) && readFloat(out.z) && readFloat(out.w);
    }

    /// Reads an element count and rejects it unless `count * minElementBytes` bytes can still follow.
    /// This bounds every allocation by the size of the (checksummed) input buffer.
    bool readCount(uint32_t& out, size_t minElementBytes) noexcept {
        if (!readU32(out)) return false;
        return minElementBytes == 0 || static_cast<size_t>(out) <= remaining() / minElementBytes;
    }

private:
    const uint8_t* data_;
    size_t size_;
    size_t pos_ = 0;
};

// Minimum serialized sizes (bytes) of the variable-length elements, used to bound counts.
constexpr size_t kVec3Bytes = 12;
constexpr size_t kConvexFaceBytes = 12 + 4 + 4 + 4;
constexpr size_t kMeshTriangleBytes = 4 + 4 + 4 + 1 + 1 + 2;
constexpr size_t kUvBytes = 8;
constexpr size_t kBvh8NodeBytes = 4 + 8 * (6 * 4 + 4); // version 2
constexpr size_t kQuantizedBvh8NodeBytes = 2 * 3 * 8 * 2 + 8 * 4; // version 3
static_assert(kQuantizedBvh8NodeBytes == sizeof(QuantizedBvh8Node));
constexpr size_t kBvh4NodeBytes = 4 + 4 * (6 * 4 + 4);
// Child transform (12 + 16) + userTag (4) + smallest child shape (5 B header + 4 B body).
constexpr size_t kCompoundChildMinBytes = 12 + 16 + 4 + 5 + 4;

[[nodiscard]] bool fitsU32(size_t n) noexcept {
    return n <= static_cast<size_t>(std::numeric_limits<uint32_t>::max());
}

// The first version that holds the materials and the holes of a HeightField.
constexpr uint32_t kCellMaterialsVersion = 4;

/// True when a height field in the shape has materials or holes.
[[nodiscard]] bool hasCellMaterials(const Shape& shape, uint32_t depth) {
    if (shape.type() == ShapeType::HeightField) {
        return !static_cast<const HeightFieldShape&>(shape).cellMaterials().empty();
    }
    if (shape.type() == ShapeType::Compound && depth <= kCyphysMaxCompoundDepth) {
        for (const auto& c : static_cast<const CompoundShape&>(shape).children()) {
            if (c.shape && hasCellMaterials(*c.shape, depth + 1u)) return true;
        }
    }
    return false;
}

Status writeShapeBody(const Shape& shape, ByteWriter& w, uint32_t depth, uint32_t version) {
    if (depth > kCyphysMaxCompoundDepth) {
        return Status::Error(StatusCode::InvalidArgument, "CompoundShape nesting exceeds kCyphysMaxCompoundDepth");
    }
    w.writeU8(static_cast<uint8_t>(shape.type()));
    w.writeU32(shape.flags());

    switch (shape.type()) {
    case ShapeType::Sphere: {
        const auto& s = static_cast<const SphereShape&>(shape);
        w.writeFloat(s.radius());
        return Status::Ok();
    }
    case ShapeType::Box: {
        const auto& s = static_cast<const BoxShape&>(shape);
        w.writeVec3(s.halfExtents());
        return Status::Ok();
    }
    case ShapeType::Capsule: {
        const auto& s = static_cast<const CapsuleShape&>(shape);
        w.writeFloat(s.radius());
        w.writeFloat(s.halfHeight());
        return Status::Ok();
    }
    case ShapeType::Cylinder: {
        const auto& s = static_cast<const CylinderShape&>(shape);
        w.writeFloat(s.radius());
        w.writeFloat(s.halfHeight());
        return Status::Ok();
    }
    case ShapeType::ConvexHull: {
        const auto& s = static_cast<const ConvexHullShape&>(shape);
        if (!fitsU32(s.vertices().size()) || !fitsU32(s.faces().size()) || !fitsU32(s.faceIndices().size())) {
            return Status::Error(StatusCode::CapacityExceeded, "ConvexHullShape too large for .cyphys");
        }
        w.writeU32(static_cast<uint32_t>(s.vertices().size()));
        for (const cyskalyr::Vec3& v : s.vertices()) w.writeVec3(v);
        w.writeU32(static_cast<uint32_t>(s.faces().size()));
        for (const auto& f : s.faces()) {
            w.writeVec3(f.normal);
            w.writeFloat(f.distance);
            w.writeU32(f.firstIndex);
            w.writeU32(f.indexCount);
        }
        w.writeU32(static_cast<uint32_t>(s.faceIndices().size()));
        for (uint32_t idx : s.faceIndices()) w.writeU32(idx);
        w.writeFloat(s.volume());
        w.writeVec3(s.centerOfMass());
        w.writeVec3(s.unitInertia().matrix.c0);
        w.writeVec3(s.unitInertia().matrix.c1);
        w.writeVec3(s.unitInertia().matrix.c2);
        return Status::Ok();
    }
    case ShapeType::Compound: {
        const auto& s = static_cast<const CompoundShape&>(shape);
        if (!fitsU32(s.children().size())) {
            return Status::Error(StatusCode::CapacityExceeded, "CompoundShape too large for .cyphys");
        }
        w.writeU32(static_cast<uint32_t>(s.children().size()));
        for (const auto& c : s.children()) {
            w.writeVec3(c.localTransform.translation);
            w.writeQuat(c.localTransform.rotation);
            w.writeU32(c.userTag);
            if (!c.shape) {
                return Status::Error(StatusCode::InvalidArgument, "Null child in CompoundShape");
            }
            Status st = writeShapeBody(*c.shape, w, depth + 1u, version);
            if (!st.ok()) return st;
        }
        return Status::Ok();
    }
    case ShapeType::TriangleMesh: {
        const auto& s = static_cast<const TriangleMeshShape&>(shape);
        if (!fitsU32(s.vertices().size()) || !fitsU32(s.triangles().size()) || !fitsU32(s.uvs().size())
            || !fitsU32(s.bvh8Nodes().size()) || !fitsU32(s.bvh4Nodes().size())) {
            return Status::Error(StatusCode::CapacityExceeded, "TriangleMeshShape too large for .cyphys");
        }
        w.writeVec3(s.localBounds().lower);
        w.writeVec3(s.localBounds().upper);
        w.writeU32(static_cast<uint32_t>(s.vertices().size()));
        for (const cyskalyr::Vec3& v : s.vertices()) w.writeVec3(v);
        w.writeU32(static_cast<uint32_t>(s.triangles().size()));
        for (const auto& t : s.triangles()) {
            w.writeU32(t.i0);
            w.writeU32(t.i1);
            w.writeU32(t.i2);
            w.writeU8(t.activeEdges);
            w.writeU8(t.surfaceFlags);
            w.writeU16(t.materialSlotId);
        }
        w.writeU32(static_cast<uint32_t>(s.uvs().size()));
        for (const auto& uv : s.uvs()) {
            w.writeFloat(uv.u);
            w.writeFloat(uv.v);
        }
        // BVH8: node count, grid (origin, exponents, one zero byte), then the quantised nodes.
        w.writeU32(static_cast<uint32_t>(s.bvh8Nodes().size()));
        for (int a = 0; a < 3; ++a) w.writeFloat(s.bvh8Grid().origin[a]);
        for (int a = 0; a < 3; ++a) w.writeU8(static_cast<uint8_t>(s.bvh8Grid().exponent[a]));
        w.writeU8(0u);
        for (const auto& n : s.bvh8Nodes()) {
            for (int a = 0; a < 3; ++a) {
                for (int k = 0; k < 8; ++k) w.writeU16(n.lower[a][k]);
            }
            for (int a = 0; a < 3; ++a) {
                for (int k = 0; k < 8; ++k) w.writeU16(n.upper[a][k]);
            }
            for (int k = 0; k < 8; ++k) w.writeU32(n.childRef[k]);
        }
        w.writeU32(static_cast<uint32_t>(s.bvh4Nodes().size()));
        for (const auto& n : s.bvh4Nodes()) {
            w.writeU32(n.childCount);
            for (int k = 0; k < 4; ++k) {
                w.writeFloat(n.minX[k]);
                w.writeFloat(n.minY[k]);
                w.writeFloat(n.minZ[k]);
                w.writeFloat(n.maxX[k]);
                w.writeFloat(n.maxY[k]);
                w.writeFloat(n.maxZ[k]);
                w.writeU32(n.childRef[k]);
            }
        }
        return Status::Ok();
    }
    case ShapeType::HeightField: {
        const auto& s = static_cast<const HeightFieldShape&>(shape);
        if (!fitsU32(s.samples().size())) {
            return Status::Error(StatusCode::CapacityExceeded, "HeightFieldShape too large for .cyphys");
        }
        w.writeU32(s.gridWidth());
        w.writeU32(s.gridHeight());
        w.writeFloat(s.cellSizeX());
        w.writeFloat(s.cellSizeY());
        w.writeU32(static_cast<uint32_t>(s.samples().size()));
        for (float h : s.samples()) w.writeFloat(h);
        if (version >= kCellMaterialsVersion) {
            w.writeU32(static_cast<uint32_t>(s.cellMaterials().size())); // 0, or one per cell
            for (const uint16_t m : s.cellMaterials()) w.writeU16(m);
        }
        return Status::Ok();
    }
    }
    return Status::Error(StatusCode::UnsupportedFeature, "Unknown ShapeType");
}

// ---------------------------------------------------------------------------
// Semantic validation (run after a structurally complete decode).
// ---------------------------------------------------------------------------

[[nodiscard]] bool finiteNonNegative(float v) noexcept {
    return cyskalyr::isFinite(v) && v >= 0.0f;
}

[[nodiscard]] ShapeResult corrupt(const char* msg) {
    return ShapeResult::Error(StatusCode::CorruptData, msg);
}

/// Validates a BVH stored in pre-order (every internal child index is strictly greater than its
/// parent's), with each internal node referenced exactly once, leaf ranges inside the triangle
/// array and a depth that the fixed 128-entry traversal stacks of TriangleMeshShape can hold.
inline uint32_t childCountOf(const QuantizedBvh8Node& n) noexcept {
    return n.childCount();
}
template <typename Node>
inline uint32_t childCountOf(const Node& n) noexcept {
    return n.childCount;
}

template <typename Node, uint32_t Arity>
[[nodiscard]] bool validateWideBvh(const std::vector<Node>& nodes, uint32_t triCount, uint32_t maxDepth, const char*& err) {
    if (nodes.empty()) {
        return true;
    }
    if (triCount == 0) {
        err = "BVH present on a mesh without triangles";
        return false;
    }
    std::vector<uint32_t> depth(nodes.size(), 0u);
    std::vector<uint8_t> referenced(nodes.size(), 0u);
    depth[0] = 1u;
    referenced[0] = 1u;
    for (size_t idx = 0; idx < nodes.size(); ++idx) {
        const Node& n = nodes[idx];
        if (!referenced[idx]) {
            err = "Unreachable BVH node";
            return false;
        }
        const uint32_t childCount = childCountOf(n);
        if (childCount == 0 || childCount > Arity) {
            err = "BVH node childCount out of range";
            return false;
        }
        if constexpr (requires { n.slotsWellFormed(); }) {
            if (!n.slotsWellFormed()) { // quantised node: any stored box is valid, the slots must be in order
                err = "BVH node with a child after an unused slot";
                return false;
            }
        }
        for (uint32_t c = 0; c < childCount; ++c) {
            if constexpr (requires { n.minX[c]; }) {
                if (!cyskalyr::isFinite(n.minX[c]) || !cyskalyr::isFinite(n.minY[c]) || !cyskalyr::isFinite(n.minZ[c])
                    || !cyskalyr::isFinite(n.maxX[c]) || !cyskalyr::isFinite(n.maxY[c])
                    || !cyskalyr::isFinite(n.maxZ[c])) {
                    err = "Non-finite BVH bounds";
                    return false;
                }
            }
            const uint32_t ref = n.childRef[c];
            if (Bvh8Node::isLeaf(ref)) {
                const uint64_t first = Bvh8Node::leafFirst(ref);
                const uint64_t count = Bvh8Node::leafCount(ref);
                if (count == 0 || first + count > triCount) {
                    err = "BVH leaf triangle range out of bounds";
                    return false;
                }
            } else {
                if (ref <= idx || ref >= nodes.size()) {
                    err = "BVH child node index out of bounds (or not in pre-order)";
                    return false;
                }
                if (referenced[ref]) {
                    err = "BVH node referenced more than once";
                    return false;
                }
                referenced[ref] = 1u;
                depth[ref] = depth[idx] + 1u;
                if (depth[ref] > maxDepth) {
                    err = "BVH deeper than the traversal stack supports";
                    return false;
                }
            }
        }
    }
    return true;
}

ShapeResult readShapeBody(ByteReader& r, uint32_t depth, uint32_t version) {
    if (depth > kCyphysMaxCompoundDepth) {
        return corrupt("CompoundShape nesting too deep");
    }
    uint8_t typeRaw = 0;
    uint32_t flags = 0;
    if (!r.readU8(typeRaw) || !r.readU32(flags)) {
        return corrupt("Truncated shape header");
    }
    const auto type = static_cast<ShapeType>(typeRaw);
    std::shared_ptr<Shape> out;

    switch (type) {
    case ShapeType::Sphere: {
        float rad = 0.0f;
        if (!r.readFloat(rad)) return corrupt("Truncated SphereShape");
        if (!finiteNonNegative(rad)) return corrupt("Invalid SphereShape radius");
        out = std::make_shared<SphereShape>(rad);
        break;
    }
    case ShapeType::Box: {
        cyskalyr::Vec3 he;
        if (!r.readVec3(he)) return corrupt("Truncated BoxShape");
        if (!finiteNonNegative(he.x) || !finiteNonNegative(he.y) || !finiteNonNegative(he.z)) {
            return corrupt("Invalid BoxShape half extents");
        }
        out = std::make_shared<BoxShape>(he);
        break;
    }
    case ShapeType::Capsule: {
        float rad = 0.0f, hh = 0.0f;
        if (!r.readFloat(rad) || !r.readFloat(hh)) return corrupt("Truncated CapsuleShape");
        if (!finiteNonNegative(rad) || !finiteNonNegative(hh)) return corrupt("Invalid CapsuleShape dimensions");
        out = std::make_shared<CapsuleShape>(rad, hh);
        break;
    }
    case ShapeType::Cylinder: {
        float rad = 0.0f, hh = 0.0f;
        if (!r.readFloat(rad) || !r.readFloat(hh)) return corrupt("Truncated CylinderShape");
        if (!finiteNonNegative(rad) || !finiteNonNegative(hh)) return corrupt("Invalid CylinderShape dimensions");
        out = std::make_shared<CylinderShape>(rad, hh);
        break;
    }
    case ShapeType::ConvexHull: {
        uint32_t vCount = 0;
        if (!r.readCount(vCount, kVec3Bytes)) return corrupt("Truncated/oversized ConvexHull vertex count");
        std::vector<cyskalyr::Vec3> verts(vCount);
        for (uint32_t i = 0; i < vCount; ++i) {
            if (!r.readVec3(verts[i])) return corrupt("Truncated ConvexHull vertices");
            if (!cyskalyr::isFinite(verts[i])) return corrupt("Non-finite ConvexHull vertex");
        }
        uint32_t fCount = 0;
        if (!r.readCount(fCount, kConvexFaceBytes)) return corrupt("Truncated/oversized ConvexHull face count");
        std::vector<ConvexFace> faces(fCount);
        for (uint32_t i = 0; i < fCount; ++i) {
            if (!r.readVec3(faces[i].normal) || !r.readFloat(faces[i].distance)
                || !r.readU32(faces[i].firstIndex) || !r.readU32(faces[i].indexCount)) {
                return corrupt("Truncated ConvexHull faces");
            }
        }
        uint32_t idxCount = 0;
        if (!r.readCount(idxCount, 4)) return corrupt("Truncated/oversized ConvexHull index count");
        std::vector<uint32_t> indices(idxCount);
        for (uint32_t i = 0; i < idxCount; ++i) {
            if (!r.readU32(indices[i])) return corrupt("Truncated ConvexHull indices");
            if (indices[i] >= vCount) return corrupt("ConvexHull face index out of bounds");
        }
        for (const ConvexFace& f : faces) {
            if (!cyskalyr::isFinite(f.normal) || !cyskalyr::isFinite(f.distance)) return corrupt("Non-finite ConvexHull face plane");
            if (f.indexCount < 3
                || static_cast<uint64_t>(f.firstIndex) + static_cast<uint64_t>(f.indexCount) > idxCount) {
                return corrupt("ConvexHull face index range out of bounds");
            }
        }
        float vol = 0.0f;
        cyskalyr::Vec3 com;
        cyskalyr::Mat3 inertiaM;
        if (!r.readFloat(vol) || !r.readVec3(com)
            || !r.readVec3(inertiaM.c0) || !r.readVec3(inertiaM.c1) || !r.readVec3(inertiaM.c2)) {
            return corrupt("Truncated ConvexHull mass properties");
        }
        if (!cyskalyr::isFinite(vol) || vol <= 0.0f || !cyskalyr::isFinite(com) || !(cyskalyr::isFinite(inertiaM.c0) && cyskalyr::isFinite(inertiaM.c1) && cyskalyr::isFinite(inertiaM.c2))) {
            return corrupt("Invalid ConvexHull volume / center of mass / inertia");
        }
        out = std::make_shared<ConvexHullShape>(
            std::move(verts), std::move(faces), std::move(indices), vol, com, InertiaTensor{inertiaM});
        break;
    }
    case ShapeType::Compound: {
        uint32_t cCount = 0;
        if (!r.readCount(cCount, kCompoundChildMinBytes)) return corrupt("Truncated/oversized Compound child count");
        std::vector<SubShape> children(cCount);
        for (uint32_t i = 0; i < cCount; ++i) {
            if (!r.readVec3(children[i].localTransform.translation)
                || !r.readQuat(children[i].localTransform.rotation)
                || !r.readU32(children[i].userTag)) {
                return corrupt("Truncated Compound child transform");
            }
            const cyskalyr::Quat& q = children[i].localTransform.rotation;
            const float qLenSq = q.x * q.x + q.y * q.y + q.z * q.z + q.w * q.w;
            if (!cyskalyr::isFinite(children[i].localTransform.translation) || !cyskalyr::isFinite(q)
                || !(qLenSq > 0.9f && qLenSq < 1.1f)) {
                return corrupt("Invalid Compound child transform");
            }
            auto childRes = readShapeBody(r, depth + 1u, version);
            if (!childRes.ok()) return childRes;
            children[i].shape = std::move(childRes.value);
        }
        out = std::make_shared<CompoundShape>(std::move(children));
        break;
    }
    case ShapeType::TriangleMesh: {
        cyskalyr::Aabb bounds;
        if (!r.readVec3(bounds.lower) || !r.readVec3(bounds.upper)) return corrupt("Truncated TriangleMesh bounds");
        if (!cyskalyr::isFinite(bounds.lower) || !cyskalyr::isFinite(bounds.upper)) return corrupt("Non-finite TriangleMesh bounds");
        uint32_t vCount = 0;
        if (!r.readCount(vCount, kVec3Bytes)) return corrupt("Truncated/oversized TriangleMesh vertex count");
        std::vector<cyskalyr::Vec3> verts(vCount);
        for (uint32_t i = 0; i < vCount; ++i) {
            if (!r.readVec3(verts[i])) return corrupt("Truncated TriangleMesh vertices");
            if (!cyskalyr::isFinite(verts[i])) return corrupt("Non-finite TriangleMesh vertex");
        }
        uint32_t tCount = 0;
        if (!r.readCount(tCount, kMeshTriangleBytes)) return corrupt("Truncated/oversized TriangleMesh triangle count");
        std::vector<MeshTriangle> tris(tCount);
        for (uint32_t i = 0; i < tCount; ++i) {
            if (!r.readU32(tris[i].i0) || !r.readU32(tris[i].i1) || !r.readU32(tris[i].i2)
                || !r.readU8(tris[i].activeEdges) || !r.readU8(tris[i].surfaceFlags) || !r.readU16(tris[i].materialSlotId)) {
                return corrupt("Truncated TriangleMesh triangles");
            }
            if (tris[i].i0 >= vCount || tris[i].i1 >= vCount || tris[i].i2 >= vCount) {
                return corrupt("TriangleMesh triangle index out of bounds");
            }
        }
        uint32_t uvCount = 0;
        if (!r.readCount(uvCount, kUvBytes)) return corrupt("Truncated/oversized TriangleMesh UV count");
        std::vector<Vec2> uvs(uvCount);
        for (uint32_t i = 0; i < uvCount; ++i) {
            if (!r.readFloat(uvs[i].u) || !r.readFloat(uvs[i].v)) return corrupt("Truncated TriangleMesh UVs");
        }
        // Version 2 stores the BVH8 with float bounds, version 3 quantised.
        const bool floatBvh8 = version < 3u;
        uint32_t n8Count = 0;
        if (!r.readCount(n8Count, floatBvh8 ? kBvh8NodeBytes : kQuantizedBvh8NodeBytes)) {
            return corrupt("Truncated/oversized BVH8 node count");
        }
        std::vector<Bvh8Node> bvh8(floatBvh8 ? n8Count : 0u);
        std::vector<QuantizedBvh8Node> quantized8(floatBvh8 ? 0u : n8Count);
        Bvh8Grid grid8{};
        if (!floatBvh8) {
            uint8_t e[3] = {}, pad = 0;
            if (!r.readFloat(grid8.origin[0]) || !r.readFloat(grid8.origin[1]) || !r.readFloat(grid8.origin[2])
                || !r.readU8(e[0]) || !r.readU8(e[1]) || !r.readU8(e[2]) || !r.readU8(pad)) {
                return corrupt("Truncated BVH8 grid");
            }
            for (int a = 0; a < 3; ++a) grid8.exponent[a] = static_cast<int8_t>(e[a]);
            if (!grid8.valid() || pad != 0u) return corrupt("Invalid BVH8 grid");
        }
        for (uint32_t i = 0; floatBvh8 && i < n8Count; ++i) {
            if (!r.readU32(bvh8[i].childCount)) return corrupt("Truncated BVH8 nodes");
            for (int k = 0; k < 8; ++k) {
                if (!r.readFloat(bvh8[i].minX[k]) || !r.readFloat(bvh8[i].minY[k]) || !r.readFloat(bvh8[i].minZ[k])
                    || !r.readFloat(bvh8[i].maxX[k]) || !r.readFloat(bvh8[i].maxY[k]) || !r.readFloat(bvh8[i].maxZ[k])
                    || !r.readU32(bvh8[i].childRef[k])) {
                    return corrupt("Truncated BVH8 nodes");
                }
            }
        }
        for (uint32_t i = 0; !floatBvh8 && i < n8Count; ++i) {
            QuantizedBvh8Node& n = quantized8[i];
            bool read = true;
            for (int a = 0; a < 3; ++a) {
                for (int k = 0; read && k < 8; ++k) read = r.readU16(n.lower[a][k]);
            }
            for (int a = 0; a < 3; ++a) {
                for (int k = 0; read && k < 8; ++k) read = r.readU16(n.upper[a][k]);
            }
            for (int k = 0; read && k < 8; ++k) read = r.readU32(n.childRef[k]);
            if (!read) return corrupt("Truncated BVH8 nodes");
        }
        uint32_t n4Count = 0;
        if (!r.readCount(n4Count, kBvh4NodeBytes)) return corrupt("Truncated/oversized BVH4 node count");
        std::vector<Bvh4Node> bvh4(n4Count);
        for (uint32_t i = 0; i < n4Count; ++i) {
            if (!r.readU32(bvh4[i].childCount)) return corrupt("Truncated BVH4 nodes");
            for (int k = 0; k < 4; ++k) {
                if (!r.readFloat(bvh4[i].minX[k]) || !r.readFloat(bvh4[i].minY[k]) || !r.readFloat(bvh4[i].minZ[k])
                    || !r.readFloat(bvh4[i].maxX[k]) || !r.readFloat(bvh4[i].maxY[k]) || !r.readFloat(bvh4[i].maxZ[k])
                    || !r.readU32(bvh4[i].childRef[k])) {
                    return corrupt("Truncated BVH4 nodes");
                }
            }
        }
        const char* err = nullptr;
        if (floatBvh8) {
            if (!validateWideBvh<Bvh8Node, 8>(bvh8, tCount, kMaxBvh8Depth, err)) return corrupt(err);
        } else if (!validateWideBvh<QuantizedBvh8Node, 8>(quantized8, tCount, kMaxBvh8Depth, err)) {
            return corrupt(err);
        }
        if (!validateWideBvh<Bvh4Node, 4>(bvh4, tCount, kMaxBvh4Depth, err)) return corrupt(err);
        if (floatBvh8) {
            out = std::make_shared<TriangleMeshShape>(
                std::move(verts), std::move(tris), std::move(uvs), std::move(bvh8), std::move(bvh4), bounds);
        } else {
            out = std::make_shared<TriangleMeshShape>(
                std::move(verts), std::move(tris), std::move(uvs), std::move(quantized8), grid8, std::move(bvh4), bounds);
        }
        break;
    }
    case ShapeType::HeightField: {
        uint32_t w = 0, h = 0, sCount = 0;
        float cx = 1.0f, cz = 1.0f;
        if (!r.readU32(w) || !r.readU32(h) || !r.readFloat(cx) || !r.readFloat(cz) || !r.readCount(sCount, 4)) {
            return corrupt("Truncated/oversized HeightField header");
        }
        if (w < 2 || h < 2 || static_cast<uint64_t>(w) * static_cast<uint64_t>(h) != sCount) {
            return corrupt("HeightField sample count does not match width * height (both must be >= 2)");
        }
        if (!cyskalyr::isFinite(cx) || !cyskalyr::isFinite(cz) || cx <= 0.0f || cz <= 0.0f) {
            return corrupt("Invalid HeightField cell size");
        }
        std::vector<float> samples(sCount);
        for (uint32_t i = 0; i < sCount; ++i) {
            if (!r.readFloat(samples[i])) return corrupt("Truncated HeightField samples");
            if (!cyskalyr::isFinite(samples[i])) return corrupt("Non-finite HeightField sample");
        }
        std::vector<uint16_t> cellMaterials;
        if (version >= kCellMaterialsVersion) {
            uint32_t mCount = 0;
            if (!r.readCount(mCount, 2)) return corrupt("Truncated/oversized HeightField materials");
            if (mCount != 0 && static_cast<uint64_t>(w - 1u) * (h - 1u) != mCount) {
                return corrupt("HeightField material count does not match its cells");
            }
            cellMaterials.resize(mCount);
            for (uint32_t i = 0; i < mCount; ++i) {
                if (!r.readU16(cellMaterials[i])) return corrupt("Truncated HeightField materials");
            }
        }
        out = std::make_shared<HeightFieldShape>(w, h, cx, cz, std::move(samples), std::move(cellMaterials));
        break;
    }
    default:
        return corrupt("Unknown shape type");
    }

    out->setFlags(flags);
    return ShapeResult::Ok(std::move(out));
}

ShapeResult deserializeShapeImpl(const uint8_t* data, size_t size) {
    if (!data || size < 16) {
        return corrupt("Buffer too small for .cyphys");
    }
    const size_t payloadSize = size - 8;
    const uint64_t computedHash = hashBytes64(data, payloadSize);

    ByteReader tailReader(data + payloadSize, 8);
    uint64_t storedHash = 0;
    if (!tailReader.readU64(storedHash) || storedHash != computedHash) {
        return corrupt("Checksum mismatch in .cyphys");
    }

    ByteReader r(data, payloadSize);
    uint32_t magic = 0, version = 0;
    if (!r.readU32(magic) || !r.readU32(version)) {
        return corrupt("Truncated .cyphys header");
    }
    if (magic != kCyphysMagic) {
        return corrupt("Invalid .cyphys magic");
    }
    if (version < kCyphysOldestReadableVersion || version > kCyphysFormatVersion) {
        if (version == 1u) {
            return ShapeResult::Error(StatusCode::UnsupportedVersion,
                ".cyphys version 1 (Y up, metres, Cyphys 0.1) is no longer read: cook the asset again for "
                "the current version (+X forward, +Z up, centimetres)");
        }
        return ShapeResult::Error(StatusCode::UnsupportedVersion,
            "Unsupported .cyphys version " + std::to_string(version) + " (this build reads versions 2 to 4)");
    }
    auto res = readShapeBody(r, 0u, version);
    if (res.ok() && r.remaining() != 0) {
        return corrupt("Trailing bytes after .cyphys shape payload");
    }
    return res;
}

} // namespace

Status serializeShape(const Shape& shape, std::vector<uint8_t>& outBytes) noexcept {
    CYI_SCOPE("Cyphys/Codec/serialize");
    try {
        outBytes.clear();
        ByteWriter w(outBytes);
        w.writeU32(kCyphysMagic);
        const uint32_t version = hasCellMaterials(shape, 0u) ? kCellMaterialsVersion : kCellMaterialsVersion - 1u;
        w.writeU32(version);
        Status st = writeShapeBody(shape, w, 0u, version);
        if (!st.ok()) {
            CYI_LOG(Error, "Cyphys/Codec", st.message.c_str());
            outBytes.clear();
            return st;
        }
        const uint64_t checksum = hashBytes64(outBytes.data(), outBytes.size());
        w.writeU64(checksum);
        return Status::Ok();
    } catch (const std::bad_alloc&) {
        outBytes.clear();
        return Status::Error(StatusCode::OutOfMemory, "Out of memory");
    } catch (...) {
        outBytes.clear();
        return Status::Error(StatusCode::InternalError, "Encode failed");
    }
}

Result<std::shared_ptr<Shape>> deserializeShape(const uint8_t* data, size_t size) noexcept {
    CYI_SCOPE("Cyphys/Codec/deserialize");
    // Error messages below fit in the small-string buffer so building them cannot throw again.
    try {
        auto result = deserializeShapeImpl(data, size);
        if (!result.ok()) CYI_LOG(Error, "Cyphys/Codec", result.status.message.c_str());
        return result;
    } catch (const std::bad_alloc&) {
        return ShapeResult::Error(StatusCode::OutOfMemory, "Out of memory");
    } catch (...) {
        return ShapeResult::Error(StatusCode::InternalError, "Decode failed");
    }
}

} // namespace cyphys::cook
