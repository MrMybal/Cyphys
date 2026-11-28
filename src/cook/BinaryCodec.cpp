#include "cyphys/cook/BinaryCodec.h"
#include "cyphys/collision/CompoundShape.h"
#include "cyphys/collision/ConvexHullShape.h"
#include "cyphys/collision/HeightFieldShape.h"
#include "cyphys/collision/Primitives.h"
#include "cyphys/collision/TriangleMeshShape.h"
#include "cyphys/core/Hash.h"

#include <bit>
#include <cstring>

namespace cyphys::cook {

namespace {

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
    void writeVec3(const Vec3& v) {
        writeFloat(v.x);
        writeFloat(v.y);
        writeFloat(v.z);
    }
    void writeQuat(const Quat& q) {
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
    ByteReader(const uint8_t* data, size_t size) : data_(data), size_(size) {}

    bool readU8(uint8_t& out) noexcept {
        if (pos_ + 1 > size_) return false;
        out = data_[pos_++];
        return true;
    }
    bool readU16(uint16_t& out) noexcept {
        if (pos_ + 2 > size_) return false;
        out = static_cast<uint16_t>(data_[pos_]) | (static_cast<uint16_t>(data_[pos_ + 1]) << 8);
        pos_ += 2;
        return true;
    }
    bool readU32(uint32_t& out) noexcept {
        if (pos_ + 4 > size_) return false;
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
    bool readVec3(Vec3& out) noexcept {
        return readFloat(out.x) && readFloat(out.y) && readFloat(out.z);
    }
    bool readQuat(Quat& out) noexcept {
        return readFloat(out.x) && readFloat(out.y) && readFloat(out.z) && readFloat(out.w);
    }

private:
    const uint8_t* data_;
    size_t size_;
    size_t pos_ = 0;
};

Status writeShapeBody(const Shape& shape, ByteWriter& w) {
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
        w.writeU32(static_cast<uint32_t>(s.vertices().size()));
        for (const Vec3& v : s.vertices()) w.writeVec3(v);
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
        w.writeU32(static_cast<uint32_t>(s.children().size()));
        for (const auto& c : s.children()) {
            w.writeVec3(c.localTransform.position);
            w.writeQuat(c.localTransform.rotation);
            w.writeU32(c.userTag);
            if (!c.shape) {
                return Status::Error(StatusCode::InvalidArgument, "Null child in CompoundShape");
            }
            Status st = writeShapeBody(*c.shape, w);
            if (!st.ok()) return st;
        }
        return Status::Ok();
    }
    case ShapeType::TriangleMesh: {
        const auto& s = static_cast<const TriangleMeshShape&>(shape);
        w.writeVec3(s.localBounds().min);
        w.writeVec3(s.localBounds().max);
        w.writeU32(static_cast<uint32_t>(s.vertices().size()));
        for (const Vec3& v : s.vertices()) w.writeVec3(v);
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
        w.writeU32(static_cast<uint32_t>(s.bvh8Nodes().size()));
        for (const auto& n : s.bvh8Nodes()) {
            w.writeU32(n.childCount);
            for (int k = 0; k < 8; ++k) {
                w.writeFloat(n.minX[k]);
                w.writeFloat(n.minY[k]);
                w.writeFloat(n.minZ[k]);
                w.writeFloat(n.maxX[k]);
                w.writeFloat(n.maxY[k]);
                w.writeFloat(n.maxZ[k]);
                w.writeU32(n.childRef[k]);
            }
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
        w.writeU32(s.gridWidth());
        w.writeU32(s.gridHeight());
        w.writeFloat(s.cellSizeX());
        w.writeFloat(s.cellSizeZ());
        w.writeU32(static_cast<uint32_t>(s.samples().size()));
        for (float h : s.samples()) w.writeFloat(h);
        return Status::Ok();
    }
    }
    return Status::Error(StatusCode::UnsupportedFeature, "Unknown ShapeType");
}

Result<std::shared_ptr<Shape>> readShapeBody(ByteReader& r) {
    uint8_t typeRaw = 0;
    uint32_t flags = 0;
    if (!r.readU8(typeRaw) || !r.readU32(flags)) {
        return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData, "Truncated shape header");
    }
    const auto type = static_cast<ShapeType>(typeRaw);
    std::shared_ptr<Shape> out;

    switch (type) {
    case ShapeType::Sphere: {
        float rad = 0.0f;
        if (!r.readFloat(rad)) return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
        out = std::make_shared<SphereShape>(rad);
        break;
    }
    case ShapeType::Box: {
        Vec3 he;
        if (!r.readVec3(he)) return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
        out = std::make_shared<BoxShape>(he);
        break;
    }
    case ShapeType::Capsule: {
        float rad = 0.0f, hh = 0.0f;
        if (!r.readFloat(rad) || !r.readFloat(hh)) return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
        out = std::make_shared<CapsuleShape>(rad, hh);
        break;
    }
    case ShapeType::Cylinder: {
        float rad = 0.0f, hh = 0.0f;
        if (!r.readFloat(rad) || !r.readFloat(hh)) return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
        out = std::make_shared<CylinderShape>(rad, hh);
        break;
    }
    case ShapeType::ConvexHull: {
        uint32_t vCount = 0;
        if (!r.readU32(vCount)) return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
        std::vector<Vec3> verts(vCount);
        for (uint32_t i = 0; i < vCount; ++i) {
            if (!r.readVec3(verts[i])) return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
        }
        uint32_t fCount = 0;
        if (!r.readU32(fCount)) return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
        std::vector<ConvexFace> faces(fCount);
        for (uint32_t i = 0; i < fCount; ++i) {
            if (!r.readVec3(faces[i].normal) || !r.readFloat(faces[i].distance)
                || !r.readU32(faces[i].firstIndex) || !r.readU32(faces[i].indexCount)) {
                return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
            }
        }
        uint32_t idxCount = 0;
        if (!r.readU32(idxCount)) return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
        std::vector<uint32_t> indices(idxCount);
        for (uint32_t i = 0; i < idxCount; ++i) {
            if (!r.readU32(indices[i])) return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
        }
        float vol = 0.0f;
        Vec3 com;
        Mat3 inertiaM;
        if (!r.readFloat(vol) || !r.readVec3(com)
            || !r.readVec3(inertiaM.c0) || !r.readVec3(inertiaM.c1) || !r.readVec3(inertiaM.c2)) {
            return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
        }
        out = std::make_shared<ConvexHullShape>(
            std::move(verts), std::move(faces), std::move(indices), vol, com, InertiaTensor{inertiaM});
        break;
    }
    case ShapeType::Compound: {
        uint32_t cCount = 0;
        if (!r.readU32(cCount)) return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
        std::vector<SubShape> children(cCount);
        for (uint32_t i = 0; i < cCount; ++i) {
            if (!r.readVec3(children[i].localTransform.position)
                || !r.readQuat(children[i].localTransform.rotation)
                || !r.readU32(children[i].userTag)) {
                return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
            }
            auto childRes = readShapeBody(r);
            if (!childRes.ok()) return childRes;
            children[i].shape = std::move(childRes.value);
        }
        out = std::make_shared<CompoundShape>(std::move(children));
        break;
    }
    case ShapeType::TriangleMesh: {
        Aabb3f bounds;
        if (!r.readVec3(bounds.min) || !r.readVec3(bounds.max)) {
            return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
        }
        uint32_t vCount = 0;
        if (!r.readU32(vCount)) return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
        std::vector<Vec3> verts(vCount);
        for (uint32_t i = 0; i < vCount; ++i) {
            if (!r.readVec3(verts[i])) return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
        }
        uint32_t tCount = 0;
        if (!r.readU32(tCount)) return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
        std::vector<MeshTriangle> tris(tCount);
        for (uint32_t i = 0; i < tCount; ++i) {
            if (!r.readU32(tris[i].i0) || !r.readU32(tris[i].i1) || !r.readU32(tris[i].i2)
                || !r.readU8(tris[i].activeEdges) || !r.readU8(tris[i].surfaceFlags) || !r.readU16(tris[i].materialSlotId)) {
                return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
            }
        }
        uint32_t uvCount = 0;
        if (!r.readU32(uvCount)) return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
        std::vector<Vec2> uvs(uvCount);
        for (uint32_t i = 0; i < uvCount; ++i) {
            if (!r.readFloat(uvs[i].u) || !r.readFloat(uvs[i].v)) {
                return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
            }
        }
        uint32_t n8Count = 0;
        if (!r.readU32(n8Count)) return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
        std::vector<Bvh8Node> bvh8(n8Count);
        for (uint32_t i = 0; i < n8Count; ++i) {
            if (!r.readU32(bvh8[i].childCount)) return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
            for (int k = 0; k < 8; ++k) {
                if (!r.readFloat(bvh8[i].minX[k]) || !r.readFloat(bvh8[i].minY[k]) || !r.readFloat(bvh8[i].minZ[k])
                    || !r.readFloat(bvh8[i].maxX[k]) || !r.readFloat(bvh8[i].maxY[k]) || !r.readFloat(bvh8[i].maxZ[k])
                    || !r.readU32(bvh8[i].childRef[k])) {
                    return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
                }
            }
        }
        uint32_t n4Count = 0;
        if (!r.readU32(n4Count)) return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
        std::vector<Bvh4Node> bvh4(n4Count);
        for (uint32_t i = 0; i < n4Count; ++i) {
            if (!r.readU32(bvh4[i].childCount)) return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
            for (int k = 0; k < 4; ++k) {
                if (!r.readFloat(bvh4[i].minX[k]) || !r.readFloat(bvh4[i].minY[k]) || !r.readFloat(bvh4[i].minZ[k])
                    || !r.readFloat(bvh4[i].maxX[k]) || !r.readFloat(bvh4[i].maxY[k]) || !r.readFloat(bvh4[i].maxZ[k])
                    || !r.readU32(bvh4[i].childRef[k])) {
                    return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
                }
            }
        }
        out = std::make_shared<TriangleMeshShape>(
            std::move(verts), std::move(tris), std::move(uvs), std::move(bvh8), std::move(bvh4), bounds);
        break;
    }
    case ShapeType::HeightField: {
        uint32_t w = 0, h = 0, sCount = 0;
        float cx = 1.0f, cz = 1.0f;
        if (!r.readU32(w) || !r.readU32(h) || !r.readFloat(cx) || !r.readFloat(cz) || !r.readU32(sCount)) {
            return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
        }
        std::vector<float> samples(sCount);
        for (uint32_t i = 0; i < sCount; ++i) {
            if (!r.readFloat(samples[i])) return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
        }
        out = std::make_shared<HeightFieldShape>(w, h, cx, cz, std::move(samples));
        break;
    }
    default:
        return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData, "Unknown shape type");
    }

    out->setFlags(flags);
    return Result<std::shared_ptr<Shape>>::Ok(std::move(out));
}

} // namespace

Status serializeShape(const Shape& shape, std::vector<uint8_t>& outBytes) {
    outBytes.clear();
    ByteWriter w(outBytes);
    w.writeU32(kCyphysMagic);
    w.writeU32(kCyphysFormatVersion);
    Status st = writeShapeBody(shape, w);
    if (!st.ok()) {
        outBytes.clear();
        return st;
    }
    const uint64_t checksum = hashBytes64(outBytes.data(), outBytes.size());
    w.writeU64(checksum);
    return Status::Ok();
}

Result<std::shared_ptr<Shape>> deserializeShape(const uint8_t* data, size_t size) {
    if (!data || size < 16) {
        return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData, "Buffer too small for .cyphys");
    }
    const size_t payloadSize = size - 8;
    const uint64_t computedHash = hashBytes64(data, payloadSize);

    ByteReader tailReader(data + payloadSize, 8);
    uint64_t storedHash = 0;
    if (!tailReader.readU64(storedHash) || storedHash != computedHash) {
        return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData, "Checksum mismatch in .cyphys");
    }

    ByteReader r(data, payloadSize);
    uint32_t magic = 0, version = 0;
    if (!r.readU32(magic) || !r.readU32(version)) {
        return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData);
    }
    if (magic != kCyphysMagic) {
        return Result<std::shared_ptr<Shape>>::Error(StatusCode::CorruptData, "Invalid .cyphys magic");
    }
    if (version != kCyphysFormatVersion) {
        return Result<std::shared_ptr<Shape>>::Error(StatusCode::UnsupportedVersion, "Unsupported .cyphys version");
    }
    return readShapeBody(r);
}

} // namespace cyphys::cook
