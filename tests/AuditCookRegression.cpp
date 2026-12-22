// Regression tests for the Cook fixes from the 2026-11 code audit.
#include "cyphys/Cyphys.h"
#include "cyphys/cook/BinaryCodec.h"
#include "cyphys/cook/BvhCooker.h"
#include "cyphys/cook/ConvexCooker.h"

#include <algorithm>
#include <bit>
#include <cmath>
#include <initializer_list>
#include <limits>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <memory>
#include <utility>
#include <vector>

namespace {

int gFailures = 0;

void check(bool cond, const char* expr, int line) {
    if (!cond) {
        std::cerr << "[FAIL] AuditCookRegression.cpp:" << line << " -> " << expr << "\n";
        ++gFailures;
    }
}

#define CHECK(expr) check((expr), #expr, __LINE__)

using cyskalyr::Vec3;
using cyphys::StatusCode;
namespace cook = cyphys::cook;

// ---------------------------------------------------------------------------
// Raw .cyphys blob helpers
// ---------------------------------------------------------------------------

struct Blob {
    std::vector<uint8_t> b;
    void u8(uint8_t v) { b.push_back(v); }
    void u16(uint16_t v) { u8(static_cast<uint8_t>(v & 0xFF)); u8(static_cast<uint8_t>(v >> 8)); }
    void u32(uint32_t v) { for (int i = 0; i < 4; ++i) u8(static_cast<uint8_t>((v >> (8 * i)) & 0xFF)); }
    void f32(float v) { u32(std::bit_cast<uint32_t>(v)); }
    void vec3(const cyskalyr::Vec3& v) { f32(v.x); f32(v.y); f32(v.z); }
    void header() { u32(cook::kCyphysMagic); u32(cook::kCyphysFormatVersion); }
    void shapeHeader(cyphys::ShapeType t) { u8(static_cast<uint8_t>(t)); u32(0u); }
    void identityChild() { vec3({0, 0, 0}); f32(0); f32(0); f32(0); f32(1); u32(0); }
    std::vector<uint8_t> finish() const {
        std::vector<uint8_t> out = b;
        const uint64_t h = cyphys::hashBytes64(out.data(), out.size());
        for (int i = 0; i < 8; ++i) out.push_back(static_cast<uint8_t>((h >> (8 * i)) & 0xFF));
        return out;
    }
};

/// Re-seals a payload (bytes before the 8-byte checksum) with a valid checksum.
std::vector<uint8_t> reseal(std::vector<uint8_t> bytes) {
    bytes.resize(bytes.size() - 8);
    const uint64_t h = cyphys::hashBytes64(bytes.data(), bytes.size());
    for (int i = 0; i < 8; ++i) bytes.push_back(static_cast<uint8_t>((h >> (8 * i)) & 0xFF));
    return bytes;
}

void patchU32(std::vector<uint8_t>& bytes, size_t offset, uint32_t v) {
    for (int i = 0; i < 4; ++i) bytes[offset + static_cast<size_t>(i)] = static_cast<uint8_t>((v >> (8 * i)) & 0xFF);
}

bool isCorrupt(const std::vector<uint8_t>& bytes) {
    const auto res = cook::deserializeShape(bytes);
    return !res.ok() && res.status.code == StatusCode::CorruptData;
}

std::vector<cyskalyr::Vec3> boxCorners(const cyskalyr::Vec3& center, const cyskalyr::Vec3& half) {
    std::vector<cyskalyr::Vec3> pts;
    for (int sx : {-1, 1})
        for (int sy : {-1, 1})
            for (int sz : {-1, 1})
                pts.push_back({center.x + static_cast<float>(sx) * half.x,
                               center.y + static_cast<float>(sy) * half.y,
                               center.z + static_cast<float>(sz) * half.z});
    return pts;
}

void appendBoxMesh(std::vector<cyskalyr::Vec3>& v, std::vector<uint32_t>& idx, const cyskalyr::Vec3& c, const cyskalyr::Vec3& h) {
    const uint32_t base = static_cast<uint32_t>(v.size());
    const float sx[8] = {-1, 1, 1, -1, -1, 1, 1, -1};
    const float sy[8] = {-1, -1, 1, 1, -1, -1, 1, 1};
    const float sz[8] = {-1, -1, -1, -1, 1, 1, 1, 1};
    for (int i = 0; i < 8; ++i) v.push_back({c.x + sx[i] * h.x, c.y + sy[i] * h.y, c.z + sz[i] * h.z});
    const uint32_t tris[36] = {0, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7, 0, 1, 5, 0, 5, 4,
                               2, 3, 7, 2, 7, 6, 0, 4, 7, 0, 7, 3, 1, 2, 6, 1, 6, 5};
    for (uint32_t t : tris) idx.push_back(base + t);
}

struct Lcg {
    uint64_t s = 0x9E3779B97F4A7C15ull;
    uint32_t next() { s = s * 6364136223846793005ull + 1442695040888963407ull; return static_cast<uint32_t>(s >> 33); }
    float unit() { return static_cast<float>(next() & 0xFFFFFF) / static_cast<float>(0xFFFFFF); }
};

uint32_t childCountOf(const cyphys::QuantizedBvh8Node& n) { return n.childCount(); }
uint32_t childCountOf(const cyphys::Bvh4Node& n) { return n.childCount; }

template <typename Node>
uint32_t wideDepth(const std::vector<Node>& nodes) {
    if (nodes.empty()) return 0;
    std::vector<uint32_t> d(nodes.size(), 0);
    d[0] = 1;
    uint32_t maxD = 1;
    for (size_t i = 0; i < nodes.size(); ++i) {
        for (uint32_t c = 0; c < childCountOf(nodes[i]); ++c) {
            const uint32_t ref = nodes[i].childRef[c];
            if (!cyphys::Bvh8Node::isLeaf(ref)) {
                d[ref] = d[i] + 1;
                maxD = (std::max)(maxD, d[ref]);
            }
        }
    }
    return maxD;
}

/// Triangle hull is closed iff each directed edge is unique and its reverse exists.
bool hullTrianglesClosed(const cyphys::ConvexHullShape& h) {
    std::vector<std::pair<uint32_t, uint32_t>> edges;
    for (const auto& f : h.faces()) {
        if (f.indexCount != 3) return false;
        const uint32_t* v = h.faceIndices().data() + f.firstIndex;
        for (int e = 0; e < 3; ++e) edges.emplace_back(v[e], v[(e + 1) % 3]);
    }
    std::sort(edges.begin(), edges.end());
    for (size_t i = 0; i < edges.size(); ++i) {
        if (i > 0 && edges[i] == edges[i - 1]) return false;
        if (!std::binary_search(edges.begin(), edges.end(), std::make_pair(edges[i].second, edges[i].first))) return false;
    }
    return !edges.empty();
}

bool allPointsInside(const cyphys::ConvexHullShape& h, const std::vector<cyskalyr::Vec3>& pts, float tol) {
    for (const auto& f : h.faces()) {
        for (const cyskalyr::Vec3& p : pts) {
            if (cyskalyr::dot(f.normal, p) - f.distance > tol) return false;
        }
    }
    return true;
}

// ---------------------------------------------------------------------------
// Findings 1-3 & 8: hostile .cyphys inputs
// ---------------------------------------------------------------------------

void testCodecHostileInputs() {
    // 40-byte file asking for ~4G convex vertices (would be ~51 GB): must be rejected, not bad_alloc.
    {
        Blob b;
        b.header();
        b.shapeHeader(cyphys::ShapeType::ConvexHull);
        b.u32(0xFFFFFFFFu);
        for (int i = 0; i < 5; ++i) b.u32(0);
        const auto bytes = b.finish();
        CHECK(bytes.size() <= 48);
        CHECK(isCorrupt(bytes));
    }
    // A version 1 file (Y up, metres) is refused with UnsupportedVersion and a message that says why;
    // the current version of the same shape is read.
    {
        const auto sphereFile = [](uint32_t version) {
            Blob b;
            b.u32(cook::kCyphysMagic);
            b.u32(version);
            b.shapeHeader(cyphys::ShapeType::Sphere);
            b.f32(50.0f);
            return b.finish();
        };
        CHECK(cook::kCyphysFormatVersion == 4u && cook::kCyphysOldestReadableVersion == 2u);
        CHECK(cook::deserializeShape(sphereFile(2u)).ok()); // version 2 is still read
        const auto v1 = cook::deserializeShape(sphereFile(1u));
        CHECK(!v1.ok() && v1.status.code == StatusCode::UnsupportedVersion);
        CHECK(!v1.ok() && v1.status.message.find("version 1") != std::string::npos);
        CHECK(cook::deserializeShape(sphereFile(cook::kCyphysFormatVersion)).ok());
    }
    // Oversized counts in every variable-length array.
    for (cyphys::ShapeType t : {cyphys::ShapeType::Compound, cyphys::ShapeType::TriangleMesh, cyphys::ShapeType::HeightField}) {
        Blob b;
        b.header();
        b.shapeHeader(t);
        if (t == cyphys::ShapeType::TriangleMesh) { b.vec3({0, 0, 0}); b.vec3({100, 100, 100}); }
        if (t == cyphys::ShapeType::HeightField) { b.u32(0xFFFFu); b.u32(0xFFFFu); b.f32(100); b.f32(100); }
        b.u32(0xFFFFFFFEu);
        for (int i = 0; i < 4; ++i) b.u32(0);
        CHECK(isCorrupt(b.finish()));
    }

    // Valid reference shapes.
    auto hull = cook::cookConvexHull(boxCorners({0, 0, 0}, {50.0f, 50.0f, 50.0f})).value;
    CHECK(hull != nullptr);
    cook::MeshInput grid;
    for (int x = 0; x <= 6; ++x)
        for (int y = 0; y <= 6; ++y) grid.vertices.push_back({100.0f * static_cast<float>(x), 100.0f * static_cast<float>(y), 10.0f * static_cast<float>((x * y) % 3)});
    for (uint32_t x = 0; x < 6; ++x)
        for (uint32_t y = 0; y < 6; ++y) {
            const uint32_t i00 = x * 7 + y, i10 = i00 + 1, i01 = i00 + 7, i11 = i01 + 1;
            for (uint32_t k : {i00, i01, i10, i10, i01, i11}) grid.indices.push_back(k);
        }
    auto mesh = cook::cookTriangleMesh(grid).value;
    CHECK(mesh != nullptr);
    auto hf = std::make_shared<cyphys::HeightFieldShape>(3u, 3u, 100.0f, 100.0f, std::vector<float>(9, 50.0f));
    std::vector<cyphys::SubShape> kids(2);
    kids[0].shape = hull;
    kids[1].shape = std::make_shared<cyphys::SphereShape>(25.0f);
    kids[1].localTransform.translation = {0, 200, 0};
    auto compound = std::make_shared<cyphys::CompoundShape>(std::move(kids));

    std::vector<std::vector<uint8_t>> valid;
    for (const cyphys::Shape* s : std::initializer_list<const cyphys::Shape*>{hull.get(), mesh.get(), hf.get(), compound.get()}) {
        std::vector<uint8_t> bytes;
        CHECK(cook::serializeShape(*s, bytes).ok());
        auto rt = cook::deserializeShape(bytes);
        CHECK(rt.ok());
        if (rt.ok()) CHECK(rt.value->type() == s->type());
        valid.push_back(std::move(bytes));
    }

    // Truncation at every length, both raw (checksum) and resealed (exercises the parser itself).
    for (const auto& bytes : valid) {
        for (size_t len = 0; len < bytes.size(); ++len) {
            std::vector<uint8_t> cut(bytes.begin(), bytes.begin() + static_cast<ptrdiff_t>(len));
            CHECK(!cook::deserializeShape(cut).ok());
            if (len >= 16) {
                std::vector<uint8_t> sealed(bytes.begin(), bytes.begin() + static_cast<ptrdiff_t>(len - 8));
                sealed.resize(len);
                CHECK(isCorrupt(reseal(sealed)));
            }
        }
        // Trailing bytes after the shape body.
        std::vector<uint8_t> longer(bytes.begin(), bytes.end() - 8);
        longer.push_back(0);
        for (int i = 0; i < 8; ++i) longer.push_back(0);
        CHECK(isCorrupt(reseal(longer)));
    }

    // Deterministic fuzz: random byte corruption with a valid checksum must never crash.
    Lcg rng;
    for (int iter = 0; iter < 4000; ++iter) {
        std::vector<uint8_t> bytes = valid[static_cast<size_t>(iter) % valid.size()];
        const int flips = 1 + static_cast<int>(rng.next() % 4);
        for (int f = 0; f < flips; ++f) {
            const size_t pos = 8 + rng.next() % (bytes.size() - 16);
            bytes[pos] = static_cast<uint8_t>(rng.next());
        }
        auto res = cook::deserializeShape(reseal(bytes));
        if (res.ok()) CHECK(res.value != nullptr);
    }

    // Bad indices / semantic corruption (offsets computed from the format).
    {
        // ConvexHull layout: 8 hdr | 1 type | 4 flags | 4 vCount | 12*v | 4 fCount | 24*f | 4 iCount | 4*i | ...
        const auto& bytes = valid[0];
        const size_t v = hull->vertices().size(), f = hull->faces().size();
        const size_t facesOff = 8 + 5 + 4 + 12 * v + 4;
        const size_t idxOff = facesOff + 24 * f + 4;
        auto badIdx = bytes; patchU32(badIdx, idxOff, static_cast<uint32_t>(v)); CHECK(isCorrupt(reseal(badIdx)));
        auto badRange = bytes; patchU32(badRange, facesOff + 16, 0xFFFFFFF0u); CHECK(isCorrupt(reseal(badRange)));
        auto badCount = bytes; patchU32(badCount, facesOff + 20, 1u); CHECK(isCorrupt(reseal(badCount)));
        auto nanVert = bytes; patchU32(nanVert, 8 + 5 + 4, 0x7FC00000u); CHECK(isCorrupt(reseal(nanVert)));
        const size_t volOff = idxOff + 4 * hull->faceIndices().size();
        auto badVol = bytes; patchU32(badVol, volOff, std::bit_cast<uint32_t>(-1.0f)); CHECK(isCorrupt(reseal(badVol)));
    }
    {
        // TriangleMesh: 8 | 5 | 24 bounds | 4 vCount | 12*v | 4 tCount | 16*t | 4 uv | 4 n8 | nodes...
        // Version 3: 12 grid origin | 3 grid exponents | 1 zero | nodes of 48 lower | 48 upper | 32 childRef.
        const auto& bytes = valid[1];
        const size_t v = mesh->vertices().size(), t = mesh->triangles().size();
        const size_t triOff = 8 + 5 + 24 + 4 + 12 * v + 4;
        auto badTri = bytes; patchU32(badTri, triOff + 4, static_cast<uint32_t>(v)); CHECK(isCorrupt(reseal(badTri)));
        const size_t n8Off = triOff + 16 * t + 4 + 4 * 0; // uvCount = 0
        CHECK(mesh->uvs().empty());
        const size_t grid = n8Off + 4;
        const size_t node0 = grid + 16;
        // lower[0] of the first slot marked unused: no child at all, and used slots after an unused one.
        auto zeroChildCount = bytes; zeroChildCount[node0] = 0xFFu; zeroChildCount[node0 + 1] = 0xFFu;
        CHECK(isCorrupt(reseal(zeroChildCount)));
        // A grid that cannot be used: exponent out of range, non-finite origin, padding not zero.
        auto badExponent = bytes; badExponent[grid + 12] = 41u; CHECK(isCorrupt(reseal(badExponent)));
        auto lowExponent = bytes; lowExponent[grid + 13] = static_cast<uint8_t>(-41); CHECK(isCorrupt(reseal(lowExponent)));
        auto nanOrigin = bytes; patchU32(nanOrigin, grid, 0x7FC00000u); CHECK(isCorrupt(reseal(nanOrigin)));
        auto badPad = bytes; badPad[grid + 15] = 1u; CHECK(isCorrupt(reseal(badPad)));
        // childRef[0] of the root -> out-of-range internal node, cyclic self reference, out-of-range leaf.
        const size_t ref0 = node0 + 96;
        auto badRef = bytes; patchU32(badRef, ref0, 0x00FFFFFFu); CHECK(isCorrupt(reseal(badRef)));
        auto cycle = bytes; patchU32(cycle, ref0, 0u); CHECK(isCorrupt(reseal(cycle)));
        auto badLeaf = bytes; patchU32(badLeaf, ref0, cyphys::Bvh8Node::makeLeaf(static_cast<uint32_t>(t) - 1u, 5u));
        CHECK(isCorrupt(reseal(badLeaf)));
    }
    {
        // HeightField: 8 | 5 | w | h | cx | cy | sCount | samples
        const auto& bytes = valid[2];
        auto badW = bytes; patchU32(badW, 13, 1u); CHECK(isCorrupt(reseal(badW)));
        auto badCount = bytes; patchU32(badCount, 13, 4u); CHECK(isCorrupt(reseal(badCount)));
        auto badCell = bytes; patchU32(badCell, 21, std::bit_cast<uint32_t>(0.0f)); CHECK(isCorrupt(reseal(badCell)));
    }
    {
        // Unknown shape type.
        Blob b; b.header(); b.shapeHeader(static_cast<cyphys::ShapeType>(200)); b.u32(0);
        CHECK(isCorrupt(b.finish()));
    }

    // Deep Compound nesting: 16 levels OK, 17 rejected, 60000 levels (~2.5 MB) rejected without
    // stack overflow.
    auto nested = [](uint32_t levels) {
        Blob b;
        b.header();
        for (uint32_t i = 0; i < levels; ++i) {
            b.shapeHeader(cyphys::ShapeType::Compound);
            b.u32(1);
            b.identityChild();
        }
        b.shapeHeader(cyphys::ShapeType::Sphere);
        b.f32(50.0f);
        return b.finish();
    };
    CHECK(cook::deserializeShape(nested(cook::kCyphysMaxCompoundDepth)).ok());
    CHECK(isCorrupt(nested(cook::kCyphysMaxCompoundDepth + 1)));
    CHECK(isCorrupt(nested(60000)));
    {
        std::shared_ptr<const cyphys::Shape> s = std::make_shared<cyphys::SphereShape>(50.0f);
        for (uint32_t i = 0; i <= cook::kCyphysMaxCompoundDepth; ++i) {
            std::vector<cyphys::SubShape> c(1);
            c[0].shape = s;
            s = std::make_shared<cyphys::CompoundShape>(std::move(c));
        }
        std::vector<uint8_t> bytes;
        const auto st = cook::serializeShape(*s, bytes);
        CHECK(!st.ok() && st.code == StatusCode::InvalidArgument);
        CHECK(bytes.empty());
    }

    // A hand-built BVH8 chain deeper than the 128-entry traversal stack guarantee is rejected.
    {
        std::vector<cyskalyr::Vec3> verts = {{0, 0, 0}, {0, 100, 0}, {100, 0, 0}};
        std::vector<cyphys::MeshTriangle> tris(1);
        tris[0].i0 = 0; tris[0].i1 = 1; tris[0].i2 = 2;
        const uint32_t chain = cook::kMaxBvh8Depth + 2;
        std::vector<cyphys::Bvh8Node> nodes(chain);
        for (uint32_t i = 0; i < chain; ++i) {
            auto& n = nodes[i];
            for (int k = 0; k < 8; ++k) { n.minX[k] = n.minY[k] = n.minZ[k] = 0; n.maxX[k] = n.maxY[k] = n.maxZ[k] = 100; }
            n.childRef[0] = cyphys::Bvh8Node::makeLeaf(0, 1);
            n.childCount = 1;
            if (i + 1 < chain) { n.childRef[1] = i + 1; n.childCount = 2; }
        }
        cyskalyr::Aabb bounds{{0, 0, 0}, {100, 100, 0}};
        cyphys::TriangleMeshShape deep(verts, tris, {}, nodes, {}, bounds);
        std::vector<uint8_t> bytes;
        CHECK(cook::serializeShape(deep, bytes).ok());
        CHECK(isCorrupt(bytes));
        nodes.resize(cook::kMaxBvh8Depth);
        nodes.back().childCount = 1;
        cyphys::TriangleMeshShape ok(verts, tris, {}, nodes, {}, bounds);
        CHECK(cook::serializeShape(ok, bytes).ok());
        CHECK(cook::deserializeShape(bytes).ok());
    }
}

// ---------------------------------------------------------------------------
// .cyphys version 2 (float BVH8) is still read, and written back as version 3 (quantised BVH8)
// ---------------------------------------------------------------------------

void testVersion2MeshStillRead() {
    const cyskalyr::Vec3 verts[4] = {{0, 0, 0}, {0, 100, 0}, {100, 0, 0}, {100, 100, 40}};
    Blob b;
    b.u32(cook::kCyphysMagic);
    b.u32(2u);
    b.shapeHeader(cyphys::ShapeType::TriangleMesh);
    b.vec3({0, 0, 0});
    b.vec3({100, 100, 40});
    b.u32(4u);
    for (const auto& v : verts) b.vec3(v);
    b.u32(2u);
    for (uint32_t t = 0; t < 2u; ++t) {
        b.u32(t == 0u ? 0u : 1u); b.u32(t == 0u ? 2u : 2u); b.u32(t == 0u ? 1u : 3u);
        b.u8(0x7u); b.u8(0u); b.u16(0u);
    }
    b.u32(0u); // no UVs
    b.u32(1u); // one float BVH8 node: two leaves
    b.u32(2u);
    for (uint32_t k = 0; k < 8u; ++k) {
        if (k == 0u) { b.vec3({0, 0, 0}); b.vec3({100, 100, 0}); b.u32(cyphys::Bvh8Node::makeLeaf(0u, 1u)); }
        else if (k == 1u) { b.vec3({0, 0, 0}); b.vec3({100, 100, 40}); b.u32(cyphys::Bvh8Node::makeLeaf(1u, 1u)); }
        else { b.vec3({0, 0, 0}); b.vec3({0, 0, 0}); b.u32(0u); }
    }
    b.u32(0u); // no BVH4
    const auto res = cook::deserializeShape(b.finish());
    CHECK(res.ok());
    if (!res.ok()) return;
    const auto& mesh = static_cast<const cyphys::TriangleMeshShape&>(*res.value);
    CHECK(mesh.bvh8Usable());
    CHECK(mesh.bvh8Nodes().size() == 1 && mesh.bvh8Nodes()[0].childCount() == 2);
    cyphys::LocalRayHit hit{}, ref{};
    CHECK(mesh.raycastLocal({80.0f, 80.0f, 200.0f}, {0, 0, -1}, 500.0f, hit));
    CHECK(mesh.raycastBruteForceLocal({80.0f, 80.0f, 200.0f}, {0, 0, -1}, 500.0f, ref));
    CHECK(hit.subIndex == 1u && hit.t == ref.t);

    // Written back with the quantised tree of version 3, which is all it needs, and the same one.
    std::vector<uint8_t> bytes;
    CHECK(cook::serializeShape(mesh, bytes).ok());
    CHECK(bytes.size() > 8 && bytes[4] == 3u);
    const auto again = cook::deserializeShape(bytes);
    CHECK(again.ok());
    if (!again.ok()) return;
    const auto& mesh3 = static_cast<const cyphys::TriangleMeshShape&>(*again.value);
    CHECK(mesh3.bvh8Usable());
    CHECK(mesh3.bvh8Nodes().size() == 1);
    CHECK(std::memcmp(mesh3.bvh8Nodes().data(), mesh.bvh8Nodes().data(), sizeof(cyphys::QuantizedBvh8Node)) == 0);
    std::vector<uint8_t> bytes3;
    CHECK(cook::serializeShape(mesh3, bytes3).ok());
    CHECK(bytes3 == bytes);

    // A version from the future is refused as unsupported, not as corrupt.
    auto future = bytes;
    patchU32(future, 4, cook::kCyphysFormatVersion + 1u);
    const auto bad = cook::deserializeShape(reseal(future));
    CHECK(!bad.ok() && bad.status.code == StatusCode::UnsupportedVersion);
}

// ---------------------------------------------------------------------------
// Materials and holes of a height field (version 4)
// ---------------------------------------------------------------------------

void testHeightFieldMaterials() {
    using cyphys::HeightFieldShape;
    const std::vector<float> heights{0, 10, 20, 30, 5, 15, 25, 35, 0, 0, 0, 1};
    const std::vector<uint16_t> cells{3, HeightFieldShape::kHole, 0, 65534, 7, 7};
    const auto plain = std::make_shared<HeightFieldShape>(4u, 3u, 50.0f, 80.0f, heights);
    const auto field = std::make_shared<HeightFieldShape>(4u, 3u, 50.0f, 80.0f, heights, cells);
    const auto inside = [](const std::shared_ptr<HeightFieldShape>& child) {
        std::vector<cyphys::SubShape> children(2);
        children[0].shape = std::make_shared<cyphys::SphereShape>(25.0f);
        children[1].shape = child;
        return std::make_shared<cyphys::CompoundShape>(std::move(children));
    };

    // Only a shape that has them needs version 4: the other files do not change, and older builds read them.
    std::vector<uint8_t> bytes;
    CHECK(cook::serializeShape(*plain, bytes).ok() && bytes[4] == 3u);
    CHECK(cook::serializeShape(*inside(plain), bytes).ok() && bytes[4] == 3u);

    CHECK(cook::serializeShape(*inside(field), bytes).ok() && bytes[4] == 4u);
    auto read = cook::deserializeShape(bytes);
    CHECK(read.ok());
    if (read.ok()) {
        const auto& children = static_cast<const cyphys::CompoundShape&>(*read.value).children();
        CHECK(static_cast<const HeightFieldShape&>(*children[1].shape).cellMaterials() == cells);
    }

    CHECK(cook::serializeShape(*field, bytes).ok() && bytes[4] == 4u);
    read = cook::deserializeShape(bytes);
    CHECK(read.ok());
    if (!read.ok()) return;
    const auto& back = static_cast<const HeightFieldShape&>(*read.value);
    CHECK(back.samples() == heights && back.cellMaterials() == cells && back.hasHoles());
    CHECK(back.localBounds().upper == field->localBounds().upper);
    std::vector<uint8_t> again;
    CHECK(cook::serializeShape(back, again).ok() && again == bytes);

    // One without materials is read from a version 4 file too (a terrain beside another one).
    Blob b;
    b.header();
    b.shapeHeader(cyphys::ShapeType::HeightField);
    b.u32(2); b.u32(2); b.f32(100); b.f32(100); b.u32(4);
    for (int i = 0; i < 4; ++i) b.f32(1);
    b.u32(0);
    CHECK(cook::deserializeShape(b.finish()).ok());

    // The count is that of the cells, or none.
    const size_t countAt = bytes.size() - 8 - 2 * cells.size() - 4;
    for (const uint32_t count : {1u, 5u, 7u, 0xFFFFFFFFu}) {
        auto bad = bytes;
        patchU32(bad, countAt, count);
        CHECK(isCorrupt(reseal(bad)));
    }
    for (size_t size = 16; size < bytes.size(); ++size) {
        std::vector<uint8_t> cut(bytes.begin(), bytes.begin() + static_cast<ptrdiff_t>(size));
        CHECK(isCorrupt(reseal(cut)));
    }
}

// ---------------------------------------------------------------------------
// Finding 8: BVH depth bounds on a pathological (SAH-unbalancing) mesh
// ---------------------------------------------------------------------------

void testBvhDepthBound() {
    // Geometric progression of triangle sizes/positions: SAH peels one triangle per level.
    cook::MeshInput in;
    const uint32_t n = 3000;
    float y = 0.0f;
    for (uint32_t i = 0; i < n; ++i) {
        const float s = 0.1f * static_cast<float>(i + 1);
        in.vertices.push_back({0, y, 0});
        in.vertices.push_back({0, y + s, 0});
        in.vertices.push_back({s, y, 0});
        for (uint32_t k = 0; k < 3; ++k) in.indices.push_back(i * 3 + k);
        y += 2.0f * s * static_cast<float>(i % 7 + 1);
    }
    cook::BvhCookParams p{};
    p.maxLeafTriangles = 1;
    auto res = cook::cookTriangleMesh(in, p);
    CHECK(res.ok());
    if (!res.ok()) return;
    const auto& m = *res.value;
    CHECK(wideDepth(m.bvh8Nodes()) <= cook::kMaxBvh8Depth);
    CHECK(wideDepth(m.bvh4Nodes()) <= cook::kMaxBvh4Depth);
    std::vector<uint8_t> bytes;
    CHECK(cook::serializeShape(m, bytes).ok());
    CHECK(cook::deserializeShape(bytes).ok());
    // Traversal agrees with brute force on every triangle (no node dropped by stack overflow).
    for (uint32_t i = 0; i < n; i += 97) {
        const cyskalyr::Vec3 c = (in.vertices[i * 3] + in.vertices[i * 3 + 1] + in.vertices[i * 3 + 2]) * (1.0f / 3.0f);
        cyphys::LocalRayHit a{}, b{}, q{};
        const bool hb = m.raycastBruteForceLocal({c.x, c.y, 100.0f}, {0, 0, -1}, 500.0f, b);
        CHECK(hb);
        CHECK(m.raycastLocal({c.x, c.y, 100.0f}, {0, 0, -1}, 500.0f, a) == hb);
        CHECK(m.raycastBvh4Local({c.x, c.y, 100.0f}, {0, 0, -1}, 500.0f, q) == hb);
        if (hb) CHECK(a.t == b.t && q.t == b.t);
    }
}

// ---------------------------------------------------------------------------
// Finding 4: small-hull mass properties vs analytic box
// ---------------------------------------------------------------------------

void checkBoxMassProps(const cyskalyr::Vec3& center, const cyskalyr::Vec3& half) {
    auto res = cook::cookConvexHull(boxCorners(center, half));
    CHECK(res.ok());
    if (!res.ok()) return;
    const auto& h = *res.value;
    // Analytic values from the actual (float-rounded) corner coordinates.
    const double a = static_cast<double>(center.x + half.x) - static_cast<double>(center.x - half.x);
    const double b = static_cast<double>(center.y + half.y) - static_cast<double>(center.y - half.y);
    const double c = static_cast<double>(center.z + half.z) - static_cast<double>(center.z - half.z);
    const double vol = a * b * c;
    const auto relErr = [](double got, double want) { return std::abs(got - want) / std::abs(want); };
    CHECK(relErr(h.volume(), vol) < 1e-4);
    if (relErr(h.volume(), vol) >= 1e-4) std::cerr << "  box vol " << h.volume() << " vs " << vol << " center.x=" << center.x << "\n";
    CHECK(cyskalyr::length(h.centerOfMass() - center) < 1e-4f * (std::max)({half.x, half.y, half.z}) + 1e-6f * cyskalyr::length(center));
    const auto& I = h.unitInertia().matrix;
    CHECK(relErr(I.c0.x, vol * (b * b + c * c) / 12.0) < 2e-3);
    CHECK(relErr(I.c1.y, vol * (a * a + c * c) / 12.0) < 2e-3);
    CHECK(relErr(I.c2.z, vol * (a * a + b * b) / 12.0) < 2e-3);
    CHECK(std::abs(I.c0.y) < 1e-3 * I.c0.x);
    CHECK(h.faces().size() == 6);
}

void testSmallHullMassProps() {
    checkBoxMassProps({0, 0, 0}, {2.5f, 2.5f, 2.5f});          // 5 cm cube
    checkBoxMassProps({300, 100, 200}, {0.5f, 2.5f, 1.0f});    // 1 x 5 x 2 cm, off-origin
    checkBoxMassProps({1200, -4000, 500}, {2.5f, 2.5f, 2.5f}); // 5 cm cube far from origin
    checkBoxMassProps({0, 0, 0}, {300.0f, 100.0f, 200.0f});    // regular size stays exact
    // NOTE: ConvexHullShape's constructor (src/collision/ConvexHullShape.cpp, outside the cooker) keeps the
    // cooked volume and only replaces a non-positive / non-finite one, so the mass properties of smaller
    // hulls (e.g. a 4 mm cube) are not covered here.
}

// ---------------------------------------------------------------------------
// Findings 5 & 7: hull closure on degenerate inputs, translation invariance of face merge
// ---------------------------------------------------------------------------

void testHullClosure() {
    cook::ConvexCookParams tri{};
    tri.mergeCoplanarFaces = false;
    tri.maxVertices = 100000; // no vertex cap: every input point must end up inside the hull
    cook::ConvexCookParams mergedParams{};
    mergedParams.maxVertices = 100000;

    std::vector<std::vector<cyskalyr::Vec3>> clouds;
    // (a) cube with dense coplanar face grids, edge points and near-duplicates.
    {
        std::vector<cyskalyr::Vec3> pts;
        for (int i = 0; i <= 8; ++i)
            for (int j = 0; j <= 8; ++j) {
                const float u = -50.0f + 100.0f * static_cast<float>(i) / 8.0f, v = -50.0f + 100.0f * static_cast<float>(j) / 8.0f;
                pts.push_back({50.0f, u, v}); pts.push_back({-50.0f, u, v});
                pts.push_back({v, u, 50.0f}); pts.push_back({v, u, -50.0f});
                pts.push_back({v, 50.0f, u}); pts.push_back({v, -50.0f, u});
                pts.push_back({50.0f - 1e-5f, u + 1e-5f, v});
            }
        clouds.push_back(pts);
    }
    // (b) cylinder made of stacked coplanar circles (many coplanar & cocircular points).
    {
        std::vector<cyskalyr::Vec3> pts;
        for (int ring = 0; ring <= 4; ++ring)
            for (int k = 0; k < 48; ++k) {
                const float ang = static_cast<float>(k) * (2.0f * cyskalyr::kPi / 48.0f);
                pts.push_back({30.0f * cyskalyr::sin(ang), 30.0f * cyskalyr::cos(ang), -100.0f + 50.0f * static_cast<float>(ring)});
            }
        clouds.push_back(pts);
    }
    // (c) random sphere shell + jittered interior points.
    {
        std::vector<cyskalyr::Vec3> pts;
        Lcg rng;
        for (int i = 0; i < 2000; ++i) {
            cyskalyr::Vec3 d{rng.unit() * 2 - 1, rng.unit() * 2 - 1, rng.unit() * 2 - 1};
            d = cyskalyr::normalizeOr(d, cyskalyr::Vec3::unitZ(), 1e-6f);
            const float r = (i % 3 == 0) ? 50.0f * rng.unit() : 100.0f;
            pts.push_back(d * r + cyskalyr::Vec3{500.0f, 10000.0f, -2000.0f});
        }
        clouds.push_back(pts);
    }
    // (d) tiny (5 mm) almost-flat slab: thickness 1e-4 relative.
    {
        std::vector<cyskalyr::Vec3> pts;
        Lcg rng;
        for (int i = 0; i < 300; ++i) {
            pts.push_back({(i % 2) ? 5e-5f : 0.0f, 0.5f * rng.unit(), 0.5f * rng.unit()});
        }
        clouds.push_back(pts);
    }

    for (size_t ci = 0; ci < clouds.size(); ++ci) {
        const auto& pts = clouds[ci];
        cyskalyr::Aabb box = cyskalyr::Aabb::empty();
        for (const cyskalyr::Vec3& p : pts) box.expand(p);
        const float scale = (std::max)({box.size().x, box.size().y, box.size().z});

        auto res = cook::cookConvexHull(pts, tri);
        CHECK(res.ok());
        if (!res.ok()) { std::cerr << "  cloud " << ci << ": " << res.status.message << "\n"; continue; }
        const auto& h = *res.value;
        CHECK(hullTrianglesClosed(h));
        // Euler characteristic of a closed triangulated sphere: V - E + F = 2, E = 3F/2.
        const size_t F = h.faces().size();
        CHECK(F % 2 == 0);
        CHECK(static_cast<long long>(h.vertices().size()) - static_cast<long long>(3 * F / 2) + static_cast<long long>(F) == 2);
        CHECK(allPointsInside(h, pts, 2e-3f * scale));
        if (!allPointsInside(h, pts, 2e-3f * scale)) {
            float worst = 0.0f;
            for (const auto& f : h.faces()) for (const cyskalyr::Vec3& p : pts) worst = (std::max)(worst, cyskalyr::dot(f.normal, p) - f.distance);
            std::cerr << "  cloud " << ci << " worst outside " << worst << " scale " << scale << " V=" << h.vertices().size() << "\n";
        }
        CHECK(h.volume() > 0.0f);

        auto merged = cook::cookConvexHull(pts, mergedParams);
        CHECK(merged.ok());
        if (merged.ok()) {
            CHECK(std::abs(merged.value->volume() - h.volume()) <= 1e-5f * h.volume() + 1e-6f);
            CHECK(allPointsInside(*merged.value, pts, 2e-3f * scale));
        }
    }
    {
        // Vertex-capped hull (maxVertices reached with points left outside) is still closed.
        cook::ConvexCookParams capped = tri;
        capped.maxVertices = 40;
        auto r = cook::cookConvexHull(clouds[2], capped);
        CHECK(r.ok());
        if (r.ok()) {
            CHECK(r.value->vertices().size() <= 40);
            CHECK(hullTrianglesClosed(*r.value));
        }
    }
    {
        // Large cloud (skinned-character sized, with many duplicates): conflict-list Quickhull stays fast
        // and closed with the default 256-vertex cap.
        std::vector<cyskalyr::Vec3> big;
        Lcg rng;
        for (int i = 0; i < 60000; ++i) {
            const cyskalyr::Vec3 p{rng.unit() * 40.0f, rng.unit() * 100.0f - 50.0f, rng.unit() * 180.0f};
            big.push_back(p);
            if (i % 4 == 0) big.push_back(p); // exact duplicates
        }
        cook::ConvexCookParams bigParams{};
        bigParams.mergeCoplanarFaces = false; // triangles, so closure can be checked exactly
        auto r = cook::cookConvexHull(big, bigParams);
        CHECK(r.ok());
        if (r.ok()) {
            CHECK(r.value->vertices().size() <= 256);
            CHECK(hullTrianglesClosed(*r.value));
            CHECK(r.value->volume() > 0.5f * 40.0f * 100.0f * 180.0f);
        }
    }
    {
        // Hexagonal antiprism (ZeroAllocAudit scene): 12 vertices, 2 hexagons + 12 side triangles.
        std::vector<cyskalyr::Vec3> prism;
        for (int i = 0; i < 12; ++i) {
            const float a = 0.5236f * static_cast<float>(i);
            prism.push_back({35.0f * cyskalyr::sin(a), 35.0f * cyskalyr::cos(a), (i % 2) ? 30.0f : -30.0f});
        }
        auto r = cook::cookConvexHull(prism);
        CHECK(r.ok());
        if (r.ok()) {
            CHECK(r.value->vertices().size() == 12);
            CHECK(r.value->faces().size() == 14);
            size_t hexagons = 0;
            for (const auto& f : r.value->faces()) hexagons += (f.indexCount == 6) ? 1u : 0u;
            CHECK(hexagons == 2);
        }
    }
    {
        // Cube (a) volume is exact and merges into 6 quads.
        auto merged = cook::cookConvexHull(clouds[0]);
        CHECK(merged.ok());
        if (merged.ok()) {
            CHECK(std::abs(merged.value->volume() - 1.0e6f) < 100.0f);
            CHECK(merged.value->faces().size() == 6);
        }
    }

    // Translation invariance of coplanar merging: same box far from the origin -> same face count.
    {
        std::vector<cyskalyr::Vec3> pts = boxCorners({0, 0, 0}, {10.0f, 30.0f, 20.0f});
        std::vector<cyskalyr::Vec3> far = pts;
        for (cyskalyr::Vec3& p : far) p = p + cyskalyr::Vec3{6000.0f, 25000.0f, -12500.0f};
        auto a = cook::cookConvexHull(pts);
        auto b = cook::cookConvexHull(far);
        CHECK(a.ok() && b.ok());
        if (a.ok() && b.ok()) {
            CHECK(a.value->faces().size() == 6);
            CHECK(b.value->faces().size() == 6);
            // Merged planes are refitted: every vertex lies on its face plane.
            for (const auto& f : b.value->faces()) {
                for (uint32_t k = 0; k < f.indexCount; ++k) {
                    const cyskalyr::Vec3& v = b.value->vertices()[b.value->faceIndices()[f.firstIndex + k]];
                    CHECK(std::abs(cyskalyr::dot(f.normal, v) - f.distance) < 0.1f);
                }
            }
        }
    }

    // Degenerate inputs fail cleanly.
    {
        std::vector<cyskalyr::Vec3> planar;
        for (int i = 0; i < 20; ++i) planar.push_back({0.0f, 100.0f * static_cast<float>(i % 5), 100.0f * static_cast<float>(i / 5)});
        auto r = cook::cookConvexHull(planar);
        CHECK(!r.ok() && r.status.code == StatusCode::InvalidArgument);
        std::vector<cyskalyr::Vec3> line;
        for (int i = 0; i < 20; ++i) line.push_back({0, 100.0f * static_cast<float>(i), 0});
        CHECK(!cook::cookConvexHull(line).ok());
        std::vector<cyskalyr::Vec3> nanPts(8, cyskalyr::Vec3{0, std::numeric_limits<float>::quiet_NaN(), 0});
        CHECK(!cook::cookConvexHull(nanPts).ok());
    }
}

// ---------------------------------------------------------------------------
// Finding 6: decomposition input validation & planar clusters
// ---------------------------------------------------------------------------

void testDecomposition() {
    std::vector<cyskalyr::Vec3> v;
    std::vector<uint32_t> idx;
    appendBoxMesh(v, idx, {0, 0, 0}, {50.0f, 50.0f, 50.0f});

    // Out-of-range index -> InvalidArgument (previously read out of bounds).
    {
        auto badIdx = idx;
        badIdx[5] = static_cast<uint32_t>(v.size()) + 10;
        auto r = cook::decomposeConvex(v, badIdx);
        CHECK(!r.ok() && r.status.code == StatusCode::InvalidArgument);
    }

    // Box + a separate flat plate (planar cluster): the plate must not be dropped.
    const uint32_t plateBase = static_cast<uint32_t>(v.size());
    // 3 x 2 quads = 12 triangles (same count as the box, so the median split separates them).
    for (int x = 0; x <= 2; ++x)
        for (int y = 0; y <= 3; ++y) v.push_back({-100.0f + 100.0f * static_cast<float>(x), 400.0f + 100.0f * static_cast<float>(y), 0.0f});
    for (uint32_t x = 0; x < 2; ++x)
        for (uint32_t y = 0; y < 3; ++y) {
            const uint32_t i00 = plateBase + x * 4 + y, i10 = i00 + 1, i01 = i00 + 4, i11 = i01 + 1;
            for (uint32_t k : {i00, i01, i10, i10, i01, i11}) idx.push_back(k);
        }
    cook::ConvexDecompositionParams dp{};
    dp.maxHulls = 2;
    dp.splitByConcavity = false;
    auto r = cook::decomposeConvex(v, idx, dp);
    CHECK(r.ok());
    if (r.ok()) {
        CHECK(r.value->children().size() == 2);
        cyphys::LocalRayHit hit{};
        CHECK(r.value->raycastLocal({0.0f, 600.0f, 100.0f}, {0, 0, -1}, 200.0f, hit)); // plate
        CHECK(r.value->raycastLocal({0.0f, 0.0f, 200.0f}, {0, 0, -1}, 300.0f, hit));   // box
        CHECK(!r.value->raycastLocal({0.0f, 250.0f, 200.0f}, {0, 0, -1}, 400.0f, hit)); // gap between them
    }

    // Purely planar mesh: previously "zero valid hulls", now one thin slab.
    {
        std::vector<cyskalyr::Vec3> pv(v.begin() + plateBase, v.end());
        std::vector<uint32_t> pi;
        for (size_t i = 36; i < idx.size(); ++i) pi.push_back(idx[i] - plateBase);
        auto pr = cook::decomposeConvex(pv, pi);
        CHECK(pr.ok());
        if (pr.ok()) {
            CHECK(!pr.value->children().empty());
            const auto b = pr.value->localBounds();
            CHECK(b.size().z > 0.0f && b.size().z < 10.0f);
            CHECK(b.size().y > 290.0f);
        }
    }
}

} // namespace

int main() {
    testCodecHostileInputs();
    testVersion2MeshStillRead();
    testHeightFieldMaterials();
    testBvhDepthBound();
    testSmallHullMassProps();
    testHullClosure();
    testDecomposition();

    if (gFailures == 0) {
        std::cout << "[PASS] AuditCookRegression\n";
        return 0;
    }
    return 1;
}
