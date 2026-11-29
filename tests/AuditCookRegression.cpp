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

using cyphys::Vec3;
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
    void vec3(const Vec3& v) { f32(v.x); f32(v.y); f32(v.z); }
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

std::vector<Vec3> boxCorners(const Vec3& center, const Vec3& half) {
    std::vector<Vec3> pts;
    for (int sx : {-1, 1})
        for (int sy : {-1, 1})
            for (int sz : {-1, 1})
                pts.push_back({center.x + static_cast<float>(sx) * half.x,
                               center.y + static_cast<float>(sy) * half.y,
                               center.z + static_cast<float>(sz) * half.z});
    return pts;
}

void appendBoxMesh(std::vector<Vec3>& v, std::vector<uint32_t>& idx, const Vec3& c, const Vec3& h) {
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

template <typename Node>
uint32_t wideDepth(const std::vector<Node>& nodes) {
    if (nodes.empty()) return 0;
    std::vector<uint32_t> d(nodes.size(), 0);
    d[0] = 1;
    uint32_t maxD = 1;
    for (size_t i = 0; i < nodes.size(); ++i) {
        for (uint32_t c = 0; c < nodes[i].childCount; ++c) {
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

bool allPointsInside(const cyphys::ConvexHullShape& h, const std::vector<Vec3>& pts, float tol) {
    for (const auto& f : h.faces()) {
        for (const Vec3& p : pts) {
            if (f.normal.dot(p) - f.distance > tol) return false;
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
    // Oversized counts in every variable-length array.
    for (cyphys::ShapeType t : {cyphys::ShapeType::Compound, cyphys::ShapeType::TriangleMesh, cyphys::ShapeType::HeightField}) {
        Blob b;
        b.header();
        b.shapeHeader(t);
        if (t == cyphys::ShapeType::TriangleMesh) { b.vec3({0, 0, 0}); b.vec3({1, 1, 1}); }
        if (t == cyphys::ShapeType::HeightField) { b.u32(0xFFFFu); b.u32(0xFFFFu); b.f32(1); b.f32(1); }
        b.u32(0xFFFFFFFEu);
        for (int i = 0; i < 4; ++i) b.u32(0);
        CHECK(isCorrupt(b.finish()));
    }

    // Valid reference shapes.
    auto hull = cook::cookConvexHull(boxCorners({0, 0, 0}, {0.5f, 0.5f, 0.5f})).value;
    CHECK(hull != nullptr);
    cook::MeshInput grid;
    for (int z = 0; z <= 6; ++z)
        for (int x = 0; x <= 6; ++x) grid.vertices.push_back({static_cast<float>(x), 0.1f * static_cast<float>((x * z) % 3), static_cast<float>(z)});
    for (uint32_t z = 0; z < 6; ++z)
        for (uint32_t x = 0; x < 6; ++x) {
            const uint32_t i00 = z * 7 + x, i10 = i00 + 1, i01 = i00 + 7, i11 = i01 + 1;
            for (uint32_t k : {i00, i01, i10, i10, i01, i11}) grid.indices.push_back(k);
        }
    auto mesh = cook::cookTriangleMesh(grid).value;
    CHECK(mesh != nullptr);
    auto hf = std::make_shared<cyphys::HeightFieldShape>(3u, 3u, 1.0f, 1.0f, std::vector<float>(9, 0.5f));
    std::vector<cyphys::SubShape> kids(2);
    kids[0].shape = hull;
    kids[1].shape = std::make_shared<cyphys::SphereShape>(0.25f);
    kids[1].localTransform.position = {2, 0, 0};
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
        const auto& bytes = valid[1];
        const size_t v = mesh->vertices().size(), t = mesh->triangles().size();
        const size_t triOff = 8 + 5 + 24 + 4 + 12 * v + 4;
        auto badTri = bytes; patchU32(badTri, triOff + 4, static_cast<uint32_t>(v)); CHECK(isCorrupt(reseal(badTri)));
        const size_t n8Off = triOff + 16 * t + 4 + 4 * 0; // uvCount = 0
        CHECK(mesh->uvs().empty());
        const size_t node0 = n8Off + 4;
        auto badChildCount = bytes; patchU32(badChildCount, node0, 9u); CHECK(isCorrupt(reseal(badChildCount)));
        auto zeroChildCount = bytes; patchU32(zeroChildCount, node0, 0u); CHECK(isCorrupt(reseal(zeroChildCount)));
        // childRef[0] of the root -> out-of-range internal node, cyclic self reference, out-of-range leaf.
        const size_t ref0 = node0 + 4 + 24;
        auto badRef = bytes; patchU32(badRef, ref0, 0x00FFFFFFu); CHECK(isCorrupt(reseal(badRef)));
        auto cycle = bytes; patchU32(cycle, ref0, 0u); CHECK(isCorrupt(reseal(cycle)));
        auto badLeaf = bytes; patchU32(badLeaf, ref0, cyphys::Bvh8Node::makeLeaf(static_cast<uint32_t>(t) - 1u, 5u));
        CHECK(isCorrupt(reseal(badLeaf)));
    }
    {
        // HeightField: 8 | 5 | w | h | cx | cz | sCount | samples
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
        b.f32(0.5f);
        return b.finish();
    };
    CHECK(cook::deserializeShape(nested(cook::kCyphysMaxCompoundDepth)).ok());
    CHECK(isCorrupt(nested(cook::kCyphysMaxCompoundDepth + 1)));
    CHECK(isCorrupt(nested(60000)));
    {
        std::shared_ptr<const cyphys::Shape> s = std::make_shared<cyphys::SphereShape>(0.5f);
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
        std::vector<Vec3> verts = {{0, 0, 0}, {1, 0, 0}, {0, 0, 1}};
        std::vector<cyphys::MeshTriangle> tris(1);
        tris[0].i0 = 0; tris[0].i1 = 1; tris[0].i2 = 2;
        const uint32_t chain = cook::kMaxBvh8Depth + 2;
        std::vector<cyphys::Bvh8Node> nodes(chain);
        for (uint32_t i = 0; i < chain; ++i) {
            auto& n = nodes[i];
            for (int k = 0; k < 8; ++k) { n.minX[k] = n.minY[k] = n.minZ[k] = 0; n.maxX[k] = n.maxY[k] = n.maxZ[k] = 1; }
            n.childRef[0] = cyphys::Bvh8Node::makeLeaf(0, 1);
            n.childCount = 1;
            if (i + 1 < chain) { n.childRef[1] = i + 1; n.childCount = 2; }
        }
        cyphys::Aabb3f bounds{{0, 0, 0}, {1, 0, 1}};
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
// Finding 8: BVH depth bounds on a pathological (SAH-unbalancing) mesh
// ---------------------------------------------------------------------------

void testBvhDepthBound() {
    // Geometric progression of triangle sizes/positions: SAH peels one triangle per level.
    cook::MeshInput in;
    const uint32_t n = 3000;
    float x = 0.0f;
    for (uint32_t i = 0; i < n; ++i) {
        const float s = 1e-3f * static_cast<float>(i + 1);
        in.vertices.push_back({x, 0, 0});
        in.vertices.push_back({x + s, 0, 0});
        in.vertices.push_back({x, 0, s});
        for (uint32_t k = 0; k < 3; ++k) in.indices.push_back(i * 3 + k);
        x += 2.0f * s * static_cast<float>(i % 7 + 1);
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
        const Vec3 c = (in.vertices[i * 3] + in.vertices[i * 3 + 1] + in.vertices[i * 3 + 2]) * (1.0f / 3.0f);
        cyphys::LocalRayHit a{}, b{}, q{};
        const bool hb = m.raycastBruteForceLocal({c.x, 1.0f, c.z}, {0, -1, 0}, 5.0f, b);
        CHECK(hb);
        CHECK(m.raycastLocal({c.x, 1.0f, c.z}, {0, -1, 0}, 5.0f, a) == hb);
        CHECK(m.raycastBvh4Local({c.x, 1.0f, c.z}, {0, -1, 0}, 5.0f, q) == hb);
        if (hb) CHECK(a.t == b.t && q.t == b.t);
    }
}

// ---------------------------------------------------------------------------
// Finding 4: small-hull mass properties vs analytic box
// ---------------------------------------------------------------------------

void checkBoxMassProps(const Vec3& center, const Vec3& half) {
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
    CHECK((h.centerOfMass() - center).length() < 1e-4f * (std::max)({half.x, half.y, half.z}) + 1e-6f * center.length());
    const auto& I = h.unitInertia().matrix;
    CHECK(relErr(I.c0.x, vol * (b * b + c * c) / 12.0) < 2e-3);
    CHECK(relErr(I.c1.y, vol * (a * a + c * c) / 12.0) < 2e-3);
    CHECK(relErr(I.c2.z, vol * (a * a + b * b) / 12.0) < 2e-3);
    CHECK(std::abs(I.c0.y) < 1e-3 * I.c0.x);
    CHECK(h.faces().size() == 6);
}

void testSmallHullMassProps() {
    checkBoxMassProps({0, 0, 0}, {0.025f, 0.025f, 0.025f});    // 5 cm cube
    checkBoxMassProps({1, 2, 3}, {0.025f, 0.01f, 0.005f});      // 5 x 2 x 1 cm, off-origin
    checkBoxMassProps({-40, 5, 12}, {0.025f, 0.025f, 0.025f});  // 5 cm cube far from origin
    checkBoxMassProps({0, 0, 0}, {1.0f, 2.0f, 3.0f});           // regular size stays exact
    // NOTE: below ~1 cm^3 ConvexHullShape's constructor clamps volume to math::kEpsilon (1e-6),
    // outside the cooker (src/collision/ConvexHullShape.cpp), so a 4 mm cube is not checked here.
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

    std::vector<std::vector<Vec3>> clouds;
    // (a) cube with dense coplanar face grids, edge points and near-duplicates.
    {
        std::vector<Vec3> pts;
        for (int i = 0; i <= 8; ++i)
            for (int j = 0; j <= 8; ++j) {
                const float u = -0.5f + static_cast<float>(i) / 8.0f, v = -0.5f + static_cast<float>(j) / 8.0f;
                pts.push_back({u, v, 0.5f}); pts.push_back({u, v, -0.5f});
                pts.push_back({u, 0.5f, v}); pts.push_back({u, -0.5f, v});
                pts.push_back({0.5f, u, v}); pts.push_back({-0.5f, u, v});
                pts.push_back({u + 1e-7f, v, 0.5f - 1e-7f});
            }
        clouds.push_back(pts);
    }
    // (b) cylinder made of stacked coplanar circles (many coplanar & cocircular points).
    {
        std::vector<Vec3> pts;
        for (int ring = 0; ring <= 4; ++ring)
            for (int k = 0; k < 48; ++k) {
                const float ang = static_cast<float>(k) * (2.0f * cyphys::math::kPi / 48.0f);
                pts.push_back({0.3f * cyphys::math::detCos(ang), -1.0f + 0.5f * static_cast<float>(ring), 0.3f * cyphys::math::detSin(ang)});
            }
        clouds.push_back(pts);
    }
    // (c) random sphere shell + jittered interior points.
    {
        std::vector<Vec3> pts;
        Lcg rng;
        for (int i = 0; i < 2000; ++i) {
            Vec3 d{rng.unit() * 2 - 1, rng.unit() * 2 - 1, rng.unit() * 2 - 1};
            d = d.normalized(Vec3::unitY());
            const float r = (i % 3 == 0) ? 0.5f * rng.unit() : 1.0f;
            pts.push_back(d * r + Vec3{100.0f, -20.0f, 5.0f});
        }
        clouds.push_back(pts);
    }
    // (d) tiny (5 mm) almost-flat slab: thickness 1e-4 relative.
    {
        std::vector<Vec3> pts;
        Lcg rng;
        for (int i = 0; i < 300; ++i) {
            pts.push_back({0.005f * rng.unit(), 0.005f * rng.unit(), (i % 2) ? 5e-7f : 0.0f});
        }
        clouds.push_back(pts);
    }

    for (size_t ci = 0; ci < clouds.size(); ++ci) {
        const auto& pts = clouds[ci];
        cyphys::Aabb3f box = cyphys::Aabb3f::empty();
        for (const Vec3& p : pts) box.expand(p);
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
            for (const auto& f : h.faces()) for (const Vec3& p : pts) worst = (std::max)(worst, f.normal.dot(p) - f.distance);
            std::cerr << "  cloud " << ci << " worst outside " << worst << " scale " << scale << " V=" << h.vertices().size() << "\n";
        }
        CHECK(h.volume() > 0.0f);

        auto merged = cook::cookConvexHull(pts, mergedParams);
        CHECK(merged.ok());
        if (merged.ok()) {
            CHECK(std::abs(merged.value->volume() - h.volume()) <= 1e-5f * h.volume() + 1e-12f);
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
        std::vector<Vec3> big;
        Lcg rng;
        for (int i = 0; i < 60000; ++i) {
            const Vec3 p{rng.unit() - 0.5f, rng.unit() * 1.8f, rng.unit() * 0.4f};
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
            CHECK(r.value->volume() > 0.5f * 1.0f * 1.8f * 0.4f);
        }
    }
    {
        // Hexagonal antiprism (ZeroAllocAudit scene): 12 vertices, 2 hexagons + 12 side triangles.
        std::vector<Vec3> prism;
        for (int i = 0; i < 12; ++i) {
            const float a = 0.5236f * static_cast<float>(i);
            prism.push_back({0.35f * cyphys::math::detCos(a), (i % 2) ? 0.3f : -0.3f, 0.35f * cyphys::math::detSin(a)});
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
            CHECK(std::abs(merged.value->volume() - 1.0f) < 1e-4f);
            CHECK(merged.value->faces().size() == 6);
        }
    }

    // Translation invariance of coplanar merging: same box far from the origin -> same face count.
    {
        std::vector<Vec3> pts = boxCorners({0, 0, 0}, {0.3f, 0.2f, 0.1f});
        std::vector<Vec3> far = pts;
        for (Vec3& p : far) p = p + Vec3{250.0f, -125.0f, 60.0f};
        auto a = cook::cookConvexHull(pts);
        auto b = cook::cookConvexHull(far);
        CHECK(a.ok() && b.ok());
        if (a.ok() && b.ok()) {
            CHECK(a.value->faces().size() == 6);
            CHECK(b.value->faces().size() == 6);
            // Merged planes are refitted: every vertex lies on its face plane.
            for (const auto& f : b.value->faces()) {
                for (uint32_t k = 0; k < f.indexCount; ++k) {
                    const Vec3& v = b.value->vertices()[b.value->faceIndices()[f.firstIndex + k]];
                    CHECK(std::abs(f.normal.dot(v) - f.distance) < 1e-3f);
                }
            }
        }
    }

    // Degenerate inputs fail cleanly.
    {
        std::vector<Vec3> planar;
        for (int i = 0; i < 20; ++i) planar.push_back({static_cast<float>(i % 5), static_cast<float>(i / 5), 0.0f});
        auto r = cook::cookConvexHull(planar);
        CHECK(!r.ok() && r.status.code == StatusCode::InvalidArgument);
        std::vector<Vec3> line;
        for (int i = 0; i < 20; ++i) line.push_back({static_cast<float>(i), 0, 0});
        CHECK(!cook::cookConvexHull(line).ok());
        std::vector<Vec3> nanPts(8, Vec3{std::numeric_limits<float>::quiet_NaN(), 0, 0});
        CHECK(!cook::cookConvexHull(nanPts).ok());
    }
}

// ---------------------------------------------------------------------------
// Finding 6: decomposition input validation & planar clusters
// ---------------------------------------------------------------------------

void testDecomposition() {
    std::vector<Vec3> v;
    std::vector<uint32_t> idx;
    appendBoxMesh(v, idx, {0, 0, 0}, {0.5f, 0.5f, 0.5f});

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
    for (int z = 0; z <= 2; ++z)
        for (int x = 0; x <= 3; ++x) v.push_back({4.0f + static_cast<float>(x), 0.0f, -1.0f + static_cast<float>(z)});
    for (uint32_t z = 0; z < 2; ++z)
        for (uint32_t x = 0; x < 3; ++x) {
            const uint32_t i00 = plateBase + z * 4 + x, i10 = i00 + 1, i01 = i00 + 4, i11 = i01 + 1;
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
        CHECK(r.value->raycastLocal({6.0f, 1.0f, 0.0f}, {0, -1, 0}, 2.0f, hit)); // plate
        CHECK(r.value->raycastLocal({0.0f, 2.0f, 0.0f}, {0, -1, 0}, 3.0f, hit)); // box
        CHECK(!r.value->raycastLocal({2.5f, 2.0f, 0.0f}, {0, -1, 0}, 4.0f, hit)); // gap between them
    }

    // Purely planar mesh: previously "zero valid hulls", now one thin slab.
    {
        std::vector<Vec3> pv(v.begin() + plateBase, v.end());
        std::vector<uint32_t> pi;
        for (size_t i = 36; i < idx.size(); ++i) pi.push_back(idx[i] - plateBase);
        auto pr = cook::decomposeConvex(pv, pi);
        CHECK(pr.ok());
        if (pr.ok()) {
            CHECK(!pr.value->children().empty());
            const auto b = pr.value->localBounds();
            CHECK(b.size().y > 0.0f && b.size().y < 0.1f);
            CHECK(b.size().x > 2.9f);
        }
    }
}

} // namespace

int main() {
    testCodecHostileInputs();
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
