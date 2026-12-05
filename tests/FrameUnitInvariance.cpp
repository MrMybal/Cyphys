// Frame and unit invariance: four scenes simulated at 9255bd1 (Cyphys in Y up and metres) and again now
// (Cyngine's frame and unit: +X forward, +Y right, +Z up, cm) must follow the same trajectories.
//
// The references below were recorded at 9255bd1 and converted once, exactly, to the new frame and unit:
// new (x, y, z) = (old z, old x, old y) * 100. The scenes are built here directly in the new frame.
//
// Tolerance. The two runs are the same physical experiment; they differ only by rounding: lengths are
// multiplied by 100 (not a power of two, so most inputs round differently), operations run on permuted
// axes, and the contact tangent basis (cyskalyr::stableOrthonormalBasis) is defined in the new axes. Such
// last-bit perturbations were measured on the same kinds of scenes when migration step 1 changed last bits
// only (fingerprints, fc8b3b3 -> 9255bd1): 1e-3 cm on the vehicle's position, 3e-4 cm on stacks, joints
// and characters, 1.1e-3 cm/s on the vehicle's speed, 2e-7 on unit axes. The tolerances are 10 to 50 times
// those figures: 0.01 cm on positions, 0.01 cm/s on speeds, 1e-5 on unit vectors. Measured when this test
// was written: 4e-5 cm (stack), 9e-5 cm (pendulum), 3e-6 cm (character), 1.6e-3 cm, 1.9e-3 cm/s and 1.7e-7
// (vehicle). A unit or axis error moves these scenes by centimetres to metres. None of the scenes holds a
// discrete decision near its threshold (no step-up, no impact at the edge of a speculative contact), which
// could turn a last-bit difference into a large one.
#include "cyphys/Cyphys.h"

#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>

namespace {

int gFailures = 0;

void check(bool cond, const char* expr, int line) {
    if (!cond) {
        std::fprintf(stderr, "[FAIL] FrameUnitInvariance.cpp:%d -> %s\n", line, expr);
        ++gFailures;
    }
}

#define CHECK(expr) check((expr), #expr, __LINE__)

constexpr float kDt = 1.0f / 60.0f;
constexpr double kPositionTolerance = 0.01; // cm
// The cubes of the stack are dropped exactly one over the other: in exact arithmetic they never leave the vertical
// axis. Their sideways position is rounding alone, amplified by the solver (up to 0.11 cm in the reference), and
// it follows the last bits of the contact points: the box against box test computed in the frame of a box (after
// 0.4.0) gives other last bits than the world-frame one of the reference, and a drift of the same size (0.12 cm,
// 0.06 cm away from the reference). It is compared within twice the drift of the reference, still far below
// what a unit or axis error does. The heights, which gravity and the contacts decide, keep the 0.01 cm.
constexpr double kStackLateralTolerance = 0.25; // cm
constexpr double kSpeedTolerance = 0.01;    // cm/s
constexpr double kAxisTolerance = 1e-5;     // unit vectors

// Recorded at 9255bd1, converted to cm, +X forward, +Y right, +Z up.
// Stack: the five cubes (x, y, z) every 20 frames.
constexpr double kStackReference[][15] = {
    {-0.0040697584, 0.0075632991, 49.6597463, -0.00404861694, 0.0233900136, 149.235543, -0.0189502578, 0.0559386163, 248.867609, -0.0240858864, 0.085494214, 348.55586, -0.0176309907, 0.113907327, 448.300473},
    {-0.00428350589, 0.00480543865, 49.6619598, -0.00428195025, 0.0106213643, 149.241132, -0.0179099916, 0.0246276478, 248.875548, -0.0198825755, 0.029461602, 348.565148, -0.00870264995, 0.0298813957, 448.309954},
    {-0.00437198143, 0.00419852367, 49.66196, -0.00465330519, 0.0080108947, 149.241116, -0.0187478847, 0.018634811, 248.87552, -0.0212967724, 0.0192609597, 348.56511, -0.0107394244, 0.0151099958, 448.309907},
    {-0.00437198143, 0.00419852367, 49.66196, -0.00465330519, 0.0080108947, 149.241116, -0.0187478847, 0.018634811, 248.87552, -0.0212967724, 0.0192609597, 348.56511, -0.0107394244, 0.0151099958, 448.309907},
    {-0.00437198143, 0.00419852367, 49.66196, -0.00465330519, 0.0080108947, 149.241116, -0.0187478847, 0.018634811, 248.87552, -0.0212967724, 0.0192609597, 348.56511, -0.0107394244, 0.0151099958, 448.309907},
    {-0.00437198143, 0.00419852367, 49.66196, -0.00465330519, 0.0080108947, 149.241116, -0.0187478847, 0.018634811, 248.87552, -0.0212967724, 0.0192609597, 348.56511, -0.0107394244, 0.0151099958, 448.309907},
};
// Pendulum: the bob (x, y, z) every 10 frames.
constexpr double kPendulumReference[][3] = {
    {99.0582714, 0, 486.187033},
    {85.7325658, 0, 448.388673},
    {39.2680616, 0, 407.891717},
    {-31.6173448, 0, 404.981682},
    {-82.2281847, 0, 442.934699},
    {-98.44476, 0, 482.261584},
    {-99.9929758, 0, 498.670793},
    {-99.3091261, 0, 488.154655},
    {-88.2779537, 0, 452.890588},
    {-46.1449906, 0, 411.14464},
    {23.6792661, 0, 402.697986},
    {78.1108257, 0, 437.406481},
};
// Character: (x, y, z, grounded) every 15 frames.
constexpr double kCharacterReference[][4] = {
    {75.0000067, 0, 92.0499959, 1},
    {150.000013, 0, 92.0499959, 1},
    {225.00002, 0, 92.0499959, 1},
    {300.000027, 0, 92.0499959, 1},
    {375.000034, 0, 92.0499959, 1},
    {450.00004, 0, 92.0499959, 1},
    {450.00004, 50.0000026, 92.0499959, 1},
    {450.00004, 100.000005, 92.0499959, 1},
    {450.00004, 150.000008, 92.0499959, 1},
    {450.00004, 200.00001, 92.0499959, 1},
};
// Vehicle: chassis (x, y, z), its forward axis (x, y, z) and forwardSpeed() in cm/s, every 20 frames.
constexpr double kVehicleReference[][7] = {
    {26.8488158, -8.67274451e-08, 89.4415829, 0.99957278, 1.18441986e-10, 0.0292276791, 153.03669},
    {104.721769, -1.70898824e-07, 89.4464592, 0.999619047, -2.46303034e-10, 0.0276000246, 305.874205},
    {233.448937, -4.84119976e-08, 89.4577372, 0.999617732, -2.16613416e-10, 0.0276476194, 458.116341},
    {412.860381, 2.08614991e-07, 89.4545343, 0.999617607, -4.41481959e-10, 0.0276521156, 609.861851},
    {642.787139, -4.39314571e-07, 89.455162, 0.99961764, -3.05489691e-11, 0.0276509365, 761.100101},
    {923.061259, -8.84148346e-07, 89.4550514, 0.999617635, -2.11959622e-10, 0.0276511041, 911.837387},
    {1239.49043, 11.2163957, 89.4598085, 0.998538949, 0.0524914635, 0.0128301745, 984.230423},
    {1578.59386, 46.2760603, 89.4616126, 0.993333592, 0.114478661, 0.0135281878, 1057.13978},
    {1938.74581, 106.56682, 89.4548953, 0.98353802, 0.180195334, 0.0135131933, 1129.72536},
};

/// Largest |actual - expected| over the samples of a scene.
struct Deviation {
    double worst = 0.0;
    void add(double actual, double expected) { worst = std::fmax(worst, std::fabs(actual - expected)); }
};

cyphys::PhysicsWorldConfig serialConfig(cyphys::SerialJobSystem& jobs) {
    cyphys::PhysicsWorldConfig cfg;
    cfg.jobSystem = &jobs;
    // The references were recorded with the solver defaults of 9255bd1 (6 velocity iterations, 0.2 cm of
    // allowed penetration, every island solved sequentially).
    cfg.solver.velocityIterations = 6;
    cfg.solver.allowedPenetration = 0.2f;
    cfg.solver.parallelIslandMinConstraints = 0;
    return cfg;
}

cyphys::BodyId addBox(cyphys::PhysicsWorld& world, const cyskalyr::Vec3& half, const cyskalyr::DVec3& at, bool dynamic,
                      float mass, float friction) {
    cyphys::BodyDesc d;
    d.motionType = dynamic ? cyphys::MotionType::Dynamic : cyphys::MotionType::Static;
    d.shape = std::make_shared<cyphys::BoxShape>(half);
    d.transform.translation = at;
    d.massOverride = mass;
    d.material.friction = friction;
    return world.createBody(d);
}

// 1. Five 1 m cubes (50 cm half extent, 1 kg) stacked on a floor, 120 frames.
void testStack() {
    cyphys::SerialJobSystem jobs;
    cyphys::PhysicsWorld world(serialConfig(jobs));
    (void)addBox(world, {4000.0f, 4000.0f, 100.0f}, {0.0, 0.0, -100.0}, false, 0.0f, 0.7f);
    std::vector<cyphys::BodyId> cubes;
    for (int i = 0; i < 5; ++i) {
        cubes.push_back(addBox(world, {50.0f, 50.0f, 50.0f}, {0.0, 0.0, 50.0 + 102.0 * i}, true, 1.0f, 0.7f));
    }
    Deviation height;
    Deviation lateral;
    double drift = 0.0;
    int sample = 0;
    for (int f = 1; f <= 120; ++f) {
        world.step(kDt);
        if (f % 20 != 0) continue;
        for (size_t k = 0; k < cubes.size(); ++k) {
            const cyskalyr::DVec3 p = world.getBodyTransform(cubes[k]).translation;
            lateral.add(p.x, kStackReference[sample][3 * k + 0]);
            lateral.add(p.y, kStackReference[sample][3 * k + 1]);
            height.add(p.z, kStackReference[sample][3 * k + 2]);
            drift = std::fmax(drift, std::fmax(std::fabs(p.x), std::fabs(p.y)));
        }
        ++sample;
    }
    std::printf("stack: worst height deviation %.3g cm, lateral %.3g cm (drift from the axis %.3g cm)\n", height.worst,
                lateral.worst, drift);
    CHECK(height.worst <= kPositionTolerance);
    CHECK(lateral.worst <= kStackLateralTolerance);
}

// 2. Hinge pendulum: 1 m arm released horizontal, hinge about the right axis, 120 frames.
void testPendulum() {
    cyphys::SerialJobSystem jobs;
    cyphys::PhysicsWorld world(serialConfig(jobs));
    cyphys::JointManager joints(world);
    cyphys::BodyDesc a;
    a.motionType = cyphys::MotionType::Static;
    a.shape = std::make_shared<cyphys::SphereShape>(5.0f);
    a.transform.translation = {0.0, 0.0, 500.0};
    const auto anchor = world.createBody(a);
    const auto bob = addBox(world, {10.0f, 10.0f, 10.0f}, {100.0, 0.0, 500.0}, true, 1.0f, 0.5f);
    // The hinge axis is the joint frame's local X: this rotation takes X to +Y (right), Y to +Z, Z to +X.
    const cyskalyr::Quat xToRight{0.5f, 0.5f, 0.5f, 0.5f};
    cyphys::JointDesc d;
    d.type = cyphys::JointType::Hinge;
    d.bodyA = anchor;
    d.bodyB = bob;
    d.localFrameA = cyskalyr::RigidTransform{{0.0f, 0.0f, 0.0f}, xToRight};
    d.localFrameB = cyskalyr::RigidTransform{{-100.0f, 0.0f, 0.0f}, xToRight};
    (void)joints.createJoint(d);
    Deviation dev;
    int sample = 0;
    for (int f = 1; f <= 120; ++f) {
        world.step(kDt);
        if (f % 10 != 0) continue;
        const cyskalyr::DVec3 p = world.getBodyTransform(bob).translation;
        dev.add(p.x, kPendulumReference[sample][0]);
        dev.add(p.y, kPendulumReference[sample][1]);
        dev.add(p.z, kPendulumReference[sample][2]);
        ++sample;
    }
    std::printf("pendulum: worst position deviation %.3g cm\n", dev.worst);
    CHECK(dev.worst <= kPositionTolerance);
}

// 3. Character walking 300 cm/s forward on a flat floor for 90 frames, then 200 cm/s to the right.
void testCharacter() {
    cyphys::SerialJobSystem jobs;
    cyphys::PhysicsWorld world(serialConfig(jobs));
    (void)addBox(world, {4000.0f, 4000.0f, 100.0f}, {0.0, 0.0, -100.0}, false, 0.0f, 0.6f);
    cyphys::CharacterController character(world, {0.0, 0.0, 95.0});
    Deviation dev;
    int sample = 0;
    for (int f = 1; f <= 150; ++f) {
        character.update(f <= 90 ? cyskalyr::Vec3{300.0f, 0.0f, 0.0f} : cyskalyr::Vec3{0.0f, 200.0f, 0.0f}, kDt);
        world.step(kDt);
        if (f % 15 != 0) continue;
        const cyskalyr::DVec3 p = character.position();
        dev.add(p.x, kCharacterReference[sample][0]);
        dev.add(p.y, kCharacterReference[sample][1]);
        dev.add(p.z, kCharacterReference[sample][2]);
        CHECK((character.isGrounded() ? 1.0 : 0.0) == kCharacterReference[sample][3]);
        ++sample;
    }
    std::printf("character: worst position deviation %.3g cm\n", dev.worst);
    CHECK(dev.worst <= kPositionTolerance);
}

// 4. Four-wheel car: throttle 0.4 for 120 frames, then throttle 0.2 and 0.05 rad of steering for 60.
void testVehicle() {
    cyphys::SerialJobSystem jobs;
    cyphys::PhysicsWorld world(serialConfig(jobs));
    (void)addBox(world, {20000.0f, 20000.0f, 100.0f}, {0.0, 0.0, -100.0}, false, 0.0f, 0.9f);
    cyphys::BodyDesc c;
    c.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{200.0f, 90.0f, 35.0f});
    c.transform.translation = {0.0, 0.0, 90.0};
    c.massOverride = 1200.0f;
    c.allowSleep = false;
    const auto chassis = world.createBody(c);
    cyphys::VehicleDesc v;
    v.chassisBody = chassis;
    const cyskalyr::Vec3 attach[4] = {
        {130.0f, -85.0f, -20.0f}, {130.0f, 85.0f, -20.0f}, {-130.0f, -85.0f, -20.0f}, {-130.0f, 85.0f, -20.0f}};
    const int pairs[4] = {1, 0, 3, 2};
    for (int i = 0; i < 4; ++i) {
        cyphys::WheelDesc w{};
        w.chassisAttachment = attach[i];
        w.isSteerable = i < 2;
        w.antiRollPairIndex = pairs[i];
        v.wheels.push_back(w);
    }
    cyphys::VehicleController car(world, v);
    Deviation pos, axis, speed;
    int sample = 0;
    for (int f = 1; f <= 180; ++f) {
        car.update(f <= 120 ? cyphys::VehicleInput{0.4f, 0.0f, 0.0f, false} : cyphys::VehicleInput{0.2f, 0.0f, 0.05f, false},
                   kDt);
        world.step(kDt);
        if (f % 20 != 0) continue;
        const cyskalyr::WorldRigidTransform tf = world.getBodyTransform(chassis);
        const cyskalyr::Vec3 forward = cyskalyr::rotate(tf.rotation, cyskalyr::Vec3::unitX());
        const double* r = kVehicleReference[sample];
        pos.add(tf.translation.x, r[0]);
        pos.add(tf.translation.y, r[1]);
        pos.add(tf.translation.z, r[2]);
        axis.add(forward.x, r[3]);
        axis.add(forward.y, r[4]);
        axis.add(forward.z, r[5]);
        speed.add(car.forwardSpeed(), r[6]);
        ++sample;
    }
    std::printf("vehicle: worst deviation %.3g cm, %.3g on the forward axis, %.3g cm/s\n", pos.worst, axis.worst,
                speed.worst);
    CHECK(pos.worst <= kPositionTolerance);
    CHECK(axis.worst <= kAxisTolerance);
    CHECK(speed.worst <= kSpeedTolerance);
}

} // namespace

int main() {
    testStack();
    testPendulum();
    testCharacter();
    testVehicle();
    if (gFailures != 0) {
        std::fprintf(stderr, "cyphys_frame_unit_invariance: %d failure(s)\n", gFailures);
        return 1;
    }
    std::printf("cyphys_frame_unit_invariance: OK\n");
    return 0;
}
