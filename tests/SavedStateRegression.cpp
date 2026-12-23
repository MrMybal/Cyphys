// Coming back to a saved state: what a network rollback or a saved game needs is that the simulation goes on from there
// exactly as it did, to the last bit, in the same world or in a new one.

#include "cyphys/Cyphys.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <iostream>
#include <limits>
#include <memory>
#include <random>
#include <string>
#include <vector>

namespace {

using cyphys::BodyDesc;
using cyphys::BodyId;
using cyphys::MotionType;
using cyphys::PhysicsWorld;
using cyphys::SavedState;
using cyphys::StateReader;
using cyphys::StateWriter;
using cyskalyr::DVec3;
using cyskalyr::Quat;
using cyskalyr::Vec3;
using ShapePtr = std::shared_ptr<const cyphys::Shape>;

constexpr float kDt = 1.0f / 60.0f;

int gFailures = 0;

void check(bool cond, const char* expr, int line) {
    if (!cond) {
        std::cerr << "[FAIL] SavedStateRegression.cpp:" << line << " -> " << expr << "\n";
        ++gFailures;
    }
}

#define CHECK(expr) check((expr), #expr, __LINE__)

cyphys::PhysicsWorldConfig config(size_t threads) {
    cyphys::PhysicsWorldConfig c;
    c.workerThreads = threads;
    return c;
}

ShapePtr box(float x, float y, float z) { return std::make_shared<cyphys::BoxShape>(Vec3{x, y, z}); }

cyskalyr::WorldRigidTransform at(double x, double y, double z) { return {{x, y, z}, Quat::identity()}; }

ShapePtr hills(int cells, float cell) {
    cyphys::cook::MeshInput mesh;
    for (int y = 0; y <= cells; ++y) {
        for (int x = 0; x <= cells; ++x) {
            const float h = 25.0f * std::sin(0.7f * static_cast<float>(x)) * std::cos(0.5f * static_cast<float>(y));
            mesh.vertices.push_back({static_cast<float>(x - cells / 2) * cell, static_cast<float>(y - cells / 2) * cell, h});
        }
    }
    const uint32_t row = static_cast<uint32_t>(cells) + 1;
    for (uint32_t y = 0; y + 1 < row; ++y) {
        for (uint32_t x = 0; x + 1 < row; ++x) {
            const uint32_t v = y * row + x;
            mesh.indices.insert(mesh.indices.end(), {v, v + 1, v + row + 1, v, v + row + 1, v + row});
        }
    }
    auto cooked = cyphys::cook::cookTriangleMesh(mesh);
    CHECK(cooked.ok());
    return cooked.value;
}

/// The shapes are shared by every game: a state names them, it does not hold them.
struct Shapes {
    ShapePtr ground = hills(24, 150.0f);
    ShapePtr crate = box(25, 25, 25);
    ShapePtr plank = box(80, 15, 4);
    ShapePtr ball = std::make_shared<cyphys::SphereShape>(18.0f);
    ShapePtr log = std::make_shared<cyphys::CapsuleShape>(15.0f, 40.0f);
    ShapePtr drum = std::make_shared<cyphys::CylinderShape>(30.0f, 40.0f);
    ShapePtr table;
    ShapePtr zone = box(300, 300, 100);
    ShapePtr limb = std::make_shared<cyphys::CapsuleShape>(8.0f, 15.0f);

    Shapes() {
        std::vector<cyphys::SubShape> parts(3);
        parts[0].shape = box(50, 30, 4);
        parts[0].localTransform.translation = {0, 0, 30};
        parts[1].shape = box(4, 25, 25);
        parts[1].localTransform.translation = {-40, 0, 0};
        parts[2].shape = box(4, 25, 25);
        parts[2].localTransform.translation = {40, 0, 0};
        table = std::make_shared<cyphys::CompoundShape>(parts);
    }
};

const Shapes& shapes() {
    static const Shapes all;
    return all;
}

/// A bit of everything, driven by the number of the tick alone: replaying a tick does what it did.
class Game : cyphys::IContactListener {
public:
    /// What the game itself remembers.
    struct Memory {
        int tick = 0;
        std::vector<BodyId> balls;
        cyphys::ConstraintId rope = cyphys::ConstraintId::invalid();
    };
    struct Save {
        SavedState physics;
        Memory memory;
    };

    PhysicsWorld world;
    cyphys::JointManager joints;
    cyphys::CharacterController walker;
    cyphys::XpbdSoftBody cloth;
    cyphys::FractureCluster wall;
    cyphys::Ragdoll ragdoll;
    cyphys::SkeletalPhysicsInstance skeleton;
    cyphys::LocalPhysicsGrid ship;
    std::unique_ptr<cyphys::VehicleController> car;
    Memory memory;

    explicit Game(size_t threads)
        : world(config(threads)), joints(world), walker(world, {-600, -300, 200}), cloth({300, 600, 260}, plastic()),
          wall(world, joints), ragdoll(world, joints), skeleton(world, joints), ship(shipConfig(threads)) {
        world.setContactListener(this);
        add(MotionType::Static, shapes().ground, at(0, 0, 0));
        add(MotionType::Static, box(300, 300, 20), at(900, 900, 60));
        for (int column = 0; column < 5; ++column) {
            for (int i = 0; i < 7; ++i) {
                crates_.push_back(add(MotionType::Dynamic, shapes().crate, at(700 + 80 * column, 700, 105.5 + 50.5 * i)));
            }
        }
        for (int i = 0; i < 24; ++i) {
            const ShapePtr& shape = i % 4 == 0 ? shapes().log : i % 4 == 1 ? shapes().drum : i % 4 == 2 ? shapes().table : shapes().ball;
            add(MotionType::Dynamic, shape, at(-300 + 70 * (i % 5), 300 + 60 * (i % 3), 120 + 45 * i));
        }
        lift_ = add(MotionType::Kinematic, box(120, 120, 10), at(-900, 600, 60));
        for (int i = 0; i < 3; ++i) add(MotionType::Dynamic, shapes().crate, at(-900, 600, 96 + 51 * i));
        add(MotionType::Static, shapes().zone, at(-200, 350, 80), true);

        BodyId link = add(MotionType::Static, shapes().crate, at(0, -600, 500));
        for (int i = 0; i < 6; ++i) {
            const BodyId next = add(MotionType::Dynamic, shapes().plank, at(95.0 + 170.0 * i, -600, 500));
            cyphys::JointDesc d;
            d.type = i % 2 == 0 ? cyphys::JointType::Hinge : cyphys::JointType::ConeTwist;
            d.bodyA = link;
            d.bodyB = next;
            d.localFrameA.translation = {i == 0 ? 15.0f : 85.0f, 0, 0};
            d.localFrameA.rotation = Quat::fromAxisAngle({0, 0, 1}, 0.5f * cyskalyr::kPi);
            d.localFrameB.translation = {-85, 0, 0};
            d.localFrameB.rotation = d.localFrameA.rotation;
            d.enableMotor = i == 2;
            d.motorTargetVelocity = 1.0f;
            d.maxMotorForceOrTorque = 3.0e5f;
            memory.rope = joints.createJoint(d);
            link = next;
        }
        cloth.buildClothGrid(9, 9, 12.0f, 0.03f, 1e-6f, 1e-4f, false);
        cloth.attachParticleToBody(0, link, {0, 0, 0});
        cloth.attachParticleToBody(8, crates_[20], {25, 0, 0}, 1e-5f);

        wall.buildBoxGrid({-700, 700, 60}, 4, 2, 4, {15, 15, 15}, 8.0f, 6.0e6f, 6.0e7f);
        (void)ragdoll.build(ragdollBones());
        (void)skeleton.instantiate(skeletonAsset(), at(400, -200, 260), cyphys::SkeletalBodyMode::PhysicalAnimation);

        BodyDesc chassis;
        chassis.shape = box(200, 90, 35);
        chassis.transform = at(-200, -900, 130);
        chassis.massOverride = 1200.0f;
        chassis.filter.channel = cyphys::CollisionChannel::Vehicle;
        cyphys::VehicleDesc vehicle;
        vehicle.chassisBody = world.createBody(chassis);
        for (int i = 0; i < 4; ++i) {
            cyphys::WheelDesc wheel;
            wheel.chassisAttachment = {(i < 2) ? 130.0f : -130.0f, (i % 2 == 0) ? -85.0f : 85.0f, -20.0f};
            wheel.isSteerable = i < 2;
            wheel.antiRollPairIndex = i ^ 1;
            vehicle.wheels.push_back(wheel);
        }
        car = std::make_unique<cyphys::VehicleController>(world, vehicle);

        BodyDesc deck;
        deck.motionType = MotionType::Static;
        deck.shape = box(400, 400, 10);
        (void)ship.localWorld().createBody(deck);
        for (int i = 0; i < 6; ++i) {
            BodyDesc crate;
            crate.shape = shapes().crate;
            crate.transform = at(60 * i - 150, 0, 40);
            (void)ship.localWorld().createBody(crate);
        }
    }

    void tick() {
        const int t = memory.tick++;
        if (t % 7 == 0) {
            BodyDesc d;
            d.shape = shapes().ball;
            d.transform = at(-1200, 300 + 13 * (t % 40), 200);
            d.linearVelocity = {t % 21 == 0 ? 9000.0f : 1200.0f, 40.0f, 0};
            d.enableCcd = true;
            memory.balls.push_back(world.createBody(d));
        }
        if (t % 31 == 30) {
            CHECK(world.destroyBody(memory.balls.front()));
            memory.balls.erase(memory.balls.begin());
        }
        if (t % 90 == 45) world.setBodyMotionType(crates_[4], MotionType::Kinematic);
        if (t % 90 == 75) world.setBodyMotionType(crates_[4], MotionType::Dynamic);
        if (t % 50 == 20) world.addCollisionExclusion(crates_[1], crates_[2]);
        if (t % 50 == 40) world.removeCollisionExclusion(crates_[1], crates_[2]);
        if (t == 260) joints.destroyJoint(memory.rope);
        if (t % 120 == 100) wall.applyExplosion({-700, 700, 60}, 9.0e4f, 200.0f);
        if (t % 200 == 150) ragdoll.setMotorsEnabled(false);
        if (t % 200 == 199) ragdoll.setMotorsEnabled(true);
        world.setBodyLinearVelocity(lift_, {0, 0, t % 160 < 80 ? 60.0f : -60.0f});

        const float turn = std::sin(0.05f * static_cast<float>(t));
        walker.update({180.0f, 90.0f * turn, t % 100 == 60 ? 400.0f : 0.0f}, kDt);
        cyphys::VehicleInput input;
        input.throttle = t % 150 < 110 ? 0.8f : 0.0f;
        input.brake = t % 150 < 110 ? 0.0f : 0.9f;
        input.steerAngle = 0.4f * turn;
        car->update(input, kDt);
        std::vector<cyskalyr::WorldRigidTransform> pose;
        skeleton.readBackBoneTransforms(pose);
        for (size_t i = 0; i < pose.size(); ++i) {
            pose[i].rotation = Quat::fromAxisAngle({0, 1, 0}, 0.4f * turn * static_cast<float>(i));
        }
        skeleton.syncFromAnimationPose(pose, kDt);
        cloth.step(world, kDt);
        ship.setGridAngularAcceleration({0, 0, 0.2f * turn});
        ship.setGridLinearAcceleration({150.0f * turn, 0, 0});
        ship.step(kDt);
        world.step(kDt);
    }

    /// Everything that advances with the time, by `dt` alone.
    void advance(float dt) {
        walker.update({180.0f, 0, 0}, dt);
        cyphys::VehicleInput input;
        input.throttle = 1.0f;
        car->update(input, dt);
        cloth.step(world, dt);
        ship.step(dt);
        world.step(dt);
    }

    /// What a tick left, for the world as for the game: the events with their impulses are in it.
    uint64_t digest() {
        events_.writeU64(world.stateHash64());
        events_.writeU64(ship.localWorld().stateHash64());
        write(ship.gridTransform().translation);
        write(walker.position());
        events_.writeU64(walker.groundBodyId().packed());
        for (const auto& p : cloth.particles()) {
            events_.writeFloat(p.position.x);
            events_.writeFloat(p.velocity.z);
        }
        for (const auto& w : car->wheelStates()) {
            events_.writeFloat(w.spinAngle);
            events_.writeFloat(w.suspensionForce);
        }
        events_.writeFloat(car->engineRpm());
        events_.writeU64(wall.intactBondCount());
        cyphys::RaycastHit hit;
        const Vec3 down = cyskalyr::normalize(Vec3{0.1f, 0.2f, -1.0f});
        for (int i = 0; i < 20; ++i) {
            if (!world.queries().raycast({-1000.0 + 100.0 * i, 300, 900}, down, 2000.0f, {}, hit)) continue;
            events_.writeU64(hit.bodyId.packed());
            events_.writeFloat(hit.distance);
        }
        const uint64_t value = events_.finish();
        events_ = cyphys::Hasher64{};
        return value;
    }

    void save(Save& out) const {
        StateWriter w(out.physics);
        world.saveState(w);
        joints.saveState(w);
        walker.saveState(w);
        cloth.saveState(w);
        wall.saveState(w);
        ragdoll.saveState(w);
        skeleton.saveState(w);
        ship.saveState(w);
        car->saveState(w);
        out.memory = memory;
    }

    cyphys::Status restore(const Save& in) {
        StateReader r(in.physics);
        for (cyphys::Status status : {world.restoreState(r), joints.restoreState(r), walker.restoreState(r), cloth.restoreState(r),
                                      wall.restoreState(r), ragdoll.restoreState(r), skeleton.restoreState(r), ship.restoreState(r),
                                      car->restoreState(r)}) {
            if (!status.ok()) return status;
        }
        memory = in.memory;
        return cyphys::Status::Ok();
    }

private:
    static cyphys::XpbdSettings plastic() {
        cyphys::XpbdSettings s;
        s.plasticYieldStrain = 0.05f;
        return s;
    }
    static cyphys::LocalGridConfig shipConfig(size_t threads) {
        cyphys::LocalGridConfig c;
        c.worldConfig = config(threads);
        c.initialLinearVelocity = {5000, 0, 0};
        return c;
    }
public:
    static std::vector<cyphys::RagdollBoneDesc> ragdollBones() {
        std::vector<cyphys::RagdollBoneDesc> bones(5);
        for (int i = 0; i < 5; ++i) {
            bones[i].name = "bone" + std::to_string(i);
            bones[i].parentIndex = i - 1;
            bones[i].shape = shapes().limb;
            bones[i].initialTransform = at(100, -300, 300 - 50 * i);
            bones[i].parentAnchor.translation = {0, 0, -25};
            bones[i].childAnchor.translation = {0, 0, 25};
        }
        return bones;
    }
private:
    static cyphys::SkeletalPhysicsAsset skeletonAsset() {
        cyphys::SkeletalPhysicsAsset asset;
        for (int i = 0; i < 5; ++i) {
            cyphys::SkeletalBoneSetup bone;
            bone.name = "bone" + std::to_string(i);
            bone.parentIndex = i - 1;
            bone.shape = shapes().limb;
            bone.bindWorldTransform = at(0, 0, -50 * i);
            bone.parentAnchor.translation = {0, 0, -25};
            bone.childAnchor.translation = {0, 0, 25};
            asset.bones.push_back(bone);
        }
        return asset;
    }

    BodyId add(MotionType motion, const ShapePtr& shape, const cyskalyr::WorldRigidTransform& tf, bool trigger = false) {
        BodyDesc d;
        d.motionType = motion;
        d.transform = tf;
        d.isTrigger = trigger;
        if (shape->type() == cyphys::ShapeType::TriangleMesh) {
            d.complexShape = shape;
        } else {
            d.shape = shape;
        }
        d.massOverride = motion == MotionType::Dynamic ? 20.0f : 0.0f;
        return world.createBody(d);
    }

    void write(const DVec3& v) {
        events_.writeDouble(v.x);
        events_.writeDouble(v.y);
        events_.writeDouble(v.z);
    }
    void write(uint8_t kind, const cyphys::ContactEvent& e) {
        events_.writeU8(kind);
        events_.writeU64(e.bodyA.packed());
        events_.writeU64(e.bodyB.packed());
        write(e.worldPoint);
        events_.writeFloat(e.normalImpulse);
        events_.writeFloat(e.approachSpeed);
    }
    void onContactAdded(const cyphys::ContactEvent& e) override { write(1, e); }
    void onContactPersisted(const cyphys::ContactEvent& e) override { write(2, e); }
    void onContactRemoved(BodyId a, BodyId b) override {
        events_.writeU8(3);
        events_.writeU64(a.packed());
        events_.writeU64(b.packed());
    }

    std::vector<BodyId> crates_;
    BodyId lift_;
    cyphys::Hasher64 events_;
};

bool same(const SavedState& a, const SavedState& b) { return a.bytes == b.bytes && a.shapes == b.shapes; }

std::vector<uint64_t> play(Game& game, int ticks) {
    std::vector<uint64_t> digests;
    for (int i = 0; i < ticks; ++i) {
        game.tick();
        digests.push_back(game.digest());
    }
    return digests;
}

/// Played, brought back, played again: the same ticks, whatever the number of threads and the world it is done in.
void goesOnTheSame() {
    Game game(1);
    Game elsewhere(8);
    for (const int before : {0, 1, 90, 170}) {
        (void)play(game, before);
        Game::Save start;
        game.save(start);
        const std::vector<uint64_t> first = play(game, 130);
        Game::Save end;
        game.save(end);
        CHECK(!same(start.physics, end.physics));

        CHECK(game.restore(start).ok());
        Game::Save again;
        game.save(again);
        CHECK(same(start.physics, again.physics));
        CHECK(play(game, 130) == first);
        game.save(again);
        CHECK(same(end.physics, again.physics));

        // In a game that has lived something else, then in a new one.
        CHECK(elsewhere.restore(start).ok());
        CHECK(play(elsewhere, 130) == first);
        elsewhere.save(again);
        CHECK(same(end.physics, again.physics));
        Game fresh(3);
        CHECK(fresh.restore(end).ok());
        CHECK(game.restore(end).ok());
        CHECK(play(fresh, 40) == play(game, 40));
    }
}

/// A network game: at every tick, some of the last ones are played again.
void rollsBackAtEveryTick() {
    Game reference(1);
    const std::vector<uint64_t> expected = play(reference, 240);
    Game game(4);
    std::vector<Game::Save> last(8);
    bool alike = true;
    for (int t = 0; t < 240; ++t) {
        game.save(last[static_cast<size_t>(t) % last.size()]);
        const int back = (std::min)(t, (t * 5) % 8);
        if (back != 0) {
            CHECK(game.restore(last[static_cast<size_t>(t - back) % last.size()]).ok());
            for (int k = t - back; k < t; ++k) {
                game.save(last[static_cast<size_t>(k) % last.size()]);
                game.tick();
                alike &= game.digest() == expected[static_cast<size_t>(k)];
            }
        }
        game.tick();
        alike &= game.digest() == expected[static_cast<size_t>(t)];
    }
    CHECK(alike);
}

/// The snapshot of the renderer shows the state restored, without waiting for a step.
void showsWhatIsRestored() {
    PhysicsWorld world(config(1));
    BodyDesc d;
    d.shape = shapes().ball;
    const BodyId id = world.createBody(d);
    world.step(kDt);
    SavedState state;
    StateWriter w(state);
    world.saveState(w);
    const double z = world.getBodyTransform(id).translation.z;
    for (int i = 0; i < 30; ++i) world.step(kDt);
    const BodyId other = world.createBody(d);
    StateReader r(state);
    CHECK(world.restoreState(r).ok());
    CHECK(r.remaining() == 0);
    CHECK(!world.isBodyValid(other));
    CHECK(world.createBody(d) == other); // the id it had the first time
    const cyphys::ReadSnapshotView view = world.readSnapshot();
    CHECK(view.count == 1 && view.data[0].position.z == z && view.stepIndex == 1);
}

/// A ragdoll that was not there yet at the moment restored is no longer there, and comes back with a later one.
void ragdollComesAndGoes() {
    PhysicsWorld world(config(1));
    cyphys::JointManager joints(world);
    cyphys::Ragdoll ragdoll(world, joints);
    const auto save = [&](SavedState& state) {
        StateWriter w(state);
        world.saveState(w);
        joints.saveState(w);
        ragdoll.saveState(w);
    };
    const auto restore = [&](const SavedState& state) {
        StateReader r(state);
        return world.restoreState(r).ok() && joints.restoreState(r).ok() && ragdoll.restoreState(r).ok();
    };
    SavedState before, built;
    save(before);
    CHECK(ragdoll.build(Game::ragdollBones()));
    world.step(kDt);
    save(built);
    const BodyId head = ragdoll.boneBody(0);
    CHECK(restore(before));
    CHECK(ragdoll.boneCount() == 0 && !world.isBodyValid(head) && joints.activeJointCount() == 0);
    CHECK(restore(built));
    CHECK(ragdoll.boneCount() == 5 && world.isBodyValid(head) && joints.activeJointCount() == 4);
    CHECK(restore(before));
    CHECK(ragdoll.build(Game::ragdollBones()));
    CHECK(ragdoll.boneBody(0) == head);
    world.step(kDt);
    SavedState again;
    save(again);
    CHECK(again.bytes == built.bytes);
}

/// The bytes may come from the network: what is cut, or is not a state, is refused and changes nothing; what is damaged
/// is refused, or is another state, but nothing breaks.
void refusesWhatIsDamaged() {
    Game game(1);
    (void)play(game, 60);
    Game::Save good;
    game.save(good);
    (void)play(game, 10);
    Game::Save now;
    game.save(now);
    Game::Save after;

    PhysicsWorld& world = game.world;
    SavedState alone;
    StateWriter w(alone);
    world.saveState(w);
    const size_t worldSize = alone.bytes.size();
    std::mt19937 random(7);
    SavedState cut = good.physics;
    size_t refused = 0;
    for (int i = 0; i < 300; ++i) {
        cut.bytes.assign(good.physics.bytes.begin(),
                         good.physics.bytes.begin() + static_cast<std::ptrdiff_t>(i < 40 ? i : random() % (worldSize / 2)));
        StateReader r(cut);
        const cyphys::Status status = world.restoreState(r);
        refused += status.code == cyphys::StatusCode::CorruptData ? 1u : 0u;
    }
    CHECK(refused == 300);
    game.save(after);
    CHECK(same(now.physics, after.physics));

    // Fewer shapes than the state names; the state of something else; another version.
    cut = alone;
    cut.shapes.pop_back();
    StateReader fewer(cut);
    CHECK(!world.restoreState(fewer).ok());
    StateReader wrong(good.physics);
    CHECK(!game.joints.restoreState(wrong).ok());
    cut = good.physics;
    cut.bytes[4] = std::byte{99};
    StateReader version(cut);
    CHECK(world.restoreState(version).code == cyphys::StatusCode::UnsupportedVersion);
    game.save(after);
    CHECK(same(now.physics, after.physics));

    // Any byte changed, anywhere, in the numbers that say how many and which more often.
    Game victim(1);
    size_t taken = 0;
    for (int i = 0; i < 1500; ++i) {
        Game::Save damaged;
        damaged.physics = good.physics;
        damaged.memory = good.memory;
        for (int k = 0; k < 3; ++k) {
            const size_t where = random() % (i % 2 == 0 ? damaged.physics.bytes.size() : size_t{4000});
            damaged.physics.bytes[where] = static_cast<std::byte>(random());
        }
        taken += victim.restore(damaged).ok() ? 1u : 0u;
        if (i % 10 == 0) victim.world.step(kDt);
    }
    CHECK(taken > 100 && taken < 1500);
    (void)victim.digest(); // forgets the events of these steps
    CHECK(victim.restore(good).ok());
    CHECK(game.restore(good).ok());
    CHECK(play(victim, 20) == play(game, 20));
}

/// Coming back costs what moved, not the size of the level.
void costsWhatMoved() {
    PhysicsWorld world(config(1));
    BodyDesc d;
    d.motionType = MotionType::Static;
    d.shape = shapes().crate;
    for (int i = 0; i < 20000; ++i) {
        d.transform = at(60.0 * (i % 150), 60.0 * (i / 150), 0);
        (void)world.createBody(d);
    }
    d.motionType = MotionType::Dynamic;
    d.shape = shapes().ball;
    for (int i = 0; i < 100; ++i) {
        d.transform = at(300.0 + 80.0 * (i % 10), 300.0 + 80.0 * (i / 10), 60);
        (void)world.createBody(d);
    }
    for (int i = 0; i < 10; ++i) world.step(kDt);
    SavedState state;
    const auto seconds = [](auto&& what) {
        double best = 1e9;
        for (int i = 0; i < 9; ++i) {
            const auto t0 = std::chrono::steady_clock::now();
            what();
            best = (std::min)(best, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        }
        return best;
    };
    const double save = seconds([&] {
        StateWriter w(state);
        world.saveState(w);
    });
    double back = 1e9;
    for (int i = 0; i < 9; ++i) {
        for (int k = 0; k < 5; ++k) world.step(kDt);
        const auto t0 = std::chrono::steady_clock::now();
        StateReader r(state);
        CHECK(world.restoreState(r).ok());
        back = (std::min)(back, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    }
    const double anew = seconds([&] {
        PhysicsWorld other(config(1));
        StateReader r(state);
        CHECK(other.restoreState(r).ok());
    });
    std::cout << "20,000 static bodies and 100 moving: " << state.bytes.size() / 1024 << " KiB, saved in " << save * 1e3
              << " ms, back in " << back * 1e3 << " ms, in a new world " << anew * 1e3 << " ms\n";
    CHECK(back * 4.0 < anew);
}

/// A step of time that is not one (a clock that went back, a division by zero in the game) changes nothing, wherever it
/// is given.
void ignoresWhatIsNotATime() {
    Game game(1);
    for (int i = 0; i < 40; ++i) game.tick();
    game.skeleton.setMode(cyphys::SkeletalBodyMode::Kinematic);
    const float inf = std::numeric_limits<float>::infinity();
    for (const float dt : {0.0f, -kDt, inf, -inf, std::numeric_limits<float>::quiet_NaN()}) {
        Game::Save before;
        Game::Save after;
        game.save(before);
        game.advance(dt);
        game.save(after);
        CHECK(before.physics.bytes == after.physics.bytes);

        // The pose of an animation is still taken, without a speed.
        std::vector<cyskalyr::WorldRigidTransform> pose;
        std::vector<cyskalyr::WorldRigidTransform> shown;
        game.skeleton.readBackBoneTransforms(pose);
        for (auto& bone : pose) bone.translation.x += 10.0;
        game.skeleton.syncFromAnimationPose(pose, dt);
        game.skeleton.readBackBoneTransforms(shown);
        for (size_t i = 0; i < pose.size(); ++i) {
            CHECK(cyskalyr::length(pose[i].translation - shown[i].translation) < 1e-3);
        }
    }
    for (int i = 0; i < 40; ++i) game.tick();
    CHECK(cyskalyr::length(game.walker.position()) < 5000.0); // false for a NaN
    CHECK(cyskalyr::length(game.cloth.particleWorldPosition(40)) < 5000.0);
    CHECK(std::abs(game.car->engineRpm()) < 1.0e5f);
}

/// A step does not work out again the bounds of a kinematic body its proxy surely holds: that must change nothing, not
/// even the proxies. The second world is made to work out all of them, at every step.
void skipsOnlyWhatIsHeld() {
    std::vector<cyphys::SubShape> parts(1); // held by its end: it turns far from its origin
    parts[0].shape = shapes().plank;
    parts[0].localTransform.translation = {80, 0, 0};
    const ShapePtr blade = std::make_shared<cyphys::CompoundShape>(parts);
    const ShapePtr movers[] = {shapes().limb, box(25, 25, 25), blade, shapes().ball, box(200, 200, 5)};

    PhysicsWorld quick(config(1));
    PhysicsWorld full(config(1));
    PhysicsWorld* const worlds[] = {&quick, &full};
    std::vector<BodyId> moved;
    for (PhysicsWorld* const world : worlds) {
        moved.clear();
        BodyDesc d;
        d.shape = box(3000, 3000, 20);
        d.motionType = MotionType::Static;
        d.transform = at(0, 0, -20);
        (void)world->createBody(d);
        for (int i = 0; i < 60; ++i) {
            d.motionType = MotionType::Dynamic;
            d.shape = i % 2 == 0 ? shapes().crate : shapes().ball;
            d.transform = at(110.0 * (i % 8) - 400, 110.0 * (i / 8) - 400, 30);
            (void)world->createBody(d);
        }
        for (int i = 0; i < 40; ++i) {
            d.motionType = MotionType::Kinematic;
            d.shape = movers[i % 5];
            d.transform = at(130.0 * (i % 7) - 400, 130.0 * (i / 7) - 400, 60 + 5.0 * i);
            moved.push_back(world->createBody(d));
        }
    }

    std::mt19937 rng(7);
    const auto random = [&rng](float most) { return (static_cast<float>(rng() % 2001) / 1000.0f - 1.0f) * most; };
    SavedState back;
    for (int tick = 0; tick < 600; ++tick) {
        for (BodyId& id : moved) {
            const uint32_t dice = rng() % 400;
            const float speed = dice % 3 == 0 ? 60.0f : 700.0f; // cm/s: under the contact distance in a step, or over
            const Vec3 v{random(speed), random(speed), random(speed * 0.3f)};
            const Vec3 w = dice % 4 == 0 ? Vec3{random(6), random(6), random(6)} : Vec3::zero();
            const auto place = at(random(400), random(400), 80 + random(60));
            BodyId remade = id;
            for (PhysicsWorld* const world : worlds) {
                if (dice < 40) {
                    world->setBodyLinearVelocity(id, v);
                    world->setBodyAngularVelocity(id, w);
                } else if (dice == 41) {
                    world->setBodyTransform(id, place);
                } else if (dice == 42) {
                    world->setBodyMotionType(id, MotionType::Dynamic);
                } else if (dice == 43) {
                    world->setBodyMotionType(id, MotionType::Kinematic);
                } else if (dice == 44) {
                    BodyDesc d; // another body in the same slot
                    d.motionType = MotionType::Kinematic;
                    d.shape = movers[static_cast<size_t>(tick) % 5];
                    d.transform = place;
                    d.linearVelocity = v;
                    CHECK(world->destroyBody(id));
                    remade = world->createBody(d);
                } else if (dice == 45) {
                    world->notifyShapeBoundsChanged(id);
                }
            }
            id = remade;
        }
        (void)full.bodies(); // it may have been written to: the world then takes nothing for granted
        quick.step(kDt);
        full.step(kDt);
        SavedState a;
        SavedState b;
        StateWriter toA(a);
        StateWriter toB(b);
        quick.saveState(toA);
        full.saveState(toB);
        CHECK(a.bytes == b.bytes);
        if (gFailures != 0) return;
        if (tick % 50 == 20) back = a;
        if (tick % 50 == 35) { // the bodies are the same ones or gone: the ids of now may be of bodies to come
            for (PhysicsWorld* const world : worlds) {
                StateReader in(back);
                CHECK(world->restoreState(in).ok());
            }
            for (BodyId& id : moved) {
                if (quick.isBodyValid(id)) continue;
                BodyDesc d;
                d.motionType = MotionType::Kinematic;
                d.shape = shapes().limb;
                d.transform = at(random(400), random(400), 80);
                BodyId made = id;
                for (PhysicsWorld* const world : worlds) made = world->createBody(d);
                id = made;
            }
        }
    }
}

/// Kinematic bodies that leave their fat bounds are enlarged in place when the pair tree is about to be rebuilt, and
/// reinserted when it is not, as among many still bodies: the pairs, and so the results, are the same.
void movesTheSameInACrowd() {
    PhysicsWorld alone(config(1));
    PhysicsWorld crowded(config(1));
    PhysicsWorld* const worlds[] = {&alone, &crowded};
    std::vector<BodyId> bodies;
    std::vector<BodyId> moved;
    for (PhysicsWorld* const world : worlds) {
        bodies.clear();
        moved.clear();
        BodyDesc d;
        d.shape = box(3000, 3000, 20);
        d.motionType = MotionType::Static;
        d.transform = at(0, 0, -20);
        (void)world->createBody(d);
        for (int i = 0; i < 60; ++i) {
            d.motionType = MotionType::Dynamic;
            d.shape = i % 2 == 0 ? shapes().crate : shapes().ball;
            d.transform = at(110.0 * (i % 8) - 400, 110.0 * (i / 8) - 400, 30);
            bodies.push_back(world->createBody(d));
        }
        for (int i = 0; i < 40; ++i) {
            d.motionType = MotionType::Kinematic;
            d.shape = i % 2 == 0 ? shapes().limb : shapes().plank;
            d.transform = at(130.0 * (i % 7) - 400, 130.0 * (i / 7) - 400, 40 + 2.0 * i);
            moved.push_back(world->createBody(d));
        }
    }
    for (int i = 0; i < 3000; ++i) { // still, far from the others, in the same tree
        BodyDesc d;
        d.motionType = MotionType::Kinematic;
        d.shape = shapes().ball;
        d.transform = at(100000.0 + 100.0 * (i % 60), 100.0 * (i / 60), 0);
        (void)crowded.createBody(d);
    }
    for (int tick = 0; tick < 240; ++tick) {
        for (size_t i = 0; i < moved.size(); ++i) {
            const float t = static_cast<float>(tick) * 0.05f + static_cast<float>(i);
            for (PhysicsWorld* const world : worlds) {
                world->setBodyLinearVelocity(moved[i], {900.0f * std::sin(t), 900.0f * std::cos(1.3f * t), 0.0f});
                world->setBodyAngularVelocity(moved[i], {0.0f, 0.0f, 5.0f * std::sin(0.7f * t)});
            }
        }
        for (PhysicsWorld* const world : worlds) world->step(kDt);
    }
    double furthest = 0.0;
    for (const BodyId id : bodies) {
        const auto a = alone.getBodyTransform(id);
        const auto b = crowded.getBodyTransform(id);
        CHECK(a.translation == b.translation && a.rotation == b.rotation);
        CHECK(alone.getBodyLinearVelocity(id) == crowded.getBodyLinearVelocity(id));
        furthest = std::max(furthest, std::abs(a.translation.z - 30.0) + std::abs(static_cast<double>(alone.getBodyLinearVelocity(id).x)));
    }
    CHECK(furthest > 1.0); // they were hit
}

} // namespace

int main() {
    ignoresWhatIsNotATime();
    goesOnTheSame();
    rollsBackAtEveryTick();
    showsWhatIsRestored();
    ragdollComesAndGoes();
    refusesWhatIsDamaged();
    costsWhatMoved();
    skipsOnlyWhatIsHeld();
    movesTheSameInACrowd();
    if (gFailures != 0) {
        std::cerr << gFailures << " check(s) failed\n";
        return 1;
    }
    std::cout << "[PASS] saved states\n";
    return 0;
}
