---
id: systems
title: Gameplay and constraint systems
description: Choose characters, vehicles, joints, cloth and fracture systems.
section: Manual
order: 60
parent: simulation
revision: 2
---

## Joints and ragdolls {#joints}

`JointManager` supplies Fixed, Point, Distance, Hinge, Slider, ConeTwist and SixDof joints. It connects constraint collection and substep hooks to the TGS solver. Configure limits, motors and breaking thresholds through joint descriptions. Keep the manager, world and referenced bodies alive for the required duration.

`Ragdoll` builds a hierarchy from `RagdollBoneDesc`, creates bone bodies and joints, and exposes `driveToPose` and `setMotorsEnabled`. Use `boneBody`, `boneJoint` and `boneTransform` to connect animation and physics. Your application supplies the rig and target rotations.

A joint without friction never stops: a limb that hangs swings like a pendulum, and its bodies stay awake. A limp `Ragdoll` or skeleton has some, `jointFriction` in the description of its bones: the distance, in cm, at which the joint holds the weight of the bone. For joints you create yourself, set `JointDesc::frictionTorque` (`Hinge` and `ConeTwist`, 0 by default): the mass of the limb x 981 x 1 cm is enough to bring it to rest.

## Character and vehicle {#controllers}

`CharacterController` is a virtual capsule controller. Configure radius, half height, slope limit, step height and push strength, then call `update(desiredVelocity, dt)` from the fixed-step loop. Read `groundState`, `groundNormal` and `groundBodyId` for locomotion decisions, and `groundMaterialSlot` for footsteps. The character is carried by what it stands on, turntables included; it has no heading, so turn its view yourself with `getBodyAngularVelocity(groundBodyId())`. Keep the referenced world alive.

`VehicleController` uses a chassis body, wheel descriptions and `VehicleInput`. Call `update(input, dt)` consistently with world stepping. Read wheel contacts, engine RPM, gear and forward speed for presentation. Suspension, tyres and anti-roll are physics features; no vehicle renderer is included.

## Cloth, ropes and fracture {#soft}

`XpbdSoftBody` builds cloth grids or ropes with particles and distance constraints. Compliance controls softness; pin options fix the requested endpoints or row. Call `step(world, dt)` explicitly to advance it and couple it to rigid bodies. Construction alone does not register an automatic update.

`FractureCluster` builds chunk grids connected by bonds and exposes `applyExplosion`. Query chunks and bonds to update their presentation. It is a chunk/bond system, not an arbitrary-mesh fracture editor.

The `RagdollAndVehicleDemo` example and public headers under `cyphys/systems/` show concrete descriptions and call order. Keep additional updates in a controlled, deterministic order when replay matters.
