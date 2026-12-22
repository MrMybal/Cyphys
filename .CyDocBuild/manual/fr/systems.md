---
id: systems
title: Systèmes de jeu et contraintes
description: Choisir personnages, véhicules, articulations, tissus et fragmentation.
section: Manuel
order: 60
parent: simulation
sourceRevision: 2
---

## Articulations et ragdolls {#joints}

`JointManager` propose Fixed, Point, Distance, Hinge, Slider, ConeTwist et SixDof. Il relie la collecte des contraintes et les callbacks de sous-pas au solveur TGS. Réglez limites, moteurs et seuils de rupture dans les descriptions d'articulation. Gardez le gestionnaire, le monde et les corps référencés vivants pendant la durée nécessaire.

`Ragdoll` construit une hiérarchie depuis `RagdollBoneDesc`, crée les corps et articulations des os, et expose `driveToPose` et `setMotorsEnabled`. Utilisez `boneBody`, `boneJoint` et `boneTransform` pour relier animation et physique. Votre application fournit le rig et les rotations cibles.

Une articulation sans frottement ne s'arrête jamais : un membre qui pend se balance comme un pendule, et ses corps restent éveillés. Un `Ragdoll` ou un squelette mou en a un, `jointFriction` dans la description de ses os : la distance, en cm, à laquelle l'articulation tient le poids de l'os. Pour les articulations que vous créez vous-même, réglez `JointDesc::frictionTorque` (`Hinge` et `ConeTwist`, 0 par défaut) : la masse du membre x 981 x 1 cm suffit à l'amener au repos.

## Personnage et véhicule {#controllers}

`CharacterController` est un contrôleur de capsule virtuelle. Configurez rayon, demi-hauteur, pente maximale, hauteur de marche et force de poussée, puis appelez `update(desiredVelocity, dt)` dans la boucle à pas fixe. Consultez `groundState`, `groundNormal` et `groundBodyId` pour la locomotion, et `groundMaterialSlot` pour les bruits de pas. Le personnage est entraîné par ce qui le porte, plateaux tournants compris ; il n'a pas d'orientation : tournez vous-même sa vue avec `getBodyAngularVelocity(groundBodyId())`. Gardez le monde référencé vivant.

`VehicleController` utilise un châssis, des descriptions de roues et `VehicleInput`. Appelez `update(input, dt)` de façon cohérente avec le pas du monde. Lisez contacts des roues, régime moteur, rapport et vitesse avant pour la présentation. Suspension, pneus et antiroulis sont des fonctions physiques ; aucun rendu de véhicule n'est inclus.

## Tissus, cordes et fragmentation {#soft}

`XpbdSoftBody` construit des tissus ou cordes avec des particules et contraintes de distance. La compliance règle la souplesse ; les options d'épinglage fixent les extrémités ou la rangée demandées. Appelez explicitement `step(world, dt)` pour le faire avancer et le coupler aux corps rigides. Sa construction seule n'enregistre pas de mise à jour automatique.

`FractureCluster` construit des grilles de fragments reliés par des liaisons et expose `applyExplosion`. Consultez fragments et liaisons pour mettre à jour leur présentation. Ce système n'est pas un éditeur de fracture pour tout maillage arbitraire.

L'exemple `RagdollAndVehicleDemo` et les en-têtes publics de `cyphys/systems/` montrent les descriptions et l'ordre des appels. Gardez un ordre contrôlé et déterministe des mises à jour si vous devez rejouer la simulation.
