---
id: worlds
title: Grands mondes et grilles mobiles
description: Préserver la précision et transférer les corps entre repères mobiles.
section: Manuel
order: 50
parent: simulation
sourceRevision: 2
---

## Coordonnées globales et locales {#coordinates}

Une position du monde est un `cyskalyr::DVec3` (f64, cm) et la pose d'un corps un `cyskalyr::WorldRigidTransform` (translation f64, rotation f32). Chaque îlot du solveur a une origine (`Island::origin`) : les positions voisines sont converties en f32 relativement à elle (`cyskalyr::toCameraRelative`), ce qui garde les calculs du solveur près d'une origine locale. Pour des secteurs entiers sur de très grandes distances, utilisez `cyskalyr/lwc/Sectors.h` de CySkalyr (secteurs de 65 536 cm).

Conservez les positions globales en f64 dans toute l'intégration. Les convertir en simple précision avant Cyphys perd des détails que le solveur ne peut récupérer. Utilisez des positions relatives à la caméra pour un rendu en float.

## Créer un intérieur mobile {#grid}

`LocalPhysicsGrid`, dans `cyphys/dynamics/LocalPhysicsGrid.h`, possède un `PhysicsWorld` local ainsi qu'une transformation globale et des vitesses de grille. Utilisez-le pour un vaisseau, train ou ascenseur.

1. Configurez `LocalGridConfig::initialTransform`, les vitesses et `localGravity`.
2. Créez les corps intérieurs dans `grid.localWorld()` en coordonnées locales.
3. Appelez `grid.step(dt)` avec un pas fixe ; il avance le repère et sa simulation locale.
4. Utilisez `localToWorld`, `worldToLocal`, `localVelocityToWorld` et `worldVelocityToLocal` pour échanger des états avec le monde global.

`inertialTransferFactor` règle la fraction de l'accélération linéaire de grille appliquée comme accélération fictive à l'intérieur. Définissez explicitement l'accélération de la grille lorsque votre modèle de mouvement change.

## Transférer un corps {#transfer}

`transferBodyToWorld(localBodyId, globalWorld)` fait sortir un corps local. `transferBodyFromWorld(globalBodyId, globalWorld)` fait entrer un corps global. Gardez l'identifiant de destination retourné et mettez à jour les références de l'hôte ; le corps source est supprimé.

Les conversions incluent rotation, translation et contribution de la vitesse angulaire à la vitesse linéaire. N'ajoutez pas une seconde fois le mouvement de grille dans l'hôte. L'exemple `LargeWorldSpaceShipGrid` illustre les repères éloignés et rapides.
