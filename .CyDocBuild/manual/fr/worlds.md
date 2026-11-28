---
id: worlds
title: Grands mondes et grilles mobiles
description: Préserver la précision et transférer les corps entre repères mobiles.
section: Manuel
order: 50
parent: simulation
sourceRevision: 1
---

## Coordonnées globales et locales {#coordinates}

`WorldPos` stocke une position globale en double précision. `SectorCoord` combine des secteurs entiers et décalages locaux pour les lieux éloignés. Les îlots du solveur utilisent un `IslandFrame` pour convertir les positions voisines en coordonnées flottantes locales, gardant les calculs SIMD près de l'origine locale.

Conservez les positions globales en `WorldPos` dans l'intégration. Les convertir en simple précision avant Cyphys perd des détails que le solveur ne peut récupérer. Utilisez des positions relatives pour un rendu en float.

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
