---
id: simulation
title: Corps et simulation
description: Faire avancer les corps, régler le solveur et contrôler le déterminisme.
section: Manuel
order: 30
parent: overview
sourceRevision: 1
---

## Créer et modifier des corps {#bodies}

Incluez `cyphys/world/PhysicsWorld.h` ou `cyphys/Cyphys.h`. Créez un monde avec `PhysicsWorldConfig`, puis appelez `createBody(const BodyDesc&)`. `BodyDesc` choisit le mouvement Static, Kinematic ou Dynamic, les formes partagées, la transformation, la vitesse, le matériau et le filtre de collision.

Les dimensions de `BoxShape` sont des demi-étendues. Une sphère prend un rayon. Donnez une valeur positive à `massOverride` pour remplacer la masse issue du volume et de la densité. Activez `enableCcd` pour les corps rapides lorsque la collision discrète risque de manquer des obstacles minces.

Conservez le `BodyId` générationnel retourné ; vérifiez `isBodyValid(id)` en cas d'incertitude. Supprimez le corps avec `destroyBody(id)`. Modifiez transformations et vitesses avec les méthodes du monde. Les forces agissent sur le temps de simulation ; les impulsions changent immédiatement la quantité de mouvement. Évitez de modifier le monde pendant son pas depuis un autre thread.

## Pas fixe et solveur {#step}

Appelez `step(float dt)` avec un pas positif fixe, par exemple `1.0f / 60.0f`. Accumulez le temps d'affichage écoulé dans l'hôte et exécutez le nombre nécessaire de pas fixes. La fréquence du rendu ne doit pas changer la séquence des pas de simulation.

`PhysicsWorldConfig::solver` règle les sous-pas, itérations de vitesse, relaxation, fréquence de contact et amortissement. Le solveur TGS Soft intègre les vitesses, réutilise les impulsions précédentes, résout les impulsions normales et le frottement de Coulomb, puis intègre les positions et relaxe le biais résiduel. Davantage d'itérations augmente le coût CPU.

## Déterminisme {#determinism}

Gardez `CYPHYS_DETERMINISTIC=ON`. La compilation utilise `/fp:strict` avec MSVC ou `-fno-fast-math -ffp-contract=off` avec GCC/Clang. Ne remplacez pas ces réglages par des options fast-math.

Rejouez le même ordre de création, le même pas et les mêmes entrées. `stateHash64()` calcule un hash de l'état des corps actifs ; ce n'est ni une sauvegarde de simulation ni une sérialisation complète de l'état du jeu. Comparez les mêmes frames et réglages de compilation. Les régressions sur les threads et SIMD/Scalar n'établissent pas la parité entre tous les compilateurs, architectures CPU ou systèmes de jeu externes.

## Opérations publiques {#api}

| Opération | Rôle |
| --- | --- |
| `getBodyTransform`, `setBodyTransform` | Lire ou remplacer une transformation globale. |
| `setBodyLinearVelocity`, `setBodyAngularVelocity` | Définir les vitesses. |
| `applyForce`, `applyTorque` | Ajouter une force ou un couple continu. |
| `applyImpulse`, `applyImpulseAtPoint` | Appliquer une impulsion. |
| `wakeBody`, `isBodySleeping` | Contrôler ou consulter l'état de sommeil. |
| `queries()` | Accéder aux [requêtes de scène](doc:queries). |
