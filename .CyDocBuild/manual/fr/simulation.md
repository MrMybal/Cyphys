---
id: simulation
title: Corps et simulation
description: Faire avancer les corps, régler le solveur et contrôler le déterminisme.
section: Manuel
order: 30
parent: overview
sourceRevision: 2
---

## Créer et modifier des corps {#bodies}

Incluez `cyphys/world/PhysicsWorld.h` ou `cyphys/Cyphys.h`. Créez un monde avec `PhysicsWorldConfig`, puis appelez `createBody(const BodyDesc&)`. `BodyDesc` choisit le mouvement Static, Kinematic ou Dynamic, les formes partagées, la transformation, la vitesse, le matériau et le filtre de collision.

Les dimensions de `BoxShape` sont des demi-étendues. Une sphère prend un rayon. Donnez une valeur positive à `massOverride` pour remplacer la masse issue du volume et de la densité. Activez `enableCcd` pour les corps rapides lorsque la collision discrète risque de manquer des obstacles minces.

Conservez le `BodyId` générationnel retourné ; vérifiez `isBodyValid(id)` en cas d'incertitude. Supprimez le corps avec `destroyBody(id)`. Modifiez transformations et vitesses avec les méthodes du monde. Les forces agissent sur le temps de simulation ; les impulsions changent immédiatement la quantité de mouvement. Évitez de modifier le monde pendant son pas depuis un autre thread.

Déplacez un corps Kinematic par ses vitesses : il va exactement là où elles le mènent pendant le pas, et porte, pousse ou tient ce qui le touche ou lui est lié. `setBodyTransform` le téléporte : rien n'est emporté.

## Pas fixe et solveur {#step}

Appelez `step(float dt)` avec un pas positif fixe, par exemple `1.0f / 60.0f`. Accumulez le temps d'affichage écoulé dans l'hôte et exécutez le nombre nécessaire de pas fixes. La fréquence du rendu ne doit pas changer la séquence des pas de simulation. Un pas nul, négatif, infini ou NaN est ignoré, par le monde comme par chaque système.

`PhysicsWorldConfig::solver` règle les sous-pas, itérations de vitesse, relaxation, fréquence de contact et amortissement. Le solveur TGS Soft intègre les vitesses, réutilise les impulsions précédentes, résout les impulsions normales et le frottement de Coulomb, puis intègre les positions et relaxe le biais résiduel. Davantage d'itérations augmente le coût CPU.

## Déterminisme {#determinism}

Gardez `CYPHYS_DETERMINISTIC=ON`. La compilation utilise `/fp:strict` avec MSVC ou `-fno-fast-math -ffp-contract=off` avec GCC/Clang. Ne remplacez pas ces réglages par des options fast-math.

Rejouez le même ordre de création, le même pas et les mêmes entrées. `stateHash64()` calcule un hash de l'état des corps actifs ; pour revenir à un instant, [sauvegardez l'état](#saves). Comparez les mêmes frames et réglages de compilation. Les régressions sur les threads et SIMD/Scalar n'établissent pas la parité entre tous les compilateurs, architectures CPU ou systèmes de jeu externes.

## Sauvegarder et restaurer un état {#saves}

`PhysicsWorld::saveState` écrit tout ce dont dépendent les pas suivants : corps, sommeil, emplacements libres, paires, impulsions dont partent les contacts, événements de contact en cours. Après `restoreState`, la simulation continue exactement comme elle l'avait fait, au bit près, dans le même monde ou dans un autre, quel que soit le nombre de threads : un jeu en réseau peut revenir en arrière et rejouer ses derniers pas, un jeu peut sauvegarder et recharger. `JointManager`, `VehicleController`, `CharacterController`, `XpbdSoftBody`, `Ragdoll`, `SkeletalPhysicsInstance`, `FractureCluster` et `LocalPhysicsGrid` ont les deux mêmes fonctions. Restaurez dans l'ordre de la sauvegarde.

```cpp
cyphys::SavedState state;
cyphys::StateWriter out(state);
world.saveState(out);
joints.saveState(out);
car.saveState(out);

cyphys::StateReader in(state);
if (!world.restoreState(in) || !joints.restoreState(in) || !car.restoreState(in)) {
    // refusé : état coupé, abîmé ou d'une autre version
}
```

- Les réglages ne sont pas sauvegardés : restaurez dans des objets créés avec les mêmes (réglages du solveur, mêmes roues, mêmes os). L'écouteur de contacts et les hooks de pas restent en place.
- Les objets qui possèdent des corps ou des articulations et qui ont été créés après la sauvegarde (ragdoll, squelette, amas de fragments) doivent être détruits **avant** de restaurer le monde : leurs identifiants seront donnés à d'autres corps. Un objet détruit depuis la sauvegarde doit d'abord être reconstruit, puis restauré.
- `SavedState` garde les formes par pointeur. Pour l'écrire dans un fichier, écrivez `bytes`, puis ce qui désigne dans votre jeu chaque forme de `shapes`, dans l'ordre ; remplissez `shapes` dans le même ordre à la lecture. Les octets peuvent venir du réseau : un état qui ne convient pas est refusé et ne change rien.
- Un maillage déformé sur place n'est pas dans l'état : rendez-lui sa forme, puis restaurez le monde.

Deux simulations égales ont des octets égaux : les comparer révèle une désynchronisation que `stateHash64()` ne montrerait que plus tard. Revenir coûte ce qui a changé : avec 20 000 corps statiques et 100 en mouvement, environ 0,4 ms pour sauvegarder (6 Mo) et 1 ms pour revenir.

## Opérations publiques {#api}

| Opération | Rôle |
| --- | --- |
| `getBodyTransform`, `setBodyTransform` | Lire ou remplacer une transformation globale. |
| `setBodyLinearVelocity`, `setBodyAngularVelocity` | Définir les vitesses. |
| `applyForce`, `applyTorque` | Ajouter une force ou un couple continu. |
| `applyImpulse`, `applyImpulseAtPoint` | Appliquer une impulsion. |
| `wakeBody`, `isBodySleeping` | Contrôler ou consulter l'état de sommeil. |
| `saveState`, `restoreState` | [Sauvegarder un état et y revenir](#saves). |
| `queries()` | Accéder aux [requêtes de scène](doc:queries). |
