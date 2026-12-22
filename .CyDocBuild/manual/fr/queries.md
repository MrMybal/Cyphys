---
id: queries
title: Requêtes de collision et de visibilité
description: Choisir la complexité des formes, les filtres et les résultats.
section: Manuel
order: 40
parent: simulation
sourceRevision: 1
---

## Choisir la géométrie {#complexity}

Un corps peut fournir trois formes. Définissez explicitement `QueryFilter::complexity` :

| Valeur | Géométrie et usage |
| --- | --- |
| `QueryComplexity::Simple` | Primitives, formes convexes ou composées pour le jeu. |
| `QueryComplexity::Complex` | Maillage triangulé détaillé pour les requêtes précises. |
| `QueryComplexity::Visibility` | Géométrie de visibilité avec indices de matériau et test alpha UV optionnel. |

Fournissez les formes correspondantes dans `BodyDesc`. Les canaux et masques de blocage/chevauchement déterminent les interactions admissibles. Utilisez `ignoreBody` pour exclure le corps de l'acteur et `layerMask` pour limiter les couches de phase large.

## Lancer un rayon {#raycast}

Cet extrait suppose un `PhysicsWorld world` existant :

```cpp
cyphys::QueryFilter filter;
filter.complexity = cyphys::QueryComplexity::Simple;
cyphys::RaycastHit hit;
if (world.queries().raycast({0, 10, 0}, {0, -1, 0}, 100.0f, filter, hit)) {
    const cyphys::BodyId body = hit.bodyId;
    (void)body;
}
```

Utilisez une direction normalisée et une distance maximale positive. En cas de succès, lisez `position`, `normal`, `distance`, `subIndex`, `materialSlotId`, `uvU` et `uvV` dans `RaycastHit`. `raycastAll` écrit plusieurs impacts dans un vecteur fourni par l'appelant.

## Balayages, chevauchements et alpha {#other}

`shapeCast` balaie une forme et sa transformation initiale dans une direction ; son résultat contient une fraction. `overlap` collecte les corps qui intersectent une forme de requête à une transformation donnée. La forme balayée est convexe, ou composée de formes convexes ; celle d'un recouvrement peut être de toute sorte. Les maillages et les champs de hauteurs sont des surfaces : un objet à l'intérieur d'un maillage fermé ne le touche pas.

Pour Visibility, `AlphaTestCallback` reçoit l'identifiant du corps, l'indice du triangle, le matériau et les UV. Retournez si l'échantillon doit être considéré opaque. L'hôte fournit l'accès aux textures et matériaux ; Cyphys n'importe pas les en-têtes d'une API graphique et n'échantillonne pas lui-même les textures du rendu.

Préparez les maillages avec [le système de cuisson](doc:cooking) pour construire les BVH et les indicateurs d'arêtes actives. Ceux-ci réduisent les contacts parasites sur les raccords triangulés. L'exemple `SimpleComplexVisibilityQueries` illustre les trois catégories.
