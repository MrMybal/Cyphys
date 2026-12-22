---
id: cooking
title: Préparer et stocker les formes
description: Préparer les collisions convexes et maillées, puis les sérialiser.
section: Manuel
order: 70
parent: overview
sourceRevision: 3
---

## Choisir une forme {#shapes}

Utilisez les primitives pour une collision simple peu coûteuse. La cuisson convexe construit des enveloppes et décompositions composées. La cuisson des maillages construit les accélérateurs BVH4/BVH8 et les informations d'arêtes actives pour les collisions détaillées et les requêtes. Les champs de hauteur servent aux terrains.

Liez `Cyphys::Cook` ou `Cyphys::Cyphys`. Les points d'entrée publics sont dans `cyphys/cook/ConvexCooker.h`, `cyphys/cook/BvhCooker.h` et `cyphys/cook/BinaryCodec.h`. Fournissez une géométrie en centimètres avec +Z vers le haut, des indices valides et les données de matériau/UV nécessaires aux requêtes.

## Terrain avec trous et matériaux {#terrain}

Une `HeightFieldShape` prend une grille de hauteurs et, si vous le donnez, un emplacement de matériau par cellule. `HeightFieldShape::kHole` à la place d'un emplacement retire la cellule : corps, personnages, tissus et requêtes passent au travers, vers une grotte ou une cave faite d'autres formes. Le bord de l'ouverture suit les cellules entières.

```cpp
std::vector<uint16_t> cells((width - 1) * (height - 1), grass);   // la cellule (x, y) est en y * (width - 1) + x
cells[y * (width - 1) + x] = cyphys::HeightFieldShape::kHole;     // l'entrée de la grotte
auto terrain = std::make_shared<cyphys::HeightFieldShape>(width, height, 100.0f, 100.0f, heights, cells);
```

`RaycastHit::materialSlotId`, `ShapeCastHit::materialSlotId` et `CharacterController::groundMaterialSlot()` donnent l'emplacement de ce qui est touché, pour les pas ou les impacts : votre jeu dit ce qu'est chaque emplacement. Les emplacements ne changent pas le frottement, qui est celui du corps.

## Sérialiser une forme {#codec}

Après inclusion de l'en-tête global :

```cpp
std::vector<uint8_t> bytes;
const cyphys::SphereShape sphere(50.0f); // rayon, cm
const auto status = cyphys::cook::serializeShape(sphere, bytes);
if (status.ok()) {
    const auto loaded = cyphys::cook::deserializeShape(bytes);
    if (loaded.ok()) {
        const auto shape = loaded.value;
        (void)shape;
    }
}
```

`Status` contient un code et un message ; `Result<T>` contient un statut et une valeur. Vérifiez `ok()` avant d'utiliser un résultat. Les entrées/sorties de fichier autour du vecteur d'octets restent à la charge de l'appelant, ou utilisez [la CLI](doc:cli).

Le conteneur `.cyphys` est en petit-boutiste, avec la signature `0x48505943`, sa version de format (`3`, ou `4` avec un terrain qui a des trous ou des matériaux), les données de forme et un hash d'intégrité 64 bits. Le décodeur contrôle signature, version et somme de contrôle, et lit les versions 2 à 4 ; un fichier en version 1 (Y haut, mètres, Cyphys 0.1) est refusé avec `UnsupportedVersion` et doit être recuit. La version du format diffère de celle de la bibliothèque ; le hash n'est pas une authentification cryptographique.

## Blocs utilisateur Cyprisme {#bridge}

Le pont optionnel prépare les formes Simple, Complex et Visibility depuis une ressource Cyprisme. Il stocke les formes sérialisées dans les blocs utilisateur `CPHS`, `CPHC` et `CPHV`. Un consommateur peut les charger sans décoder les pages de rendu si les options de lecture Cyprisme incluent ces blocs.

Configurez et liez d'abord [le pont](doc:integration#bridge). Incluez son en-tête explicitement ; il n'est pas une dépendance obligatoire du moteur. `cookAssetPhysics` retourne l'ensemble des formes préparées et peut réutiliser les données précalculées disponibles.
