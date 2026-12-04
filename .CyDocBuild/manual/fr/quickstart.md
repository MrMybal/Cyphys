---
id: quickstart
title: Compiler et exécuter
description: Compiler la bibliothèque et lancer une première simulation.
section: Manuel
order: 10
parent: overview
sourceRevision: 4
---

## Prérequis {#requirements}

Utilisez CMake 3.24 ou ultérieur et un compilateur C++20. Les préréglages Windows nécessitent Visual Studio 2022 avec les outils C++. Exécutez les commandes à la racine du dépôt avec CMake dans le PATH. Runtime et Cook ne téléchargent aucune dépendance tierce à la configuration ; ils trouvent CySokl 0.3.1 et CySkalyr 0.11.1 par `CMAKE_PREFIX_PATH`, par défaut dans les dépôts voisins `CySokl/build/install` et `CySkalyr/build/install`.

## Compiler sous Windows {#build}

```sh
cmake --preset windows-x64-tests
cmake --build --preset windows-x64-tests --parallel
ctest --test-dir build/windows-x64-tests -C Release --output-on-failure
```

Les exécutables se trouvent dans `build/windows-x64-tests/Release/`. Lancez `cyphys_cli` dans ce dossier sans argument pour afficher les commandes.

Avec Ninja et un compilateur compatible, utilisez `portable-tests` pour la configuration et la compilation, puis `ctest --test-dir build/portable-tests --output-on-failure`. Ce parcours ne signifie pas que toutes les plateformes hôtes ont été exercées.

## Première scène {#first-scene}

Liez ce programme à `Cyphys::Cyphys` selon le guide d'[intégration](doc:integration). Il laisse tomber une sphère sur un sol statique et affiche sa hauteur finale.

```cpp
#include <cyphys/Cyphys.h>
#include <iostream>
#include <memory>

int main() {
    cyphys::PhysicsWorldConfig config;
    config.workerThreads = 1;
    cyphys::PhysicsWorld world(config);
    cyphys::BodyDesc floor;
    floor.motionType = cyphys::MotionType::Static;
    floor.shape = std::make_shared<cyphys::BoxShape>(cyskalyr::Vec3{1000, 1000, 100}); // half extents, cm
    floor.transform.translation = {0, 0, -100};
    (void)world.createBody(floor);
    cyphys::BodyDesc sphere;
    sphere.shape = std::make_shared<cyphys::SphereShape>(50.0f);
    sphere.transform.translation = {0, 0, 300};
    const auto id = world.createBody(sphere);
    for (int frame = 0; frame < 300; ++frame) world.step(1.0f / 60.0f);
    std::cout << world.getBodyTransform(id).translation.z << '\n';
}
```

La sphère (rayon 50 cm) doit se stabiliser avec son centre à environ 50 cm au-dessus du sol. Les longueurs sont en centimètres et +Z pointe vers le haut ; voir [repère, unités et types](doc:overview#units).

## Exemples {#examples}

Reconfigurez avec `-DCYPHYS_BUILD_EXAMPLES=ON`, puis compilez. Les exemples illustrent l'empilement et le déterminisme, les requêtes Simple/Complex/Visibility, les grilles locales mobiles, ainsi que les ragdolls et véhicules. Poursuivez avec le [contrôle de la simulation](doc:simulation).
