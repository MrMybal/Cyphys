---
id: quickstart
title: Compiler et exécuter
description: Compiler la bibliothèque et lancer une première simulation.
section: Manuel
order: 10
parent: overview
sourceRevision: 1
---

## Prérequis {#requirements}

Utilisez CMake 3.24 ou ultérieur et un compilateur C++20. Les préréglages Windows nécessitent Visual Studio 2022 avec les outils C++. Exécutez les commandes à la racine du dépôt avec CMake dans le PATH. Runtime et Cook ne téléchargent aucune dépendance tierce à la configuration.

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
    floor.shape = std::make_shared<cyphys::BoxShape>(cyphys::Vec3{10, 1, 10});
    floor.transform.position = {0, -1, 0};
    (void)world.createBody(floor);
    cyphys::BodyDesc sphere;
    sphere.shape = std::make_shared<cyphys::SphereShape>(0.5f);
    sphere.transform.position = {0, 3, 0};
    const auto id = world.createBody(sphere);
    for (int frame = 0; frame < 300; ++frame) world.step(1.0f / 60.0f);
    std::cout << world.getBodyTransform(id).position.y << '\n';
}
```

La sphère doit se stabiliser avec son centre à environ 0,5 mètre. Utilisez des mètres, des secondes et des unités de masse cohérentes dans toute la scène.

## Exemples {#examples}

Reconfigurez avec `-DCYPHYS_BUILD_EXAMPLES=ON`, puis compilez. Les exemples illustrent l'empilement et le déterminisme, les requêtes Simple/Complex/Visibility, les grilles locales mobiles, ainsi que les ragdolls et véhicules. Poursuivez avec le [contrôle de la simulation](doc:simulation).
