---
id: troubleshooting
title: Dépannage
description: Résoudre les problèmes de configuration, collision et simulation.
section: Manuel
order: 90
parent: overview
sourceRevision: 1
---

## CMake ne trouve pas un paquet {#cmake}

Si `find_package(Cyphys)` échoue, vérifiez l'exécution de `cmake --install` et que `CMAKE_PREFIX_PATH` désigne le préfixe d'installation, pas son dossier `include`. Il doit contenir `lib/cmake/Cyphys/CyphysConfig.cmake` (ou le dossier choisi par votre chaîne d'outils).

Si le pont ne trouve pas Cyprisme, installez son paquet CMake compatible et définissez `CYPRISME_PREFIX` avant d'utiliser le préréglage du pont. Les préréglages autonomes n'en ont pas besoin. Utilisez des bibliothèques Debug/Release correspondantes et des réglages de compilateur/runtime compatibles.

## Un corps traverse le sol ou un rayon manque sa cible {#collision}

Vérifiez la forme et l'identifiant du corps. Contrôlez unités, transformations, masques de canaux et complexité de requête. Utilisez une direction normalisée et une distance positive. Visibility nécessite une géométrie adaptée et un callback alpha qui accepte l'échantillon attendu.

Activez le CCD pour les corps rapides et utilisez un pas fixe. `BoxShape` prend des demi-étendues. Dessinez les formes avec `IDebugRenderer` pour comparer physique et rendu.

## Les états rejoués divergent {#determinism}

Comparez numéro de frame, pas fixe, ordre de création, forces externes et ordre des mises à jour. Recompilez avec `CYPHYS_DETERMINISTIC=ON` et retirez les options fast-math de l'hôte. Un système de tâches injecté doit attendre la fin des travaux et fournir des indices de travailleur valides.

La parité universelle entre architectures ou compilateurs n'est pas garantie. Utilisez une petite scène et la [comparaison CLI](doc:cli#scenes) pour isoler la différence.

## Le manuel ne s'ouvre pas {#manual}

Gardez `Documentation.html` à côté du dossier `DocData/` complet. Ouvrez le HTML après téléchargement ou clonage du dépôt ; une page de fichier GitHub affiche les sources au lieu d'exécuter le lecteur. Des scripts ou styles absents indiquent souvent une copie incomplète.

Utilisez le sélecteur de langue pour l'anglais/français et Ctrl+K pour rechercher. Signalez les problèmes reproductibles du produit sur le [suivi Cyphys](https://github.com/MrMybal/Cyphys/issues).
