---
id: overview
title: Cyphys
description: Choisir un parcours avec le moteur physique C++20.
section: Manuel
order: 0
sourceRevision: 1
---

Cyphys 0.1.0 est une bibliothèque physique 3D autonome en C++20 pour les jeux, moteurs et outils. Runtime et Cook utilisent uniquement la bibliothèque standard C++. Le rendu reste à la charge de l'application hôte.

## Commencer {#start}

1. [Compiler et exécuter une première scène](doc:quickstart).
2. [Lier Cyphys à votre application](doc:integration).
3. [Contrôler les corps et la simulation](doc:simulation).
4. [Interroger les collisions et la visibilité](doc:queries).

Pour les intérieurs mobiles, consultez les [grands mondes et grilles locales](doc:worlds). Ajoutez des [personnages, véhicules et autres systèmes](doc:systems) selon vos besoins. Préparez les ressources avec la [cuisson et la sérialisation](doc:cooking), ou utilisez l'[outil en ligne de commande](doc:cli).

## Composants {#components}

| Cible | Rôle |
| --- | --- |
| `Cyphys::Runtime` | Mondes physiques, requêtes de collision, solveur, articulations et systèmes de jeu. |
| `Cyphys::Cook` | Préparation des formes, construction des BVH et codec `.cyphys` ; lie Runtime. |
| `Cyphys::Cyphys` | Cible regroupant Runtime et Cook. |
| `Cyphys::CyprismeBridge` | Pont optionnel nécessitant un paquet Cyprisme installé séparément. |

La CLI est compilée par défaut. Les tests, exemples, mesures et le pont Cyprisme sont activés sur demande. Aucun plugin Unreal n'est inclus. CMake refuse explicitement ARM64EC.

## Licence et périmètre {#license}

Cyphys est sous licence MIT, Copyright © 2026 MrMybal CyberAlien. Le lecteur utilise CyDoc 0.2.0 sous sa propre licence MIT et avec ses notices. Node.js sert uniquement à régénérer la documentation.

Windows x64 est le parcours exercé localement. Les autres cibles nécessitent une validation sur les appareils concernés. Le déterminisme suppose une compilation flottante stricte et des entrées contrôlées ; consultez la [simulation](doc:simulation#determinism). En cas de difficulté, commencez par le [dépannage](doc:troubleshooting).
