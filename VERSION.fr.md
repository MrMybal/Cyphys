# Cyphys 0.1.0

Version des sources : **0.1.0**. Aucun statut Alpha, Beta ou Stable n'est établi pour cette version.

## Disponible dans les sources

- Cibles C++20 autonomes Runtime et Cook, CLI, exemples et exports de paquet CMake.
- Corps rigides, formes et requêtes de collision, solveur TGS Soft, CCD et articulations.
- Coordonnées de grands mondes, grilles locales mobiles et sélection SIMD à l'exécution.
- Systèmes de personnage, ragdoll, véhicule, tissus/cordes XPBD et fragmentation.
- Intégration optionnelle avec Cyprisme et manuel bilingue hors ligne généré avec CyDoc 0.2.0.

## Limites connues

- Windows x64 est la cible exercée localement. D'autres parcours de compilation existent ; cette documentation ne certifie pas l'exécution sous Linux, macOS ou Android.
- Le déterminisme dépend des options flottantes strictes, d'entrées de scène identiques et d'un pas de temps fixe. La parité entre architectures ou compilateurs n'est pas promise.
- CMake refuse explicitement ARM64EC. Aucun plugin Unreal n'est livré dans ce dépôt.
- Le pont Cyprisme nécessite un paquet Cyprisme compatible installé séparément.
- Ces notes ne contiennent pas de liste détaillée de bugs. Consulter le [suivi des problèmes](https://github.com/MrMybal/Cyphys/issues) pour les signalements.
