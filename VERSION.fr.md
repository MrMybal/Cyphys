# Cyphys 0.3.1

Version des sources : **0.3.1**. Aucun statut Alpha, Beta ou Stable n'est établi pour cette version.

## Disponible dans les sources

- Cibles C++20 autonomes Runtime et Cook, CLI, exemples et exports de paquet CMake.
- Corps rigides, formes et requêtes de collision, solveur TGS Soft, CCD et articulations.
- Coordonnées de grands mondes, grilles locales mobiles et sélection SIMD à l'exécution.
- Systèmes de personnage, ragdoll, véhicule, tissus/cordes XPBD et fragmentation.
- Intégration optionnelle avec Cyprisme et manuel bilingue hors ligne généré avec CyDoc 0.2.0.

## Changements de la 0.3.1 : correctif d'installation

- Le `cyphys_cli` installé dans le préfixe Linux de la 0.3.0 construit avec le CySkalyr partagé ne démarrait pas : il n'avait aucun chemin d'exécution, et ne trouvait ni la bibliothèque de CySkalyr ni les copies installées à côté de lui. Les installations avaient été annoncées comme vérifiées ; pour la 0.3.0, cette vérification construisait et lançait un consommateur des bibliothèques contre chaque préfixe, mais ne lançait pas l'outil installé, et l'échec est passé inaperçu. Il trouve désormais `libcyskalyr` et `libcysokl` dans leurs propres préfixes par son chemin d'exécution, et le préfixe Linux n'en contient plus de copie.
- Sous Windows, des copies de `cyskalyr.dll` et `cysokl.dll` restent à côté de `cyphys_cli.exe`. Ne mettez jamais ce `bin/` dans le `PATH` d'une application (voir `docs/ConsumerHandoff.md`).
- `cyphys_cli --version` affiche la version. `scripts/validate.py` vérifie chaque installation : la version annoncée à CMake, l'outil installé, et `ldd` sous Linux.
- Rien d'autre ne change : les bibliothèques, leur API et leurs résultats sont ceux de la 0.3.0.

## Changements de la 0.3.0 : plus de maths par lots propres

- Nécessite CySkalyr 0.10 (`find_package(CySkalyr 0.10)`). Les poses d'une grille mobile et la pose de liaison d'un squelette sont composées avec les fonctions de repère de CySkalyr (`repère * pose`, `relativeToFrame`), dont la rotation en f64 garde `LocalPhysicsGrid::localToWorld` et `worldToLocal` inverses l'un de l'autre loin du centre de la grille.
- Les fonctions par lots publiques de `cyphys/core/Cpu.h` sont retirées : `cyphys::simd::mulAddFloat`, `dotFloat`, `intersectRayAabb4` et `intersectRayAabb8`. Utilisez les noyaux par lots de CySkalyr (`cyskalyr/batch/Kernels.h`), comme `intersectAabbs`. La détection du processeur (`CpuBackend`, `detectCpuFeatures`, `resolveBackend`, `backendName`) reste.
- En interne, la bibliothèque de maths de Cyphys n'existe plus et les traitements par lots utilisent les noyaux de CySkalyr ; Cyphys garde un seul noyau à lui, le test de recouvrement de 8 boîtes d'un nœud BVH8 là où l'AVX2 tourne. Les résultats ne changent pas.

## Changements de la 0.2.0 : la base commune de Cyngine

- Construit sur CySokl 0.2 et CySkalyr 0.9 (`find_package(CySkalyr 0.9)`), en statique ou en partagé, et sur Cyprisme 0.4 pour le pont.
- Repère et unité de Cyngine : +X avant, +Y droite, +Z haut (main gauche), 1 unité = 1 cm. La gravité vaut (0, 0, -981) ; forces en kg·cm/s², inertie en kg·cm², densités en kg/cm³ (`cyphys/core/Units.h`).
- L'API publique utilise les types de CySkalyr : `cyskalyr::Vec3`, `DVec3`, `Quat`, `Mat3`, `Mat4`, `Aabb`, `DAabb`, `RigidTransform` (repères locaux) et `WorldRigidTransform` (poses du monde : translation f64, rotation f32). Les types de maths propres à Cyphys et les en-têtes `cyphys/math/` sont supprimés, ainsi qu'`IslandFrame` (devenu `Island::origin`, `XpbdSoftBody::origin()`) et `SectorCoord` (`lwc/Sectors.h` de CySkalyr).
- Format `.cyphys` version 2. Les fichiers de version 1 (Y haut, mètres) sont refusés avec `UnsupportedVersion` : il faut les recuire.

## Changements antérieurs de comportement et d'API

- `readSnapshot()` est un triple tampon à consommateur unique, publié une fois par `step()` ; `createBody` ne publie plus.
- Les événements de contact sont émis une fois par paire de corps ; `onContactRemoved` reçoit la paire ; `normalImpulse` est l'impulsion cumulée sur les sous-pas et `approachSpeed` est mesurée avant la résolution.
- Les corps respectent le centre de masse de leur forme ; restitution, relâchement du frottement, contacts spéculatifs et articulations souples (`stiffnessHertz`, `dampingRatio`) suivent la sémantique de Box2D v3.
- `JointDesc::collideConnected = false` désactive désormais les collisions entre les corps reliés (`PhysicsWorld::addCollisionExclusion`), jusqu'à la destruction ou la rupture de l'articulation.
- Les callbacks de `SubstepConstraintHooks` reçoivent un `IslandSolveContext`. Les raycasts sur compound indiquent l'enfant dans `childIndex` et conservent le triangle ou la face dans `subIndex`. Les callbacks de requête maillage, heightfield et broad-phase prennent un `FunctionRef`.
- Les véhicules acceptent `throttle` dans [-1, 1] (marche arrière). Les os squelettiques cinématiques sont pilotés uniquement par vitesse. Ragdolls et assets squelettiques ne bloquent plus leur propre canal ; deux personnages différents entrent en collision.
- Les raycasts et les balayages de forme ignorent les corps trigger (`BodyDesc::isTrigger` ou `ShapeFlag_Trigger`) sauf si `QueryFilter::includeTriggers` est activé ; les requêtes d'overlap les signalent toujours. `QueryFilter::ignoreFn` écarte des corps dans la requête, et `SceneQueries::queryAabb` est la requête broad-phase verrouillée.
- Un consommateur d'un build déterministe ne peut pas compiler avec `/fp:fast` ou `-ffast-math` (erreur de compilation).

## Limites connues

- Windows x64 est la cible exercée localement. D'autres parcours de compilation existent ; cette documentation ne certifie pas l'exécution sous Linux, macOS ou Android.
- Le déterminisme dépend des options flottantes strictes, d'entrées de scène identiques et d'un pas de temps fixe. La parité entre architectures ou compilateurs n'est pas promise.
- CMake refuse explicitement ARM64EC. Aucun plugin Unreal n'est livré dans ce dépôt.
- Le pont Cyprisme nécessite un paquet Cyprisme compatible installé séparément.
- Ces notes ne contiennent pas de liste détaillée de bugs. Consulter le [suivi des problèmes](https://github.com/MrMybal/Cyphys/issues) pour les signalements.
