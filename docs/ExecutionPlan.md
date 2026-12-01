# Cyphys — Plan d'Architecture & Spécification Complète

> **Note (0.2.0).** Ce plan décrit la conception d'origine. Depuis la 0.2.0, Cyphys est construit sur la base commune de Cyngine : les maths sont celles de CySkalyr (les en-têtes `math/` et les noyaux de `src/simd/` décrits plus bas n'existent plus, sauf le test de recouvrement de 8 boîtes en AVX2), le repère est +X avant, +Y droite, +Z haut et l'unité le centimètre. Voir `ConsumerHandoff.md` et `VERSION.fr.md`.

> **Document de référence & brief d'implémentation** destiné à guider le développement complet de **Cyphys** dans son dépôt dédié, aligné sur les standards d'ingénierie de **`CyDSP`**, **`Cyprisme`** et **`Cyveyl`**.
>
> **Indépendance & Séquencement** : `Cyphys` est une librairie **100 % standalone** qui peut démarrer **immédiatement** (elle ne dépend pas de `Cyveyl`, et le pont `Cyphys::CyprismeBridge` est optionnel et activable dès que `Cyprisme` atteint son Jalon 5).

---

## 1. Vision & Positionnement dans l'écosystème Cyngine

**Cyphys** est un moteur physique 3D **C++20 standalone (licence MIT)** conçu de zéro pour le matériel moderne (CPU multi-cœurs, SIMD large **AVX2 / AVX-512 / NEON**, Data-Oriented Design), les **très grands mondes (LWC `double`)** et le **déterminisme PC**.

* **Objectif double** :
  1. Être le cœur physique natif de **Cyngine** (relié à `Cyprisme` pour l'extraction de géométrie collision/visibilité, à `Cyveyl` pour les snapshots lock-free de transforms, et à `CyDSP` pour les événements d'impact/audio physique).
  2. Offrir une architecture proprement découpée (*Simple Collision*, *Complex Collision*, *Visibility/Trace Channels*, *Ragdolls*, *Vehicles*, *Cloth/XPBD*, *Destruction*) permettant à terme de **remplacer ou coexister avec Unreal Chaos** via un plugin dédié (`CyphysUE`) sans jamais polluer le cœur C++.
* **Zéro dépendance graphique** : aucun header Vulkan, DX12, Metal, ImGui ou Unreal dans `Cyphys`.

---

## 2. Standards d'ingénierie (alignés sur `CyDSP` & `Cyprisme`)

* **Langage & Build** : CMake **3.24+**, **C++20**, bibliothèques statiques portables exportées via `find_package(Cyphys CONFIG REQUIRED)`.
* **Plateformes cibles** : Windows x64, Linux x64, macOS (ARM64/x64), Android ARM64.
* **Zéro dépendance externe lourde** : le cœur `Cyphys::Runtime` et `Cyphys::Cook` n'a **aucune dépendance tierce obligatoire** (zéro téléchargement au configure CMake).
* **Portabilité SIMD** :
  * **Interdiction** de `-march=native` global.
  * **Dispatch runtime** inspiré de `cydsp/core/Cpu.h` (`automatic`, `scalar`, `sse2`, `avx2`, `avx512`, `neon`, `sve`) avec unités de traduction dédiées dans `src/simd/`.
  * Parité stricte testée entre chaque backend SIMD et `scalar`.
* **Déterminisme (PC par défaut, extensible cross-platform)** :
  * **Interdiction** de `-ffast-math` / `/fp:fast`.
  * Option `CYPHYS_DETERMINISTIC` (ON par défaut) : IEEE-754 strict (`/fp:precise`, `-ffp-contract=off`), pas d'instructions approximées (`rcp`/`rsqrt`), **tri déterministe** des paires de broad-phase, des contacts, des contraintes et des îlots.
  * Garantie testée en CI : **résultat identique au bit près** entre une exécution 1 thread et une exécution N threads sur le même PC x86-64.
* **Zéro allocation sur la boucle de simulation (`step`)** :
  * Utilisation exclusive d'allocateurs linéaires par frame (`FrameAllocator`) et de pools SoA préalloués.
* **Validation opt-in** : `CYPHYS_BUILD_TESTS`, `CYPHYS_BUILD_MEASUREMENTS`, `CYPHYS_SANITIZE_ADDRESS` (OFF par défaut).
* **Licence** : MIT, Copyright © 2026 MrMybal CyberAlien.

---

## 3. Architecture des Cibles CMake & Arborescence

### 3.1 Cibles exportées
| Cible CMake | Rôle | Dépendances |
| --- | --- | --- |
| `Cyphys::Runtime` | Simulation 3D complète (SoA, Job System, Broad-phase DBVT, GJK/EPA/SAT, Solveur TGS Soft + XPBD, CCD, Joints, Queries Simple/Complex/Visibility, Character, Vehicles, Ragdolls, lecture `.cyphys`). | Aucune (STL C++20 uniquement) |
| `Cyphys::Cook` | Cooking de formes de collision : BVH4/BVH8 SAH pour `TriangleMeshShape`, Quickhull 3D déterministe + décomposition convexe, calcul exact volume/inertie, écriture `.cyphys`. | `Cyphys::Runtime` |
| `Cyphys::CyprismeBridge` *(opt-in)* | Pont direct vers `Cyprisme::Runtime` : lit `extractCollisionSource` & `extractVisibilityGeometry`, cuisine les formes `Cyphys`, et peut lire/écrire dans les `UserChunks` de `.cyprisme`. | `Cyphys::Cook`, `Cyprisme::Runtime` |
| `Cyphys::Cyphys` | Cible complète regroupant `Runtime` + `Cook`. | — |
| `cyphys_cli` *(opt-in)* | Outil CLI : `cook`, `inspect`, `bench`, `verify-determinism`. | `Cyphys::Cyphys` |

### 3.2 Arborescence du dépôt
```text
Cyphys/
├── CMakeLists.txt
├── CMakePresets.json
├── LICENSE
├── README.md
├── README.fr.md
├── VERSION.md
├── .clang-format
├── .gitignore
├── cmake/
│   ├── CyphysConfig.cmake.in
│   ├── SimdTargets.cmake
│   └── toolchains/
├── docs/
│   ├── Architecture.md
│   ├── Determinism.md                 # Règles IEEE-754, tri déterministe, SIMD & multi-thread
│   ├── SolverDesign.md                # TGS Soft, substepping, warm-starting, XPBD
│   ├── LargeWorlds.md                 # LWC double, îlots centrés float32, Local Physics Grids
│   ├── CollisionAndVisibility.md      # Simple vs Complex, Visibility Channels, Unreal mapping
│   ├── BinaryFormat.md                # Format .cyphys & intégration UserChunk .cyprisme
│   └── Validation.md
├── include/
│   └── cyphys/
│       ├── Cyphys.h                   # Umbrella header
│       ├── core/
│       │   ├── Cpu.h                  # Détection & dispatch SIMD (scalar/sse2/avx2/avx512/neon/sve)
│       │   ├── FrameAllocator.h       # Allocateur linéaire par frame + pools par thread
│       │   ├── Hash.h                 # Hash 64-bit déterministe (vérification d'état monde)
│       │   ├── JobSystem.h            # Interface IJobSystem + WorkStealingJobSystem par défaut
│       │   ├── Status.h
│       │   ├── Types.h                # Handles générationnels (BodyId, ShapeId, ConstraintId)
│       │   └── Version.h
│       ├── math/
│       │   ├── DeterminismMath.h      # Primitives IEEE-754 strictes & fonctions portables
│       │   ├── Lwc.h                  # WorldPos (double3), SectorCoord, îlot-relatif float3
│       │   ├── Quat.h
│       │   ├── Vectors.h              # Vec3, Vec4, Mat3, Mat4, Transform, InertiaTensor
│       │   └── Bounds.h               # Aabb3f, Aabb3d
│       ├── collision/
│       │   ├── Channels.h             # CollisionLayer, CollisionMask, QueryType (Simple/Complex/Visibility)
│       │   ├── Shape.h                # Interface base + ShapeFlags
│       │   ├── Primitives.h           # Sphere, Box, Capsule, Cylinder
│       │   ├── ConvexHullShape.h      # Sommets, faces, demi-arêtes, volume, inertie
│       │   ├── CompoundShape.h        # Hiérarchie de formes simples / multi-hull
│       │   ├── TriangleMeshShape.h    # BVH4/BVH8 SAH SIMD + active edge flags (anti-ghost)
│       │   ├── HeightFieldShape.h     # Terrains haute densité / planétaires
│       │   ├── BroadPhase.h           # Multi-Layer DBVT (Static vs Dynamic) LWC double
│       │   ├── NarrowPhase.h          # Analytique + GJK/EPA + Manifold Clipping + Ghost Edge Filter
│       │   └── SceneQueries.h         # Raycast, ShapeCast, Overlap (Simple / Complex / Visibility)
│       ├── dynamics/
│       │   ├── Body.h                 # BodyDesc, MotionType (Static/Kinematic/Dynamic), Material
│       │   ├── BodyStorage.h          # Stockage SoA + ReadSnapshot lock-free pour Cyveyl
│       │   ├── IslandBuilder.h        # Union-Find parallèle déterministe + Sleep
│       │   ├── Solver.h               # TGS Soft (substepping, warm-start, restitution/friction)
│       │   ├── Ccd.h                  # Speculative contacts + TOI linear/angular cast
│       │   ├── ContactListener.h      # Événements d'impact (impulsion, vélocité -> CyDSP / VFX)
│       │   └── LocalPhysicsGrid.h     # Repères physiques mobiles imbriqués (vaisseaux/ascenseurs)
│       ├── constraints/
│       │   ├── Constraint.h           # Base + seuils breakForce / breakTorque
│       │   └── Joints.h               # Fixed, Point, Distance, Hinge, Slider, ConeTwist, 6DOF, Motors
│       ├── systems/
│       │   ├── CharacterController.h  # Contrôleur virtuel (pentes, marches, plateformes mobiles)
│       │   ├── Ragdoll.h              # Squelette articulé, motor drive vers pose d'animation
│       │   ├── Vehicle.h              # Suspensions, pneus, transmission, anti-roll
│       │   ├── XpbdSoftBody.h         # Cloth / Soft Bodies / Cordes couplés aux corps rigides
│       │   └── Destruction.h          # Clusters cassables / fracture basée sur graphe de contraintes
│       ├── world/
│       │   └── PhysicsWorld.h         # Façade principale step(dt), stateHash64(), debugDraw()
│       ├── cook/
│       │   ├── BvhCooker.h            # SAH BVH2 -> BVH4/BVH8 SIMD + calcul active edges
│       │   ├── ConvexCooker.h         # Quickhull 3D déterministe + simplification + inertie
│       │   └── BinaryCodec.h          # Lecture/écriture format .cyphys (et UserChunk .cyprisme)
│       ├── bridge/
│       │   └── CyprismeBridge.h       # Pont optionnel vers Cyprisme::Runtime
│       └── debug/
│           └── DebugRenderer.h        # Interface abstraite (lignes/triangles/Aabb -> Cyveyl/Cy3DView)
├── src/
│   ├── core/
│   ├── math/
│   ├── collision/
│   ├── dynamics/
│   ├── constraints/
│   ├── systems/
│   ├── world/
│   ├── cook/
│   ├── bridge/
│   └── simd/                          # Kernels isolés: Scalar.cpp, Avx2.cpp, Avx512.cpp, Neon.cpp
├── cli/
│   └── main.cpp
├── examples/
│   ├── StackingAndDeterminism.cpp
│   ├── LargeWorldSpaceShipGrid.cpp
│   ├── SimpleComplexVisibilityQueries.cpp
│   └── RagdollAndVehicleDemo.cpp
├── tests/
│   ├── Contracts.cpp                  # ABI, alignement SoA, tailles handles, CPU dispatch
│   ├── MathAndLwcRegression.cpp       # LWC 10^8 km, quaternions, inertie, SIMD vs Scalar
│   ├── CollisionRegression.cpp        # Analytique, GJK/EPA, Manifold, anti-ghost edges, BVH4/8
│   ├── StabilityRegression.cpp        # Tours 20 boîtes, ratio masse 1:100, CCD haute vitesse, sleep
│   ├── DeterminismRegression.cpp      # Bit-à-bit 1 thread vs N threads + replay stateHash64()
│   ├── QueriesVisibilityRegression.cpp# Simple vs Complex vs Visibility + AlphaTest hook
│   ├── SystemsRegression.cpp          # Joints, Character, Ragdoll, Vehicle, XPBD Cloth, Destruction
│   └── Measurements.cpp               # Benchmarks 10k corps, raycasts BVH4/8 SIMD, scaling 1..16 cœurs
├── scripts/
│   ├── build.py
│   ├── validate.py
│   ├── verify_simd.py
│   └── build_android.py
└── third_party/
    └── manifest.json                  # Vide par défaut (zéro dépendance cœur)
```

---

## 4. Spécifications Techniques Clés

### 4.1 Stockage Data-Oriented (SoA) & Multithreading Sans Contention
* Toutes les données chaudes des corps sont stockées en **Structure of Arrays (SoA)** alignées sur 64 octets (lignes de cache & registres AVX-512) :
  * `positionsWorld` (`double` SoA : `px[]`, `py[]`, `pz[]`)
  * `rotations` (`float` SoA : `qx[]`, `qy[]`, `qz[]`, `qw[]`)
  * `linearVelocities`, `angularVelocities`, `invMasses`, `invInertiasWorld`, `sleepStates`, `layerIds`.
* **Double-Buffer / Read Snapshot** : à la fin de `step()`, les transforms actifs sont publiés dans un snapshot lisible sans verrou par **Cyveyl** pendant que **Cyphys** calcule la frame suivante.
* **Job System injectable (`IJobSystem`)** : `Cyphys` embarque un `WorkStealingJobSystem` C++20 performant par défaut, mais tout moteur hôte (`Cyngine` ou Unreal `TaskGraph`) peut injecter son propre pool de threads.

### 4.2 Déterminisme PC Bit-à-Bit malgré le Multithreading & le SIMD
Pour garantir `stateHash64(1 thread) == stateHash64(16 threads)` :
1. **Compilation mathématique stricte** : `/fp:precise`, `-fno-fast-math`, `-ffp-contract=off` (pas de FMA implicite imprévisible).
2. **Ordre canonique indépendant des threads** :
   * Les paires issues de la Broad-Phase parallèle sont **triées déterministement** par `(minBodyId, maxBodyId)` avant la Narrow-Phase.
   * Les contacts et contraintes d'un îlot sont triés selon un ordre stable avant le solveur.
   * Les îlots indépendants peuvent tourner dans n'importe quel ordre sur N threads (ils ne partagent aucun corps mutable !).
   * Au sein d'un très gros îlot parallélisé par *graph coloring*, les couleurs sont résolues dans un ordre fixe et déterministe.
3. **Parité SIMD** : les réductions horizontales SIMD respectent un arbre de sommation fixe (identique au chemin de référence déterministe).

### 4.3 Large World Coordinates (LWC) & `LocalPhysicsGrid`
* **Monde global** : `WorldPos` (`double3`) + `SectorCoord` (`int64x3` + `double3` local). Broad-phase en `Aabb3d`.
* **Zéro perte de vitesse SIMD** : au début de chaque îlot, on définit une origine locale `islandOrigin = double3(...)` et on projette tous les corps de l'îlot en `float3` local → GJK/EPA, clipping et solveur TGS tournent **100 % en `float32` SIMD** (AVX2 / AVX-512 / NEON) avec une précision sub-millimétrique, même à 100 millions de km !
* **`LocalPhysicsGrid`** : un vaisseau spatial (ou un train/ascenseur géant) peut posséder son propre repère physique local. Les objets à l'intérieur simulent dans le repère du vaisseau (avec transfert d'accélération inertielle optionnel) et basculent sans couture vers le monde global à la sortie du sas.

### 4.4 Broad-Phase, Narrow-Phase & Élimination des "Ghost Collisions"
* **Broad-Phase Multi-Layer DBVT** : arbres dynamiques séparés (`StaticLayer`, `DynamicLayer`, `QueryOnlyLayer`, `VisibilityLayer`) — ne reconstruit jamais l'arbre statique des décors à chaque frame.
* **Narrow-Phase** :
  * Chemins analytiques dédiés (`Sphere`, `Box`, `Capsule`, `Triangle`) + **GJK/EPA** robuste avec marges convexes + **Sutherland-Hodgman Manifold Clipping** (jusqu'à 4 points persistants avec *Warm Starting*).
  * **Active Edge Flagging (Anti-Ghost Collisions)** : lors du cooking d'un `TriangleMeshShape`, `BvhCooker` précalcule un masque 3 bits par triangle indiquant quelles arêtes sont concaves/coplanaires avec leurs voisins → empêche les corps/véhicules/personnages de "trébucher" sur les coutures internes d'un maillage statique !

### 4.5 Solveur Moderne : **TGS Soft (Substepping)** + **XPBD**
* **TGS Soft (Temporal Gauss-Seidel avec contraintes souples & substepping)** :
  * Intégration de vitesse + résolution séquentielle des impulsions + mise à jour des positions dans chaque sous-étape (`substeps = 2..4`, `velocityIterations = 4..8`, `relaxationIterations = 1..2`).
  * **Soft Constraints** (fréquence & damping physiques façon Box2D v3 / Erin Catto) : stabilité remarquable sur les hautes piles de boîtes, les ragdolls et les ratios de masse extrêmes (`1:100`), sans les explosions de Baumgarte classique.
  * **Friction de Coulomb** (statique + dynamique) couplée à l'impulsion normale + seuil de restitution anti-rebond micro.
* **Extension XPBD** : partage la boucle de substepping pour simuler **tissus (cloth)**, **corps mous** et **cordes** avec couplage bidirectionnel propre contre les corps rigides.

### 4.6 Simple Collision, Complex Collision, Visibility Queries & Pont `Cyprisme`
Pensé pour offrir toute la souplesse d'Unreal Engine sans aucun couplage :
* **Canaux & Masques** : `CollisionChannel` (`WorldStatic`, `WorldDynamic`, `Pawn`, `Vehicle`, `Visibility`, `Camera`, `Custom0..25`) + matrice de réponse (`Ignore`, `Overlap`, `Block`).
* **Simple vs Complex par requête** :
  * `QueryComplexity::Simple` → teste `Primitives` / `ConvexHullShape` / `CompoundShape`.
  * `QueryComplexity::Complex` → teste `TriangleMeshShape` (BVH4/BVH8 SIMD).
  * `QueryComplexity::Visibility` → dédié aux **collisions de visibilité** (caméra, tirs précis, picking, foot IK, occlusion audio `CyDSP`), avec support optionnel d'un **callback d'évaluation alpha-test** utilisant les `UV0` + `materialSlotId` extraits par `Cyprisme::extractVisibilityGeometry`.
* **BVH4 / BVH8 SIMD (`src/simd/`)** : les `raycast`, `shapeCast` et `overlap` testent **4 boîtes simultanément (SSE2/NEON)** ou **8 boîtes simultanément (AVX2/AVX-512)** en une seule instruction vectorielle.
* **Pont `Cyphys::CyprismeBridge`** :
  * Appelle `cyprisme::extractCollisionSource` → alimente `BvhCooker` (Complex) et `ConvexCooker` (Simple).
  * Appelle `cyprisme::extractVisibilityGeometry` → alimente le `TriangleMeshShape` de visibilité + table optionnelle d'UV alpha-test.
  * Peut lire/écrire le blob `.cyphys` directement dans un `UserChunk` du fichier `.cyprisme` ou en fichier `.cyphys` séparé.

---

## 5. Feuille de Route par Jalons (Exécution Séquentielle)

Chaque jalon doit compiler sans warnings critiques (`/W4` / `-Wall -Wextra`) et passer tous ses tests avant d'entamer le suivant.

### Jalon 0 — Socle, Maths LWC, SIMD Runtime & Job System
* [ ] Initialiser le dépôt (`LICENSE` MIT © 2026 MrMybal CyberAlien, `CMakeLists.txt`, `CMakePresets.json`, export `CyphysConfig.cmake`, `SimdTargets.cmake`).
* [ ] Implémenter `core/Cpu.h`, `core/Types.h`, `core/Status.h`, `core/Hash.h`, `core/FrameAllocator.h`, `core/JobSystem.h` (`WorkStealingJobSystem`).
* [ ] Implémenter `math/Vectors.h`, `math/Quat.h`, `math/Lwc.h`, `math/Bounds.h`, `math/DeterminismMath.h` (sans `-ffast-math`).
* **Validation** : `Contracts.cpp` + `MathAndLwcRegression.cpp` (LWC à `10^8` km, parité SIMD vs Scalar, stress-test Job System sans data race sous TSAN/ASAN).

### Jalon 1 — Formes, Cooking (BVH4/8 & Quickhull) & Requêtes de Scène
* [ ] Implémenter `Primitives` (Sphere, Box, Capsule, Cylinder), `ConvexHullShape`, `CompoundShape`, `TriangleMeshShape`, `HeightFieldShape`.
* [ ] Implémenter `cook/ConvexCooker.h` (Quickhull 3D déterministe + volume/tenseur d'inertie exacts), `cook/BvhCooker.h` (SAH BVH2 → BVH4/BVH8 SIMD + calcul active edges), et `cook/BinaryCodec.h` (`.cyphys`).
* [ ] Implémenter `collision/BroadPhase.h` (Multi-Layer DBVT en `double`) et `collision/SceneQueries.h` (`raycast`, `shapeCast`, `overlap`, canaux `Simple / Complex / Visibility` + callback alpha-test) avec kernels BVH4/8 dans `src/simd/`.
* **Validation** : `QueriesVisibilityRegression.cpp` (raycasts/sweeps BVH4/8 SIMD vs brute-force exact, filtrage Simple/Complex/Visibility, parité AVX2/AVX-512/NEON vs Scalar).

### Jalon 2 — Narrow-Phase Complète & Noyau Rigid Body (TGS Soft)
* [ ] Implémenter `collision/NarrowPhase.h` : chemins analytiques, **GJK + EPA** robuste, **Manifold Clipping** (4 points + warm-starting), filtrage anti-ghost edges sur `TriangleMesh`.
* [ ] Implémenter `dynamics/BodyStorage.h` (SoA + ReadSnapshot lock-free), `dynamics/IslandBuilder.h` (parallèle déterministe + Sleep), `dynamics/Solver.h` (**TGS Soft** avec substepping, friction de Coulomb, restitution), `dynamics/ContactListener.h`.
* [ ] Implémenter `world/PhysicsWorld.h` (`step`, `stateHash64`, `debugDraw`).
* **Validation** :
  * `CollisionRegression.cpp` (toutes combinaisons de formes + glisse sans accroc sur maillage triangulaire).
  * `StabilityRegression.cpp` (tour de 20 boîtes stable sans jitter, ratio de masse `1:100`, mise en sommeil propre).
  * `DeterminismRegression.cpp` (**`stateHash64` strictement identique bit-à-bit entre 1 thread et N threads sur 1000 frames**).

### Jalon 3 — CCD, Contraintes/Joints & `LocalPhysicsGrid`
* [ ] Implémenter `dynamics/Ccd.h` (Speculative Contacts + Linear/Angular TOI Cast pour objets très rapides).
* [ ] Implémenter `constraints/Joints.h` : Fixed, Point, Distance, Hinge, Slider, ConeTwist/SwingTwist, 6-DOF, moteurs, limites souples et `breakForce`/`breakTorque`.
* [ ] Implémenter `dynamics/LocalPhysicsGrid.h` (repères mobiles imbriqués LWC, transition sans couture vaisseau ↔ espace).
* **Validation** : tests de projectiles haute vitesse (zéro tunneling), chaînes de 20 maillons stables, pendules/moteurs, et simulation stable à l'intérieur d'un repère en mouvement à 20 000 m/s à `10^8` km de l'origine.

### Jalon 4 — Systèmes Avancés (Character, Ragdoll, Vehicle, XPBD Cloth, Destruction)
* [ ] Implémenter `systems/CharacterController.h` (pentes, marches, plateformes mobiles, push dynamique).
* [ ] Implémenter `systems/Ragdoll.h` (squelette ConeTwist/Hinge + motor drive vers pose d'animation).
* [ ] Implémenter `systems/Vehicle.h` (suspensions raycast/shapecast, friction pneus, transmission, anti-roll).
* [ ] Implémenter `systems/XpbdSoftBody.h` (tissus / corps mous / cordes couplés aux corps rigides) et `systems/Destruction.h` (clusters de corps liés par contraintes cassables).
* **Validation** : `SystemsRegression.cpp` (scénarios déterministes pour chaque système + vérif stabilité et zéro NaN).

### Jalon 5 — Pont `Cyprisme::Runtime` (`Cyphys::CyprismeBridge`) & Outils
* *(Activé dès que `Cyprisme` Jalon 5 est disponible.)*
* [ ] Implémenter `bridge/CyprismeBridge.h` : cooking automatique Simple/Complex/Visibility depuis `CyprismeAsset` via `extractCollisionSource` & `extractVisibilityGeometry`, lecture/écriture optionnelle dans les `UserChunks` de `.cyprisme`.
* [ ] Finaliser `cyphys_cli` (`cook`, `inspect`, `bench`, `verify-determinism`) et `debug/DebugRenderer.h` (export/streaming léger pour `Cyveyl` / `Cy3DView` / `CyGameSDK`).
* **Validation** : tests end-to-end `CyprismeAsset` → `Cyphys` (collision + visibility alpha-test) + vérification zéro dépendance inverse.

### Jalon 6 — Benchmarks, Multiplateforme Android/Linux/macOS & Documentation
* [ ] Implémenter `tests/Measurements.cpp` (scène 10 000 corps rigides, débit raycasts BVH4/8 SIMD, scaling 1→16 cœurs, mémoire par corps).
* [ ] Créer `scripts/build.py`, `scripts/validate.py`, `scripts/verify_simd.py`, `scripts/build_android.py`.
* [ ] Finaliser la documentation complète (`docs/Architecture.md`, `Determinism.md`, `SolverDesign.md`, `LargeWorlds.md`, `CollisionAndVisibility.md`) + note d'intégration pour le futur plugin Unreal Engine (`CyphysUE`).

---

## 6. Consignes Opérationnelles pour l'Agent d'Implémentation

1. **Zéro NaN, zéro allocation dans `step()`** : toute primitive mathématique doit protéger ses divisions/normalisations (`epsilon` explicite), et `step()` ne doit faire aucun `malloc`/`new` en régime établi.
2. **Déterminisme vérifié dès le Jalon 2** : ne jamais attendre la fin du projet pour tester le déterminisme multi-thread. `DeterminismRegression.cpp` doit faire partie de chaque validation dès que le solveur existe.
3. **Frontières strictes** : `Cyphys::Runtime` ne doit jamais inclure de header graphique, ni dépendre de `Cyprisme` (qui reste strictement isolé dans la cible optionnelle `Cyphys::CyprismeBridge`).
4. **Kernels SIMD isolés** : chaque kernel vectorisé (`src/simd/Avx2.cpp`, `Avx512.cpp`, `Neon.cpp`) doit avoir un test de parité dédié face à `Scalar.cpp` dans `verify_simd.py`.
5. **Avancer jalon par jalon** : compiler, exécuter `Contracts` + `Regression` + `Determinism` et vérifier 0 fuite/0 data race avant d'ouvrir le jalon suivant.
