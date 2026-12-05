<table width="100%">
  <tr>
    <td width="300" align="left" valign="top">
      <a href="Documentation/Documentation.html#/fr/overview">Manuel hors ligne</a><br>
      <a href="https://github.com/MrMybal/Cyphys">Dépôt</a><br><br>
      <sub>README</sub><br>
      <a href="README.md">English</a> · <a href="README.fr.md">Français</a>
    </td>
    <td width="400" align="center" valign="middle"><strong>Cyphys</strong></td>
    <td width="300" align="right" valign="top">
      <p><sub>Licence de la bibliothèque</sub><br><a href="LICENSE"><strong>MIT</strong></a></p>
      <p><sub>Version</sub><br><a href="VERSION.fr.md"><strong>0.5.0</strong></a><br><sub>Sources C++20</sub></p>
    </td>
  </tr>
</table>

<h1 align="center">Cyphys</h1>

**Moteur physique 3D autonome en C++20** pour les développeurs de jeux, de moteurs et d’outils. Cyphys sépare la simulation, la préparation des formes et les intégrations optionnelles, sans dépendance graphique.

> **0.5.0** — Consultez les [notes de version et limites](VERSION.fr.md). Aucun statut Alpha, Beta ou Stable n’est actuellement établi.

## Utiliser Cyphys

Créez un `PhysicsWorld`, ajoutez des corps et avancez la simulation avec un pas fixe. Interrogez les formes Simple, Complex ou Visibility pour les déplacements, les tirs et l'occultation. Exportez les transformations vers votre moteur avec `readSnapshot()` et implémentez `IDebugRenderer` pour le dessin de diagnostic.

- `Cyphys::Runtime` : corps rigides, TGS Soft, CCD, articulations, personnages, ragdolls, véhicules, XPBD et fragmentation.
- `Cyphys::Cook` : enveloppes convexes, maillages BVH4/BVH8 et codec binaire `.cyphys`.
- Positions globales en `double`, résolution locale en `float` et `LocalPhysicsGrid` pour les intérieurs mobiles.
- Sélection SIMD Scalar/SSE2/AVX2/AVX-512/NEON selon l'architecture et les capacités du CPU.
- `Cyphys::CyprismeBridge` optionnel pour préparer les formes depuis des ressources Cyprisme.

Cyphys utilise le repère et l'unité de Cyngine, comme toutes les bibliothèques Cyngine : +X avant, +Y droite, +Z haut (main gauche), 1 unité = 1 cm. Les masses sont en kg et les durées en s : les vitesses sont donc en cm/s, la gravité vaut (0, 0, -981) cm/s², les forces sont en kg·cm/s² (1 N = 100), les couples en kg·cm²/s² (1 N·m = 10⁴), les moments d'inertie en kg·cm² et les densités en kg/cm³ (eau : 10⁻³). `cyphys/core/Units.h` donne toutes les unités dérivées.

Le déterminisme repose sur `CYPHYS_DETERMINISTIC=ON`, des entrées identiques et un pas fixe ; il ne constitue pas une garantie entre toutes les architectures et tous les compilateurs. `CYPHYS_DETERMINISTIC=OFF` garde les mêmes options de compilation et fait passer les chemins chauds par les fonctions `cyskalyr::fast` de CySkalyr : plus rapide, identique d'une exécution à l'autre et quel que soit le nombre de threads pour une même construction, mais pas au bit près d'une construction ou d'une machine à l'autre ([docs/Determinism.md](docs/Determinism.md)).

---

## Installation

Prérequis : compilateur C++20, CMake 3.24 ou ultérieur et, sous Windows, Visual Studio 2022 avec les outils C++. Les cibles Runtime et Cook reposent sur [CySkalyr](https://github.com/MrMybal/CySkalyr) 0.12.0 (les mathématiques de Cyngine) et [CySokl](https://github.com/MrMybal/CySokl) 0.3.1 (sa bibliothèque de fondation). CMake les trouve, dans cet ordre, dans `CYPHYS_CYSKALYR_PREFIX` (un préfixe qui contient les deux), dans `CySkalyr_DIR` / `CMAKE_PREFIX_PATH`, ou dans les préfixes d'installation des dépôts voisins `CySkalyr/` et `CySokl/` (`build/install`, `install-shared`, `install-linux`...). Les en-têtes CyInsightLib proviennent de l'hôte ou d'un paquet installé, sinon ils sont récupérés depuis son [dépôt public](https://github.com/MrMybal/CyInsightLib) à une révision fixée (0.1.1) (même lorsque le suivi est OFF).

```sh
git clone https://github.com/MrMybal/Cyphys.git
cd Cyphys
cmake --preset windows-x64-tests
cmake --build --preset windows-x64-tests --parallel
ctest --test-dir build/windows-x64-tests -C Release --output-on-failure
cmake --install build/windows-x64-tests --config Release --prefix build/install
```

Avec le Clang de Cyngine (clang-cl 23.1.7 et Ninja de `../CyngineCore/Toolchains`, installés par `cybuild tools install`), les presets `windows-x64-clang` (déterministe) et `windows-x64-clang-fast` (`CYPHYS_DETERMINISTIC=OFF`) construisent les tests de la même façon ; on les lance avec `ctest --test-dir build/windows-x64-clang`.

Dans votre projet consommateur :

```cmake
find_package(Cyphys CONFIG REQUIRED)
target_link_libraries(MyGame PRIVATE Cyphys::Cyphys)
```

Ajoutez le chemin absolu de `build/install` à `CMAKE_PREFIX_PATH` lors de la configuration du consommateur, avec les préfixes de CySkalyr et de CySokl utilisés pour construire Cyphys (même variante, statique ou partagée : une seule copie de chacune par processus). Vous pouvez aussi intégrer ce dépôt avec `add_subdirectory`.

### Autres configurations et exemples

Les préréglages `portable` et `portable-tests` utilisent Ninja et un compilateur C++20 ; `windows-x64-shared` et `portable-shared-tests` lient les versions partagées de CySkalyr et CySokl. Les préfixes installés de CySkalyr contiennent des bibliothèques Release : les préréglages MSVC `windows-x64-debug` et `windows-x64-asan` utilisent des variantes que `python scripts/build_deps.py --config Debug [--asan]` construit dans `build/deps/` depuis le dernier commit des dépôts voisins (`scripts/build.py` et `scripts/validate.py` le font d'eux-mêmes). Le script `scripts/build_android.py` requiert le NDK Android.

Pour construire les quatre exemples, ajoutez `-DCYPHYS_BUILD_EXAMPLES=ON` à la configuration. La CLI fournit `cook`, `inspect`, `bench` et `verify-determinism`.

Pour le pont Cyprisme, définissez `CYPRISME_PREFIX` vers son préfixe d'installation avant d'utiliser `windows-x64-cyprisme`, ou transmettez `--with-cyprisme --cyprisme-prefix` au script `scripts/build.py`.

### Traces de diagnostic

Activez `-DCYPHYS_TRACE=ON`, puis lancez `cyphys_cli --trace=capture.cytrace bench --frames=120`. L'application possède la session CyInsightLib commune ; seules les implémentations de Cyphys sont instrumentées. En mode OFF, aucun runtime de suivi n'est lié. Consultez le [guide d'intégration et de déploiement](docs/Tracing.md).

### Manuel

Téléchargez ou clonez le dépôt, puis ouvrez [Documentation/Documentation.html](Documentation/Documentation.html#/fr/overview) sur votre ordinateur en conservant tout le dossier `Documentation/`. Le lecteur fonctionne directement depuis les fichiers locaux. GitHub affiche le code HTML ; il n'exécute pas le lecteur dans sa vue des fichiers.

---

## Licence

[Licence MIT](LICENSE) — Copyright © 2026 MrMybal CyberAlien.

| Bibliothèque · source | Licence · texte | Utilisation / périmètre |
| --- | --- | --- |
| [Cyphys](https://github.com/MrMybal/Cyphys) | [MIT](LICENSE) | Runtime, Cook, CLI et exemples. |
| [CyInsightLib](https://github.com/MrMybal/CyInsightLib) | [MIT](third_party/licenses/CyInsightLib.txt) | En-têtes de macros à la compilation ; runtime partagé optionnel avec `CYPHYS_TRACE=ON`. |
| [CyDoc 0.2.0](https://github.com/MrMybal/CyDoc) | [MIT et notices du lecteur](Documentation/DocData/licenses/CyDoc-MIT.txt) | Génération du manuel et lecteur distribué ; indépendant du moteur C++. |
| [marked](https://github.com/markedjs/marked), [PrismJS](https://github.com/PrismJS/prism), [esbuild](https://github.com/evanw/esbuild) | [Textes complets des licences](Documentation/DocData/licenses/) | Génération Markdown, coloration et assemblage ; versions fixées par le lockfile documentaire. |
| [CySkalyr](https://github.com/MrMybal/CySkalyr), [CySokl](https://github.com/MrMybal/CySokl) | MIT dans leurs paquets | Dépendances externes obligatoires de Runtime et Cook, non vendoriées. |
| [Cyprisme](https://github.com/MrMybal/Cyprism) | MIT dans le paquet Cyprisme compatible | Dépendance externe optionnelle, non vendoriée ; requise uniquement pour le pont. |

Les notices complètes accompagnent le lecteur et les paquets concernés. La bibliothèque standard et le compilateur conservent les conditions de votre chaîne d'outils.

## Références

- [Manuel français](Documentation/Documentation.html#/fr/overview) · [English manual](Documentation/Documentation.html#/en/overview).
- [Intégration CMake et contrats](docs/ConsumerHandoff.md) · [Architecture](docs/Architecture.md).
- [Notes de version et limites](VERSION.fr.md) · [Suivi des problèmes](https://github.com/MrMybal/Cyphys/issues).
