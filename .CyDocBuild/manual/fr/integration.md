---
id: integration
title: Intégrer la bibliothèque
description: Choisir les cibles CMake et connecter les services du moteur.
section: Manuel
order: 20
parent: quickstart
sourceRevision: 8
---

## Installer et consommer {#cmake}

Après compilation, installez dans le préfixe de votre choix :

```sh
cmake --install build/windows-x64-tests --config Release --prefix build/install
```

Ajoutez le préfixe d'installation absolu au `CMAKE_PREFIX_PATH` du consommateur, avec les préfixes de CySkalyr et CySokl utilisés pour construire Cyphys (la même variante : statique ou partagée). Dans son `CMakeLists.txt` :

```cmake
cmake_minimum_required(VERSION 3.24)
project(MyGame LANGUAGES CXX)
find_package(Cyphys 0.5 CONFIG REQUIRED)
add_executable(MyGame main.cpp)
target_link_libraries(MyGame PRIVATE Cyphys::Cyphys)
```

Vous pouvez aussi ajouter les sources avec `add_subdirectory` avant de lier les cibles. Choisissez `Cyphys::Runtime` si la cuisson est inutile. Les préfixes installés sont des builds Release, comme ceux de CySkalyr et CySokl. Pour un consommateur Debug, construisez Cyphys depuis ses sources : `scripts/build_deps.py` construit les dépendances Debug correspondantes. Gardez une chaîne C++ et une bibliothèque d'exécution cohérentes.

Les bibliothèques de Cyphys sont statiques : avec un CySkalyr partagé, votre application charge `cyskalyr` et `cysokl` depuis leurs propres préfixes. Le `cyphys_cli` installé dans un tel préfixe les trouve par son chemin d'exécution sous Linux, et par des copies de `cyskalyr.dll` et `cysokl.dll` placées à côté de `cyphys_cli.exe` sous Windows. Ne mettez jamais le dossier `bin/` de Cyphys dans le `PATH` de votre application : Windows chargerait ces copies, renouvelées seulement quand Cyphys est réinstallé, au lieu des DLL du CySkalyr contre lequel vous construisez.

## Services de l'hôte {#host}

Affectez un `IJobSystem` détenu par l'hôte à `PhysicsWorldConfig::jobSystem`, ou laissez le monde créer son propre pool. Le système injecté doit vivre plus longtemps que le monde. `parallelFor` doit terminer tous les travaux avant son retour, et chaque indice de travailleur doit respecter `workerCount()`.

Utilisez `readSnapshot()` pour lire les transformations publiées et `debugDraw(IDebugRenderer&)` pour alimenter votre rendu. Les snapshots utilisent trois tampons : la simulation n'écrit jamais dans le tampon détenu par le consommateur, donc la lecture n'est jamais incohérente et ne bloque pas la physique. Appelez `readSnapshot()` depuis un seul thread consommateur ; la vue renvoyée reste valide jusqu'au prochain appel de `readSnapshot()` par ce même thread. Un snapshot est publié une fois par `step()` : un corps créé depuis le dernier pas apparaît après le suivant. Il contient tous les corps, mais un pas ne réécrit que les entrées des corps qui ont changé, si bien que les corps endormis ne coûtent rien ; il est réécrit en entier quand un corps a été créé ou détruit, et après un appel à la version non constante de `PhysicsWorld::bodies()`, dont les écritures ne sont pas suivies (pour lire les tableaux des corps, appelez `bodies()` sur une référence constante au monde).

Enregistrez un `IContactListener` avec `setContactListener()` pour les contacts ajoutés, persistants et supprimés. Gardez l'écouteur vivant tant qu'il est enregistré. Il peut se retirer, ou en enregistrer un autre, depuis ses propres rappels.

## Pont Cyprisme optionnel {#bridge}

Installez séparément un paquet CMake Cyprisme compatible. Sous PowerShell, définissez son préfixe avant la configuration :

```powershell
$env:CYPRISME_PREFIX = (Resolve-Path ../Cyprism/build/install).Path
cmake --preset windows-x64-cyprisme
cmake --build --preset windows-x64-cyprisme --parallel
```

Adaptez le chemin relatif à votre installation. Une configuration générique peut transmettre `-DCYPHYS_BUILD_CYPRISME_BRIDGE=ON` et `-DCMAKE_PREFIX_PATH=...`. Liez explicitement `Cyphys::CyprismeBridge` et incluez `cyphys/bridge/CyprismeBridge.h`. La page [cuisson](doc:cooking#bridge) décrit le stockage des ressources.

## Traces de diagnostic {#tracing}

Configurez Cyphys avec `-DCYPHYS_TRACE=ON` pour instrumenter ses propres bibliothèques et sa CLI. CySokl, CySkalyr et Cyprisme ne sont pas instrumentés par cette option. Le mode par défaut OFF compile les macros sans évaluer leurs arguments et ne lie aucun runtime de suivi.

L'hôte doit posséder l'unique session CyInsightLib du processus et fournir le même runtime partagé à tous ses modules instrumentés. Cyphys réutilise les cibles de l'hôte ou un paquet CyInsightLib 0.1.1 installé ; sinon CMake récupère la révision fixée `bc844721f2c1be0d037cc506be4f7d0d921329a4` (étiquette `v0.1.1`) du dépôt public. La première configuration peut donc nécessiter le réseau, même en mode OFF. `FETCHCONTENT_SOURCE_DIR_CYINSIGHTLIB` accepte une copie locale hors ligne.

La bibliothèque n'ouvre aucun fichier et ne commence aucune frame applicative. Nommez vos threads et encadrez vos frames côté application ; rejoignez les producteurs avant d'arrêter la session. Consultez les données en direct hors du travail mesuré. Les portées commencent par `Cyphys/` ; les jauges indiquent les corps actifs, paires, manifolds et îlots.

Pour le paquet installé en mode ON, fournissez également le paquet du runtime partagé compatible. Les exécutables Windows construits ici et la CLI installée reçoivent sa DLL ; une application consommatrice déploie son runtime commun. Le mode OFF installé n'impose pas de paquet CyInsightLib. La [CLI](doc:cli#tracing) peut créer une capture à la demande.
