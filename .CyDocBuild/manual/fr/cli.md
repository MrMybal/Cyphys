---
id: cli
title: Parcours en ligne de commande
description: Préparer, inspecter et exécuter des scènes avec cyphys_cli.
section: Manuel
order: 80
parent: cooking
sourceRevision: 3
---

## Trouver l'exécutable {#run}

`CYPHYS_BUILD_CLI` est ON par défaut. Le préréglage Windows de tests produit `build/windows-x64-tests/Release/cyphys_cli.exe`. Les commandes suivantes se lancent depuis son dossier (sous PowerShell, `./cyphys_cli.exe`) ; `cyphys_cli --version` affiche sa version. N'ajoutez pas au `PATH` le dossier `bin/` d'un préfixe installé avec un CySkalyr partagé (voir [intégration](doc:integration#cmake)).

## Préparer et inspecter {#cook}

```sh
cyphys_cli cook demo-box box.cyphys --mode=convex
cyphys_cli inspect box.cyphys
cyphys_cli cook demo-grid grid.cyphys --mode=mesh
cyphys_cli cook model.obj model.cyphys --mode=mesh
```

Les entrées de démonstration permettent d'essayer le parcours sans ressource externe. Le lecteur OBJ prend en charge les positions et indices de faces simples ; ce n'est pas un importeur complet de matériaux ou scènes. Gardez les exigences de production dans votre pipeline de ressources.

`inspect` décode une forme `.cyphys` et en affiche les informations. Traitez les fichiers corrompus ou non pris en charge comme des erreurs sans réutiliser leur géométrie comme valide.

## Exécuter des scènes {#scenes}

```sh
cyphys_cli bench --bodies=500 --frames=120 --threads=4
cyphys_cli verify-determinism --frames=300 --threads=4
```

`bench` lance une scène générée et affiche le temps et un hash d'état. Comparez les temps dans des conditions contrôlées ; ils ne constituent pas des garanties de performance. `verify-determinism` compare les exécutions série et avec pool, puis signale si les hashes concordent.

Utilisez des nombres de corps, frames et threads positifs. Lancez sans argument pour consulter l'usage exact du binaire. En cas de divergence, comparez réglages de compilation et entrées ; consultez le [dépannage](doc:troubleshooting#determinism).

## Capturer une trace {#tracing}

Avec un binaire construit en mode `CYPHYS_TRACE=ON`, placez l'option avant la commande :

```sh
cyphys_cli --trace=capture.cytrace bench --frames=120 --threads=4
```

La CLI possède la session, nomme son thread principal et encadre les pas simulés par des frames. La capture contient aussi les portées des travailleurs Cyphys. Les commandes `cook`, `inspect` et `verify-determinism` acceptent cette option. Si le démarrage du suivi échoue, l'erreur est affichée et la commande continue. Un binaire OFF refuse la demande explicite avec le code 2. Consultez l'[intégration](doc:integration#tracing) pour le runtime partagé.
