# Documentation toolchain

The manual uses **CyDoc 0.2.0**, packaged from the official [CyDoc repository](https://github.com/MrMybal/CyDoc). The exact archive is in `vendor/`; do not substitute a registry package with the same name. Its MIT license is included in the archive and the generated reader notices.

With Node.js 22 or later, run from this directory:

```sh
npm ci
npm run build
npm run check
```

The wrapper invokes the official CyDoc CLI, copies the authored `reader.html` entry template and includes component license texts. Both commands write `../Documentation/`. Edit `manual/en/` first, increment the revision when a page's meaning changes, then translate `manual/fr/` and update its `sourceRevision`. Keep page IDs, parent IDs and explicit anchors identical. The compiler rejects incomplete or outdated required locales.

Open `../Documentation/Documentation.html` directly. Distribute the complete `Documentation/` directory. The generated `DocAI.md` sidecar is separate from human pages. No optional media readers are enabled. The C++ build does not require Node.js.

Keep working reports outside the manual roots. Never edit generated bundles or manifests by hand. Existing technical notes under `../docs/` remain available; development plans and validation records are not imported into the human manual.
