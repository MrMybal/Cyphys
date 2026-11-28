import './verify-version.mjs';
import { spawnSync } from 'node:child_process';
import { copyFile, mkdir, writeFile } from 'node:fs/promises';
const command = process.argv[2] ?? 'build';
if (!['build', 'check'].includes(command)) throw new Error('Expected build or check');
const result = spawnSync(process.execPath, ['node_modules/cydoc/tools/cli.mjs', command, 'cydoc.config.json'], { cwd: import.meta.dirname, stdio: 'inherit' });
if (result.error) throw result.error;
if (result.status !== 0) process.exit(result.status ?? 1);
const output = new URL('../Documentation/', import.meta.url);
await copyFile(new URL('./reader.html', import.meta.url), new URL('Documentation.html', output));
const notices = new URL('DocData/licenses/', output);
await mkdir(notices, { recursive: true });
for (const [source, destination] of [
  ['cydoc/LICENSE', 'CyDoc-MIT.txt'],
  ['marked/LICENSE.md', 'marked.txt'],
  ['prismjs/LICENSE', 'PrismJS-MIT.txt'],
  ['esbuild/LICENSE.md', 'esbuild-MIT.txt']
]) await copyFile(new URL(`./node_modules/${source}`, import.meta.url), new URL(destination, notices));
await writeFile(new URL('DocData/THIRD-PARTY-NOTICES.txt', output), `Cyphys documentation uses CyDoc 0.2.0 (MIT).\nCyDoc builds the reader; marked and PrismJS process authored content and esbuild bundles scripts at generation time.\nComplete license texts are in DocData/licenses/. No optional media readers are included.\nThe Cyphys engine license is supplied separately at the repository root.\n`);
