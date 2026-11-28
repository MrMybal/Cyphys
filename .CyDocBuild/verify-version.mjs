import { readFileSync } from 'node:fs';
const pkg = JSON.parse(readFileSync(new URL('./node_modules/cydoc/package.json', import.meta.url), 'utf8'));
if (pkg.name !== 'cydoc' || pkg.version !== '0.2.0') {
  throw new Error('Cyphys documentation requires CyDoc 0.2.0. Run npm ci in .CyDocBuild.');
}
console.log('CyDoc 0.2.0');
