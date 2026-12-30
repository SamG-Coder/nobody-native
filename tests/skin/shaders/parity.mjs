// Compare the WGSL that went into SPIR-V with the author's unminified shader
// builders. The original TS is loaded for this test only.
import { readFileSync } from 'node:fs';
import { registerHooks } from 'node:module';
import { join } from 'node:path';
import { strict as assert } from 'node:assert';

registerHooks({
  load(url, context, nextLoad) {
    if (!url.endsWith('.wgsl?raw')) return nextLoad(url, context);
    const raw = readFileSync(new URL(url), 'utf8');
    return { format: 'module', shortCircuit: true, source: 'export default ' + JSON.stringify(raw) };
  }
});
const { pisirMetni, deriKod } = await import('../../../src/doku/deri.ts');
const [uret, harita] = pisirMetni(true, {}, false);
const read = (path) => readFileSync(new URL('../../../' + path, import.meta.url), 'utf8');
const deri = deriKod(0) + read('src/hucre/yaskabart.wgsl') + read('native/skin/extract.wgsl');
for (const [name, original] of Object.entries({ uret, harita, deri })) {
  const actual = readFileSync(join(process.argv[2], name + '.wgsl'), 'utf8');
  assert.ok(actual === original, name + ' source mismatch');
  console.log(name, Buffer.byteLength(original), 'WGSL bytes match');
}

// Both original lip fragment functions are dispatched in UV space. Undo
// just the compute entry signature, supplied derivative, and discard mapping.
const lip = readFileSync(join(process.argv[2], 'lip.wgsl'), 'utf8');
const [shared, contact, aged] = read('src/agiz/dudakboya.wgsl').split(/\/\/#(?:temas|yas)/);
assert.ok(lip.startsWith(shared.slice(shared.indexOf('struct DudakYas'), shared.indexOf('@bag var'))));
assert.ok(lip.includes(shared.slice(shared.indexOf('fn kes3('))));
for (const [name, original] of Object.entries({ contact, aged })) {
  const body = lip.slice(lip.indexOf('fn ' + name + '(v: Ara)'));
  const restored = body
    .replace('fn ' + name + '(v: Ara) -> vec4f', '@fragment fn fs(v: Ara) -> @location(0) vec4f')
    .replace('let fp = v.d.x;', 'let fp = max(fwidth(v.d.x), fwidth(v.d.y));')
    .replace('return vec4f(1.0);', 'discard;');
  const helpers = original.slice(0, original.indexOf('@fragment'));
  if (helpers.trim()) assert.ok(lip.includes(helpers.replace('@bag var', '@group(0) @binding(4) var')));
  assert.ok(restored.startsWith(original.slice(original.indexOf('@fragment'))), name + ' lip fragment mismatch');
  console.log(name, 'lip fragment matches');
}
