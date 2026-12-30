// Node 24. Link dump.cpp against the native library, then run
// node tests/skin/extra/eyes/parity.mjs PATH_TO_DUMP
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { readFileSync } from 'node:fs';
import { registerHooks } from 'node:module';
import { resolve } from 'node:path';
import { kafaKur } from '../../../../src/kafes/kafa.ts';
import { yuzKur } from '../../../../src/doku/basta.ts';
import { ADAM } from '../../../../src/sozlesme/kisi.ts';
import { cevreIzgara } from '../../../../src/goz/cevre_izgara.ts';

assert(process.argv[2], 'Expected a path to the compiled eye skin probe');
// Reproduce Vite's raw imports for this test without modifying the reference.
const hooks = registerHooks({
  load(url, context, next) {
    if (!url.endsWith('.wgsl?raw')) return next(url, context);
    const text = readFileSync(new URL(url), 'utf8');
    return { format: 'module', shortCircuit: true, source: 'export default ' + JSON.stringify(text) };
  },
});
const { cevreAc, cevreYas, cevreKivrim } = await import('../../../../src/goz/cevre.ts');
hooks.deregister();

const face = yuzKur(kafaKur(ADAM), ADAM);
const trace = [];
const layers = cevreAc(cevreIzgara((u, v) => {
  const p = face.yer(u, v);
  trace.push(u, v, ...p);
  return p;
}));
assert(trace.length > 0);
const ages = [8, 12.5, 24, 37.125, 58, 73, 90];
const output = execFileSync(resolve(process.argv[2]), ages.map(String), {
  input: Buffer.from(Float64Array.from(trace).buffer),
  maxBuffer: 16 * 1024 * 1024,
});

let offset = 0;
let compared = 0;
function check(name, expected) {
  assert.equal(output.readUInt32LE(offset), expected.length, name + ' element count');
  offset += 4;
  const bytes = output.subarray(offset, offset + expected.byteLength);
  assert.equal(bytes.length, expected.byteLength, name + ' byte count');
  const ref = Buffer.from(expected.buffer, expected.byteOffset, expected.byteLength);
  if (!bytes.equals(ref)) {
    const firstByte = ref.findIndex((value, i) => bytes[i] !== value);
    const index = Math.floor(firstByte / expected.BYTES_PER_ELEMENT);
    const native = new expected.constructor(Uint8Array.from(bytes).buffer);
    assert.fail(`${name}[${index}] native ${native[index]}, reference ${expected[index]} (byte ${firstByte})`);
  }
  offset += expected.byteLength;
  compared += expected.byteLength;
}

for (const layer of ['kab', 'renk', 'ince']) check(layer, layers[layer]);
for (const age of ages) {
  check(`cevreYas(${age})`, cevreYas(age));
  check(`cevreKivrim(${age})`, cevreKivrim(age));
}
assert.equal(offset, output.length, 'Unexpected trailing eye data');
console.log(`Eye skin matches ${trace.length / 5} surface queries and ${compared} bytes including ${ages.length} age samples.`);
