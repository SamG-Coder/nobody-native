// node --experimental-strip-types tests/viewer/caustic/parity.mjs PATH_TO_nobody_caustic_dump
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { resolve } from 'node:path';
import { KOSTIK, kostikKur } from '../../../src/goz/kostik.ts';

const [exe] = process.argv.slice(2);
assert(exe, 'Expected the path to nobody_caustic_dump');
const { n, aci } = KOSTIK;
const expected = kostikKur();
const raw = execFileSync(resolve(exe), { windowsHide: true, maxBuffer: 2 << 20 });
assert.equal(expected.length, n * n * aci * 4);
assert.equal(raw.length, expected.byteLength, 'Unexpected caustic table byte count');
const actual = new Float32Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));
const channels = ['irradiance', 'entry X', 'entry Y', 'alpha'];
let mismatches = 0;
for (let c = 0; c < 4; ++c) {
  let count = 0, maxError = -1, worst = -1;
  for (let i = c; i < expected.length; i += 4) {
    const a = actual[i], b = expected[i];
    if (!Number.isFinite(a) || !Number.isFinite(b)) assert.fail('Non-finite number at index ' + i);
    if (Object.is(a, b)) continue;
    ++count;
    const delta = Math.abs(a - b);
    if (delta > maxError) {
      maxError = delta;
      worst = i;
    }
  }
  if (count) {
    const p = Math.floor(worst / 4);
    const xyz = [p % n, Math.floor(p / n) % n, Math.floor(p / (n*n))];
    console.error(`${channels[c]} differs at ${count} texels, max delta ${maxError} at [${xyz}] (C++ ${actual[worst]}, TS ${expected[worst]})`);
  }
  mismatches += count;
}
console.log(`Caustic LUT ${n} x ${n} x ${aci}, ${actual.length - mismatches}/${actual.length} bit-identical float32 values`);
assert.equal(mismatches, 0, 'Native caustic table differs from TypeScript');
