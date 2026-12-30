// node tests/body/field/parity.mjs <path to compiled check.cpp>
// Use the same skin in both implementations to isolate the collision field.
import { execFileSync } from 'node:child_process';
import { resolve } from 'node:path';
import assert from 'node:assert/strict';
import { kafaKur } from '../../../src/kafes/kafa.ts';
import { bedenKur, yokla } from '../../../src/giysi/beden.ts';
import { TISORT } from '../../../src/giysi/kalip.ts';
import { dik } from '../../../src/giysi/dik.ts';
import { cocukDik } from '../../../src/giysi/cocuk_dik.ts';
import { gorunenDeri } from '../../../src/giysi/yuzey.ts';

const exe = process.argv[2];
assert(exe, 'Expected a field test executable');
const adult = kafaKur({ yas: 58 }), young = kafaKur({ yas: 24 }), child = kafaKur({ yas: 8 });
const shirt = dik(TISORT, adult);
const visible = gorunenDeri(adult, shirt.P);
const rest = shirt.beden;
const moved = bedenKur(young.konum, shirt.ucgen, rest);
const small = cocukDik(child, adult, shirt.P).beden;

// Exercise longitude wraparound, both poles and points distributed across
// the torso. Include both signs of zero at the seam of atan2.
const positions = [0,-230,-125, -0,-230,-125, 1e-6,-230,-125, -1e-6,-230,-125, 0,-75,-25, 0,-400,-25];
for (let i = 0; i < 4096; ++i) positions.push(i%511 - 256, i%347 - 410, (i*13)%223 - 134);
const arrays = [adult.konum, adult.ucgen, adult.bolge, young.konum, child.konum, visible, Float64Array.from(positions)];
const input = Buffer.concat(arrays.flatMap(a => [
  Buffer.from(Uint32Array.of(a.length).buffer), Buffer.from(a.buffer, a.byteOffset, a.byteLength),
]));
const out = execFileSync(resolve(exe), { input, windowsHide: true, maxBuffer: 8 << 20 });
const sample = new Float64Array(4);
let p = 0;
for (const [name, field] of [['rest', rest], ['moved', moved], ['age 8', small]]) {
  let maxError = 0;
  for (let i = 0; i < positions.length; i += 3) {
    yokla(field, positions[i], positions[i+1], positions[i+2], sample);
    for (const expected of sample) {
      maxError = Math.max(maxError, Math.abs(out.readDoubleLE(p) - expected));
      p += 8;
    }
  }
  console.log(name, positions.length / 3, 'distance and normal probes, max absolute error', maxError);
  // C++ and JS acos and atan2 may differ at the last place in binary64.
  assert(maxError <= 1e-9);
}
assert(out.subarray(p).equals(Buffer.from(moved.h.buffer)), 'Moved radial field differs from TypeScript');
