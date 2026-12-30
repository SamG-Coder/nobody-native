import { execFileSync } from 'node:child_process';
import { kabAc, kabYaz, kaplama } from '../../../../src/doku/yaskab.ts';
import { KAB90 } from '../../../../src/doku/yaskabarti90.ts';
import { YAS_BENEK } from '../../../../src/doku/yasharita.ts';

const actual = execFileSync(process.argv[2], [], { maxBuffer: 8 * 1024 * 1024 });
let offset = 0;
function check(expected, label) {
  let count = 0, first;
  for (let i = 0; i < expected.length; ++i) {
    if (actual[offset+i] !== expected[i]) {
      first ??= i;
      ++count;
    }
  }
  if (count) throw new Error(`${label}: ${count} differing bytes, first at ${first} (C++ ${actual[offset+first]}, TS ${expected[first]})`);
  console.log(`${label}: ${expected.length} bytes match`);
  offset += expected.length;
}
function run(generator) {
  for (;;) {
    const next = generator.next();
    if (next.done) return next.value;
  }
}
const n = 512, mask = new Uint8Array(n*n), coverage = kaplama(KAB90);
for (let j = 0; j < n; ++j) {
  for (let i = 0; i < n; ++i) {
    const x = ((i+0.5)/n - YAS_BENEK[0]) / YAS_BENEK[2];
    const y = ((j+0.5)/n - YAS_BENEK[1]) / YAS_BENEK[3];
    if (x>0 && y>0 && x<1 && y<1) mask[j*n+i] = Math.round(255*coverage(x,y));
  }
}
check(mask, 'age 90 coverage');
const field = run(kabAc(KAB90));
for (const side of [512,1024]) {
  const tile = new Uint8Array(4*side*side).fill(128);
  run(kabYaz(field, KAB90.n, tile, side, side/(400*YAS_BENEK[2])));
  check(tile, `age 90 relief at ${side}x${side}`);
}
if (offset !== actual.length) throw new Error('unexpected trailing bytes');
