// node tests/tissue/folds.mjs <path-to-native-probe>
import { strict as assert } from 'node:assert';
import { execFileSync } from 'node:child_process';
import { resolve } from 'node:path';
import { kafaKur } from '../../src/kafes/kafa.ts';
import { olukKur, kivrimKur, gencKaz } from '../../src/fizik/kivrim.ts';

const head = kafaKur({ yas: 58 });
const n = head.konum.length / 3;
const [mature, young] = olukKur(head);
const fields = [
  ['olukKur[0]', mature],
  ['olukKur[1]', young],
  ['kivrimKur', kivrimKur(head, mature)],
  ['gencKaz', gencKaz(head)],
];
const native = execFileSync(resolve(process.argv[2]), [], { windowsHide: true, maxBuffer: 32 << 20 });
let start = 0, errors = 0;
for (const [name, expected] of fields) {
  assert.equal(expected.length, name === 'kivrimKur' ? 2 * n : n, name);
  const reference = Buffer.from(expected.buffer, expected.byteOffset, expected.byteLength);
  const actual = native.subarray(start, start + reference.length);
  assert.equal(actual.length, reference.length, 'Truncated ' + name);
  for (let i = 0; i < expected.length; ++i) {
    const position = 4 * i;
    if (reference.readUInt32LE(position) !== actual.readUInt32LE(position)) {
      if (errors < 5) console.error(`${name}[${i}] TS ${expected[i]} native ${actual.readFloatLE(position)}`);
      ++errors;
    }
  }
  start += reference.length;
}
assert.equal(start, native.length, 'Unexpected trailing bytes');
assert.equal(errors, 0, `${errors} non-identical float32 values`);
console.log(`Age 58 expression folds matched all ${start / 4} float32 values across ${n} vertices.`);
