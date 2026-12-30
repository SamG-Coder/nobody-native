// Compare every Float32 slot at 480 Hz, including the delayed right side
// and the transitions out of each action. Check separate eye controls in f64.
import { strict as assert } from 'node:assert';
import { execFileSync } from 'node:child_process';
import { resolve } from 'node:path';
import { AU, Denetim, MIMIK } from '../../src/fizik/denetim.ts';

const ids = Object.keys(AU);
const data = execFileSync(resolve(process.argv[2]), ids, { windowsHide: true, maxBuffer: 16 << 20 });
const d = new Denetim({}, {});
let offset = 0, step = 0;
function compare(expected) {
  const raw = Buffer.from(expected.buffer, expected.byteOffset, expected.byteLength);
  const actual = data.subarray(offset, offset + raw.length);
  if (!actual.equals(raw)) {
    for (let i = 0; i < expected.length; ++i) {
      const v = expected instanceof Float32Array ? actual.readFloatLE(i*4) : actual.readDoubleLE(i*8);
      assert.equal(v, expected[i], 'Frame ' + step + ' slot ' + i);
    }
  }
  offset += raw.length;
}
function run(weights, duration) {
  d.au(weights);
  for(let i = 0; i < duration; ++i) {
    compare(d.adim(1/480));
    const lids = d.kapakIstek;
    compare(Float64Array.of(d.kisma,...lids.kapali,lids.kalkik));
    ++step;
  }
}
for(const id of ids) {
  run({[id]:1},96);
  run({},24);
}
run(MIMIK.gulumse,240);
run(MIMIK.kahkaha,240);
run({},240);
assert.equal(offset,data.length);
console.log(ids.length + ' action units, ' + step + ' frames and ' + offset + ' bytes matched exactly');
