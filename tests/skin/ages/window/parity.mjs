import { strict as assert } from 'node:assert';
import { execFileSync } from 'node:child_process';
import { kafaKur, yasAlan } from '../../../../src/kafes/kafa.ts';
import { yasYuzeyleri } from '../../../../src/hucre/yuzey824.ts';

const base = kafaKur();
const expected = yasYuzeyleri(base.uv,base.ucgen,base.konum,yasAlan());
const actual = execFileSync(process.argv[2]);
assert.equal(actual.length,expected.byteLength);
for (let i=0;i<expected.length;++i) {
  assert.equal(actual.readUInt32LE(4*i),expected[i],'UV window word '+i);
}
console.log('Ages 8 and 24 displacement windows match all',expected.length,'words.');
