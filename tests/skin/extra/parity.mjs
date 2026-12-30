import { execFileSync } from 'node:child_process';
import { strict as assert } from 'node:assert';
import { resolve } from 'node:path';
import { kubbeTablo, kubPay } from '../../../src/hucre/kubbe.ts';
import { ADLAR } from '../../../src/doku/bolge.ts';
import { kulakIzKaro } from '../../../src/doku/kulakiz.ts';
import { sozlukAc } from '../../../src/doku/sozluk.ts';
import { SOZLUK_ADAM } from '../../../src/doku/cizgisozluk.ts';

const face = {
  yer(u,v) {
    if (u < .2 || v < .2 || (u > .55 && u < .57)) return [u*400,v*400,0];
    const x = Math.min(u,.89)-.5, y = v-.5;
    return [x*300,y*360,95-80*x*x-70*y*y];
  },
  agirlik(u,v) {
    const result = new Array(19).fill(0), i = Math.floor(u*19);
    result[i] = v;
    result[(i+3)%19] = 1-v;
    return result;
  }
};
const result = execFileSync(resolve(process.argv[2]), {maxBuffer:8*1024*1024});
let offset = 0;
function check(name, expected) {
  const ref = Buffer.from(expected.buffer,expected.byteOffset,expected.byteLength);
  const out = result.subarray(offset,offset+ref.length);
  const difference = ref.findIndex((byte,i) => out[i] !== byte);
  assert.equal(difference,-1,`${name} byte ${difference}, native ${out[difference]}, expected ${ref[difference]}`);
  offset += ref.length;
  console.log(`${name} matches ${ref.length} bytes`);
}
check('kubbeTablo',kubbeTablo(face,ADLAR,[.1,-3.5,96]));
check('kubPay',new Float64Array(ADLAR.flatMap((_,i) => kubPay(face.agirlik((i+.5)/19,.75),ADLAR))));
check('sozlukAc',sozlukAc(SOZLUK_ADAM,400,2));
for (const age of [8,24,58,90]) check(`kulakIzKaro(${age})`,kulakIzKaro(age));
assert.equal(result.length,offset);
