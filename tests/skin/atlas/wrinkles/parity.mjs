import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { resolve } from 'node:path';
import { kafaKur } from '../../../../src/kafes/kafa.ts';
import { ADAM } from '../../../../src/sozlesme/kisi.ts';
import { yuzKur } from '../../../../src/doku/basta.ts';
import { kirisikKur, izKur } from '../../../../src/doku/kirisik.ts';

const face = yuzKur(kafaKur(ADAM), ADAM);
const { parca, ornek } = kirisikKur(ADAM, face);
const data = execFileSync(resolve(process.argv[2]), [], { maxBuffer: 8*1024*1024 });
let offset = 0;
for (const [name, rows] of Object.entries({ parca, ornek, iz: izKur(ADAM, face) })) {
    assert.equal(data.readUInt32LE(offset), rows.length, name+' record count');
    offset += 4;
    let max = 0, count = 0;
    for (const [i, row] of rows.entries()) for (const [j, expected] of row.entries()) {
        const actual = data.readDoubleLE(offset);
        offset += 8;
        const d = Math.abs(actual-expected);
        max = Math.max(max,d);
        // GPU storage uses float32. Also check the CPU source values at
        // double precision to catch changes hidden by the upload conversion.
        if (!(d <= 1e-10) || !Object.is(Math.fround(actual), Math.fround(expected))) {
            assert.fail(JSON.stringify({ name, i, j, expected, actual, d }));
        }
        ++count;
    }
    console.log(name, rows.length, 'records,', count, 'float32 values matched, max double error', max);
}
assert.equal(offset, data.length, 'unexpected trailing data');
