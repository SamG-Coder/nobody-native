// node tests/skin/atlas/ogrenci/parity.mjs path/to/compiled/probe.exe
import { strict as assert } from 'node:assert';
import { mkdtempSync, readFileSync, rmSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { execFileSync } from 'node:child_process';
import { ogrenciAc, kulakAc, boyunAc, ortaAc, yanAc } from '../../../../src/doku/ogrencikur.ts';

const directory = mkdtempSync(join(tmpdir(), 'nobody-ogrenci-'));
try {
    const output = join(directory, 'probe.bin');
    execFileSync(process.argv[2], [output]);
    const bytes = readFileSync(output);
    const o = ogrenciAc(), ear = kulakAc(), neck = boyunAc(), mid = ortaAc(), side = yanAc();
    let offset = 0;
    function compare(name, reference, tolerance) {
        const native = new reference.constructor(bytes.buffer, bytes.byteOffset + offset, reference.length);
        let maxError = 0, differences = 0, worst = 0;
        for (let i = 0; i < reference.length; ++i) {
            const delta = Math.abs(native[i] - reference[i]);
            assert(Number.isFinite(delta));
            if (!Object.is(native[i], reference[i])) ++differences;
            if (delta > maxError) {
                maxError = delta;
                worst = i;
            }
        }
        console.log({name, values: reference.length, differences, maxError});
        assert(maxError <= tolerance, `${name}[${worst}]: ${native[worst]} vs ${reference[worst]}`);
        offset += reference.byteLength;
    }
    for (const name of ['kab', 'renk', 'izgara']) compare(name, o[name], 0);
    const samples = [];
    for (let j = 0; j <= 40; ++j) for (let i = 0; i <= 40; ++i) {
        const u = i/40, v = j/40;
        for (const name of ['ph','pr','hlo','hin','mel','kan','ok','gm','gk',
                            'hor','parla','puruz','goz','aGuc','aOlcek'])
            samples.push(o.oku(name, u, v));
        samples.push(...(mid(u,v) ?? [-100,-100,-100]), ...side(u,v));
        for (const sign of [-1, 1]) {
            samples.push(...ear([sign*(66+31*u), -33+69*v, -29+44*u]));
            samples.push(...neck([sign*(60-60*u), -190+155*v, -45+60*v]));
        }
    }
    compare('samples', Float64Array.from(samples), 1e-12);
    assert.equal(offset, bytes.length);
} finally {
    rmSync(directory, { recursive: true });
}
