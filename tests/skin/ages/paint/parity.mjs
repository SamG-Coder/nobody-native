import { execFileSync } from 'node:child_process';
import { mkdtempSync, readFileSync, rmSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { yasBoyaKur } from '../../../../src/doku/yasboya.ts';

const n = 512, m = 129;
const bel = new Float32Array(m*m*2), density = new Uint8Array(n*n), metric = new Uint8Array(n*n*4);
for (let i=0; i<m*m; ++i) {
    bel[2*i] = 15+(i%233)*.25;
    bel[2*i+1] = (i%101)/64;
}
for (let i=0; i<n*n; ++i) {
    density[i] = (i*17+Math.floor(i/n))%156;
    metric[4*i] = 64+(i*7)%70;
    metric[4*i+1] = 110+(i*23)%37;
    metric[4*i+2] = 52+(i*11)%65;
}
const ages = [8, 15.25, 24, 45, 90];
const dir = mkdtempSync(join(tmpdir(),'nobody-paint-'));
const output = join(dir,'paint.bin');
let actual;
try {
    execFileSync(process.argv[2],[output,...ages.map(String)]);
    actual = readFileSync(output);
} finally {
    rmSync(dir,{recursive:true,force:true});
}
const spots = [];
const iter = yasBoyaKur(n,bel,density,2*n,metric,(i,map)=>{ spots[i]=map; });
let result;
do { result=iter.next(); } while (!result.done);
const paint=result.value;
let pos = 0;
const errors = [];
function check(name, bytes) {
    const ref = Buffer.from(bytes.buffer, bytes.byteOffset, bytes.byteLength);
    const native = actual.subarray(pos,pos+ref.length);
    if (!native.equals(ref)) {
        let mismatches=0, first=-1;
        for (let i=0;i<ref.length;++i) if (native[i]!==ref[i]) {
            if (first===-1) first=i;
            ++mismatches;
        }
        errors.push(`${name} differs at ${mismatches} bytes, first [${first}] got ${native[first]} expected ${ref[first]}`);
    }
    pos += ref.length;
}
check('sabit',paint.sabit);
check('sabit2',paint.sabit2);
for (const [i,map] of spots.entries()) check(`benek ${i}`,map);
let colour,light;
for (const age of ages) {
    colour = paint.karo(age) ?? colour;
    light = paint.isik(age) ?? light;
    check(`age ${age} colour`,colour);
    check(`age ${age} light`,light);
    check(`age ${age} uniforms`,Float64Array.from(paint.sayi(age)));
}
if (pos!==actual.length) errors.push('unexpected dump size');
if (errors.length) throw Error(errors.join('\n'));
console.log(`Age paint verified for ages ${ages.join(', ')}, ${pos} bytes equal`);
