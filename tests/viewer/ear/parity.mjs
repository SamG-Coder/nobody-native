// Test only. Feed both implementations exactly the same original surface so
// a difference in head generation cannot mask a transmission discrepancy.
import { mkdtempSync, rmSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { tmpdir } from 'node:os';
import { execFileSync } from 'node:child_process';
import { kafaKur } from '../../../src/kafes/kafa.ts';
import { kulakInce } from '../../../src/cizici/kulak.ts';
import { tenKur } from '../../../src/sayfa/yumusat.ts';

const folder=mkdtempSync(join(tmpdir(),'nobody-ear-'));
try {
    const k=kafaKur({yas:58});
    const ear=kulakInce(k);
    const ten=tenKur(k,{melanin:0.02,kan:0.023,oksijen:0.75},0,0).cikti;
    // src/cizici/cizici.ts adds the ear-wall correction after diffusion.
    const transmission=ear.map((v,i)=>{
        const w=ten[8*i+3];
        return Math.max(0,-w)+(w<-.8 ? v : 0);
    });
    const arrays=[
        new Uint32Array([k.bolge.length,k.ucgen.length]), k.konum, k.ucgen, k.asil, k.bolge,
        k.maske.cenesakal,k.maske.biyik,k.maske.yanaksakal,k.maske.boyunsakal,k.maske.favori,
        ear,transmission
    ];
    const fixture=join(folder,'transmission.bin');
    writeFileSync(fixture,Buffer.concat(arrays.map(a=>Buffer.from(a.buffer,a.byteOffset,a.byteLength))));
    execFileSync(process.argv[2],[fixture],{stdio:'inherit'});
} finally {
    rmSync(folder,{recursive:true,force:true});
}
