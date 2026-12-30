// Use the source root-mapping shader and source patch, before the age-specific
// pass. The shader receives mask and weight data from tests/hair/age/oracle.mjs.
import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { YASDERI_WGSL } from '../../../src/kil/yas.ts';
import { onDeri } from '../../../src/kil/tutam.ts';

const [dir, reference] = process.argv.slice(2);
mkdirSync(dir, {recursive:true});
writeFileSync(dir+'/maps.wgsl', YASDERI_WGSL);
for (const age of [8, 24, 42, 52, 90]) {
    const kok = readFileSync(reference+'/kok.bin');
    const w = Math.round(32*Math.min(1,Math.max(0,(age-46)/12)))/32;
    const patch = onDeri(kok,1024,w);
    for (let y=0;y<patch.boy;++y) {
        const row = patch.veri.subarray(y*patch.en*4,(y+1)*patch.en*4);
        kok.set(row,4*((patch.y+y)*1024+patch.x));
    }
    writeFileSync(dir+'/kok'+age+'.bin',kok);
}
