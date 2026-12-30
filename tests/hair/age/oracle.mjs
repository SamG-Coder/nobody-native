// Compare the supplemental groom to the worker using the same reference head
// as the main hair parity test. No runtime data is produced by this script.
import { readFileSync, writeFileSync } from 'node:fs';
import { ADAM } from '../../../src/sozlesme/kisi.ts';
import { birlestir } from '../../../src/kil/kok.ts';
import { yakinPay } from '../../../src/kil/yakin.ts';
import { gencTeller, ardina, sigdir, PARCA_SON, yasMaske, deriPay } from '../../../src/kil/yas.ts';
const dir=process.argv[2]||'build/hair/reference';
function load(name, ctor=Uint32Array) {
    const data=readFileSync(dir+'/'+name+'.bin');
    return new ctor(data.buffer.slice(data.byteOffset,data.byteOffset+data.byteLength));
}
const egri={};
const curves=readFileSync(dir+'/egri.bin');
for(let p=0;p<curves.length;) {
    const n=curves[p++], key=curves.toString('utf8',p,p+n);
    p+=n;
    const count=curves.readUInt32LE(p);
    p+=4;
    const off=curves.byteOffset+p;
    egri[key]=new Uint32Array(curves.buffer.slice(off,off+4*count));
    p+=4*count;
}
const planted={konum:load('planted',Float32Array),ucgen:load('ucgen'),asil:load('asil'),
    bolge:load('bolge',Uint8Array),egri};
function input(prefix) {
    const get=(key,ctor)=>load(prefix+'.'+key,ctor);
    const kok={tur:get('tur',Uint8Array),cap:get('cap',Uint8Array),ak:get('ak',Uint8Array),
        ucgen:get('ucgen'),agirlik:get('agirlik',Float32Array),uv:get('uv',Float32Array)};
    kok.sayi=kok.tur.length;
    return {kok,tel:get('tel'),nokta:get('nokta'),parca:get('parca'),yakin:prefix==='scalp'?undefined:get('yakin')};
}
function output(name,t) {
    for(const k of ['tel','parca','nokta','yakin'])
        if(t[k]) writeFileSync(dir+'/young-'+name+'.'+k+'.bin',t[k]);
    console.log(name,t.kok?.sayi??t.sayi,t.nokta.length,t.parca.length,(t.yakin?.length??0)/12);
}
const a=gencTeller(planted,ADAM,input('scalp'),'sac');
const b=gencTeller(planted,ADAM,input('face'),'oteki');
output('scalp',a);
output('face',b);
const base=input('all'), both=birlestir(a,b);
const fitted=sigdir(both,PARCA_SON-48000-base.parca.length);
output('fitted',fitted);
output('trimmed',sigdir(both,both.parca.length-40000));
output('all',ardina(base,fitted));
// The runtime samples the original head for masks, even though hair roots were
// planted on the posed lids. The blend weights are uploaded as Float32Array.
const rest={konum:load('konum',Float32Array),ucgen:planted.ucgen,uv:load('uv',Float32Array)};
writeFileSync(dir+'/young-mask.bin',yasMaske({...base,genc:fitted},rest));
const weights=[], near=[];
for(let age=8;age<=90;age+=0.25) {
    weights.push(...deriPay(age));
    near.push(...yakinPay(age));
}
writeFileSync(dir+'/young-weights.bin',new Float32Array(weights));
writeFileSync(dir+'/young-near.bin',new Float32Array(near));
