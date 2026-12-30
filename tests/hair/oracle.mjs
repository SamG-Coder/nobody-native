// Regenerate source data for parity tests only. Run from the repository root.
import { mkdirSync, writeFileSync } from 'node:fs';
import { kafaKur } from '../../src/kafes/kafa.ts';
import { ADAM } from '../../src/sozlesme/kisi.ts';
import { kilYari, birlestir, ayvaTablo } from '../../src/kil/kok.ts';
import { deriHaritasi } from '../../src/kil/deri.ts';
import { onDeri } from '../../src/kil/tutam.ts';
import { acikKayma, halBul, kaymaUygula } from '../../src/goz/kapak_oynat.ts';

const dir = process.argv[2] || 'build/hair/reference';
mkdirSync(dir, { recursive:true });
const save = (name, b) => writeFileSync(dir + '/' + name + '.bin', b);
const saveStrings = (name, data) => {
  const raw = [];
  for (const [key,value] of Object.entries(data)) {
    const k = Buffer.from(key);
    raw.push(Buffer.from([k.length]), k, Buffer.from(Uint32Array.of(value.length).buffer),
        Buffer.from(value.buffer, value.byteOffset,value.byteLength));
  }
  save(name,Buffer.concat(raw));
};
const K = kafaKur(ADAM);
for (const key of ['konum','ucgen','asil','bolge','uv']) save(key,K[key]);
for (const key of ['egri','maske']) saveStrings(key,K[key]);
for (const key of ['L','R']) save(key, Float64Array.from([...K.goz[key].merkez,K.goz[key].yaricap]));

// src/goz/ek.ts kameraBasta() and src/sayfa/kil_is.ts bakista()
const [x,y] = [5,-7].map(v=>v*Math.PI/180);
const [cx,sx,cy,sy] = [Math.cos(x),Math.sin(x),Math.cos(y),Math.sin(y)];
const M=[[cy,-sy*sx,sy*cx],[0,cx,sx],[-sy,-cy*sx,cy*cx]];
const cam = [0,1,2].map(j=>M[0][j]*-.004+M[1][j]*.004+M[2][j]*1.53);
const angles = key => {
  const p = K.goz[key].merkez.map((v,j)=>cam[j]-v);
  return [Math.atan2(p[0],p[2])/(Math.PI/180),Math.atan2(p[1],Math.hypot(p[0],p[2]))/(Math.PI/180)];
};
const planted = {...K,konum:K.konum.slice()};
kaymaUygula(planted.konum,acikKayma(K,{L:halBul(1,angles('L')), R:halBul(1,angles('R'))}));
save('planted',planted.konum);
const output = (name,t) => {
  for(const [k,v] of Object.entries(t.kok)) if(k!=='sayi') save(name+'.'+k,v);
  for(const k of ['tel','nokta','parca','yakin']) if(t[k]) save(name+'.'+k,t[k]);
  console.log(name,t.kok.sayi,t.nokta.length,t.parca.length);
};
const a = kilYari(K,ADAM,'sac'), b = kilYari(planted,ADAM,'oteki');
output('scalp',a); output('face',b); output('all',birlestir(a,b));
save('ayva',ayvaTablo(planted));
save('tau',deriHaritasi(K,a,'tau').tau);
const pigment=deriHaritasi(planted,b,'kok').kok;
save('kok',pigment);
// On the first draw, Kil.onDeriYaz(1) replaces the frontal scalp region.
const patch=onDeri(pigment,1024,1);
for(let y=0;y<patch.boy;++y)
    pigment.set(patch.veri.subarray(y*patch.en*4,(y+1)*patch.en*4),4*((patch.y+y)*1024+patch.x));
save('kok58',pigment);
