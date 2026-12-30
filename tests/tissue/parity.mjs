import { kafaKur } from '../../src/kafes/kafa.ts';
import { agKur } from '../../src/fizik/ag.ts';
import { altKur } from '../../src/fizik/alt.ts';
import { KASLAR, kasKur, cekKur, agizCek } from '../../src/fizik/kas.ts';
import { Basvuru } from '../../src/fizik/basvuru.ts';
import { Denetim, yuzVeriKur, hazirla, ceneMat, CENE_ALAN } from '../../src/fizik/denetim.ts';
import { yuzeyGeom } from '../../src/fizik/cikis.ts';
import { execFileSync } from 'node:child_process';
import { readFileSync, mkdtempSync, rmSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join, resolve } from 'node:path';
import assert from 'node:assert/strict';

const tmp=mkdtempSync(join(tmpdir(),'nobody-physics-'));
let bytes;
try {
  const output=join(tmp,'data.bin');
  execFileSync(resolve(process.argv[2]),[output],{windowsHide:true});
  bytes=readFileSync(output);
} finally {
  rmSync(tmp,{recursive:true,force:true});
}

const k=kafaKur({yas:58}), ag=agKur(k);
kasKur(ag,k);
const alt=altKur(k), y=yuzVeriKur(ag,k), d=new Denetim(ag,y), b=new Basvuru(ag);
const refs = new Map();
for(const [name,field] of Object.entries(ag)) {
  if (ArrayBuffer.isView(field)) refs.set('ag.'+name,field);
  if (Array.isArray(field)) refs.set('ag.'+name,Int32Array.from(field));
}
for(const name of ['bas','kol','deg']) refs.set('alt.M.'+name,alt.M[name]);
for(const name of ['satir','dortgen']) refs.set('alt.'+name,alt[name]);
for(const [name,field] of Object.entries(y)) if(ArrayBuffer.isView(field)) refs.set('y.'+name,field);
KASLAR.forEach((muscle,i)=>refs.set('cek'+i,cekKur(ag,muscle)));
for (const a of CENE_ALAN) refs.set('jaw'+a,agizCek(ag,ceneMat(a),a));
d.au({6:.28,12:.57,26:.32,10:.65,9:.2});
for (let j=0;j<8;++j) b.adim(h=>hazirla(b,ag,y,d,d.adim(h)));
refs.set('d.kare',d.kare);
for(const field of ['e','c','bagU','bagN','hedef','duzlem','kuvvet','u','v']) refs.set('b.'+field,b[field]);
refs.set('positions',yuzeyGeom(k,ag,alt,b.u,d.kare).konum);
let total=0,failed=0;
for(let offset=0;offset<bytes.length;) {
  const sep=bytes.indexOf(10,offset);
  assert(sep>offset);
  const [name,len]=bytes.toString('ascii',offset,sep).split(' ');
  const expected=refs.get(name);
  assert(expected,'Unexpected or duplicate field '+name);
  refs.delete(name);
  assert.equal(Number(len),expected.byteLength,name);
  const data=bytes.subarray(sep+1,sep+1+expected.byteLength);
  offset=sep+1+expected.byteLength;
  total+=expected.length;
  if (data.equals(Buffer.from(expected.buffer,expected.byteOffset,expected.byteLength))) continue;
  const got=new expected.constructor(data.buffer.slice(data.byteOffset,data.byteOffset+data.byteLength));
  let count=0,max=-1,index=0;
  for(let i=0;i<expected.length;++i) {
    if (Object.is(got[i],expected[i])) continue;
    ++count;
    const delta=Math.abs(got[i]-expected[i]);
    if(delta>max) {max=delta; index=i;}
  }
  console.error(name,count,'differ, maximum',max,'at',index,got[index],expected[index]);
  failed+=count;
}
assert.equal(refs.size,0,'Missing fields '+[...refs.keys()].join(', '));
console.log(ag.n,'nodes,',ag.m,'tetrahedra,',ag.esK.length,'seams,',KASLAR.length,'muscles,',total-failed,'of',total,'values bit-identical');
assert.equal(failed,0,'Native facial simulation differs from the source CPU reference');
