// Node 24 generates the same dry shirt buffers as src/giysi/ek.ts. A small
// Vulkan runner dispatches the original WGSL, then check.cpp compares C++.
import {execFileSync} from 'node:child_process';
import {mkdirSync, readFileSync, writeFileSync} from 'node:fs';
import {dirname, join, resolve} from 'node:path';
import {fileURLToPath} from 'node:url';
import {kafaKur} from '../../../src/kafes/kafa.ts';
import {dik} from '../../../src/giysi/dik.ts';
import {A,N,R,NF,YK,TISORT,kalipKur} from '../../../src/giysi/kalip.ts';
import {NP,NT,MB} from '../../../src/giysi/beden.ts';
import {cocukFark} from '../../../src/giysi/cocuk.ts';
import {satirlar,astarSatir,duzYer,inceUcgen,FS,KOL} from '../../../src/giysi/yuzey.ts';
import {agirlik,beden} from '../../../src/yas/yas.ts';

const here = dirname(fileURLToPath(import.meta.url));
const exe = process.argv[2] ? resolve(process.argv[2]) : null;
const out = resolve(process.argv[3] ?? join(exe ? dirname(exe) : 'build','shirt-oracle'));
mkdirSync(out,{recursive:true});
const save = (file, data) => writeFileSync(join(out,file),data);
const f32 = (file, data) => save(file,Float32Array.from(data));

const fit = dik(TISORT,kafaKur({yas:58}));
save('P',fit.P);
save('h',fit.beden.h);
const fine=satirlar(TISORT).s, rows=[...fine,...astarSatir(TISORT)];
save('indices',Uint32Array.from([...inceUcgen(fine.length),...inceUcgen(rows.length,fine.length)]));
save('duz',duzYer(TISORT,kalipKur(TISORT),rows));
f32('satir',rows.flat());
f32('durus',[1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1]);
const gy=new Float32Array(36);
gy.set([(TISORT.yaka.kalin/2+.05)/1000,(.22+.6*TISORT.kalin)/1000,rows.length]);
save('gy',gy);
save('kum',Float32Array.from({length:4*N},(_,i)=>(i%4===3?0:fit.P[3*(i>>2)+i%4]/1000)));
save('beden',fit.beden.h.map((v,i)=>i%4 ? v : v/1000));
save('cocD',cocukFark(TISORT).D);
for(const age of [8,24,58,90]){
  const {olcek:o,kay:y}=beden(agirlik(age));
  const uz=(1-o[1])*.474+y[1], cw=Math.min(1,Math.max(0,(.95-o[0])/(.95-.73)));
  // Straight ahead view. Only gyY fields affecting position are needed.
  f32('gyY'+age,[...o,uz,...y,0,cw,1-cw,0,1]);
}
const constants = [
  ...Object.entries({A,R,YK,NP,NT}).map(([k,v])=>'const '+k+': i32 = '+v+';'),
  'const NF: u32 = '+NF+';',
  'const FS: u32 = '+FS+';',
  'const MB = vec3f('+MB.map(x=>x/1000).join(', ')+');',
  ...Object.entries(KOL).map(([k,v])=>'const '+k+': f32 = '+v+';')
].join('\n');
let binding=0;
const source=readFileSync(join(here,'../../../src/giysi/yuzey.wgsl'),'utf8')
  .split('@bag var<storage, read> vekilNo')[0]
  .replaceAll('@bag',()=> '@group(0) @binding('+(binding++)+')');
save('shirt.wgsl',constants+'\n'+source);
execFileSync('cargo',['run','--locked','--manifest-path',join(here,'Cargo.toml'),
    '--target-dir',join(out,'rust'),'--',out],{stdio:'inherit'});
if(exe) execFileSync(exe,[out],{stdio:'inherit'});
