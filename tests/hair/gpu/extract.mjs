// Extract the ORIGINAL WGSL geometry from the TypeScript project. No shading,
// projection, camera clipping, or screen-space decimation in this probe.
import {readFileSync, writeFileSync, mkdirSync} from 'node:fs';
import {join} from 'node:path';
import {normaller} from '../../../src/kil/kok.ts';
import {kuyruk, yakinPay} from '../../../src/kil/yakin.ts';
import {ayva} from './ayva.mjs';

const [out,reference] = process.argv.slice(2);
mkdirSync(out,{recursive:true});
const read = (file,Type) => {
  const b=readFileSync(join(reference,file+'.bin'));
  return new Type(b.buffer,b.byteOffset,b.byteLength/Type.BYTES_PER_ELEMENT);
};
const n=normaller(read('planted',Float32Array),read('ucgen',Uint32Array),read('asil',Uint32Array));
writeFileSync(join(out,'normal.bin'),n);
writeFileSync(join(out,'teller.bin'),kuyruk(read('all.tel',Uint32Array),[read('all.yakin',Uint32Array)],58));
// The age shader writes only the primary rows. The original worker keeps
// its reverse-ordered alternate beard tail and updates six weights there.
const weights = Array.from({length:91},(_,age)=>yakinPay(age));
writeFileSync(join(out,'age-pay.bin'),new Float32Array(weights.flat()));
const src=readFileSync(new URL('../../../src/kil/kil.wgsl',import.meta.url),'utf8');
const wgsl=src.replace(/\/\*[\s\S]*?\*\//g,' ').replace(/\/\/[^\n]*/g,'');
function span(start,end,after='') {
  const p=wgsl.indexOf(after);
  const a=wgsl.indexOf(start,p), b=wgsl.indexOf(end,a+start.length);
  if(p<0||a<0||b<0) throw new Error('Missing WGSL source between '+start+' and '+end);
  return wgsl.slice(a,b);
}
const layer='fn donustur(';
const pieces=[
  span('struct Tel {','@group(0) @binding(2)'),
  span('@group(0) @binding(4)','struct Nokta'),
  '@group(0) @binding(7) var<storage,read_write> probe: array<vec4f>;',
  '@group(0) @binding(11) var<storage,read_write> interval: array<vec2u>;',
  span('fn kare2','const OZ'),
  span('fn sikligi','fn tutamIsik'),
  span('const TUT58A','fn tutamli'),
  span('const TUTILIK58','fn uzakFavori'),
  span('fn kirPay','fn koyuYer'),
  span('const ONC =','fn boyTonu'),
  span('fn sigma','}', 'fn boyTonu')+'}',
  span('fn v3(', 'fn nokYaz'),
  span('fn yaricapi','fn kilAgzi'),
  span('const YAK =','fn gecis('),
  span('fn gencSakal(', '}')+'}',
  span('const YENI58','const ISIKLIK'),
  span('fn durus()', 'let V0 = normalize(K.goz - kok)'),
  // Keep the age shader's explicit absence rule. Inactive source rows can
  // have no tangent or length, and never enter the original knot loop.
  'if (r0 <= 0.0 || yPay <= 0.0) { interval[i]=vec2u(0u); probe[q.ilk]=vec4f(0.0); return; }',
  // Record the source shader's actual near-beard slot selection. Native
  // meshes weld each continuation to its parent, sharing one knot.
  'interval[i] = select(vec2u(0u),vec2u(u32(yA),u32(yM)),yT);',
  span('let yk = select','yuva = yk.x;',layer),
  'let gencSac=saturate(-8.0*yk.x);',
  span('let pig = unpack2x16float(q.pigment);','akS =',layer),
  'let '+span('akS = select','akTavan =',layer),
  span('let yasa = select','let ort = sikligi',layer),
  'let mk=m;',
  span('let bol = select','let bitis',layer),
  span('let gs = gencSakal','if (gs >',layer),
  span('for (var j = 0u; j < mk; j++)','let V = normalize(K.goz - P);',layer),
  span('let psi = psi0','let e = ekran(P);',layer),
  span('let rp = r * select','* pay * K.odak',layer),
  '* yPay; probe[q.ilk + j] = vec4f(P, rp); }}',
  ayva(src)
];
writeFileSync(join(out,'probe.wgsl'),pieces.join('\n'));
