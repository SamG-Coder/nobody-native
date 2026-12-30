// Port the browser's alanKur orchestration to the original JS *CPU*
// reference solver. This compares native CPU fields, not GPU rounding.
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { resolve } from 'node:path';
import { kafaKur } from '../../src/kafes/kafa.ts';
import { agKur } from '../../src/fizik/ag.ts';
import { KASLAR, kasKur, cekKur, agizCek, kasNo } from '../../src/fizik/kas.ts';
import { Basvuru, AYAR } from '../../src/fizik/basvuru.ts';
import { ALAN_B, CENE_ALAN, Denetim, KARE, ceneMat, hazirla, yuzVeriKur } from '../../src/fizik/denetim.ts';

const data = execFileSync(resolve(process.argv[2]), [], { windowsHide: true, maxBuffer: 8 << 20 });
const actual = new Float32Array(data.buffer, data.byteOffset, data.byteLength / 4);
const head = kafaKur({ yas:58 }), ag = agKur(head);
kasKur(ag,head);
const contacts = yuzVeriKur(ag,head), stride = ag.n * ALAN_B;
assert.equal(actual.length, 3*stride);
const expected = new Float16Array(actual.length), f = Math.fround;

function solve(index) {
  const z = new Basvuru(ag), d = new Denetim(ag,contacts);
  const jaw = index >= KASLAR.length, angle = jaw ? CENE_ALAN[index-KASLAR.length] : 0;
  const springs = jaw ? agizCek(ag,ceneMat(angle),angle) : cekKur(ag,KASLAR[index]);
  if (!jaw) { d.kasEk.set(index*2,1); d.kasEk.set(index*2+1,1); }
  const full = d.adim(AYAR.h);
  const sweeps = 400, isin = 0.4*sweeps;
  let t = 0;
  z.dur(sweeps, () => {
    const r = Math.min(1,(t+4)/isin), q = full.slice();
    t += 4;
    for (let j=KARE.kas; j<KARE.alan; j+=2) q[j] *= r;
    q.fill(0,KARE.alan);
    q.set(ceneMat(angle*r),KARE.cene);
    q[KARE.tut+3] = r;
    hazirla(z,ag,contacts,d,q);
    for (let i=0; i<ag.n; i++) {
      const p = 4*i;
      if (springs[p+3] <= 0) continue;
      z.tutH.set(springs.subarray(p,p+3),p);
      z.tutH[p+3] = f(springs[p+3]*q[KARE.tut+3]);
    }
  }, { ara:4, ro:0.985, isin });

  // Mirror the f32 operations in coz.wgsl alanYaz then store as binary16.
  let peak = 0;
  for (let i=0; i<ag.n; i++) {
    const p = 4*i, k = springs[p+3], o = 3*i;
    const t = Math.min(1,Math.max(0,f(f(f(ag.X[o])+f(.006))/f(.012))));
    const s = f(f(t*t)*f(3-f(2*t)));
    for (const [channel,w] of jaw ? [[2,1]] : [[0,s],[1,f(1-s)]]) {
      const dest = channel*stride + i*ALAN_B;
      for (let a=0; a<3; a++) {
        const u = f(z.u[o+a]);
        expected[dest+a] = f(w*f(u - (jaw ? f(z.bagU[o+a]) : 0)));
        expected[dest+4+a] = f(w*f(k*f(springs[p+a]-u)));
        peak = Math.max(peak,Math.abs(expected[dest+a]));
      }
      expected[dest+3] = f(w*k);
    }
  }
  assert(peak > 0.001, 'No visible equilibrium displacement');
}

solve(kasNo('elmacik_buyuk',0)/2);
solve(KASLAR.length);
let different = 0, max = 0, index = -1;
for (let i=0; i<expected.length; ++i) {
  assert(Number.isFinite(expected[i]) && Number.isFinite(actual[i]));
  if (Object.is(actual[i],expected[i])) continue;
  const error = Math.abs(actual[i]-expected[i]);
  if (error>max) { max=error; index=i; }
  ++different;
}
console.log(`Equilibrium fields, left/right smile and 10° jaw, ${expected.length} values, ${different} differences`);
if (different) console.error(`Peak error ${max} at ${index}`);
assert.equal(different,0);
