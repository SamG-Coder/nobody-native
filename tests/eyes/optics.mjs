import { execFileSync } from 'node:child_process';
import assert from 'node:assert/strict';
import { OLCU, YUZEY_TABLO, bir, carp, fresnel, gozDon, kat, kir, nok, top, yuzey } from '../../src/goz/olcu.ts';
import { KAPPA, SAHNE_F, gozBebegi } from '../../src/goz/bakis.ts';
import { GOZLER } from '../../src/kafes/hedef.ts';
import { PORTRE_BAKIS } from '../../src/goz/portre.ts';

const input = [], expected = [...YUZEY_TABLO];
for (const age of [8,24,39,58,75,90]) expected.push(gozBebegi(SAHNE_F,age));
for (const [i,centre] of GOZLER.entries()) {
  const m = centre.map(c => c/1000);
  input.push(...m);
  const p = PORTRE_BAKIS.map((x,k) => x-m[k]);
  const x = Math.atan2(p[0],p[2])*180/Math.PI;
  const y = Math.atan2(p[1],Math.hypot(p[0],p[2]))*180/Math.PI;
  expected.push(...gozDon(x+(i===0 ? 1 : -1)*KAPPA[0], y+KAPPA[1]).flat());
}
let rays = 0;
for (const angle of [0,3,30,51,75,88]) {
  const a = angle*Math.PI/180, c = Math.cos(a), s = Math.sin(a);
  for (let i=-13; i<=13; ++i) for(let j=-13; j<=13; ++j) {
    const x = i*0.615, y = j*0.615;
    const o = [c*x+40*s,y,9-s*x+40*c], d = [-s,0,-c];
    input.push(...o,...d);
    ++rays;
    const t = carp(o,d);
    expected.push(t);
    if(t<0) continue;
    const p = top(o,kat(d,t)), n = bir(yuzey(p).g);
    expected.push(...p,...n,...kir(d,n,1/OLCU.n),fresnel(-nok(d,n)));
  }
}
const actual = execFileSync(process.argv[2],[],{input:input.join(' '),encoding:'utf8',maxBuffer:4<<20}).trim().split(/\s+/).map(Number);
assert.equal(actual.length,expected.length);
let maxError=0;
expected.forEach((value,i) => {
  const e = Math.abs(value-actual[i]);
  if (i < YUZEY_TABLO.length) assert.equal(e,0,'surface table ['+i+']');
  assert(e<1e-9,'optical value '+i+': '+actual[i]+' vs '+value);
  maxError = Math.max(e,maxError);
});
console.log('Surface lookup, gaze, pupil, and',rays,'ray probes passed. Maximum absolute error',maxError);
