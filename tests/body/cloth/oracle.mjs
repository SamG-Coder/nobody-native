// Generate regression inputs with Node 24 directly from the original TS.
// Run as node tests/body/cloth/oracle.mjs [path-to-check.exe] [output-directory].
import { execFileSync } from 'node:child_process';
import { writeFileSync, mkdirSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { kafaKur } from '../../../src/kafes/kafa.ts';
import { KAZAK, TISORT, kalipKur } from '../../../src/giysi/kalip.ts';
import { dik } from '../../../src/giysi/dik.ts';
import { ilkYer } from '../../../src/giysi/oturt.ts';
import { COCUK, cocukDik, uzakC } from '../../../src/giysi/cocuk_dik.ts';
import { gorunenDeri } from '../../../src/giysi/yuzey.ts';

const exe = process.argv[2] && resolve(process.argv[2]);
const root = process.argv[3] ?? join(exe ? dirname(exe) : 'build', 'cloth-oracle');
mkdirSync(root, { recursive: true });
function save(name, data) {
  writeFileSync(join(root, name), Buffer.from(data.buffer, data.byteOffset, data.byteLength));
}
for (const [name, pattern] of [['adult', kalipKur(TISORT)], ['child', kalipKur(COCUK, uzakC)]]) {
  save(name + '.yol', pattern.yol);
  if (name === 'adult') save('initial', ilkYer(TISORT, pattern));
  for (const stride of [4, 2, 1]) for (const stretch of [0, 1]) {
    for (const [field, value] of Object.entries(pattern.kisit(stride, stretch))) {
      save([name, stride, stretch, field].join('.'), value);
    }
  }
}
const adult = kafaKur({ yas: 58 }), child = kafaKur({ yas: 8 });
save('adult.konum', adult.konum);
save('child.konum', child.konum);
save('ucgen', adult.ucgen);
save('bolge', adult.bolge);
const fit = dik(TISORT, adult);
save('sweater.P', dik(KAZAK, adult).P);
save('visible', gorunenDeri(adult, fit.P));
save('bodyTriangles', fit.ucgen);
for (const [name, result] of [['adult', fit], ['child', cocukDik(child, adult, fit.P)]]) {
  save(name + '.P', result.P);
  save(name + '.h', result.beden.h);
  save(name + '.devam', result.beden.devam);
}
if (exe) execFileSync(exe, [root], { stdio: 'inherit' });
