// Run after generating build/generated/tables.hpp, from the repository root.
// clang++ -std=c++20 -O2 -fno-fast-math -ffp-contract=off -Inative -Ibuild/generated tests/skin/atlas/region/probe.cpp native/skin/atlas/bolge.cpp -o build/region_probe
// node tests/skin/atlas/region/parity.mjs build/region_probe
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { readFileSync } from 'node:fs';
import { stripTypeScriptTypes } from 'node:module';
import { resolve } from 'node:path';
import {
  ADLAR, AG_TABAN, ALACA, BOLGE, CIL, KIZARIK, KUBBE,
  agirlik, dudakMi, yasCarpan, yon,
} from '../../../../src/doku/bolge.ts';
import { filmYeri, kuruYeri, FILM_YER, KURU_YER } from '../../../../src/doku/parlak.ts';
import { ten, renkHarita } from '../../../../src/doku/ten.ts';
import { belirisYasi } from '../../../../src/doku/yasboya.ts';
import { ADAM } from '../../../../src/sozlesme/kisi.ts';

assert(process.argv[2], 'Pass the path to the compiled region probe');
const t = ten(ADAM);
// The private sayi function depends on the local "ince" table. Evaluate both
// declarations directly from the original, independently of GPU initialization.
const src = readFileSync(new URL('../../../../src/doku/deri.ts', import.meta.url), 'utf8');
const start = src.indexOf('const ince:', src.indexOf('export function deriVeri('));
const end = src.indexOf(', NS = 25,', start);
assert(start >= 0 && end > start, 'Check the original sayi declaration in deri.ts');
const declarations = stripTypeScriptTypes(src.slice(start, end));
const sayi = Function('tn', 'CIL', 'ALACA', 'KUBBE', declarations + '; return sayi;')(t, CIL, ALACA, KUBBE);
const checks = [];
function sample(input, values, tolerance = 1e-12) {
  checks.push({ input, values, tolerance });
}
sample('adam', [
  ADAM.tohum, ADAM.yas, ADAM.erkek, ADAM.melanin, ADAM.kan, ADAM.oksijen,
  t.cil, t.cilKoyu, t.alaca, t.kuru, t.gozenek, t.kubbe, t.kubRenk,
  t.kubYag, t.ortak, t.benek, t.capraz, t.yagInce, t.leke2, t.leke,
  t.iz, +t.yara, t.sakakDamari, t.sozlukGuc, t.nokta.length, ...t.kapak, ...t.dudak,
  ...[...AG_TABAN, ...KIZARIK].flatMap(([name, v]) => [ADLAR.indexOf(name), v]),
], 0);
for (const [i, ad] of ADLAR.entries()) {
  const r = BOLGE[ad];
  sample('region ' + ad, [i, r.n, r.nG, r.d, r.Dg, r.uz, r.L, r.D, r.a, r.yag, r.mel,
    r.kan, r.ok, r.sakal, ...sayi(r, ad)], 0);
}
for (let yas = 0; yas <= 95; yas += 0.25) {
  const y = yasCarpan({ yas });
  sample('age ' + yas, [y.gozenek, y.uzama, y.L, y.D, y.ikincil, y.a, y.D0, y.D1, y.ince,
    y.leke, y.damar, y.mel, y.kan, y.ok, y.yag, y.ak], 0);
}
for (let i = -1; i < ADLAR.length; ++i) {
  const w = ADLAR.map((_, j) => +(i === j));
  sample('weights ' + w.join(' '), belirisYasi(w), 0);
}
function point(x, y, z) {
  const w = agirlik(x, y);
  const dry = kuruYeri(x, y, z, 1.25);
  sample('point ' + [x, y, z].join(' '), [dudakMi(x, y), ...w, ...agirlik(x, y, false),
    ...yon(x, y), dry, ...filmYeri(x, y, z, dry, 0.4, 0.02)]);
  sample('weights ' + w.join(' '), belirisYasi(w));
}
// Test both sides of the face, the lip boundary and depth-dependent highlights.
for (let y = -160; y <= 104; y += 8)
  for (let x = -84; x <= 84; x += 6) point(x, y, 70);
for (const [x, y] of [...KURU_YER, ...FILM_YER])
  for (const z of [-40, -4, 0, 6, 70]) point(x, y, z);
const maps = [renkHarita(t.renk), renkHarita(t.renk2), renkHarita(t.oksijen), renkHarita(t.yonler, true)];
// Every 48x48 texel centre, half-step interpolants and out-of-bounds clamping.
for (let j = -1; j <= 97; ++j) for (let i = -1; i <= 97; ++i) {
  const u = i / 96, v = j / 96;
  sample('uv ' + u + ' ' + v, maps.flatMap(fn => fn(u, v)));
}
const rows = execFileSync(resolve(process.argv[2]), [], {
  input: checks.map(c => c.input).join('\n') + '\n',
  encoding: 'utf8', maxBuffer: 16 * 1024 * 1024,
}).trim().split(/\r?\n/);
assert.equal(rows.length, checks.length);
let maxAbs = 0, tested = 0, exact = 0;
for (const [i, { input, values, tolerance }] of checks.entries()) {
  const row = rows[i].trim().split(/\s+/).map(Number);
  assert.equal(row.length, values.length, input);
  for (const [j, ref] of values.entries()) {
    const delta = Math.abs(row[j] - ref);
    if (!(delta <= tolerance)) assert.fail(input + ' [' + j + '] native ' + row[j] + ', TS ' + ref);
    maxAbs = Math.max(maxAbs, delta);
    if (!delta) ++exact;
    ++tested;
  }
}
console.log(JSON.stringify({ samples: rows.length, tested, exact, maxAbs }));
