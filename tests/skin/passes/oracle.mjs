// From the repository root: node --experimental-transform-types tests/skin/passes/oracle.mjs
// Writes test inputs for the isolated C++ pass recorder under build/skin-passes.
// None of the generated data is consumed by the application.
import './raw.mjs';
import { record } from './record.mjs';
import { mkdirSync, writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { parseArgs } from 'node:util';

const { values } = parseArgs({
  options: {
    'no-hair': { type: 'boolean' },
    webgpu: { type: 'string' },
    out: { type: 'string', default: 'build/skin-passes' },
  },
});
const dest = resolve(values.out);
mkdirSync(dest, { recursive: true });
const src = path => import('../../../src/' + path + '.ts');
const { ADAM } = await src('sozlesme/kisi');
const { kafaKur } = await src('kafes/kafa');
const { deriIsi } = await src('doku/hazir');
const { deriBasla } = await src('doku/deri');
const { cevreAc } = await src('goz/cevre');
const { ten } = await src('doku/ten');
const { sozlukAc } = await src('doku/sozluk');
const { kulakIzKaro } = await src('doku/kulakiz');
const { LEKE_ADAM } = await src('doku/hedefiz');
const { CGPAY } = await src('hucre/cizgiag');

// Mirror sahne_isci.ts opening gaze and the worker's two-phase strand seeding.
// The skin UVs come from the undisturbed head, the lash roots from posed lids.
async function roots(kafa) {
  if (values['no-hair']) return { sayi: 0, uv: new Float32Array(), cap: new Uint8Array(), map: new Uint8Array() };
  const { kameraBasta } = await src('goz/ek');
  const { RAD } = await src('sayfa/hesap_kucuk');
  const { kilIs, kilTopla } = await src('sayfa/kil_is');
  const cam = kameraBasta();
  const bakis = Object.fromEntries(['L', 'R'].map(side => {
    const [x, y, z] = cam.map((v, i) => v - kafa.goz[side].merkez[i]);
    return [side, [Math.atan2(x, z) / RAD, Math.atan2(y, Math.hypot(x, z)) / RAD]];
  }));
  const hair = await kilTopla(yari => kilIs({ kafa, kisi: ADAM, bakis, yari }));
  return { ...hair.teller.kok, map: hair.kok };
}

const kafa = kafaKur(ADAM);
const slice = deriIsi({ kafa, kisi: ADAM, dilim: [0, 1] });
const { P, B, Y, tum } = slice;
const { bel, tablo, ks, parca, iz, oluk, ogr, cev, kub, ag } = tum;
const cv = cevreAc(cev);
const tn = ten(ADAM);
const kok = await roots(kafa);
const fields = {
  P, B, Y, bel, tablo, ks: Uint32Array.of(ks),
  parca: Float64Array.from(parca.flat()), iz: Float64Array.from(iz.flat()),
  oluk: Float64Array.from(oluk.flat()), leke: Float64Array.from(LEKE_ADAM),
  'ogr.izgara': ogr.izgara, 'ogr.kab': ogr.kab, 'ogr.renk': ogr.renk,
  'cv.kab': cv.kab, 'cv.renk': cv.renk, 'cv.ince': cv.ince,
  sozluk: sozlukAc(tn.sozluk, 400, tn.sozlukGuc), kulakIzi: kulakIzKaro(58),
  kub, ag, yuzey: new Uint32Array(), cgBytes: Uint32Array.of(CGPAY.bayt),
  uv: kok.uv, cap: kok.cap, kok: kok.map, headUV: kafa.uv, triangles: kafa.ucgen,
};
for (const [field, array] of Object.entries(fields)) {
  writeFileSync(resolve(dest, field + '.bin'), array);
}
console.log('Original head and skin', { vertices: kafa.konum.length / 3, roots: kok.sayi, ks, dest });
if (values.webgpu) {
  if (values['no-hair']) throw new Error('Material validation requires the hair roots');
  const { webgpu } = await import('./webgpu.mjs');
  await webgpu(values.webgpu, dest, slice, kok, kafa.uv);
}
const trace = await record(deriBasla, ADAM, slice, values['no-hair'] ? undefined : kok);
writeFileSync(resolve(dest, 'trace.txt'), trace);
console.log('Traced skin pass records', trace.trimEnd().split('\n').length);
