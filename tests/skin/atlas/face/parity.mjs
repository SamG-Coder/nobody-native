// From the repo root after build/generated/tables.hpp is generated
// clang++ -std=c++20 -O2 -ffp-contract=off -Inative -Ibuild/generated tests/skin/atlas/face/probe.cpp native/skin/atlas/basta.cpp native/skin/atlas/vadi.cpp native/skin/atlas/bolge.cpp -o build/face_probe
// node tests/skin/atlas/face/parity.mjs build/face_probe
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { resolve } from 'node:path';
import { kafaKur } from '../../../../src/kafes/kafa.ts';
import { BOLGELER } from '../../../../src/sozlesme/kafa.ts';
import { yuzKur } from '../../../../src/doku/basta.ts';
import { ADAM } from '../../../../src/sozlesme/kisi.ts';

function input(k) {
  const chunks = [];
  const word = x => chunks.push(Buffer.from(Uint32Array.of(x).buffer));
  function array(a) {
    word(a.length);
    chunks.push(Buffer.from(a.buffer, a.byteOffset, a.byteLength));
  }
  for (const a of [k.konum, k.uv, k.ucgen, k.asil, k.bolge]) array(a);
  for (const name of ['cenesakal','biyik','yanaksakal','boyunsakal','favori']) array(k.maske[name]);
  word(Object.keys(k.egri).length);
  for (const [name, a] of Object.entries(k.egri)) {
    array(Buffer.from(name));
    array(a);
  }
  word(Object.keys(k.nokta).length);
  for (const [name, v] of Object.entries(k.nokta)) {
    array(Buffer.from(name));
    word(v);
  }
  return Buffer.concat(chunks);
}

for (const yas of [58,8,24,90]) {
  const k = kafaKur({...ADAM, yas});
  const y = yuzKur(k, ADAM);
  const data = execFileSync(resolve(process.argv[2]), [], { input: input(k), maxBuffer: 64*1024*1024 });
  const native = new Float64Array(data.buffer, data.byteOffset, data.byteLength/8);
  let cursor = 0, maxAbs = 0, exact = 0;
  function check(ref) {
    const x = native[cursor++];
    const d = Math.abs(x-ref);
    if (!(d<=1e-12)) assert.fail(JSON.stringify({ yas, cursor, ref, x, d }));
    if (d===0) ++exact;
    maxAbs = Math.max(maxAbs,d);
  }
  check(y.vadi.length);
  for (const c of y.vadi) {
    check(BOLGELER.indexOf(c.bolge));
    check(c.n.length);
    for (const p of c.n) p.forEach(check);
    c.k.forEach(check);
  }
  for (const name of Object.keys(k.nokta).sort()) {
    const p = y.nokta(name);
    p.forEach(check);
    y.uv3(p).forEach(check);
  }
  for (const name of Object.keys(k.egri).sort())
    for (const p of y.egri(name)) p.forEach(check);
  for (let j=0; j<=256; ++j) for (let i=0; i<=256; ++i) {
    const u = i/256, v = j/256;
    y.konum(u,v).forEach(check);
    y.agirlik(u,v).forEach(check);
    y.olcek(u,v).forEach(check);
    y.yonu(u,v).forEach(check);
    for (const n of ['sakal','dudak','islak','ic','oncelik']) check(y[n](u,v));
    y.yer(u,v).forEach(check);
  }
  for (let j=0; j<360; ++j) for (let i=0; i<240; ++i)
    y.uv(i-120+.25,j-215+.75).forEach(check);
  assert.equal(cursor, native.length);
  console.log({ age: yas, curves: y.vadi.length, samples: cursor, exact, maxAbs });
}
