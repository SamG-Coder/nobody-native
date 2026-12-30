// cmake --build build --config Release --target nobody_lids_dump
// ctest --test-dir build -C Release -R lids_parity --output-on-failure
import { strict as assert } from 'node:assert';
import { execFileSync } from 'node:child_process';
import { kafaKur } from '../../src/kafes/kafa.ts';
import { agEgri, halBul, kapakKayma, kaymaUygula, kurguAl } from '../../src/goz/kapak_oynat.ts';
import { pinarAg, rafAg, siviAg } from '../../src/goz/kapak.ts';
import { PORTRE_BAKIS } from '../../src/goz/portre.ts';
import { KAPPA } from '../../src/goz/bakis.ts';
import { gozDon } from '../../src/goz/olcu.ts';

const k = kafaKur();
const sides = ['L', 'R'];
const rig = kurguAl(k);
const pose = Object.fromEntries(sides.map(side => {
  const [dx, dy, dz] = PORTRE_BAKIS.map((c, i) => c - k.goz[side].merkez[i]);
  const x = Math.atan2(dx, dz) * 180 / Math.PI;
  const y = Math.atan2(dy, Math.hypot(dx, dz)) * 180 / Math.PI;
  return [side, {
    ...halBul(1, [x, y], 0, side),
    don: gozDon(x + (side === 'L' ? 1 : -1) * KAPPA[0], y + KAPPA[1])
  }];
}));
const pos = k.konum.slice();
kaymaUygula(pos, kapakKayma(k, pose));
const input = [];
const checks = [];
const bytes = a => Buffer.from(a.buffer, a.byteOffset, a.byteLength);
for (const side of sides) {
  const paths = ['ust_on', 'ust_arka', 'alt_on', 'alt_arka'].map(a => k.egri['kapak_' + a + '_' + side]);
  input.push(bytes(Float64Array.from(k.goz[side].merkez)));
  for (const path of [...paths, ...rig[side].dis]) {
    assert.equal(path.length, 73);
    for (const v of path) input.push(bytes(pos.subarray(3*v, 3*v+3)));
  }
  const e = agEgri(k, pos, side);
  const { don } = pose[side];
  for (const [part, grid] of Object.entries({
    pinar: pinarAg(e,don), raf: rafAg(e,don), sivi: siviAg(e,.30,don)
  })) {
    for (const a of ['konum', 'normal', 'ek', 'ucgen']) checks.push([side + '.' + part + '.' + a, grid[a]]);
  }
}
const buf = execFileSync(process.argv[2], [], { input: Buffer.concat(input), maxBuffer: 4*1024*1024 });
let offset = 0;
for (const [tag, ref] of checks) {
  const val = buf.subarray(offset, offset += ref.byteLength);
  assert.equal(val.length,ref.byteLength,tag);
  const source = bytes(ref);
  if (source.equals(val)) continue;
  let max = 0, count = 0, first = -1;
  for (let j = 0; j < ref.length; j++) {
    const actual = ref instanceof Uint32Array ? val.readUInt32LE(j*4) : val.readFloatLE(j*4);
    if (val.readUInt32LE(j*4) !== source.readUInt32LE(j*4)) {
      if (first === -1) first = j;
      count++;
    }
    max = Math.max(max,Math.abs(ref[j]-actual));
  }
  console.error(tag, {count, max, first, nativeBits: val.readUInt32LE(first*4), sourceBits: source.readUInt32LE(first*4)});
  process.exitCode = 1;
}
assert.equal(offset, buf.length);
if (!process.exitCode) console.log('Both lids match the source byte-for-byte for positions, normals, attributes and indices ('+offset+' bytes).');
