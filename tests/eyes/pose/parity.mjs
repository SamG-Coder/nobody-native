// node --experimental-strip-types tests/eyes/pose/parity.mjs PATH_TO_nobody_pose_dump [ages...]
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { mkdtempSync, rmdirSync, unlinkSync, writeFileSync } from 'node:fs';
import { endianness, tmpdir } from 'node:os';
import { join, resolve } from 'node:path';
import { kafaKur, yasAlan, yasGozler } from '../../../src/kafes/kafa.ts';
import { acikKayma, halBul, KAPALI, kapakBirles, kapakKayma, kapakTablo, kapakYari,
  kaymaUygula, KAYIT, kurguAl, kurguEs, SUTUN, tekKayma, YANLAR } from '../../../src/goz/kapak_oynat.ts';
import { hal58, kapakPayi, kenarOturt, portreHal, yasHal } from '../../../src/goz/kapak_hedef.ts';
import { PORTRE_BAKIS } from '../../../src/goz/portre.ts';
import { agirlik, ANAHTAR, SIRA } from '../../../src/yas/yas.ts';

assert.equal(endianness(), 'LE');
const [executable, ...args] = process.argv.slice(2);
assert(executable, 'Expected the path to nobody_pose_dump');
const ages = args.length ? args.map(Number) : [58, 8, 16, 24, 41, 74, 90];
assert(ages.every(age => Number.isFinite(age) && age >= 8 && age <= 90), 'Invalid age');
const perEye = fn => Object.fromEntries(YANLAR.map((side, i) => [side, fn(side, i)]));
const baseHead = kafaKur({ yas: 58 });
const base = kurguAl(baseHead);
const baseline = kapakTablo(base);
const centres = YANLAR.map(side => baseHead.goz[side].merkez);

// kameraBasta from goz/ek.ts is bundled with browser-only WGSL imports.
// Apply its inverse head rotation to the initial studio camera, as in
// sayfa/sahne_isci.ts, before the hair worker calls halBul without a side.
function plantingPose(side) {
  const [x, y] = [5, -7].map(v => v * Math.PI / 180);
  const [cx, sx, cy, sy] = [Math.cos(x), Math.sin(x), Math.cos(y), Math.sin(y)];
  const cam = [cy * -0.004 - sy * 1.53, -sy * sx * -0.004 + cx * 0.004 - cy * sx * 1.53,
    sy * cx * -0.004 + sx * 0.004 + cy * cx * 1.53];
  const [a, b, c] = cam.map((v, i) => v - baseHead.goz[side].merkez[i]);
  const rad = Math.PI / 180;
  return halBul(1, [Math.atan2(a, c) / rad, Math.atan2(b, Math.hypot(a, c)) / rad]);
}

// Prepare the same keyframe deltas that yas/hazir.ts sends to KapakKart.
// kurguEs reuses the age-58 surface graph and vertex order for both eyes.
const frames = new Map();
let offsets;
function keyframe(index) {
  if (frames.has(index)) return frames.get(index);
  offsets ??= yasAlan();
  const age = ANAHTAR[index], eyes = yasGozler(age);
  const start = SIRA.indexOf(index) * baseHead.konum.length;
  const head = {
    ...baseHead,
    konum: baseHead.konum.map((v, i) => v + offsets[start + i]),
    goz: perEye((side, i) => ({ ...baseHead.goz[side], merkez: eyes[i] })),
  };
  const target = kurguEs(head, base, age);
  const diff = kapakBirles(perEye(side => kapakYari(target[side], base[side])));
  const pay = kapakPayi(baseline.kenar, diff.kenar, index);
  kenarOturt(baseline.kenar, diff, index, centres, pay);
  const frame = { target, pay, rim: diff.kenar };
  frames.set(index, frame);
  return frame;
}

function portrait(head, age) {
  const pose = perEye(side => portreHal(head.goz[side].merkez, side));
  if (age === 58) return kapakKayma(head, perEye(side => hal58(pose[side])), base);
  const w = agirlik(age), pay = [0, 0];
  const mixed = perEye(side => ({ ...base[side], on: base[side].on.slice(), tablo: base[side].tablo.slice() }));
  // Apply each delta separately, rounding to float32 at the same points
  // as kapak_kart.ts. The two closing arcs follow the four rim rows.
  const size = 4 * 4 * SUTUN;
  for (const index of SIRA) {
    if (!w[index]) continue;
    const frame = keyframe(index);
    for (let i = 0; i < 2; i++) pay[i] += w[index] * frame.pay[i];
    YANLAR.forEach((side, s) => {
      const { on, tablo } = mixed[side];
      const target = frame.target[side].on, rest = base[side].on;
      assert.equal(target.length, rest.length);
      for (let i = 0; i < on.length; i++) on[i] += w[index] * Math.fround(target[i] - rest[i]);
      for (let i = 0; i < tablo.length; i++) {
        const slot = i < size ? s * size + i : size + 4 * SUTUN * s + i;
        tablo[i] += w[index] * frame.rim[slot];
      }
    });
  }
  return kapakKayma(head, perEye(side => yasHal(pose[side], w, pay)), mixed);
}

// A paired 2 mm cheek lift with inward compression and a small outward bulge.
// Feed both implementations the same rounded post-solver positions in metres.
function tissuePositions() {
  const result = baseHead.konum.slice();
  for (let i = 0; i < result.length; i += 3) {
    const [x, y, z] = baseHead.konum.subarray(i, i + 3);
    for (const [cx, cy, cz] of centres) {
      const dx = (x - cx) / 0.018, dy = (y - cy + 0.013) / 0.014, dz = (z - cz - 0.010) / 0.021;
      const weight = Math.exp(-(dx * dx + dy * dy + dz * dz));
      result[i] -= 0.0013 * dx * weight;
      result[i + 1] += 0.002 * weight;
      result[i + 2] += 0.00075 * weight;
    }
  }
  return result;
}

// kapak.wgsl cek() projected onto each rim vertex's spherical basis. The
// original CPU reference takes this shader-side operation as a callback.
function rimPull(k, input, lower, column) {
  const v = 3 * k.capa[lower][column];
  const u = [0, 1, 2].map(i => 1000 * (input[v + i] - baseHead.konum[v + i]) * (i ? 1 : k.yon));
  const scale = Math.min(1, 9 / Math.max(1e-3, Math.hypot(...u)));
  const [x, y, z] = u.map(n => n * scale);
  const a = 4 * (lower * SUTUN + column);
  const sx = Math.sin(k.tablo[a]), sy = Math.sin(k.tablo[a + 1]);
  const cx = Math.cos(k.tablo[a]), cy = Math.cos(k.tablo[a + 1]);
  return [(x * cx - z * sx) / Math.max(cy, 0.4) / 13.2,
    (x * (-sy * sx) + y * cy + z * (-sy * cx)) / 13.2];
}

function overlay(input, squint, closed, raised) {
  const positions = input.slice();
  const eyes = perEye((side, g) => {
    const k = base[side], centre = centres[g];
    const [x, y, z] = PORTRE_BAKIS.map((p, i) => p - centre[i]);
    const gaze = [Math.atan2(x, z) * 180 / Math.PI, Math.atan2(y, Math.hypot(x, z)) * 180 / Math.PI];
    const open = 1 - closed[g];
    const state = halBul(open, gaze, squint, side);
    state.don = portreHal(centre, side).don;
    state.ust -= raised * (0.3 * KAPALI) * open;
    state.alt -= raised * (0.1 * 1.5) * open;
    const h = hal58(state);
    // The GPU expands each source record once per UV copy. Keep the input
    // displacement on the corresponding draw vertex even across a seam.
    const expanded = { ...k, on: kapakYari(k).kay };
    const field = new Float32Array(3 * expanded.on.length / KAYIT);
    for (let i = 0; i < k.kopya.length; i++) {
      const v = 3 * k.kopya[i];
      for (let c = 0; c < 3; c++) field[3 * i + c] = input[v + c] - baseHead.konum[v + c];
    }
    const delta = tekKayma(expanded, h, undefined, field, (lower, col) => rimPull(k, input, lower, col));
    for (let i = 0; i < k.kopya.length; i++) {
      const v = 3 * k.kopya[i];
      for (let c = 0; c < 3; c++) positions[v + c] = baseHead.konum[v + c] + delta[3 * i + c];
    }
    const eye = Float64Array.from(centre);
    eye[2] -= 0.0007 * h.kirp;
    return eye;
  });
  return { positions, eyes };
}

function check(age, planting) {
  const label = `age ${age} ${planting ? 'planting' : 'portrait'}`;
  const head = kafaKur({ yas: age });
  const shift = planting ? acikKayma(baseHead, perEye(plantingPose)) : portrait(head, age);
  const positions = head.konum.slice();
  kaymaUygula(positions, shift);
  return checkNative(label, [String(age), ...(planting ? ['--planting'] : [])], head.konum, positions);
}

function checkPhysics() {
  const dir = mkdtempSync(join(tmpdir(), 'nobody-pose-'));
  const path = join(dir, 'positions.f32');
  const input = tissuePositions();
  let failures = 0;
  try {
    writeFileSync(path, input);
    for (const [closed, raised] of [[[0, 0], 0.28], [[1, 0.51], 0.15]]) {
      const squint = 0.45;
      const { positions, eyes } = overlay(input, squint, closed, raised);
      const label = `age 58 tissue squint ${squint} closed ${closed} raised ${raised}`;
      const argv = ['58', '--overlay', path, ...[squint, ...closed, raised].map(String)];
      failures += checkNative(label, argv, input, positions, eyes);
    }
  } finally {
    unlinkSync(path);
    rmdirSync(dir);
  }
  return failures;
}

function checkNative(label, argv, input, positions, eyes) {
  const moved = positions.reduce((count, v, i) => count + Number(v !== input[i]), 0);
  assert(moved > 0, 'Expected an active lid deformation');
  const bytes = execFileSync(resolve(executable), argv, { windowsHide: true, maxBuffer: 16 << 20 });
  let offset = 0, mismatches = 0;
  function compare(name, reference) {
    const length = bytes.readUInt32LE(offset);
    assert.equal(length, reference.length, `${label} ${name} length`);
    offset += 4;
    const start = bytes.byteOffset + offset;
    const native = new reference.constructor(bytes.buffer.slice(start, start + reference.byteLength));
    offset += reference.byteLength;
    let diff = 0, max = -1, index = -1;
    for (let i = 0; i < length; i++) {
      assert(Number.isFinite(reference[i]) && Number.isFinite(native[i]), `${label} ${name}[${i}] is non-finite`);
      if (Object.is(native[i], reference[i])) continue;
      diff++;
      const delta = Math.abs(native[i] - reference[i]);
      if (delta > max) { max = delta; index = i; }
    }
    mismatches += diff;
    if (diff) console.error(`${label} ${name} ${diff}/${length} differ, max ${max} at ${index} (C++ ${native[index]}, TS ${reference[index]})`);
  }
  compare('konum', positions);
  for (const side of YANLAR) {
    compare('kapak_ust_dis_' + side, base[side].dis[0]);
    compare('kapak_alt_dis_' + side, base[side].dis[1]);
    if (eyes) compare('goz.' + side, eyes[side]);
  }
  assert.equal(bytes.length, offset, 'Unexpected native output length');
  console.log(`${label}  ${positions.length} coordinates (${moved} moved), ${4 * SUTUN} contour indices, ${mismatches} bit mismatches`);
  return mismatches;
}

let failures = 0;
for (const age of ages) {
  failures += check(age, false);
  if (age === 58) {
    failures += check(age, true);
    failures += checkPhysics();
  }
}
assert.equal(failures, 0, 'Native lid pose differs from TypeScript');
