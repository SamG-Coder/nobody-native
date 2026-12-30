// node tests/eyes/sclera.mjs build/sclera/probe.exe
// The C++ probe links the native sclera and age-weight code. Node runs the
// original TypeScript independently and supplies the eye-space test rays.
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { haritaIsi } from '../../src/goz/harita.ts';
import { gozKisi, yasSayi } from '../../src/goz/kisilik.ts';
import { OLCU, ara, bir, kat, kis, yaricap, yum, yuzey } from '../../src/goz/olcu.ts';
import { ADAM } from '../../src/sozlesme/kisi.ts';
import { agirlik } from '../../src/yas/yas.ts';

// CPU reference for the WGSL sampler in goz.ts. gzAkRenk uses two equal,
// axis-aligned gradients. Linear mip filtering therefore uses log2(k * size).
function sample(levels, u, v, k, channel) {
  const lod = kis(Math.log2(k * levels[0].w), 0, levels.length - 1);
  const index = Math.floor(lod);
  function bilinear({ v: bytes, w, h }) {
    const stride = bytes.length / (w * h);
    const x = kis(u * w - 0.5, 0, w - 1), y = kis(v * h - 0.5, 0, h - 1);
    const i = Math.floor(x), j = Math.floor(y);
    const row = r => {
      const offset = (r * w + i) * stride + channel;
      return i === w - 1 ? bytes[offset] : ara(bytes[offset], bytes[offset + stride], x - i);
    };
    return ara(row(j), row(Math.min(h - 1, j + 1)), y - j) / 255;
  }
  return ara(bilinear(levels[index]), bilinear(levels[Math.ceil(lod)]), lod - index);
}

// gzRas and gzGur from src/goz/goz.wgsl, including uint32 overflow.
function hash(x, y) {
  const mul = n => Math.imul(n, 1664525);
  x = (mul(x) + 1013904223) | 0;
  y = (mul(y) + 1013904223) | 0;
  x = (x + mul(y)) | 0;
  y = (y + mul(x)) | 0;
  x ^= x >>> 16;
  y ^= y >>> 16;
  x = (x + mul(y)) | 0;
  return ((x ^ (x >>> 16)) & 0xffffff) / 16777215;
}
function noise(x, y) {
  const i = Math.floor(x), j = Math.floor(y);
  const row = r => ara(hash(i, r), hash(i + 1, r), yum(0, 1, x - i));
  return 2 * ara(row(j), row(j + 1), yum(0, 1, y - j)) - 1;
}

// Evaluate gzAkRenk and the view-independent parts of gzGolge in JS doubles.
// This checks material values independently of illumination and rasterization.
function shade([x, y, z, nx, ny, nz, fp], side, maps, w, params) {
  const arc = OLCU.R * Math.acos(kis(z / Math.hypot(x, y, z), -1, 1));
  const scale = arc / Math.hypot(x + 1e-5, y + 1e-5);
  const X = (x + 1e-5) * scale, Y = (y + 1e-5) * scale;
  const uv = [X / 36 + 0.5, Y / 36 + 0.5, kis(fp / 36, 1e-5, 0.1)];
  const red = sample(maps.keskin, ...uv, 0);
  const [green, blue, alpha] = [0, 1, 2].map(i => sample(maps.yumusak, ...uv, i));
  const lateral = X * side;
  const corner = yum(7.5, 14.5, Math.hypot(X, 0.8 * Y)) * ara(1, 0.72, yum(-2, 4, lateral));
  const [w8, w24, w58, w90] = w;
  const gain = side === 1 ? 0.42 * w8 + 0.34 * w24 + 0.1 * w58 : 0.06 * w8 + 0.12 * w24;
  const limbus = yum(5.5, ara(7.6, 8.8, yum(2, -4, lateral) * w58), arc);
  const age = w58 + w90;
  const rgb = [0, 1, 2].map(i => {
    let base = ara(params[i], params[i + 4], kis(corner + 0.95 * (alpha - 0.28)));
    base *= 0.885 + 0.40 * (alpha - 0.28);
    base *= ara([0.52, 0.52, 0.53][i] + gain * ara(0.35, 1, yum(0.09, 0.24, fp)), 1, limbus);
    if (side === 1) base *= 1 + 0.48 * w8 * w24;
    const absorption = blue * [0.22, 0.34, 0.20][i] + age * corner * [0.02, 0.07, 0.16][i]
      + (1 + 0.45 * age) * green * [0.15, 0.85, 0.82][i]
      + (1 + 0.45 * age) * red * (1.15 + 0.50 * noise(1.4 * X, 1.4 * Y)) * (1 - 0.40 * corner) * [0.2, 1.35, 1.28][i]
      + [0.08, 0.42, 0.44][i] * corner ** 2 * ara(0.3, 1, yum(4, -4, lateral));
    return ara(base, base * Math.exp(-absorption), params[3]);
  });
  const radius = Math.hypot(x, y / 0.9576), angle = Math.atan2(y, x);
  const g1 = noise(angle * 6 + 40, 1), vertical = Math.abs(Math.sin(angle));
  const width = 0.50 + 0.14 * vertical - 0.17 * (w8 + w24);
  const edge = 5.88 + 0.16 * w24 + 0.06 * g1 + 0.05 * noise(angle * 17 + 90, radius * 1.5)
    + 0.02 * noise(angle * 45 + 300, radius * 3) - 0.1 * vertical;
  const t = z > 0 ? yum(edge - width, edge + width, radius) : 1;
  const cover = kis(t + t * (1 - t) * (0.40 * noise(angle * 26 + 500, radius * 2.8) + 0.18 * noise(angle * 60 + 900, radius * 9)));
  const arcus = cover === 1 ? 0 : params[7] * yum(4.55, 5, radius) * yum(5.78, 5.40, radius)
    * ara(yum(0.35, 0.9, vertical), 1, 0.65 * params[13]) * (0.80 + 0.28 * g1);
  const perturb = (a, b) => 0.020 * cover * (noise(2.6 * x + a, 2.6 * y + a) + 0.5 * noise(6.1 * x + b, 6.1 * y + b));
  let normal = bir([nx + perturb(7, 0), ny + perturb(31, 50), nz]);
  let roughness = ara(0.018, 0.08, cover ** 2);
  if (cover < 1) {
    const jitter = 0.30 * noise(0.7 * x + 5, 0.7 * y + 5);
    const film = (f, bias) => noise((1.15 * x + jitter) * f + bias, (0.90 * y + jitter) * f + bias);
    const ripple = (a, b, c) => (0.026 * film(0.95, a) + 0.011 * film(2.7, b) + 0.004 * film(7.5, c))
      * (1 - cover) * ara(1, 0.62, params[19]);
    normal = bir([normal[0] + ripple(11, 3, 19), normal[1] + ripple(47, 71, 53), normal[2]]);
    roughness = ara(roughness, ara(0.036, 0.078, yum(-0.35, 0.45, film(0.6, 29))) * ara(1, 0.55, params[19]), 1 - cover);
  }
  return [...rgb, cover, arcus, roughness, ...normal];
}

const ages = Array.from({length: 329}, (_, i) => 8 + i / 4);
const cases = ['L', 'R'].flatMap(ad => [58, 8, 16.25, 24, 42.5, 73.25, 90].map(age => [ad, age]));
const probes = [];
for (let j = 0; j < 32; ++j) {
  for (const [i, theta] of [0, 0.14, 0.29, 0.38, 0.412, 0.445, 0.46, 0.47, 0.48, 0.49, 0.50, 0.515, 0.53, 0.55, 0.61, 0.72, 0.84, 1, 1.4, 1.7, 2.2].entries()) {
    const angle = 2 * Math.PI * (j + 0.13) / 32;
    const ray = [Math.cos(angle) * Math.sin(theta), Math.sin(angle) * Math.sin(theta), Math.cos(theta)];
    const p = kat(ray, yaricap(ray));
    const footprint = [0, 0.03, 0.077, 0.12, 0.26, 0.92, 4][(i + j) % 7];
    probes.push([...p, ...bir(yuzey(p).g), footprint]);
  }
}
const input = [ages.length, ...ages, probes.length, ...probes.flat(), cases.length,
  ...cases.flatMap(([ad, age]) => [age, Number(ad === 'L')])].join(' ') + '\n';
const result = execFileSync(process.argv[2], [], { input, maxBuffer: 32 * 1024 * 1024 });
let offset = 0, byteCount = 0, mipCount = 0, maxError = 0;
function readU32() { const n = result.readUInt32LE(offset); offset += 4; return n; }
function compare(expected, tolerance, name) {
  for (const [i, ref] of expected.entries()) {
    const actual = result.readDoubleLE(offset);
    offset += 8;
    const error = Math.abs(actual - ref);
    assert.ok(error <= tolerance, `${name}[${i}] native ${actual}, reference ${ref}, error ${error}`);
    maxError = Math.max(maxError, error);
  }
}
function compareMips(levels, name) {
  assert.equal(readU32(), levels.length, name);
  for (const [index, {v}] of levels.entries()) {
    assert.equal(readU32(), v.byteLength, name);
    const actual = result.subarray(offset, offset + v.byteLength);
    if (!actual.equals(v)) {
      let first = -1, count = 0;
      for (let i = 0; i < v.length; ++i) {
        if (actual[i] !== v[i]) {
          if (first === -1) first = i;
          ++count;
        }
      }
      assert.fail(`${name} mip ${index} differs in ${count} bytes, first at ${first}, native ${actual[first]}, TS ${v[first]}`);
    }
    offset += v.byteLength;
    byteCount += v.byteLength;
    ++mipCount;
  }
}
const person = gozKisi(ADAM);
for (const age of ages) {
  compare([...agirlik(age), ...yasSayi(person, age)], 1e-13, `Age ${age}`);
}
const references = {};
for (const [ad, age] of cases) {
  const maps = references[ad] ??= haritaIsi({ ad, tohum: ADAM.tohum, parca: 'damar' }).damar;
  if (age === 58) {
    compareMips(maps.keskin, ad + ' sharp');
    compareMips(maps.yumusak, ad + ' soft');
  }
  const w = agirlik(age), params = yasSayi(person, age);
  for (const [i, p] of probes.entries()) {
    compare(shade(p, ad === 'L' ? 1 : -1, maps, w, params), 1e-9, `${ad} age ${age} point ${i}`);
  }
}
assert.equal(offset, result.length);
console.log(`Sclera matches ${mipCount} TS mip levels (${byteCount} bytes), ${ages.length} ages and ${cases.length * probes.length} JS material probes. Maximum absolute error ${maxError}.`);
