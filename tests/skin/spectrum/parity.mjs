// In a Visual Studio x64 developer shell, from the repository root with build/ present:
// cl /std:c++20 /utf-8 /O2 /fp:strict /EHsc /Inative /Fobuild/ /Febuild/spectrum_test.exe tests/skin/spectrum/dump.cpp native/skin/spectrum.cpp
// node tests/skin/spectrum/parity.mjs build/spectrum_test.exe
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { resolve } from 'node:path';
import * as ref from '../../../src/cizici/renk.ts';
import { BOLGELER } from '../../../src/sozlesme/kafa.ts';

assert(process.argv[2], 'Pass the compiled spectrum test executable as the first argument');
const calls = [];
function probe(op, ...args) {
  const fn = [ref.deriRengi, ref.isikRengi, ref.isikRengi, ref.srgb, ref.dogrusal, ref.lab, ref.xyzRgb, ref.dE00][op];
  const name = fn.name;
  const expected = [fn(...args)].flat();
  const row = [op, ...args.flat()];
  while (row.length < 7) row.push(0);
  calls.push({ name, args, row, expected });
}

for (const region of Object.values(ref.TEN)) probe(0, ...region.ten);
for (const m of ref.TABLO.mel) for (const k of ref.TABLO.kan) for (const o of ref.TABLO.oks) probe(0, m, k, o);
for (const T of [1800, 3200, 5300, 6500, 10000]) {
  probe(1, T);
  probe(2, T, 5600);
}
for (const x of [-0.125, 0, 0.0031308, 0.00313080001, 0.04045, 0.0404500001, 1, 1.5]) {
  probe(3, x);
  probe(4, x);
}
for (const v of [[0, 0, 0], [1, 1, 1], [0.95047, 1, 1.08883], [1, 0, 0], [0, 1, 0], [0, 0, 1]]) {
  probe(5, v);
  probe(6, v);
}
// Zero chroma, wraparound, and violet hue rotation all take distinct CIEDE2000 paths.
probe(7, [50, 0, 0], [50, 0, 0]);
probe(7, [50, 2, -5], [50, 0, 0]);
probe(7, [50, 40, 2], [50, 40, -2]);
probe(7, [50, 2.6772, -79.7751], [50, 0, -82.7485]);
let state = 0xf2de15;
const random = () => ((state = (Math.imul(state, 1664525) + 1013904223) >>> 0) / 4294967296);
const triplet = () => [random(), random(), random()];
for (let i = 0; i < 256; ++i) {
  probe(0, random() * 0.15, random() * 0.15, random());
  probe(2, 1800 + random() * 8000, 4500 + random() * 2000);
  probe(3, random());
  probe(4, random());
  probe(5, triplet());
  probe(6, triplet());
  probe(7, ref.lab(triplet()), ref.lab(triplet()));
}

// Every finite binary16 value, every midpoint, and values on both sides of each tie.
// A binary32 intermediate rounds near-ties back to ties. Check both conversion paths.
const positive = new Float16Array(Uint16Array.from({ length: 0x7c00 }, (_, i) => i).buffer);
const samples = [Infinity, -Infinity, NaN];
for (const [i, a] of positive.entries()) {
  const mid = (a + (positive[i + 1] ?? 65536)) / 2;
  const step = mid * Number.EPSILON;
  for (const x of [a, mid - step, mid, mid + step]) samples.push(x, -x);
}
const values = Float64Array.from(samples);
const halves = new Float16Array(values.length * 2);
for (const [i, x] of values.entries()) {
  halves[i * 2] = x;
  halves[i * 2 + 1] = Math.fround(x);
}
const input = Buffer.concat([
  Buffer.from(Uint32Array.of(values.length).buffer),
  Buffer.from(values.buffer),
  Buffer.from(Float64Array.from(calls.flatMap(call => call.row)).buffer),
]);
const out = execFileSync(resolve(process.argv[2]), [], { input, maxBuffer: 4 * 1024 * 1024 });
let offset = 0;
function exact(label, data) {
  const expected = Buffer.from(data.buffer, data.byteOffset, data.byteLength);
  const actual = out.subarray(offset, offset += expected.length);
  assert.equal(actual.length, expected.length, label);
  if (!actual.equals(expected)) {
    const first = expected.findIndex((b, i) => actual[i] !== b);
    assert.fail(`${label} first different byte ${first}, native ${actual[first]}, reference ${expected[first]}`);
  }
}

exact('binary16 conversion', halves);
console.log(`All ${halves.length} binary16 conversions match.`);
const lut = ref.renkTablosu();
exact('binary32 LUT', lut);
exact('binary16 upload', new Float16Array(lut));
for (const name of BOLGELER) {
  const { ten, yag } = ref.TEN[name];
  exact('region name', Buffer.from(name + '\0'));
  exact(name, Float64Array.from([...ten, ...yag]));
  exact(name + ' translucency', Uint8Array.of(+ref.SIZAR.test(name)));
}
console.log(`LUTs match all ${lut.length} channels at both precisions. All ${BOLGELER.length} regions match.`);

const peaks = {};
for (const { name, args, expected } of calls) {
  for (const y of expected) {
    const x = out.readDoubleLE(offset);
    offset += 8;
    const error = Math.abs(x - y);
    // Host libm and V8 can differ by a few ulps before the Lab and distance transforms.
    const tolerance = ['lab', 'dE00'].includes(name) ? 1e-11 : 1e-13;
    assert(error <= tolerance, `${name}(${args}) native ${x}, reference ${y}, delta ${error}`);
    peaks[name] = Math.max(error, peaks[name] ?? 0);
  }
}
assert.equal(offset, out.length);
console.log(`${calls.length} probes passed. Maximum absolute errors by function`, peaks);
