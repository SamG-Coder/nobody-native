// node --experimental-strip-types tests/head/parity.mjs PATH_TO_nobody_head_dump [ages...] [--tolerant]
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { resolve } from 'node:path';
import { kafaKur, yasAlan, yasGozler, yasKonum } from '../../src/kafes/kafa.ts';
import { icYas } from '../../src/yas/yas.ts';

const [exe, ...args] = process.argv.slice(2);
assert(exe, 'Expected the path to nobody_head_dump');
const exact = !args.includes('--tolerant');
const ages = args.filter(x => x !== '--exact' && x !== '--tolerant').map(Number);
if (!ages.length) ages.push(58, 8, 16, 24, 41, 74, 90);
assert(ages.every(Number.isFinite), 'Invalid age');

// Flatten the actual object, so adding, losing or renaming a map entry or
// changing a typed array's precision causes a structural failure.
function fields(yas) {
  const out = new Map();
  function visit(path, value) {
    if (ArrayBuffer.isView(value)) out.set(path, value);
    else if (Array.isArray(value)) out.set(path, Float64Array.from(value));
    else if (typeof value === 'number') {
      out.set(path, path.startsWith('nokta.') ? Uint32Array.of(value) : Float64Array.of(value));
    } else {
      for (const [key, val] of Object.entries(value)) {
        if (path === '' && key === 'olay') continue; // Worker timings only.
        visit(path ? path + '.' + key : key, val);
      }
    }
  }
  visit('', kafaKur({ yas }));
  visit('yasKonum', yasKonum(yas));
  const [L, R] = yasGozler(yas);
  visit('yasGozler', { L, R });
  if (yas === 58) visit('yasAlan', yasAlan());
  return out;
}

// CTest requires bit-for-bit parity. --tolerant is a diagnostic option for
// platforms with differing standard-library transcendental functions.
// Everything discrete, including all landmark names and UVs, must match exactly.
function tolerance(name) {
  if (exact) return 0;
  if (name === 'S') return 1e-8; // mm, unrounded internal template
  if (name === 'konum' || name === 'yasKonum' || name === 'yasAlan') return 3e-8; // m
  if (name === 'kalinlik') return 4e-9; // m
  if (name === 'cene' || name.startsWith('maske.')) return 1.2e-7;
  if (name.startsWith('goz.') || name.startsWith('yasGozler.')) return 1e-15; // m
  return 0;
}

function compare(age, bytes, ref) {
  let offset = 0, total = 0, different = 0, failures = 0;
  const count = ref.size;
  while (offset < bytes.length) {
    const end = bytes.indexOf(10, offset);
    assert(end !== -1, 'Missing field header');
    const [name, type, length] = bytes.toString('utf8', offset, end).split(' ');
    const source = ref.get(name);
    assert(source, 'Unexpected or duplicate native field ' + name);
    ref.delete(name);
    assert.equal(type, source.constructor.name, name + ' type');
    assert.equal(Number(length), source.length, name + ' length');
    offset = end + 1;
    const next = offset + source.byteLength;
    assert(next <= bytes.length, 'Truncated native field ' + name);
    // Make a properly aligned view of the native bytes.
    const actual = new source.constructor(bytes.buffer.slice(bytes.byteOffset + offset, bytes.byteOffset + next));
    offset = next;
    const limit = tolerance(name);
    let diff = 0, bad = 0, max = -1, index = -1;
    for (let j = 0; j < source.length; j++) {
      const a = actual[j], b = source[j];
      if (!Number.isFinite(a) || !Number.isFinite(b)) assert.fail(name + ' non-finite at ' + j);
      if (Object.is(a, b)) continue;
      diff++;
      const delta = Math.abs(a - b);
      if (delta > max) { max = delta; index = j; }
      if (limit === 0 || delta > limit) bad++;
    }
    total += source.length;
    different += diff;
    failures += bad;
    if (diff) {
      console.log(`  ${name} ${diff}/${source.length} differ, ${bad} exceed tolerance ${limit}, max ${max} at [${index}] (C++ ${actual[index]}, TS ${source[index]})`);
    }
  }
  assert.equal(ref.size, 0, 'Missing fields ' + [...ref.keys()].join(', '));
  const fraction = (100 * (total - different) / total).toFixed(7);
  console.log(`Age ${age}  ${count} fields, ${total-different}/${total} bit-identical (${fraction}%), ${failures} failures`);
  return failures;
}

let failures = 0;
const slider = Float64Array.from({ length: 329 }, (_, i) => icYas(8 + i/4));
failures += compare('slider', execFileSync(resolve(exe), ['--slider'], { windowsHide: true }), new Map([['icYas', slider]]));
console.log(exact ? 'Requiring bit-for-bit equality' : 'Using diagnostic floating-point tolerances');
for (const yas of ages) {
  const original = fields(yas);
  const bytes = execFileSync(resolve(exe), [String(yas)], { windowsHide: true, maxBuffer: 64 << 20 });
  failures += compare(yas, bytes, original);
}
assert.equal(failures, 0, 'Native head differs from TypeScript');
