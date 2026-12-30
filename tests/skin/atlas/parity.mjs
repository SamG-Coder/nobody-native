// node tests/skin/atlas/parity.mjs path/to/skin_atlas_dump
// Generates both heads independently. The C++ process receives no reference data.
import { execFileSync } from 'node:child_process';
import { mkdtempSync, readFileSync, rmSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import assert from 'node:assert/strict';

const fields = {
  P: Float16Array, B: Float16Array, Y: Uint8Array, bel: Float32Array, tablo: Uint32Array, ks: Uint32Array,
  parca: Float64Array, oluk: Float64Array, iz: Float64Array, leke: Float64Array,
  'ogr.izgara': Float32Array, 'ogr.kab': Float32Array, 'ogr.renk': Float32Array,
  'cv.kab': Float32Array, 'cv.renk': Float32Array, 'cv.ince': Float32Array, sozluk: Float32Array,
  kulakIzi: Uint8Array, kub: Uint32Array, ag: Uint32Array, cgBytes: Uint32Array, headUV: Float32Array,
};

function compare(native, reference) {
  let total = 0, identical = 0, errors = 0;
  for (const [field, Type] of Object.entries(fields)) {
    const read = dir => {
      const file = readFileSync(join(dir, field + '.bin'));
      return new Type(file.buffer, file.byteOffset, file.byteLength / Type.BYTES_PER_ELEMENT);
    };
    const a = read(native), b = read(reference);
    assert.equal(a.length, b.length, field + ' scalar count');
    // Only the double-precision curve generation depends on the host libm.
    const curves = field === 'parca' || field === 'oluk' || field === 'iz';
    const tolerance = curves ? 2e-12 : 0;
    let diffs = 0, max = -1, at = 0, failures = 0;
    for (let i = 0; i < a.length; i++) {
      if (!Number.isFinite(a[i]) || !Number.isFinite(b[i])) assert.fail(field + ' non-finite at ' + i);
      if (Object.is(a[i], b[i])) continue;
      ++diffs;
      const d = Math.abs(a[i] - b[i]);
      if (d > max) { max = d; at = i; }
      if (!curves || d > tolerance || !Object.is(Math.fround(a[i]), Math.fround(b[i]))) ++failures;
    }
    total += a.length;
    identical += a.length - diffs;
    errors += failures;
    console.log(field, a.length - diffs, '/', a.length, 'exact',
      ...(diffs ? ['max abs', max, 'at', at, 'C++', a[at], 'TS', b[at], 'failures', failures] : []));
  }
  console.log('Skin atlas age 58', identical, '/', total, 'bit-identical,', errors, 'outside tolerance');
  assert.equal(errors, 0);
}

const [exe, existing] = process.argv.slice(2);
assert(exe, 'Expected executable path');
const root = mkdtempSync(join(tmpdir(), 'nobody-atlas-'));
try {
  const dir = join(root, 'native');
  const oracle = fileURLToPath(new URL('../passes/oracle.mjs', import.meta.url));
  const ref = existing ? resolve(existing) : join(root, 'source');
  const opts = { windowsHide: true, stdio: 'inherit' };
  execFileSync(resolve(exe), [dir], opts);
  if (!existing) execFileSync(process.execPath, ['--experimental-strip-types', oracle, '--no-hair', '--out', ref], opts);
  compare(dir, ref);
} finally {
  rmSync(root, { recursive: true, force: true });
}
