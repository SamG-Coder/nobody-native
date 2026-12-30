// Build with a C++20 compiler, native include path and strict floating point.
// clang++ -std=c++20 -O2 -ffp-contract=off -Inative native/eyes/iris.cpp native/eyes/iris_mips.cpp tests/eyes/iris_dump.cpp -o build/iris_dump
// node tests/eyes/iris_parity.mjs build/iris_dump
import { execFileSync } from 'node:child_process';
import { strict as assert } from 'node:assert';
import { haritaIsi } from '../../src/goz/harita.ts';
import { ADAM } from '../../src/sozlesme/kisi.ts';
import { gozKisi } from '../../src/goz/kisilik.ts';

const result = execFileSync(process.argv[2], [], { maxBuffer: 32 * 1024 * 1024 });
let offset = 0;
function check(actual, tag) {
  const expected = Buffer.from(actual.buffer, actual.byteOffset, actual.byteLength);
  const native = result.subarray(offset, offset += expected.length);
  assert.equal(native.length, expected.length, tag);
  if (!native.equals(expected)) {
    let differences = 0;
    let first = -1;
    for (let i = 0; i < expected.length; ++i) {
      if (native[i] !== expected[i]) {
        ++differences;
        if (first === -1) first = i;
      }
    }
    console.error(`${tag}: ${differences}/${expected.length} bytes differ, first at ${first}: native ${native[first]}, TS ${expected[first]}`);
    process.exitCode = 1;
  }
}

for (const ad of ['L', 'R']) {
  const { iris } = haritaIsi({ ad, tohum: ADAM.tohum, iris: gozKisi(ADAM).iris, parca: 'iris' });
  for (const [i, level] of iris.renk.entries()) {
    check(level.v, `${ad} colour + occlusion ${i}`);
    check(Float32Array.from(iris.yukseklik[i].v), `${ad} height ${i}`);
  }
}
assert.equal(offset, result.length);
if (!process.exitCode) console.log(`Both iris maps match all TypeScript mip levels byte-for-byte (${offset} bytes).`);
