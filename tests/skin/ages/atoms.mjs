// Node 24, from the project root: node tests/skin/ages/atoms.mjs <compiled-probe>
import '../passes/raw.mjs';
import { strict as assert } from 'node:assert';
import { registerHooks } from 'node:module';
import { execFileSync } from 'node:child_process';
import { readFileSync } from 'node:fs';

// Expose the original layer gains to the test without duplicating them.
registerHooks({
  load(url, context, nextLoad) {
    if (!url.endsWith('/src/doku/yaskatman.ts')) return nextLoad(url, context);
    const source = readFileSync(new URL(url), 'utf8') + '\nexport { PAY };\n';
    return { format: 'module-typescript', source, shortCircuit: true };
  },
});
const { ac, PAY } = await import('../../../src/doku/yaskatman.ts');
const { YAS_OGRENCI } = await import('../../../src/doku/yasogrenci.ts');
const ages = [8, 24, 90];
const output = execFileSync(process.argv[2], [], { maxBuffer: 8 << 20 });
let offset = 0;
for (const [layer, age] of ages.entries()) {
  const generator = ac(YAS_OGRENCI[layer], PAY[layer], layer);
  let result;
  do { result = generator.next(); } while (!result.done);
  for (const key of ['kab', 'renk', 'izgara']) {
    const expected = result.value[key];
    const count = output.readUInt32LE(offset);
    offset += 4;
    assert.equal(count, expected.length, age + ' ' + key + ' length');
    let first = -1, different = 0, max = 0;
    for (let i = 0; i < count; ++i) {
      const v = output.readFloatLE(offset + 4 * i);
      if (!Number.isFinite(v)) throw new Error('Invalid float at ' + i);
      if (Object.is(v, expected[i])) continue;
      if (first < 0) first = i;
      max = Math.max(max, Math.abs(v - expected[i]));
      ++different;
    }
    console.log({ age, key, count, different, first, max });
    if (different) {
      console.error({ native: output.readFloatLE(offset + 4 * first), expected: expected[first] });
      process.exitCode = 1;
    }
    offset += 4 * count;
  }
}
assert.equal(offset, output.length);
