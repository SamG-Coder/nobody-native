// node tests/skin/extra/grid/parity.mjs <path to native grid dump executable>
import { execFileSync } from 'node:child_process';
import { mkdtempSync, readFileSync, rmSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { agTampon } from '../../../../src/hucre/cizgiag.ts';
import { yuzCizgiEkle } from '../../../../src/doku/yuzcizgi90.ts';
import { izEkle } from '../../../../src/doku/izler.ts';

const expected = izEkle(yuzCizgiEkle(agTampon()));
const dir = mkdtempSync(join(tmpdir(), 'nobody-grid-'));
try {
  const path = join(dir, 'grid.bin');
  execFileSync(process.argv[2], [path]);
  const data = readFileSync(path);
  if (data.length !== expected.byteLength) throw new Error(`Expected ${expected.byteLength} bytes, got ${data.length}`);
  let n = 0;
  for (let i = 0; i < expected.length; ++i) {
    const actual = data.readUInt32LE(i * 4);
    if (expected[i] === actual) continue;
    if (n++ < 10) console.error(`word ${i}: ${actual}, expected ${expected[i]}`);
  }
  if (n) throw new Error(`${n} word differences`);
  console.log(`Skin line and mark buffer matches all ${data.length} bytes`);
} finally {
  rmSync(dir, {recursive:true, force:true});
}
