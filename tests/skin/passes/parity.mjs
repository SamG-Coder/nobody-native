// Check host scheduling, uniforms, uploads and packed buffers independently
// of the shader compiler or video driver.
import { execFileSync } from 'node:child_process';
import { mkdtempSync, readFileSync, rmSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';

const probe = process.argv[2];
if (!probe) throw new Error('Expected path to skin_pass_trace');
const dir = mkdtempSync(join(tmpdir(), 'nobody-skin-passes-'));
const lines = text => text.trimEnd().split(/\r?\n/);
try {
  const oracle = fileURLToPath(new URL('./oracle.mjs', import.meta.url));
  execFileSync(process.execPath, ['--experimental-transform-types', oracle, '--out', dir], { stdio: 'inherit' });
  const expected = lines(readFileSync(join(dir, 'trace.txt'), 'utf8'));
  const actual = lines(execFileSync(probe, [dir], { encoding: 'utf8' }));
  for (let i = 0; i < Math.max(expected.length, actual.length); ++i) {
    if (actual[i] !== expected[i]) {
      throw new Error(`Skin command ${i + 1} differs\nTypeScript  ${expected[i]}\nNative      ${actual[i]}`);
    }
  }
  const count = key => actual.filter(s => s.startsWith(key + ' ')).length;
  console.log(`Skin pass parity, ${actual.length} matching records including ${count('C')} dispatches and ${count('R')} draws`);
} finally {
  rmSync(dir, { recursive: true, force: true });
}
