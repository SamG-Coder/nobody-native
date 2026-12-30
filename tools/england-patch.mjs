// Export only the integration paths, including new files, without changing either
// checkout's index. Check the result against a clean index at the pinned base.
import { spawnSync } from 'node:child_process';
import { mkdtempSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';

const base = '442add1f8b59ced84ba6c320650320e135a626d3';
const published = '04c55994b4d56a8b4fc119bf2fb289603dd66779';
const root = fileURLToPath(new URL('../integration/', import.meta.url));
const cwd = join(root,'EnglandRPG');
const tmp = mkdtempSync(join(tmpdir(),'nobody-index-'));
function git(args,input) {
  const p = spawnSync('git', args, {cwd, input, windowsHide: true, maxBuffer: 8<<20,
    env:{...process.env,GIT_INDEX_FILE:join(tmp,'index')}});
  if (p.status !== 0) throw Error(p.error || p.stderr.toString() || args.join(' '));
  return p.stdout;
}
try {
  if (![base,published].includes(git(['rev-parse','HEAD']).toString().trim())) throw Error('Unexpected EnglandRPG revision');
  git(['read-tree',base]);
  git(['add','--','src','shaders','tools/nobody.ps1','tools/nobody-walk.ps1','docs/running.md']);
  const paths=git(['diff','--cached','--name-only',base]).toString().trim().split('\n');
  if (!paths.includes('src/scene/nobody.rs')) throw Error('Missing loader');
  console.log(paths.join('\n'));
  git(['diff','--cached','--check',base]);
  const patch=git(['-c','diff.suppressBlankEmpty=true','diff','--cached','--no-ext-diff','--binary','--full-index',base]);
  const targetTree=git(['write-tree']).toString();
  git(['read-tree',base]);
  git(['apply','--cached','--whitespace=error','-'],patch);
  if (git(['write-tree']).toString()!==targetTree) throw Error('Patch verification failed');
  writeFileSync(join(root,'EnglandRPG.patch'),patch);
  console.log('Verified EnglandRPG tree',targetTree);
} finally {
  rmSync(tmp,{recursive:true,force:true});
}
