// Isolate the CPU conversion from any WebGPU/Vulkan differences. Both runs
// execute the very same Vulkan programs. Only one uses the TS worker data.
import { execFileSync } from 'node:child_process';
import { mkdtempSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { onDeri } from '../../src/kil/tutam.ts';

const [exe, keep] = process.argv.slice(2);
if (!exe) throw new Error('Expected the path to skin_material_probe');
const dir = keep ? resolve(keep) : mkdtempSync(join(tmpdir(), 'skin-material-'));
const tool = name => fileURLToPath(new URL('./passes/'+name+'.mjs', import.meta.url));
const opts = { stdio:'inherit', windowsHide:true };
try {
  const ref = join(dir,'inputs'), native = join(dir,'native');
  execFileSync(process.execPath,['--experimental-transform-types',tool('oracle'),'--out',ref],opts);
  // kil.ts::onDeriYaz(1), applied by the live program after the worker returns.
  const rootFile=join(ref,'kok.bin');
  const roots=readFileSync(rootFile);
  const { x,y,en,boy,veri }=onDeri(roots,1024,1);
  for(let j=0;j<boy;++j) roots.set(veri.subarray(j*en*4,(j+1)*en*4), ((y+j)*1024+x)*4);
  writeFileSync(rootFile,roots);
  execFileSync(resolve(exe),[ref,ref],opts);
  execFileSync(resolve(exe),['--native',native],opts);
  execFileSync(process.execPath,[tool('compare'),ref,native],opts);
} finally {
  if(!keep) rmSync(dir,{recursive:true,force:true});
}
