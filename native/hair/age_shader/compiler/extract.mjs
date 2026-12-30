// The original module assembles this pass from the age, eyebrow and clump
// templates. Import it once at build time so those tables stay authoritative.
import { writeFileSync } from 'node:fs';
import { YAS_WGSL } from '../../../../src/kil/yas.ts';
writeFileSync(process.argv[2], YAS_WGSL);
