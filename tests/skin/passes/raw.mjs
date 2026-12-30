// The original TypeScript imports WGSL sources as strings through Vite.
// Reproduce that one import convention for test-only Node 24 execution.
import { readFileSync } from 'node:fs';
import { registerHooks } from 'node:module';

registerHooks({
  load(url, context, nextLoad) {
    if (!url.endsWith('.wgsl?raw')) return nextLoad(url, context);
    const code = readFileSync(new URL(url), 'utf8');
    return {
      format: 'module',
      shortCircuit: true,
      source: 'export default ' + JSON.stringify(code) + ';',
    };
  },
});
