// Evaluate the source vellus geometry in head space. Replace the
// screen-space thinning, lighting and atomic draw queue with deterministic
// output slots so every knot can be compared with the native tube rings.
export function ayva(src) {
  const start = src.indexOf('@compute @workgroup_size(64) fn ayvaUret(');
  const end = src.indexOf('\n}', start);
  if (start < 0 || end < 0) throw new Error('Missing ayvaUret in kil.wgsl');
  const kernel = src.slice(start, end);
  let cursor = 0;
  function take(from, until) {
    const a = kernel.indexOf(from, cursor);
    const b = kernel.indexOf(until, a);
    if (a < 0 || b < 0) throw new Error(`ayvaUret changed between "${from}" and "${until}"`);
    cursor = b;
    return kernel.slice(a, b).trim();
  }
  return `
@group(0) @binding(8) var<storage, read> ayvaT: array<u32>;
@group(0) @binding(9) var<storage, read_write> fuzzOut: array<vec4f>;
@group(0) @binding(10) var<uniform> ayvaFirst: u32;
${take('@compute', 'let i = g.x;')}
  let i = ayvaFirst + g.x;
  if (i >= arrayLength(&ayvaT)) { return; }
  let base = g.x * 36u;
  for (var slot = 0u; slot < 36u; slot++) { fuzzOut[base + slot] = vec4f(0.0); }
  ${take('let w = ayvaT[i];', 'if (K.mm')}
  ${take('let N0 =', 'let nv =')}
  ${take('let e1 =', 'let q0 =')}
  ${take('let y = unpack4x8snorm', 'let azal =')}
  // K.isiklar[3].yay and K._a.x keep the source age and density factors.
  ${take('let n = min(', 'for (var j =')}
  let pk = 1.0;
  if (s.w == 0.0) { return; }
  ${take('for (var j =', 'let pk =')}
    ${take('var a = rast(t);', 'let o = atomicAdd')}
    ${take('for (var k =', 'let e = ekran(P);')}
      let radius = ${take('r0 * (1.0 - 0.45', ' * K.odak / e.z')};
      fuzzOut[base + 3u * j + k] = vec4f(P, radius);
    }
  }
}
`;
}
