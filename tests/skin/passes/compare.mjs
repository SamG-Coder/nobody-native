// Compare both the complete exported maps and the head's UV footprint.
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import assert from 'node:assert/strict';

const [, , webgpu, vulkan] = process.argv;
if (!webgpu || !vulkan) throw new Error('Expected WebGPU and native Vulkan output directories');

const size = 4096;
function mask() {
  const arr = (file, ctor) => {
    const b = readFileSync(join(webgpu, file));
    return new ctor(b.buffer, b.byteOffset, b.byteLength/4);
  };
  const uv = arr('headUV.bin', Float32Array), triangles = arr('triangles.bin', Uint32Array);
  const result = new Uint8Array(size*size);
  for (let i = 0; i < triangles.length; i += 3) {
    const a = 2 * triangles[i], b = 2 * triangles[i+1], c = 2 * triangles[i+2];
    const x0 = size*uv[a]-.5, y0 = size*uv[a+1]-.5;
    const x1 = size*uv[b]-.5, y1 = size*uv[b+1]-.5;
    const x2 = size*uv[c]-.5, y2 = size*uv[c+1]-.5;
    const minX = Math.max(0, Math.ceil(Math.min(x0,x1,x2)));
    const minY = Math.max(0, Math.ceil(Math.min(y0,y1,y2)));
    const maxX = Math.min(size-1, Math.floor(Math.max(x0,x1,x2)));
    const maxY = Math.min(size-1, Math.floor(Math.max(y0,y1,y2)));
    const det = (x1-x0)*(y2-y0) - (x2-x0)*(y1-y0);
    if (det === 0) continue;
    for (let y = minY; y <= maxY; ++y) for (let x = minX; x <= maxX; ++x) {
      const u = ((x-x0)*(y2-y0) - (x2-x0)*(y-y0)) / det;
      const v = ((x1-x0)*(y-y0) - (x-x0)*(y1-y0)) / det;
      if (u >= 0 && v >= 0 && u+v <= 1) result[y*size+x] = 1;
    }
  }
  return result;
}
const occupied = mask();

function pair(file) {
  const a = readFileSync(join(webgpu, file)), b = readFileSync(join(vulkan, file));
  assert.equal(a.byteLength, b.byteLength);
  assert(a.byteLength);
  return [a, b];
}

function distribution(hist) {
  const total = hist.reduce((n,h) => n + h, 0);
  let sum = 0, sq = 0, max = 0;
  for (let i = 1; i < hist.length; ++i) if (hist[i]) {
    sum += i*hist[i];
    sq += i*i*hist[i];
    max = i;
  }
  const pct = q => {
    let cumulative = 0;
    for (let i = 0; i < hist.length; ++i)
      if ((cumulative += hist[i]) >= q * total) return i;
  };
  return { samples: total, exact: hist[0]/total, mae: sum/total,
    rms: Math.sqrt(sq/total), p95:pct(.95), p99:pct(.99), p999:pct(.999), max };
}

function texture(file, labels, covered = false) {
  const [a, b] = pair(file);
  assert.equal(a.byteLength, size * size * 4);
  const hist = labels.map(() => new Uint32Array(256));
  for (let i = 0; i < a.length; i += 4) {
    if (covered && !occupied[i >> 2]) continue;
    for (let k = 0; k < 3; ++k) ++hist[k][Math.abs(a[i+k] - b[i+k])];
    const x = a[i+3], y = b[i+3];
    if (labels.length === 4) ++hist[3][Math.abs(x-y)];
    else {
      ++hist[3][Math.abs((x&15) - (y&15))];
      ++hist[4][Math.abs((x>>4) - (y>>4))];
    }
  }
  return Object.fromEntries(labels.map((name,i) => [name, distribution(hist[i])]));
}

function reflectance() {
  const [a,b] = pair('f0.bin').map(v => new Float32Array(v.buffer, v.byteOffset, v.byteLength/4));
  let sum = 0, sq = 0;
  const deltas = a.map((v,i) => Math.abs(v - b[i])).sort();
  for (const d of deltas) { assert(Number.isFinite(d)); sum += d; sq += d*d; }
  const n = deltas.length;
  return { samples:n, mae:sum/n, rms:Math.sqrt(sq/n), p95:deltas[Math.floor(n*.95)],
    p99:deltas[Math.floor(n*.99)], p999:deltas[Math.floor(n*.999)], max:deltas[n-1] };
}

const maps = covered => ({
  ...texture('albedo.rgba', ['red','green','blue','roughness'], covered),
  ...texture('normal.rgba', ['normalX','normalY','normalZ','oil','film'], covered),
});
console.log(JSON.stringify({
  all:maps(false),
  covered:maps(true),
  F0:reflectance()
}, null, 2));
