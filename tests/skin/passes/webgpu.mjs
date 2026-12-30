// Optional hardware oracle. Run the original full-size TypeScript skin pass
// planner with Dawn and apply the same static material export as in Vulkan.
import { readFileSync, writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { Gpu } from '../../../src/ortak/gpu.ts';
import { ADAM } from '../../../src/sozlesme/kisi.ts';
import { deriBasla, deriKod } from '../../../src/doku/deri.ts';
import { renkTablosu } from '../../../src/cizici/renk.ts';

export async function webgpu(module, dest, slice, kok, uv) {
  const { create, globals } = await import(pathToFileURL(resolve(module)));
  Object.assign(globalThis, globals);
  navigator.gpu = create([]);
  const g = await Gpu.ac();
  // Dawn's N-API binding does not yet recognize Float16Array. An unsigned
  // view presents the exact same half-precision bit pattern for upload.
  const queue = g.d.queue;
  const writeTexture = queue.writeTexture.bind(queue);
  queue.writeTexture = (to, data, layout, size) => writeTexture(to,
    data instanceof Float16Array ? new Uint16Array(data.buffer, data.byteOffset, data.length) : data, layout, size);
  const save = (file, data) => writeFileSync(resolve(dest, file), data);
  console.log('WebGPU device', g.bilgi);
  const extract = readFileSync(new URL('../../../native/skin/extract.wgsl', import.meta.url), 'utf8');
  const pass = await g.boru(deriKod(0) + '\n' + extract, 'extract');
  const skin = await deriBasla(g, ADAM, 400, { kok, tembel:true })([slice]);
  console.log('WebGPU skin', skin.say);
  try {
    const lut = g.d.createTexture({ size: [64, 64, 4], dimension: '3d', format: 'rgba16float',
      usage: GPUTextureUsage.TEXTURE_BINDING | GPUTextureUsage.COPY_DST });
    g.d.queue.writeTexture({ texture: lut }, new Float16Array(renkTablosu()),
      { bytesPerRow: 64 * 8, rowsPerImage: 64 }, [64, 64, 4]);
    const roots = g.d.createTexture({ size: [1024, 1024], format: 'rgba8unorm',
      usage: GPUTextureUsage.TEXTURE_BINDING | GPUTextureUsage.COPY_DST });
    g.d.queue.writeTexture({ texture: roots }, kok.map, { bytesPerRow: 4096 }, [1024, 1024]);
    const n = 4096, rows = 128;
    const buffer = g.tampon(n * rows * 16), params = g.duzgun(16);
    const albedo = new Uint32Array(n * n), normal = new Uint32Array(n * n);
    const f0 = new Float32Array(n * n);
    for (let y = 0; y < n; y += rows) {
      g.d.queue.writeBuffer(params, 0, new Uint32Array([n, y, rows, 0]));
      g.is(pass, { ...skin.bag, 6: lut, 7: roots, 8: params, 9: buffer }, n/8, rows/8);
      const b = await g.oku(buffer), data = new Uint32Array(b), floats = new Float32Array(b);
      for (let i = 0; i < n * rows; ++i) {
        albedo[y*n + i] = data[i*4];
        normal[y*n + i] = data[i*4 + 1];
        f0[y*n + i] = floats[i*4 + 2];
      }
    }
    const specular = new Float32Array(uv.length / 2);
    const texel = x => Math.min(n-1, Math.max(0, x*n-.5));
    const lerp = (a,b,t) => a + t*(b-a);
    for (let i = 0; i < specular.length; ++i) {
      const x = texel(uv[2*i]), y = texel(uv[2*i+1]);
      const a = Math.floor(x), b = Math.floor(y);
      const row = j => lerp(f0[j*n+a], f0[j*n+Math.min(n-1,a+1)], x-a);
      specular[i] = Math.max(0, Math.min(1, lerp(row(b), row(Math.min(n-1,b+1)), y-b)));
    }
    save('albedo.rgba', albedo);
    save('normal.rgba', normal);
    save('f0.bin', specular);
    save('webgpu.json', JSON.stringify({ device:g.bilgi, ...skin.say }, null, 2));
  } finally {
    skin.birak();
    g.kapat();
    delete navigator.gpu;
  }
}
