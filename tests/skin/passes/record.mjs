// Trace the unmodified TypeScript pass planner without loading a browser.
// This checks uploads and command parameters. It does not emulate shader execution.
import assert from 'node:assert/strict';

const shortFormat = f => ({ r16float: 'r16', rg16float: 'rg16', rgba16float: 'rgba16', rgba8unorm: 'rgba8' })[f];

function hash(data) {
  const bytes = ArrayBuffer.isView(data)
    ? new Uint8Array(data.buffer, data.byteOffset, data.byteLength)
    : new Uint8Array(data);
  let h = 0x811c9dc5;
  for (let i = 0; i < bytes.length; ++i) h = Math.imul(h ^ bytes[i], 0x01000193);
  return (h >>> 0).toString(16).padStart(8, '0');
}

class BufferStub {
  constructor(source, kind) {
    this.size = typeof source === 'number' ? source : source.byteLength;
    this.key = kind + (typeof source === 'number' ? '00000000' : hash(source));
  }
  destroy() {}
}
class TextureStub {
  constructor({ size: [width, height, layers = 1], format, mipLevelCount = 1 }) {
    Object.assign(this, { width, height, format, depthOrArrayLayers: layers, mipLevelCount, key: shortFormat(format) });
    assert(this.key, format);
  }
  createView({ baseMipLevel = 0, baseArrayLayer = 0 } = {}) {
    return { key: this.key, mip: baseMipLevel, layer: baseArrayLayer };
  }
  destroy() {}
}
function bindings(entries) {
  return Object.entries(entries)
    .sort(([a], [b]) => Number(a) - Number(b))
    .map(([binding, res]) => {
      const key = (res.buffer ?? res).key;
      assert(key, 'missing binding ' + binding);
      return binding + '=' + key;
    }).join(' ');
}
function blendMode({ blend, writeMask }) {
  if (!blend) return 'none';
  if (blend.color.srcFactor === 'src-alpha') return 'pay';
  if (blend.color.srcFactor === 'dst') return writeMask === 7 ? 'kat' : 'carp';
  return blend.color.operation;
}

export async function record(deriBasla, kisi, slice, kok) {
  Object.assign(globalThis, {
    GPUBuffer: BufferStub,
    GPUTexture: TextureStub,
    GPUTextureUsage: { TEXTURE_BINDING: 1, RENDER_ATTACHMENT: 2, COPY_DST: 4, COPY_SRC: 8 },
  });
  const lines = [];
  const emit = (...parts) => lines.push(parts.join(' '));
  const device = {
    createTexture: desc => new TextureStub(desc),
    createSampler: () => ({ key: 's' }),
    createBindGroupLayout: desc => desc,
    createPipelineLayout: desc => desc,
    async createRenderPipelineAsync({ vertex, fragment }) {
      return { vertex: vertex.entryPoint, fragment: fragment.entryPoint,
        blend: blendMode(fragment.targets[0]), getBindGroupLayout() {} };
    },
    createBindGroup: ({ entries }) => Object.fromEntries(entries.map(e => [e.binding, e.resource])),
    createCommandEncoder() {
      return {
        beginRenderPass({ colorAttachments: [{ view }] }) {
          let pipeline, inputs, rect;
          return {
            setPipeline(p) { pipeline = p; },
            setBindGroup(i, b) { assert.equal(i, 0); inputs = b; },
            setBlendConstant(v) { assert.deepEqual(v, [0.5, 0.5, 0.5, 0.5]); },
            setScissorRect(...args) { rect = args; },
            draw(vertices, instances = 0) {
              assert.equal(vertices, instances === 0 ? 3 : 6);
              emit('R', pipeline.vertex, pipeline.fragment, view.key, view.layer, view.mip, pipeline.blend,
                instances, ...rect, bindings(inputs));
            },
            end() {},
          };
        },
        finish() {},
      };
    },
    queue: {
      submit() {},
      writeBuffer(_buffer, offset, data) { emit('W', offset, data.byteLength, hash(data)); },
      writeTexture({ texture, origin = [0, 0, 0] }, data, _layout, [width, height, layers = 1]) {
        emit('T', texture.key, ...origin, width, height, layers, hash(data));
      },
    },
  };
  const gpu = {
    d: device,
    async modul(_code, name) { return name; },
    async boru(_module, entry) { return entry; },
    tampon: v => new BufferStub(v, 'b'),
    duzgun: v => new BufferStub(v, 'u'),
    async bitti() {},
    is(entry, inputs, x, y = 1, z = 1) { emit('C', entry, x, y, z, bindings(inputs)); },
    async oku(buffer) {
      // A fixed counter isolates the CPU draw decision from GPU execution.
      assert.equal(buffer.size, 64);
      const counts = new Uint32Array(16);
      counts[2] = 10000;
      return counts.buffer;
    },
  };
  // The full-size startup path. Release the result before background age work
  // begins so the trace covers exactly the initial 58-year-old.
  const bake = deriBasla(gpu, kisi, 400, { kok });
  const result = await bake([slice]);
  emit('U', result.bag[0].key.slice(1));
  result.birak();
  return lines.join('\n') + '\n';
}
