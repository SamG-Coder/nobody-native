// Compare all channels against a fresh run of the upstream TS generator.
// The reference generator does not participate in native asset production.
import { execFileSync } from 'node:child_process'
import assert from 'node:assert/strict'
import { ADAM } from '../../src/sozlesme/kisi.ts'
import { agizKur, agizYas } from '../../src/agiz/kur.ts'
import { dilAg } from '../../src/agiz/dil.ts'
import { dudakBoya } from '../../src/agiz/dudakboya.ts'
import { dudakKazanc } from '../../src/agiz/dudak_renk.ts'

const poses = [[0,0,0,0,0], [.5,.25,.3,0,0], [1,0,0,0,0], [0,-.7,-.4,0,.1], [0,0,0,1,0], [0,0,0,0,1]]
for (const yas of [58,8,24,90]) {
  const native = execFileSync(process.argv[2], [String(yas)], { maxBuffer: 20 << 20 })
  let offset = 0, changed = 0, peak = 0
  function compare(name, src) {
    const length = native.readUInt32LE(offset)
    offset += 4
    assert.equal(length, src.length, name+' length')
    const end = offset + 4 * length
    if (!native.subarray(offset, end).equals(Buffer.from(src.buffer,src.byteOffset,src.byteLength))) {
      for (let i=0; i<length; ++i) {
        const integer = src instanceof Uint32Array
        const value = integer ? native.readUInt32LE(offset+4*i) : native.readFloatLE(offset+4*i)
        const diff = Math.abs(value - src[i])
        if (diff > 0) { ++changed; peak = Math.max(diff, peak) }
        // Integer topology must match. Allow rounding of elementary functions in f32.
        if (!(diff <= (integer ? 0 : 1e-6 + 1.2e-7 * Math.abs(src[i])))) {
          throw new Error('age '+yas+' '+name+'['+i+'] reference='+src[i]+' native='+value)
        }
      }
    }
    offset = end
  }
  const m = agizKur({ ...ADAM, yas })
  compare('mouth.v',m.kose); compare('mouth.u',m.ucgen); compare('mouth.u2',m.ucgen2)
  for (const [uzat,kaldir,yana,yut,cek] of poses) {
    const d=dilAg({uzat,kaldir,yana,yut,cek},m.k)
    compare('tongue.v',d.v); compare('tongue.u',d.u); compare('tongue.u2',d.u2)
  }
  if (yas===58) for (const a of [8,16,24,37.5,58,70,90]) compare('agizYas '+a,agizYas(m.dis,ADAM,a).Y)
  if (yas===58) for (let a=8; a<=90; a+=.5) {
    compare('lip uniforms '+a, Float32Array.from(dudakBoya(a)))
    compare('lip gains '+a, dudakKazanc(a))
  }
  assert.equal(offset, native.length)
  console.log({ age:yas, oralVertices:m.kose.length/16, oralIndices:m.ucgen.length, tonguePoses:poses.length, changed, peak })
}
