// Atlas space, with coordinates expressed in the mouth basis. Each sample
// represents one covered texel. The normal and ray use a front-on view so
// the resulting multiplier stays attached to the UVs as the camera moves.
struct MouthFrame { C: vec4f, X: vec4f, Y: vec4f, Z: vec4f, kes: array<vec4f,32> }
struct Ara { a: vec3f, alt: f32, d: vec3f, p: vec3f, n: vec3f }
struct Point { x: f32, y: f32, ny: f32, fp: f32, k: f32, o: f32, t: f32, alt: f32, facing: f32 }
struct Light { m: vec3f }
struct Scene { goz: vec3f, isik: array<Light,1> }
@group(0) @binding(0) var<uniform> dbA: DudakYas;
@group(0) @binding(1) var<storage, read> agV: MouthFrame;
@group(0) @binding(2) var<storage, read> pixels: array<Point>;
@group(0) @binding(3) var<storage, read_write> results: array<vec4f>;
var<private> S: Scene;

fn sampleAt(i: u32) -> Ara {
  let v = pixels[i];
  let p = vec3f(v.x * agV.X.w, v.y, 0.0);
  // Only the projections onto Y and Z are used in this view.
  let n = vec3f(sqrt(max(0.0, 1.0 - v.ny * v.ny - v.facing * v.facing)), v.ny, v.facing);
  S.goz = p + vec3f(0.0, 0.0, 1.0);
  let lightX = agV.C.w;
  S.isik[0].m = vec3f(lightX, 0.0, sqrt(max(0.0, 1.0 - lightX * lightX)));
  return Ara(vec3f(v.k, v.o, v.t), v.alt, vec3f(v.fp,0.0,0.0), p, n);
}

@compute @workgroup_size(64) fn lip58(@builtin(global_invocation_id) id: vec3u) {
  if (id.x < arrayLength(&pixels)) {
    results[id.x] = contact(sampleAt(id.x));
  }
}
@compute @workgroup_size(64) fn lipAge(@builtin(global_invocation_id) id: vec3u) {
  if (id.x < arrayLength(&pixels)) {
    results[id.x] = aged(sampleAt(id.x));
  }
}
