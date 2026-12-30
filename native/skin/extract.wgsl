// Material export in the same UV frame as cizici/uvtek.wgsl. Rest strain and
// perfusion are neutral. The game supplies all light, visibility and shadows.
@group(0) @binding(6) var nbLut: texture_3d<f32>;
@group(0) @binding(7) var nbRoots: texture_2d<f32>;
@group(0) @binding(8) var<uniform> nbBand: vec4u; // size, first row, rows, reserved
@group(0) @binding(9) var<storage, read_write> nbMaterial: array<vec4u>;

// cizici/temel.wgsl deriRenk. The CPU LUT is the 31-wavelength model.
fn nbSkin(mel: f32, kan: f32, oks: f32) -> vec3f {
  let t = vec3f(log(clamp(mel, 0.005, 0.15) / 0.005) / log(30.0),
                log(clamp(kan, 0.001, 0.15) / 0.001) / log(150.0),
                clamp((oks - 0.3) / 0.65, 0.0, 1.0));
  return textureSampleLevel(nbLut, dOrn, (t * vec3f(63.0, 63.0, 3.0) + 0.5) / vec3f(64.0, 64.0, 4.0), 0.0).rgb;
}

fn nbSrgb(x: vec3f) -> vec3f {
  return select(12.92 * x, 1.055 * pow(max(x, vec3f(0.0)), vec3f(1.0/2.4)) - 0.055, x > vec3f(0.0031308));
}

// doku/yassapma.ts applies a low-frequency normal adjustment on the 8 and
// 24 year meshes. Evaluate that same adjustment in tangent space, using
// the two local UV directions tu=(1,0) and tv=(cos,sin).
fn nbAgeNormal(uv: vec2f, cs: f32, grad: vec2f) -> vec3f {
  let p = (uv - vec2f(0.1,0.2)) / vec2f(0.8,0.7);
  if (dA.agr.x + dA.agr.y < 0.004 || any(p < vec2f(0.0)) || any(p > vec2f(1.0))) {
    return normalize(vec3f(-grad, 1.0));
  }
  let en = f32(textureDimensions(dRenk).x);
  let xy = vec2f(0.25,0.5)*en + vec2f(64.0,128.0) + clamp(p*96.0,vec2f(0.5),vec2f(95.5));
  let k = round(textureSampleLevel(dRenk,dOrn,xy/en,1,0.0).xy*25500.0)/100.0;
  let e = (k - 128.0) * 0.0016740;
  let n = normalize(vec3f(e.x + cs*e.y, sqrt(1.0-cs*cs)*e.y, 1.0));
  let t = normalize(vec3f(1.0,0.0,0.0) - n.x*n);
  return normalize(n - grad.x*t - grad.y*cross(n,t));
}

@compute @workgroup_size(8,8,1)
fn extract(@builtin(global_invocation_id) id: vec3u) {
  if (id.x >= nbBand.x || id.y >= nbBand.z) { return; }
  let pitch = 1.0 / f32(nbBand.x);
  let uv = (vec2f(vec2u(id.x, id.y + nbBand.y)) + 0.5) * pitch;
  let d = deri(uv, vec2f(pitch,0.0), vec2f(0.0,pitch), vec3f(0.0));
  let roots = textureSampleLevel(nbRoots, dOrn, uv, 0.0);
  let colour = nbSkin(d.melanin, d.kan, d.oksijen) * max(roots.rgb, vec3f(1e-3));
  let roughness = sqrt(sqrt(max(0.0, d.puruz.x * d.puruz.y)));

  // Deri.egim is the slope along each *unit* UV direction. Convert the
  // covectors of cizici/cizim.wgsl egik to the game's orthonormal TBN frame,
  // retaining skew of the measured UV metric (P4).
  let metric = 3.0 * dPk(4, uv).xyz - vec3f(0.0,1.5,0.0);
  let cs = clamp(dot(metric.xy, metric.yz) / max(length(metric.xy)*length(metric.yz), 1e-6), -0.99999, 0.99999);
  let ny = (d.egim.y - cs*d.egim.x) * inverseSqrt(1.0 - cs*cs);
  let normal = nbAgeNormal(uv, cs, vec2f(d.egim.x, ny));
  let oil = u32(round(15.0 * clamp(d.yag, 0.0, 1.0)));
  let film = u32(round(15.0 * clamp(d.film, 0.0, 1.0)));
  let f0 = 0.028 * (0.8 + 0.4 * d.yag) * d.parlak;
  let albedo = pack4x8unorm(vec4f(nbSrgb(colour), roughness));
  // Outside the UV islands the source metric can have zero area. No unit
  // normal encodes as 0,0,0. Pad that gap with the flat tangent normal so
  // filtered border texels cannot introduce a dark fringe.
  let xyz = pack4x8unorm(vec4f(normal*0.5+0.5, 0.0));
  let tangent = select(xyz, 0x00ff8080u, xyz == 0u) | (oil << 24u) | (film << 28u);
  nbMaterial[id.y * nbBand.x + id.x] = vec4u(albedo, tangent, bitcast<u32>(f0), 0u);
}
