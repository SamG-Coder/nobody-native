// Read original shader bodies from the worktree each time, including the
// noise implementation shared with cizici. Only the entry points are new.
import { readFileSync, writeFileSync } from 'node:fs';
import { ADAM } from '../../../src/sozlesme/kisi.ts';
import { agizKur, agizYas } from '../../../src/agiz/kur.ts';
import { dilAg, DIL0 } from '../../../src/agiz/dil.ts';
import { dudakBoya } from '../../../src/agiz/dudakboya.ts';

function source(name) {
  return readFileSync(new URL(`../../../src/${name}.wgsl`, import.meta.url), 'utf8').replaceAll('\r', '');
}

function body(code, name) {
  const start = code.indexOf('fn ' + name + '(');
  if (start < 0) throw new Error('Missing ' + name);
  let depth = 1, end = code.indexOf('{', start) + 1;
  while (depth > 0 && end < code.length) {
    if (code[end] === '{') ++depth;
    if (code[end] === '}') --depth;
    ++end;
  }
  if (depth !== 0) throw new Error('Incomplete ' + name);
  return code.slice(start, end) + '\n';
}

const mouth = agizKur(ADAM);
const tongue = dilAg(DIL0, mouth.k);
const ages = [8, 24, 41, 58, 90];
const vertices = new Float32Array(mouth.kose.length + tongue.v.length);
vertices.set(mouth.kose);
vertices.set(tongue.v, mouth.kose.length);
writeFileSync('vertices.bin', vertices);
writeFileSync('ages.bin', new Float64Array(ages));
writeFileSync('params.bin', new Float32Array(ages.flatMap(age => {
  const { S, Y } = agizYas(mouth.dis, ADAM, age);
  return [ADAM.tohum % 1000, ...S, 0, Number(age > 45), 0, 1, ...Y.slice(0, 4), ...Y.slice(228, 232)];
})));
writeFileSync('lip-params.bin', new Float32Array(ages.flatMap(age => dudakBoya(age))));

const oral = source('agiz/agiz');
const lip = source('agiz/dudakboya');
const oracle = `
struct Params { a:vec4f, b:vec4f, c:vec4f, ya:vec4f, yb:vec4f }
struct Age { a:vec4f, b:vec4f }
struct Axes { X:vec4f, Z:vec4f }
struct Ara { d:vec3f, e:vec4f, f:vec4f, t:vec2f }
const ZAR = false;
var<private> gGul:f32;
@group(0) @binding(0) var<storage,read> src:array<vec4f>;
@group(0) @binding(1) var<storage,read> params:array<Params>;
@group(0) @binding(2) var<storage,read_write> dst:array<vec4f>;
var<private> agS:Params;
var<private> agY:Age;
const agV=Axes(vec4f(1,0,0,0),vec4f(0,0,1,0));
fn donusu(w:f32)->mat4x4f {
  return mat4x4f(vec4f(.001,0,0,0),vec4f(0,.001,0,0),vec4f(0,0,.001,0),vec4f(0,0,0,1));
}
fn isikX()->f32 { return -1.0; }
${oral.split('\n').find(x => x.startsWith('struct Yuzey'))}
${body(source('cizici/temel'), 'karma')}
${body(source('agiz/yas'), 'dalga')}
${['h3', 'gur', 'fbm', 'egimi', 'disi', 'eti', 'dilNokta', 'dili', 'zari'].map(name => body(oral, name)).join('')}
@compute @workgroup_size(64) fn oracle(@builtin(global_invocation_id) id:vec3u) {
  let n=arrayLength(&src)/4u;
  let i=id.x;
  if (i>=n) { return; }
  let s=i*4u;
  let at=src[s];
  let nt=src[s+1u];
  let v=Ara(at.xyz,src[s+2u],src[s+3u],vec2f(nt.w,at.w));
  let N=select(normalize(nt.xyz), vec3f(0,0,1), length(nt.xyz)<1e-10);
  agS=params[id.y];
  agY=Age(agS.ya,agS.yb);
  var a:Yuzey;
  switch (u32(nt.w)) {
    case 0u: { a=disi(v,N,0.0); }
    case 1u: { a=eti(v,N,0.0); }
    case 3u: { a=dili(v,N,0.0); }
    default: { a=zari(v,N,0.0); }
  }
  let j=(id.y*n+i)*2u;
  dst[j]=vec4f(a.A,sqrt(a.alfa));
  dst[j+1u]=vec4f(a.F0,a.n);
}`;
writeFileSync('oracle.wgsl', oracle);

const lips = `
${lip.split('\n').find(x => x.startsWith('struct DudakYas'))}
@group(0) @binding(0) var<storage,read> src:array<vec4f>;
@group(0) @binding(1) var<storage,read> params:array<DudakYas>;
@group(0) @binding(2) var<storage,read_write> dst:array<vec4f>;
var<private> dbA:DudakYas;
${['h1', 'kare', 'oluk', 'cizgi', 'catlak', 'ince', 'yuzey'].map(name => body(lip, name)).join('')}
@compute @workgroup_size(64) fn lips(@builtin(global_invocation_id) id:vec3u) {
  let n=arrayLength(&src)/2u;
  let i=id.x;
  if (i>=n) { return; }
  let s=i*2u;
  let at=src[s];
  let u=at.x; let o=at.y; let t=at.z; let alt=at.w; let fp=src[s+1u].x;
  dbA=params[id.y];
  let ob=max(0.0,o);
  let j=(id.y*n+i)*2u;
  dst[j]=vec4f(ince(u,o,t,alt,fp),yuzey(u,o,t,alt,fp));
  dst[j+1u]=vec4f(cizgi(u,ob,alt,dbA.ciz.y,dbA.ciz.z,fp),
    catlak(u,ob,alt,dbA.ciz.y,dbA.ciz.z*mix(1.2,1.7,alt),fp),0,0);
}`;
writeFileSync('lips.wgsl', lips);
