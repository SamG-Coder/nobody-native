// Two connected tetrahedra with muscle fibres, bone attachments, a stitch,
// tension/compression, both contact types, and an inverted first prediction.
import assert from 'node:assert/strict';
import {execFileSync} from 'node:child_process';
import {tetKur} from '../../src/fizik/ag.ts';
import {Basvuru} from '../../src/fizik/basvuru.ts';

const X = [0,0,0, .01,0,0, 0,.01,0, 0,0,.01, .01,.01,.01];
const tet = [0,1,2,3, 4,2,1,3];
const G = new Float64Array(18);
const V = [0,1].map(t => tetKur(X,tet,t*4,G,t*9));
assert(V.every(v=>v>0));
const ag = {
  n:5, m:2, X, kutle:[.00006,.0001,.0001,.0001,.0001], tet,G,V,
  mal:[2000,18000,2, 4000,32000,4],
  kasNo:[0,4,8, 1,4,-1],
  kasA:[1,0,0, 0,1,0, .6,0,.8, 0,.8,.6, 0,1,0, 0,0,0],
  kasK:[42000,66000,48000, 85000,44000,0],
  kenar:[0,1, 1,2, 2,3, 3,4, 4,1],
  L0:[.012,.014,.010,.015,.013], K:[4,8,6,12,7],
  kn:[120,180,0,0,22], kt:[50,80,0,0,12],
  yon:[0,1,0, .6,.8,0, 0,0,0, 0,0,0, 0,0,1],
  es:[1,0,2,4], esB:[.25,.25,.5], esK:[8],
  adim:[.002,.002,.003,.001,.002], asiri:[1,1,1,1.6,1],
};
const z = new Basvuru(ag);
z.e.set([.8,.12,0,0,.34,0,0,0,.4]);
z.c[0]=.52;
z.bagU[13]=-.0002;
z.hedef.set([.003,.001,.002,80],8);
z.tutH.set([.001,.003,-.0004,300],16);
z.duzlem.set([0,0,1,.0102,240,.2, 0,1,0,-.0001,-20,.4],36);
z.kuvvet[13]=-.1;
z.kay[4]=.0001;
z.v[11]=-5.2;
z.sonum=.35;
const fields=[...Object.values(ag).slice(2),z.e,z.c,z.bagU,z.hedef,z.tutH,z.duzlem,z.kuvvet,z.kay,z.v];
const input=[ag.n,ag.m,...fields.flatMap(field=>[field.length,...field])].join(' ')+'\n';
const output=execFileSync(process.argv[2],{input,encoding:'utf8',windowsHide:true}).trim().split(/\s+/).map(Number);
let index=0;
function check() {
  const d=z.durum();
  const expected=[...z.u,...z.v,...z.y,...z.ut,...z.F,...z.Ft,d.J,d.ters,d.uzama,d.u,d.hiz];
  for (const x of expected) {
    assert(Number.isFinite(x));
    assert.equal(output[index],x,'solver mismatch at '+index+' ('+output[index]+' versus '+x+')');
    ++index;
  }
}
for (let i=0;i<12;++i) {
  if (i===4) z.etkin=new Uint8Array([1,0,1,1,0]);
  if (i===7) z.etkin=null;
  z.adim(); check();
}
z.dur(32); check();
assert.equal(output.length,index);
console.log(index+' reference solver values identical after dynamic and static steps');
