// Preserve the original compressed measurements. Only source constants are
// read at build time. The C++ port performs all decoding and reconstruction.
import { strict as assert } from 'node:assert';
import { readFileSync, writeFileSync, mkdirSync } from 'node:fs';
import { dirname } from 'node:path';

const output = process.argv[2];
assert(output, 'Expected path to age-data.inc');
const file = (name) => readFileSync(new URL('../../../src/doku/' + name + '.ts', import.meta.url),'utf8');
const data = (name, symbol) => {
  const line = file(name).split(/\r?\n/).find(l=>l.startsWith('export const '+symbol+':') || l.startsWith('export const '+symbol+' '));
  assert(line && line.endsWith(';'), 'Unknown source literal ' + symbol);
  return JSON.parse(line.slice(line.indexOf('=')+1,-1).replaceAll("'", '"'));
};
const literal = v => {
  if (typeof v === 'number') { assert(Number.isFinite(v)); return String(v); }
  if (typeof v === 'string') {
    assert(/^[A-Za-z0-9+/=]*$/.test(v));
    return v ? v.match(/.{1,6000}/g).map(s=>JSON.stringify(s)).join('\n') : '""';
  }
  assert(Array.isArray(v));
  return '{' + v.map(literal).join(',') + '}';
};
const array = rows => '{' + literal(rows) + '}';
const keys = ['08','24','90'];
const lines = ['// Generated from src/doku by age-data.mjs.'];
function emit(name, value) { lines.push('const decltype(' + name + ') ' + name + ' = ' + value + ';'); }
const people = keys.map(k => {
  const {kab, renk, kabO, renkO, en, ...grid} = data('ogrenci'+k,'OGRENCI'+k);
  assert(en.length === 16 && kab.length === 8 && renk.length === 8);
  for (const [n,...columns] of [kab,renk]) {
    for (const column of columns.slice(1)) assert.equal(column.length,n);
  }
  for (const [g,a,b,t] of Object.values(grid)) assert(t.length === g*g && b > a);
  return literal([Object.entries(grid),en,kab,renk,kabO,renkO]);
});
emit('YAS_OGRENCI', '{{' + people.join(',\n') + '}}');
const dye = keys.map(k => {
  const {taban,orta,renk,leke,damar} = data('yasharita'+k,'YAS'+k);
  return [[taban],[orta],renk,leke,damar];
});
emit('YAS_BOYA',array(dye));
const gloss = data('yasisik','YAS_PARLAK');
emit('YAS_PARLAK',array(keys.map(k=>[gloss[+k]])));
emit('SAPMA_TABLO',array(data('yassapmaharita','SAPMA_TABLO')));
for (const key of ['BURUN','ENBOY']) emit(key,array(keys.slice(0,2).map(k=>data('yasburunveri',key+k))));
const relief = file('yaskabarti90').match(/n:\s*(\d+), adim:\s*([\d.]+), kap: '([A-Za-z0-9+/])'\.repeat\((\d+)\), kod: '([A-Za-z0-9+/=]+)'/);
assert(relief, 'KAB90 source format changed');
emit('KAB90',literal([+relief[1],+relief[2],relief[3].repeat(+relief[4]),relief[5]]));
for (const id of ['TABLO','T24']) {
  const raw = file('yassol').split('/*'+id+'*/')[1].split('/*SON*/')[0];
  const rows = JSON.parse('[' + raw.replaceAll("'", '"') + ']');
  assert.equal(rows.length,3);
  emit(id === 'TABLO' ? 'TABLO' : 'TABLO24',array(rows));
}
mkdirSync(dirname(output),{recursive:true});
const next = lines.join('\n')+'\n';
let old;
try { old = readFileSync(output,'utf8'); } catch(e) { if(e.code !== 'ENOENT') throw e; }
if (old !== next) writeFileSync(output,next);
