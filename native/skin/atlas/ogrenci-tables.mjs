// Embed the literal measurements used by src/doku/ogrencikur.ts. Decoding,
// interpolation and atom construction all happen in the native generator.
import { strict as assert } from 'node:assert';
import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { dirname } from 'node:path';

const output = process.argv[2];
if (!output) throw new Error('Expected path to ogrenci-tables.hpp');
const source = new URL('../../../src/doku/', import.meta.url);
const lines = [
  '// Generated from the original skin measurements by ogrenci-tables.mjs.',
  '#pragma once',
  '#include <array>',
  '#include <string_view>',
  'namespace nobody::skin::measurements {',
  'struct Grid { int g; double a, b; std::string_view t; };'
];

function literal(file, name) {
  const text = readFileSync(new URL(file + '.ts', source), 'utf8');
  const row = text.split(/\r?\n/).find(s => s.startsWith('export const ' + name + ' ') ||
                                            s.startsWith('export const ' + name + ':'));
  assert(row && row.endsWith(';'), 'Missing data literal ' + name);
  let data = row.slice(row.indexOf('=') + 1, -1);
  // This one object uses unquoted field names and single-quoted columns.
  if (name === 'BOYUN_YON') {
    data = data.replace(/(\w+)\s*:/g, '"$1":').replaceAll("'", '"');
  }
  return JSON.parse(data);
}

function packed(name, text, count) {
  assert(Number.isSafeInteger(count) && count > 0 && typeof text === 'string' &&
         text.length === count && /^[A-Za-z0-9+/]+$/.test(text), 'Invalid six-bit column ' + name);
  // MSVC limits the size of individual string literal tokens.
  return text.match(/.{1,8000}/g).map(s => JSON.stringify(s)).join('\n');
}

function numbers(name, data, count) {
  assert(Array.isArray(data) && data.length === count && data.every(Number.isFinite), name);
  lines.push(`inline constexpr std::array<double, ${count}> ${name} = {`);
  for (let i = 0; i < count; i += 16) lines.push('  ' + data.slice(i, i + 16).join(', ') + ',');
  lines.push('};');
}

function columns(name, data, count, rows) {
  assert.equal(data.length, count, name);
  lines.push(`inline constexpr std::array<std::string_view, ${count}> ${name} = {`,
             data.map(s => packed(name, s, rows)).join(',\n'), '};');
}

function grids(name, data, keys) {
  for (const key of keys) {
    const id = name + '_' + key;
    assert.equal(data[key]?.length, 4, id);
    const [g, a, b, t] = data[key];
    assert(Number.isInteger(g) && g > 1 && Number.isFinite(a) && Number.isFinite(b), id);
    if (name === 'ORTA_ADAM' || name === 'YAN_ADAM')
      assert.equal(g, data[keys[0]][0], id + ' must share the UV rectangle resolution');
    lines.push(`inline constexpr Grid ${id} = {${g}, ${a}, ${b},\n${packed(id, t, g*g)}};`);
  }
}

const face = literal('ogrenci', 'OGRENCI');
grids('OGRENCI', face, ['ph', 'pr', 'hlo', 'hin', 'mel', 'kan', 'ok', 'gm', 'gk', 'hor', 'parla', 'puruz', 'goz']);
numbers('OGRENCI_en', face.en, 16);
for (const key of ['kab', 'renk']) {
  const [count, ...fields] = face[key];
  columns('OGRENCI_' + key, fields, 8, count);
  // Two bits each select the width and length tables.
  assert(/^[A-P]+$/.test(fields[5]), 'Atom size index out of range in ' + key);
  numbers('OGRENCI_' + key + 'O', face[key + 'O'], key === 'kab' ? 2 : 1);
  const name = 'AYRINTI_' + key.toUpperCase();
  const extra = literal('ayrintiharita', name);
  assert.equal(extra.length % 8, 0, name);
  numbers(name, extra, extra.length);
}
grids('DOKU_ADAM', literal('dokuharita', 'DOKU_ADAM'), ['aGuc', 'aOlcek']);
for (const region of ['ORTA', 'YAN']) {
  const file = region.toLowerCase() + 'harita';
  const box = literal(file, region + '_KUTU');
  numbers(region + '_KUTU', box, 4);
  assert(box[2] > 0 && box[3] > 0, 'Empty UV rectangle');
  if (region === 'YAN') assert.deepEqual(box, [0, 0, 1, 1]);
  grids(region + '_ADAM', literal(file, region + '_ADAM'),
        region === 'ORTA' ? ['mel', 'kan', 'ok'] : ['mel', 'kan', 'ok', 'pay']);
}

const ear = literal('kulakharita', 'KULAK_ADAM');
const width = literal('kulakharita', 'KULAK_EN');
assert(Number.isFinite(width) && width > 0, 'KULAK_EN');
lines.push(`inline constexpr double KULAK_EN = ${width};`);
for (const side of ['L', 'R']) {
  const [count, bounds, ...fields] = ear[side];
  numbers('KULAK_ADAM_' + side + '_kutu', bounds, 12);
  columns('KULAK_ADAM_' + side, fields, 6, count);
}

const neck = literal('boyunharita', 'BOYUN_YON');
numbers('BOYUN_YON_kutu', neck.kutu, 4);
numbers('BOYUN_YON_boy', neck.boy, 2);
assert(neck.boy.every(n => Number.isInteger(n) && n > 1), 'BOYUN_YON_boy');
for (const key of ['r', 'z0']) {
  assert(Number.isFinite(neck[key]), 'BOYUN_YON_' + key);
  lines.push(`inline constexpr double BOYUN_YON_${key} = ${neck[key]};`);
}
for (const key of ['c', 's']) {
  const name = 'BOYUN_YON_' + key;
  lines.push(`inline constexpr std::string_view ${name} = ${packed(name, neck[key], neck.boy[0] * neck.boy[1])};`);
}
lines.push('}', '');
const next = lines.join('\n');
mkdirSync(dirname(output), { recursive: true });
let old;
try { old = readFileSync(output, 'utf8'); } catch (error) { if (error.code !== 'ENOENT') throw error; }
if (old !== next) writeFileSync(output, next);
