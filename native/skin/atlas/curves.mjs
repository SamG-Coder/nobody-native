// Transfer only literal measurements from the source tables. No face generation.
import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { dirname } from 'node:path';

const output = process.argv[2];
const rows = ['// Original measurements from src/doku, copied by curves.mjs.'];
for (const [file, id] of [['hedefiz', 'CIZGI_ADAM'], ['hedefiz', 'LEKE_ADAM'],
    ['boyunharita', 'BOYUN_EGRI'], ['egriler', 'EGRI_ADAM'], ['kirisik', 'BURUN_ADAM']]) {
    const source = readFileSync(new URL('../../../src/doku/'+file+'.ts', import.meta.url), 'utf8');
    const match = source.match(new RegExp('const '+id+'\\b[^=]*=\\s*(\\[[^;]+\\]);'));
    if (!match) throw Error('Missing source measurement '+id);
    const data = JSON.parse(match[1].replace(/\/\/[^\n]*/g, '').replaceAll("'", '"').replace(/,\s*\]/g, ']'));
    if (id === 'LEKE_ADAM') {
        if (!data.length || data.length % 5 || !data.every(Number.isFinite)) throw Error('Invalid '+id);
        rows.push('const std::vector<double> '+id+' = {');
        for (let j=0; j<data.length; j+=25) rows.push('    '+data.slice(j,j+25).join(',')+',');
    } else {
        rows.push('static const Measurement '+id+'[] = {');
        for (const record of data) {
            const [name, width, depth, xy] = id === 'BURUN_ADAM' ? ['burun', ...record] : record;
            if (!/^[a-z]+$/.test(name) || !Number.isFinite(width) || !Number.isFinite(depth)
                || !xy.length || xy.length % 2 || !xy.every(Number.isFinite)) throw Error('Invalid '+id);
            rows.push('    {"'+name+'",'+width+','+depth+',{'+xy.join(',')+'}},');
        }
    }
    rows.push('};');
}
mkdirSync(dirname(output), {recursive:true});
writeFileSync(output, rows.join('\n')+'\n');
