// Every gene symbol the pages show must be the one in NCBI's current record for that gene ID. Run by build.R last: node R/audit.js now.tsv
const fs = require('fs'), path = require('path'), D = path.join(__dirname, '../docs/data/'), J = f => JSON.parse(fs.readFileSync(D + f));
const now = new Map(fs.readFileSync(process.argv[2], 'utf8').split('\n').slice(1).filter(Boolean).map(l => { const a = l.split('\t'); return [+a[0], a[1]]; }));
const bad = [], n = {}; const see = (where, id, sym) => { if (!id || sym == null || sym === '') return; n[where] = (n[where] || 0) + 1; if (now.get(+id) !== sym) bad.push(`${where}: gene ${id} shown as ${sym}, NCBI has ${now.get(+id) ?? 'no such record'}`); };
const g = J('genes.json'), c = k => g.cols.indexOf(k); for (const r of g.rows) { see('chicken genes', r[c('cid')], r[c('csym')]); see('human genes', r[c('hid')], r[c('hsym')]); } for (const [s, i] of g.others) see('other chicken records', i, s);
const o = J('order.json'); for (const [k] of o.species) for (const r of o.order[k].rows) see(`trees and neighborhoods, ${k}`, r[1], r[2]);
const t = J('tree.json'); for (const [i, k, s] of t.extra) see(`trees, ${t.extra_species[k]}`, i, s);
for (const f of J('families.json')) for (const r of f.rows) see('families', r[0], r[1]); for (const r of J('finch.json').rows) see('zebra finch', r[0], r[1]); for (const [h, s] of J('treecheck.json').names) see('quick trees', h, s);
// symbols quoted inside text: the expected place of a missing gene, and its possible chicken match
const cur = new Set(g.rows.map(r => r[c('csym')]).concat(g.others.map(r => r[0]), o.order.chicken.rows.map(r => r[2]))), said = (w, s) => { n[w] = (n[w] || 0) + 1; if (!cur.has(s)) bad.push(`${w}: ${s} is not a current chicken symbol`); };
for (const r of g.rows) { const m = /, between (.+) and (.+) \(from /.exec(r[c('loc')] || ''); if (m) { said('expected places', m[1]); said('expected places', m[2]); } if (r[c('cand')]) said('possible matches', r[c('cand')].split(':')[0]); }
console.log('symbols checked against NCBI:', Object.entries(n).map(([k, v]) => `${k} ${v}`).join(', ')); console.log(`mismatches: ${bad.length}`); if (bad.length) { console.error(bad.slice(0, 20).join('\n')); process.exit(1); }
fs.writeFileSync(D + 'audit.json', JSON.stringify({n: Object.values(n).reduce((a, b) => a + b, 0), bad: 0}));
