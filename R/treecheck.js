// Runs a tree for every gene on the "naming candidates", "conflicting" and "likely match" lists, with MAFFT and FastTree,
// and records which human gene each chicken gene groups with. Run by build.R after the page's data is written: node R/treecheck.js
const fs = require('fs'), cp = require('child_process'), path = require('path'), os = require('os');
const {choose, judge, unroot, parseNewick, rootTree} = require('../docs/treeworker.js');
const D = path.join(__dirname, '../docs/data/'), J = f => JSON.parse(fs.readFileSync(D + f)), g = J('genes.json'), G = g.rows.map(r => Object.fromEntries(g.cols.map((c, i) => [c, r[i]]))), o = J('order.json'), T = J('tree.json');
const sp = new Map(), orth = new Map(), shard = new Map(), rel = new Map(T.rel.map(r => [r[0], r.slice(1)])), bySym = new Map(G.filter(r => r.cid).map(r => [r.csym, r]));
for (const [k] of o.species) if (k !== 'layer') for (const r of o.order[k].rows) { sp.set(r[1], k); if (r[4]) { if (!orth.has(r[4])) orth.set(r[4], {}); orth.get(r[4])[k] ??= r[1]; } }
for (const r of G) if (r.cid && !sp.has(r.cid)) sp.set(r.cid, 'chicken'); T.shards.forEach((l, j) => l.forEach(i => shard.set(i, j)));
const known = new Set(G.map(r => r.hid)), hsym = new Map(o.order.human.rows.map(r => [r[1], r[2]]));
for (const [id, k, , h] of T.extra) { sp.set(id, T.extra_species[k]); if (!orth.has(h)) orth.set(h, {}); orth.get(h)[T.extra_species[k]] ??= id; }
const cache = {}, seq = i => (cache[shard.get(i)] ??= new Map(J(`seq/${String(shard.get(i)).padStart(3, '0')}.json`).rows)).get(i);
const jobs = []; for (const r of G) { if ((r.st === 'ready' || r.st === 'differs') && r.cid) jobs.push([r.cid, r.hid]); else if (r.cand) { const c = bySym.get(r.cand.split(':')[0]); if (c) jobs.push([c.cid, r.hid]); } }
const dir = fs.mkdtempSync(path.join(os.tmpdir(), 'tree')), out = []; let skip = 0, next = 0;
const one = async w => { while (next < jobs.length) { const [c, h] = jobs[next++], f = path.join(dir, `x${w}`), ids = [...choose(c, h, rel, orth, i => sp.get(i), 36).keys()].filter(i => shard.has(i));
  if (!ids.includes(c) || !ids.includes(h) || ids.length < 4) { skip++; continue; }
  fs.writeFileSync(f + '.fa', ids.map((i, j) => `>${j}\n${seq(i)}\n`).join(''));
  const ok = await new Promise(r => cp.exec(`mafft --auto --quiet --thread 1 ${f}.fa > ${f}.aln && fasttree -quiet -nopr -lg ${f}.aln > ${f}.nwk 2>/dev/null`, {timeout: 240000, env: {...process.env, OMP_NUM_THREADS: '1'}}, e => r(!e))); if (!ok) { skip++; continue; }
  const m = unroot(parseNewick(fs.readFileSync(f + '.nwk', 'utf8').trim()), ids.length), k = ids.map(i => sp.get(i)), v = judge(rootTree(m, k, m.sup), k.map(s => ({sp: s})), ids.indexOf(c)); if (v) out.push([c, h, v.human.map(i => ids[i]), v.support, v.co ? 1 : 0, v.closer.length || v.root ? 1 : 0]); } };
Promise.all(Array.from({length: Math.max(2, os.cpus().length)}, (_, w) => one(w))).then(() => { fs.rmSync(dir, {recursive: true}); out.sort((a, b) => a[0] - b[0] || a[1] - b[1]); fs.writeFileSync(D + 'treecheck.json', JSON.stringify({rows: out, names: [...new Set(out.flatMap(r => r[2]))].filter(h => !known.has(h)).map(h => [h, hsym.get(h)])})); console.log(`tree checks ${out.length}, skipped ${skip}`);
  if (jobs.length > 50 && out.length < jobs.length / 2) { console.error('most tree checks failed'); process.exit(1); } });
