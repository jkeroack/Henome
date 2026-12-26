// Aligns proteins and builds a tree in the reader's browser.
// 1. Guide tree from shared 4-letter words, then progressive profile alignment (BLOSUM62, affine gaps) with one round in
//    which each sequence is realigned to the rest. 2. Columns more than half gaps are dropped. 3. Maximum likelihood tree
//    with FastTree (LG model). 4. Rooted where the fewest gene duplications are needed.
// If FastTree cannot run, a neighbor-joining tree on Kimura distances with 200 bootstrap replicates is used instead.
const AA = 'ARNDCQEGHILKMFPSTWYV', IX = new Int8Array(128).fill(-1); [...AA].forEach((c, i) => { IX[c.charCodeAt(0)] = i; });
const B62 = `4 -1 -2 -2 0 -1 -1 0 -2 -1 -1 -1 -1 -2 -1 1 0 -3 -2 0
-1 5 0 -2 -3 1 0 -2 0 -3 -2 2 -1 -3 -2 -1 -1 -3 -2 -3
-2 0 6 1 -3 0 0 0 1 -3 -3 0 -2 -3 -2 1 0 -4 -2 -3
-2 -2 1 6 -3 0 2 -1 -1 -3 -4 -1 -3 -3 -1 0 -1 -4 -3 -3
0 -3 -3 -3 9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
-1 1 0 0 -3 5 2 -2 0 -3 -2 1 0 -3 -1 0 -1 -2 -1 -2
-1 0 0 2 -4 2 5 -2 0 -3 -3 1 -2 -3 -1 0 -1 -3 -2 -2
0 -2 0 -1 -3 -2 -2 6 -2 -4 -4 -2 -3 -3 -2 0 -2 -2 -3 -3
-2 0 1 -1 -3 0 0 -2 8 -3 -3 -1 -2 -1 -2 -1 -2 -2 2 -3
-1 -3 -3 -3 -1 -3 -3 -4 -3 4 2 -3 1 0 -3 -2 -1 -3 -1 3
-1 -2 -3 -4 -1 -2 -3 -4 -3 2 4 -2 2 0 -3 -2 -1 -2 -1 1
-1 2 0 -1 -3 1 1 -2 -1 -3 -2 5 -1 -3 -1 0 -1 -3 -2 -2
-1 -1 -2 -3 -1 0 -2 -3 -2 1 2 -1 5 0 -2 -1 -1 -1 -1 1
-2 -3 -3 -3 -2 -3 -3 -3 -1 0 0 -3 0 6 -4 -2 -2 1 3 -1
-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4 7 -1 -1 -4 -3 -2
1 -1 1 0 -1 0 0 0 -1 -2 -2 0 -1 -2 -1 4 1 -3 -2 -2
0 -1 0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1 1 5 -2 -2 0
-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1 1 -4 -3 -2 11 2 -3
-2 -2 -2 -3 -2 -1 -2 -3 2 -1 -1 -2 -1 3 -3 -2 -2 2 7 -1
0 -3 -3 -3 -1 -2 -2 -3 -3 3 1 -2 1 -1 -2 -2 0 -3 -1 4`.split('\n').map(r => r.split(' ').map(Number));
const enc = s => Int8Array.from(s, c => IX[c.charCodeAt(0)] ?? -1);          // -1: unknown letter
const GAP = -2;

function profile(rows) { const L = rows[0].length, n = rows.length, f = new Float32Array(L * 20), occ = new Float32Array(L);
  for (const r of rows) for (let i = 0; i < L; i++) { if (r[i] !== GAP) occ[i] += 1 / n; if (r[i] >= 0) f[i * 20 + r[i]] += 1 / n; } return {rows, L, f, occ}; }
function align(A, B) { const n = A.L, m = B.L, S = new Float32Array(m * 20), OP = 10, EX = .6, END = .15;
  for (let j = 0; j < m; j++) for (let a = 0; a < 20; a++) { let t = 0; for (let b = 0; b < 20; b++) { const q = B.f[j * 20 + b]; if (q) t += q * B62[a][b]; } S[j * 20 + a] = t; }
  const W = m + 1, T = new Uint8Array((n + 1) * W); let H = new Float32Array(W), Y = new Float32Array(W).fill(-1e9);   // T: bits 0-1 best state, 2 = X extends, 3 = Y extends
  for (let j = 1; j <= m; j++) { H[j] = -OP * END - EX * END * j; T[j] = 1 | 4; }
  const nz = new Int8Array(20);
  for (let i = 1; i <= n; i++) { let k = 0; for (let a = 0; a < 20; a++) if (A.f[(i - 1) * 20 + a]) nz[k++] = a; const o = (i - 1) * 20, last = i === n, ga = A.occ[i - 1]; let diag = H[0], X = -1e9; H[0] = -OP * END - EX * END * i; T[i * W] = 2 | 8;
    for (let j = 1; j <= m; j++) { let s = 0; const q = (j - 1) * 20; for (let z = 0; z < k; z++) { const a = nz[z]; s += A.f[o + a] * S[q + a]; }
      const ex = last ? END : 1, ey = j === m ? END : 1, gb = B.occ[j - 1]; let t = 0;
      const xo = H[j - 1] - OP * ex * gb, xe = X; X = (xe > xo ? (t |= 4, xe) : xo) - EX * ex * gb; const yo = H[j] - OP * ey * ga, ye = Y[j]; Y[j] = (ye > yo ? (t |= 8, ye) : yo) - EX * ey * ga;
      let h = diag + s; if (X > h) { h = X; t |= 1; } if (Y[j] > h) { h = Y[j]; t = (t & ~3) | 2; } diag = H[j]; H[j] = h; T[i * W + j] = t; } }
  const pa = [], pb = []; let i = n, j = m, st = T[i * W + j] & 3; while (i || j) { if (!i) st = 1; else if (!j) st = 2; if (st === 0) { pa.push(--i); pb.push(--j); st = T[i * W + j] & 3; } else if (st === 1) { const e = T[i * W + j] & 4; pa.push(-1); pb.push(--j); st = e ? 1 : T[i * W + j] & 3; } else { const e = T[i * W + j] & 8; pa.push(--i); pb.push(-1); st = e ? 2 : T[i * W + j] & 3; } }
  pa.reverse(); pb.reverse(); const put = (r, p) => Int8Array.from(p, x => x < 0 ? GAP : r[x]); return {a: A.rows.map(r => put(r, pa)), b: B.rows.map(r => put(r, pb))}; }

function msa(seqs, tick = () => {}) { const n = seqs.length, E = seqs.map(enc), K = E.map(e => { const m = new Map(); for (let i = 0; i + 4 <= e.length; i++) { const k = (e[i] + 1) * 9261 + (e[i + 1] + 1) * 441 + (e[i + 2] + 1) * 21 + e[i + 3]; m.set(k, (m.get(k) || 0) + 1); } return m; });
  let C = E.map((e, i) => ({ix: [i], rows: [e], id: i})); const D = []; for (let i = 0; i < n; i++) { D[i] = []; for (let j = 0; j < i; j++) { let c = 0; const [a, b] = K[i].size < K[j].size ? [K[i], K[j]] : [K[j], K[i]]; for (const [k, v] of a) c += Math.min(v, b.get(k) || 0); D[i][j] = D[j][i] = 1 - c / Math.max(1, Math.min(E[i].length, E[j].length) - 3); } }
  let step = 0; const all = n - 1 + (n > 2 ? n : 0);
  while (C.length > 1) { let b = [1e9]; for (let i = 0; i < C.length; i++) for (let j = 0; j < i; j++) { let s = 0; for (const x of C[i].ix) for (const y of C[j].ix) s += D[x][y]; s /= C[i].ix.length * C[j].ix.length; if (s < b[0]) b = [s, i, j]; }
    const [, i, j] = b, r = align(profile(C[i].rows), profile(C[j].rows)), M = {ix: C[i].ix.concat(C[j].ix), rows: r.a.concat(r.b)}; C = C.filter((_, k) => k !== i && k !== j); C.push(M); tick(++step / all); }
  let R = []; C[0].ix.forEach((x, k) => { R[x] = C[0].rows[k]; });
  const squeeze = rows => { const keep = []; for (let c = 0; c < rows[0].length; c++) if (rows.some(r => r[c] !== GAP)) keep.push(c); return rows.map(r => Int8Array.from(keep, c => r[c])); };
  if (n > 2) for (let i = 0; i < n; i++) { const o = squeeze(R.filter((_, k) => k !== i)), r = align(profile(o), profile([E[i]])); const N = []; let q = 0; for (let k = 0; k < n; k++) N[k] = k === i ? r.b[0] : r.a[q++]; R = N; tick(++step / all); }
  return squeeze(R); }

function dist(R, cols) { const n = R.length, D = Array.from({length: n}, () => new Float64Array(n)); for (let i = 0; i < n; i++) for (let j = 0; j < i; j++) { let c = 0, x = 0; const a = R[i], b = R[j]; for (let k = 0; k < cols.length; k++) { const p = a[cols[k]], q = b[cols[k]]; if (p >= 0 && q >= 0) { c++; if (p !== q) x++; } } const p = c ? x / c : 1, t = 1 - p - .2 * p * p; D[i][j] = D[j][i] = c < 10 ? 4 : t > .02 ? Math.min(4, -Math.log(t)) : 4; } return D; }
function nj(D0) { const N = D0.length, D = D0.map(r => Array.from(r)), nodes = D0.map((_, i) => ({i, e: []})), act = D0.map((_, i) => i); const link = (a, b, l) => { l = Math.max(0, l); nodes[a].e.push([b, l]); nodes[b].e.push([a, l]); };
  while (act.length > 3) { const m = act.length, r = new Map(act.map(i => [i, act.reduce((s, j) => s + (i === j ? 0 : D[i][j]), 0)])); let b = [1e99]; for (let x = 0; x < m; x++) for (let y = 0; y < x; y++) { const i = act[x], j = act[y], q = (m - 2) * D[i][j] - r.get(i) - r.get(j); if (q < b[0] - 1e-12) b = [q, i, j]; }
    const [, i, j] = b, u = nodes.length, li = D[i][j] / 2 + (r.get(i) - r.get(j)) / (2 * (m - 2)); nodes.push({i: u, e: []}); link(i, u, Math.min(Math.max(li, 0), D[i][j])); link(j, u, Math.min(Math.max(D[i][j] - li, 0), D[i][j])); D[u] = []; act.splice(act.indexOf(i), 1); act.splice(act.indexOf(j), 1); for (const k of act) D[u][k] = D[k][u] = Math.max(0, (D[i][k] + D[j][k] - D[i][j]) / 2); D[u][u] = 0; act.push(u); }
  if (act.length === 3) { const [a, b, c] = act, u = nodes.length; nodes.push({i: u, e: []}); link(a, u, (D[a][b] + D[a][c] - D[b][c]) / 2); link(b, u, (D[a][b] + D[b][c] - D[a][c]) / 2); link(c, u, (D[a][c] + D[b][c] - D[a][b]) / 2); } else if (act.length === 2) link(act[0], act[1], D[act[0]][act[1]]); return {N, nodes}; }
function splits(t) { const full = (1n << BigInt(t.N)) - 1n, out = new Map(); const w = (x, p) => { let s = x < t.N ? 1n << BigInt(x) : 0n; for (const [y] of t.nodes[x].e) if (y !== p) { const k = w(y, x); out.set(`${x}>${y}`, k); s |= k; } return s; }; w(0, -1); return {out, norm: s => s & 1n ? full ^ s : s}; }
// ---- maximum likelihood tree with FastTree (compiled to WebAssembly, in fasttree.js)
const parseNewick = s => { let i = 0; const f = () => { const n = {c: [], n: '', l: 0}; if (s[i] === '(') { i++; do n.c.push(f()); while (s[i++] === ','); } let m = /^[^:,();]*/.exec(s.slice(i, i + 80))[0]; n.n = m; i += m.length; if (s[i] === ':') { m = /^:[-\d.eE+]+/.exec(s.slice(i, i + 40))[0]; n.l = Math.max(0, +m.slice(1)); i += m.length; } return n; }; return f(); };
// Newick with tips named 0..N-1 to an unrooted tree; support 0-1 becomes percent
const unroot = (t, N) => { const nodes = [], S = new Map(); let k = N; const w = n => { const id = n.c.length ? k++ : +n.n; nodes[id] = {i: id, e: []}; for (const c of n.c) { const y = w(c); nodes[id].e.push([y, c.l]); nodes[y].e.push([id, c.l]); if (c.c.length && c.n !== '') { S.set(`${id}-${y}`, Math.round(100 * c.n)); S.set(`${y}-${id}`, Math.round(100 * c.n)); } } return id; }; w(t); return {N, nodes, sup: (a, b) => S.get(`${a}-${b}`) ?? null}; };
async function fastTree(aln) { const M = await FastTreeModule({print() {}, printErr() {}}); M.FS.writeFile('/a.fa', aln.map((s, i) => `>${i}\n${s}\n`).join('')); const a = ['fasttree', '-nopr', '-lg', '-out', '/o.nwk', '/a.fa'], q = M._malloc(4 * (a.length + 1)); a.forEach((x, i) => M.setValue(q + 4 * i, M.allocateUTF8(x), 'i32')); M.setValue(q + 4 * a.length, 0, 'i32'); try { M._ft_run(a.length, q); } catch (e) { if (e?.name !== 'ExitStatus') throw e; } return M.FS.readFile('/o.nwk', {encoding: 'utf8'}).trim(); }

// Root where the fewest gene duplications are needed. A duplication is a split with the same species on both sides.
// Ties go to the root that makes the tips most even (midpoint). sp[i] is the species of tip i, or '' if unknown.
function rootTree(t, sp, sup) { const memo = new Map(), side = (v, from) => { const k = `${v}<${from}`; if (memo.has(k)) return memo.get(k); let r; if (v < t.N) r = {s: new Set(sp[v] ? [sp[v]] : []), d: 0, h: 0}; else { r = {s: new Set(), d: 0, h: 0}; let first = true, dup = false; for (const [y, l] of t.nodes[v].e) if (y !== from) { const q = side(y, v); if (!first && [...q.s].some(x => r.s.has(x))) dup = true; q.s.forEach(x => r.s.add(x)); r.d += q.d; r.h = Math.max(r.h, q.h + l); first = false; } if (dup) r.d++; } memo.set(k, r); return r; };
  let b = null; for (const x of t.nodes) for (const [y, l] of x.e) if (x.i < y) { const p = side(x.i, y), q = side(y, x.i), d = p.d + q.d + ([...p.s].some(z => q.s.has(z)) ? 1 : 0), h = Math.max(p.h, q.h, (p.h + q.h + l) / 2); if (!b || d < b.d || d === b.d && h < b.h - 1e-9) b = {d, h, x: x.i, y, l, px: p.h, py: q.h}; }
  const lx = Math.min(b.l, Math.max(0, (b.py + b.l - b.px) / 2)); const mk = (v, from, l) => { const c = t.nodes[v].e.filter(e => e[0] !== from).map(e => mk(e[0], v, e[1])); return {i: v < t.N ? v : -1, l, s: v < t.N ? null : sup(from, v), c, dup: v >= t.N && over(c)}; };
  const set = n => n.c.length ? n.c.reduce((s, c) => (set(c).forEach(x => s.add(x)), s), new Set()) : new Set(sp[n.i] ? [sp[n.i]] : []), over = c => c.some((a, i) => c.some((z, j) => j < i && [...set(a)].some(x => set(z).has(x)))); const c = [mk(b.x, b.y, lx), mk(b.y, b.x, b.l - lx)]; return {i: -1, l: 0, s: null, c, dup: over(c), dups: b.d}; }

const trimmed = R => { const n = R.length, cols = []; for (let c = 0; c < R[0].length; c++) { let g = 0; for (const r of R) if (r[c] === GAP) g++; if (g * 2 <= n) cols.push(c); } return cols; };
async function build(seqs, sp, tick = () => {}) { const R = msa(seqs, x => tick('Aligning', x)), cols = trimmed(R), let1 = x => x === GAP ? '-' : x < 0 ? 'X' : AA[x], base = {used: cols.length, length: R[0].length, aln: R.map(r => Array.from(r, let1).join(''))};
  if (cols.length < 20) throw Error('these proteins share too little sequence to compare'); try { tick('Building the tree', .5); const t = unroot(parseNewick(await fastTree(R.map(r => cols.map(c => let1(r[c])).join('')))), R.length); return {...base, method: 'ml', tree: rootTree(t, sp, t.sup)}; }
  catch (e) { return {...base, method: 'nj', why: String(e?.message || e), tree: njTree(R, cols, sp, tick)}; } }
function njTree(R, cols, sp, tick, B = 200) { const t = nj(dist(R, cols)), q0 = splits(t), cnt = new Map(); let sd = 12345; const rnd = () => { sd = (sd * 1103515245 + 12345) & 0x7fffffff; return sd / 0x7fffffff; };
  for (let b = 0; b < B; b++) { const q = splits(nj(dist(R, cols.map(() => cols[Math.min(cols.length - 1, Math.floor(rnd() * cols.length))])))); for (const k of new Set([...q.out.values()].map(q.norm))) cnt.set(k, (cnt.get(k) || 0) + 1); if (b % 10 === 9) tick('Testing support', (b + 1) / B); }
  return rootTree(t, sp, (a, b) => { const k = q0.out.get(`${a}>${b}`) ?? q0.out.get(`${b}>${a}`); return k == null ? null : Math.round(100 * (cnt.get(q0.norm(k)) || 0) / B); }); }

// closer: chicken genes that sit nearer to the human gene than the tested one does, so a duplication separates the two.
// What the tree says about one gene. co means the human genes are recent copies of each other.
// support: the best support of any branch that separates the gene and these human genes from every other human gene. Branches inside
// that group only order the species, so a shaky one there does not weaken the match.
// tips: [{sp, sym}], f: index of the gene in question.
function judge(tree, tips, f) { const path = []; const leaves = n => n.c.length ? n.c.flatMap(leaves) : [n.i]; const w = n => { if (n.i === f) return true; for (const c of n.c) if (w(c)) { path.push(n); return true; } return false; }; w(tree);
  for (const n of path) { const L = leaves(n), H = L.filter(i => tips[i].sp === 'human'); if (H.length) { let co = false; (function v(m) { const l = leaves(m); if (H.every(h => l.includes(h))) { co ||= H.length > 1 && l.every(i => ['human', 'mouse'].includes(tips[i].sp)); m.c.forEach(v); } })(n); const near = n.c.map(leaves).find(l => !l.includes(f) && l.some(i => H.includes(i))) || []; let s = n.s; for (const m of path.slice(path.indexOf(n) + 1)) { if (m === tree || leaves(m).filter(i => tips[i].sp === 'human').length !== H.length) break; if (m.s != null && (s == null || m.s > s)) s = m.s; } return {human: H, inside: L, support: s, root: n === tree, co, closer: near.filter(i => tips[i].sp === 'chicken')}; } } return null; }
// Which proteins to put in the tree: the gene, the human gene it may match, their orthologs in the other birds, and the closest relatives.
// start: gene id; hid: expected human gene (0 if none); rel: Map id -> relatives; orth: Map human id -> {species: id}; sp: id -> species.
// Every chicken relative comes with its human partner and the reverse. Without that, a tree can miss the true match and seem to support a wrong one.
function choose(start, hid, rel, orth, sp, max = 48) { const pick = new Map(), add = (id, why) => { if (id && sp(id) && !pick.has(id) && pick.size < max) pick.set(id, why); };
  if (!orth.back) { orth.back = new Map(); for (const [h, o] of orth) if (o.chicken) orth.back.set(o.chicken, h); }
  add(start, 'the gene'); if (hid) { add(hid, 'human candidate'); const o = orth.get(hid) || {}; for (const k of ['chicken', 'mouse', 'alligator', 'finch', 'duck', 'turkey', 'frog', 'zebrafish']) add(o[k], 'ortholog of the human candidate'); }
  const a = (hid && rel.get(hid)) || [], b = rel.get(start) || [], near = []; for (let i = 0; i < Math.max(a.length, b.length); i++) near.push(a[i], b[i]);
  const hum = [...new Set(near.map(i => i && (sp(i) === 'human' ? i : sp(i) === 'chicken' && i !== start ? orth.back.get(i) : 0)).filter(h => h && h !== hid))].slice(0, 7), chk = [...new Set(near.filter(i => i && sp(i) === 'chicken' && i !== start))].slice(0, 8);
  for (const h of hum) { add(h, 'human relative'); add(orth.get(h)?.chicken, 'chicken relative'); } chk.forEach(c => add(c, 'chicken relative'));
  for (const h of hum) { const o = orth.get(h) || {}; for (const k of ['alligator', 'frog', 'zebrafish']) add(o[k], 'ortholog of a relative'); add(o.finch || o.duck || o.turkey, 'ortholog of a relative'); } return pick; }
if (typeof module !== 'undefined') module.exports = {build, judge, msa, choose, unroot, parseNewick, rootTree};
if (typeof importScripts === 'function') { importScripts('fasttree.js'); onmessage = async e => { try { postMessage({done: await build(e.data.seqs, e.data.sp, (what, x) => postMessage({what, x}))}); } catch (err) { postMessage({error: String(err?.message || err)}); } }; }
