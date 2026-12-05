# -*- coding: utf-8 -*-
# r1621a_class.py  (v2) : anatomy INSIDE the structural layer.
# For CM(4)+swap simple graphs, k=2n/3, enumerate k-sets with e(A)=2k (edge channel) that are
# pseudoforests, classify each by its number of components c (all components unicyclic by R1618(i)),
# and decompose the (A4) ratio exactly over component classes:
#     ratio_pf = sum_{c,c'} M_{c,c'},   M_{c,c'} := E[X_c X_{c'}] / E[X_pf]^2 ,
#     (upper triangle only; the full sum adds the off-diagonal twice)
# with a graph-level jackknife on every entry, plus each class's own ratio_c = E[X_c^2]/E[X_c]^2.
import json, time
from math import comb
from itertools import combinations

class Rng:
    def __init__(self, seed): self.s = (seed & 0xFFFFFFFF) or 1
    def next(self):
        x = self.s
        x ^= (x << 13) & 0xFFFFFFFF; x ^= x >> 17; x ^= (x << 5) & 0xFFFFFFFF
        self.s = x; return x
    def below(self, k): return self.next() % k

def sample_dregular(n, d, rng, swaps):
    stubs = list(range(n)) * d
    edges = None
    for _ in range(300):
        perm = stubs[:]
        for i in range(len(perm) - 1, 0, -1):
            j = rng.below(i + 1); perm[i], perm[j] = perm[j], perm[i]
        ok = True; es = []; used = set()
        for i in range(0, len(perm), 2):
            a, b = perm[i], perm[i + 1]
            if a == b: ok = False; break
            key = (min(a, b), max(a, b))
            if key in used: ok = False; break
            used.add(key); es.append(key)
        if ok: edges = es; break
    if edges is None: return None
    m = len(edges); eset = set(edges)
    for _ in range(swaps):
        i = rng.below(m); j = rng.below(m)
        if i == j: continue
        (a, b) = edges[i]; (cc, dd) = edges[j]
        if len({a, b, cc, dd}) < 4: continue
        n1 = (min(a, cc), max(a, cc)); n2 = (min(b, dd), max(b, dd))
        if n1 in eset or n2 in eset: continue
        eset.discard(edges[i]); eset.discard(edges[j])
        edges[i] = n1; edges[j] = n2; eset.add(n1); eset.add(n2)
    return edges

def classes_of(n, edges, k):
    adj = [0] * n
    for (a, b) in edges:
        adj[a] |= 1 << b; adj[b] |= 1 << a
    bc = int.bit_count
    out = []
    for cb in combinations(range(n), k):
        mask = 0
        for v in cb: mask |= 1 << v
        e = 0
        for v in cb: e += bc(adj[v] & mask)
        if e != 2 * k: continue
        idx = {v: i for i, v in enumerate(cb)}
        par = list(range(k))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]; x = par[x]
            return x
        for v in cb:
            w = adj[v] & mask
            while w:
                lb = w & (-w); u = lb.bit_length() - 1
                if u > v:
                    ri, rj = find(idx[v]), find(idx[u])
                    if ri != rj: par[ri] = rj
                w ^= lb
        ed = {}; sz = {}
        for v in cb:
            r = find(idx[v]); sz[r] = sz.get(r, 0) + 1
            ed[r] = ed.get(r, 0) + bc(adj[v] & mask)
        if all(ed[r] <= 2 * sz[r] for r in ed):
            out.append(len(sz))
    return out

CM = 12

def run(n, G, rng):
    d = 4; k = 2 * n // 3; t0 = time.time()
    Xc = []
    while len(Xc) < G:
        edges = sample_dregular(n, d, rng, 100 * d * n)
        if edges is None: continue
        cs = classes_of(n, edges, k)
        vec = [0] * (CM + 1)
        for c in cs: vec[min(c, CM)] += 1
        Xc.append(vec)
    N = len(Xc)
    S = [sum(v[c] for v in Xc) for c in range(CM + 1)]
    EX = [s / N for s in S]
    EXp = sum(EX)
    keys = [(a, b) for a in range(1, CM + 1) for b in range(a, CM + 1)]
    M = {}
    for (a, b) in keys:
        M[(a, b)] = sum(v[a] * v[b] for v in Xc) / N / (EXp * EXp)
    jM = {key: [] for key in keys}
    jR = {c: [] for c in range(1, CM + 1)}
    for i in range(N):
        Sp = [(S[c] - Xc[i][c]) / (N - 1) for c in range(CM + 1)]
        Ep = sum(Sp)
        for (a, b) in keys:
            sc = sum(Xc[j][a] * Xc[j][b] for j in range(N)) - Xc[i][a] * Xc[i][b]
            jM[(a, b)].append(sc / (N - 1) / (Ep * Ep))
        for c in range(1, CM + 1):
            s1 = Sp[c]; s2 = (sum(v[c] * v[c] for v in Xc) - Xc[i][c] ** 2) / (N - 1)
            jR[c].append(s2 / (s1 * s1) if s1 > 1e-9 else float('nan'))
    def jse(v):
        v = [x for x in v if x == x]
        m = sum(v) / len(v)
        return ((len(v) - 1) / len(v) * sum((x - m) ** 2 for x in v)) ** 0.5
    tot = sum(M[k0] for k0 in keys) + sum(M[(a, b)] for (a, b) in keys if a != b)
    ratio_direct = sum(sum(v) ** 2 for v in Xc) / N / (EXp * EXp)
    res = dict(n=n, k=k, graphs=N, EX_pf=round(EXp, 3), ratio_pf=round(tot, 5),
               ratio_direct=round(ratio_direct, 5),
               EXc={c: round(EX[c], 3) for c in range(1, CM + 1) if S[c] > 0},
               ratio_c={c: [round(sum(v[c] * v[c] for v in Xc) / N / (EX[c] ** 2), 4), round(jse(jR[c]), 4)]
                        for c in jR if S[c] > 0},
               M={('%d,%d' % k0): [round(M[k0], 5), round(jse(jM[k0]), 5)] for k0 in keys if M[k0] > 5e-5},
               secs=round(time.time() - t0, 1))
    return res

def fmt(r):
    print('n=%d k=%d G=%d EX_pf=%.2f  ratio_pf=%.4f (direct %.4f)  frac c=1: %.4f  (%.0fs)'
          % (r['n'], r['k'], r['graphs'], r['EX_pf'], r['ratio_pf'], r['ratio_direct'],
             r['EXc'][1] / r['EX_pf'], r['secs']), flush=True)
    print('   EX_c: ' + ' '.join('c=%d:%.2f' % (c, v) for c, v in r['EXc'].items()), flush=True)
    print('   ratio_c: ' + ' '.join('c=%d:%.4f+-%.4f' % (c, v[0], v[1]) for c, v in r['ratio_c'].items()), flush=True)
    diag = sum(v[0] for key, v in r['M'].items() if key.split(',')[0] == key.split(',')[1])
    off = sum(v[0] for key, v in r['M'].items() if key.split(',')[0] != key.split(',')[1])
    print('   M: ' + ' '.join('%s:%.4f+-%.4f' % (key, v[0], v[1]) for key, v in r['M'].items()), flush=True)
    print('   diag=%.4f  2*offdiag=%.4f  total=%.4f' % (diag, 2 * off, diag + 2 * off), flush=True)

def main():
    rng = Rng(8801)
    out = {}
    for (n, G) in [(12, 1200), (15, 900), (18, 600), (21, 600), (24, 200)]:
        r0 = run(n, G, rng)
        out['n%d' % n] = r0
        fmt(r0)
    print('JSON_BEGIN'); print(json.dumps(out)); print('JSON_END')

if __name__ == '__main__':
    main()
