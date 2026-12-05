# -*- coding: utf-8 -*-
# r1621a_class.py  (v2) : anatomy INSIDE the structural layer.
# For CM(4)+swap simple graphs, k=2n/3, enumerate k-sets with e(A)=2k (edge channel) that are
# pseudoforests, classify each by its number of components c (all components unicyclic by R1618(i)),
# and decompose the (A4) ratio exactly over component classes:
#     ratio_pf = sum_{c,c'} M_{c,c'},   M_{c,c'} := E[X_c X_{c'}] / E[X_pf]^2 ,
#     (upper triangle only; the full sum adds the off-diagonal twice)
# with a graph-level jackknife on every entry, plus each class's own ratio_c = E[X_c^2]/E[X_c]^2.
import json, sys, time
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

def run(n, d, G, rng):
    k = (2 * n // 3) if d == 4 else (3 * n // 4)
    t0 = time.time()
    Xc = []
    tries = 0
    while len(Xc) < G and tries < 6 * G:
        tries += 1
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
    P = [sum(v) for v in Xc]
    tot = sum(x * x for x in P) / N / (EXp * EXp)
    jr = []
    for i in range(N):
        Ep = (N * EXp - P[i]) / (N - 1)
        s2 = (sum(x * x for x in P) - P[i] ** 2) / (N - 1)
        jr.append(s2 / (Ep * Ep))
    m = sum(jr) / N
    se = ((N - 1) / N * sum((x - m) ** 2 for x in jr)) ** 0.5
    def jse(key):
        vals = []
        for i in range(N):
            Ep = (N * EXp - P[i]) / (N - 1)
            sc = sum(v[key[0]] * v[key[1]] for v in Xc) - Xc[i][key[0]] * Xc[i][key[1]]
            vals.append(sc / (N - 1) / (Ep * Ep))
        mm = sum(vals) / N
        return ((N - 1) / N * sum((x - mm) ** 2 for x in vals)) ** 0.5
    # class ratios with jackknife
    rc = {}
    for c in range(1, CM + 1):
        if S[c] == 0: continue
        r = sum(v[c] * v[c] for v in Xc) / N / (EX[c] ** 2)
        vals = []
        for i in range(N):
            s1 = (S[c] - Xc[i][c]) / (N - 1)
            s2 = (sum(v[c] * v[c] for v in Xc) - Xc[i][c] ** 2) / (N - 1)
            vals.append(s2 / (s1 * s1) if s1 > 1e-9 else float('nan'))
        vals = [x for x in vals if x == x]
        mm = sum(vals) / len(vals)
        se_c = ((len(vals) - 1) / len(vals) * sum((x - mm) ** 2 for x in vals)) ** 0.5
        rc[c] = (r, se_c)
    Ms = {key: (M[key], jse(key)) for key in keys if M[key] > 1e-4}
    diag = sum(v[0] for key, v in Ms.items() if key[0] == key[1])
    off = sum(v[0] for key, v in Ms.items() if key[0] != key[1])
    res = dict(n=n, d=d, k=k, graphs=N, EX_pf=round(EXp, 4), ratio_pf=round(tot, 5), se=round(se, 5),
               C=round((tot - 1) * n ** 0.5, 4),
               frac1=round(EX[1] / EXp, 5),
               EXc={c: round(EX[c], 4) for c in range(1, CM + 1) if S[c] > 0},
               ratio_c={c: [round(v[0], 5), round(v[1], 5)] for c, v in rc.items()},
               M={('%d,%d' % key): [round(v[0], 5), round(v[1], 5)] for key, v in Ms.items()},
               diag=round(diag, 5), off=round(off, 5), total=round(diag + 2 * off, 5),
               secs=round(time.time() - t0, 1))
    return res

def fmt(r):
    print('n=%d d=%d k=%d G=%d EX_pf=%.3f ratio_pf=%.5f+-%.5f C=%.4f frac_c1=%.5f (%.0fs)'
          % (r['n'], r['d'], r['k'], r['graphs'], r['EX_pf'], r['ratio_pf'], r['se'], r['C'], r['frac1'], r['secs']), flush=True)
    print('   EX_c: ' + ' '.join('c=%d:%.3f' % (c, v) for c, v in r['EXc'].items()), flush=True)
    print('   ratio_c: ' + ' '.join('c=%d:%.4f+-%.4f' % (c, v[0], v[1]) for c, v in r['ratio_c'].items()), flush=True)
    print('   M: ' + ' '.join('%s:%.4f+-%.4f' % (key, v[0], v[1]) for key, v in r['M'].items()), flush=True)
    print('   diag=%.4f 2*off=%.4f total=%.4f' % (r['diag'], 2 * r['off'], r['total']), flush=True)

def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else 'd4'
    rng = Rng(int(sys.argv[2]) if len(sys.argv) > 2 else 8801)
    if mode == 'd4':
        plan = [(12, 4000), (15, 2000), (18, 1500), (21, 900), (24, 400), (27, 80)]
        d = 4
    else:
        plan = [(12, 300), (16, 300), (20, 300), (24, 150)]
        d = 3
    out = {}
    for (n, G) in plan:
        r0 = run(n, d, G, rng)
        out['n%d' % n] = r0
        fmt(r0)
    print('JSON_BEGIN'); print(json.dumps(out)); print('JSON_END')

if __name__ == '__main__':
    main()
