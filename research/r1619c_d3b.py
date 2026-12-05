# -*- coding: utf-8 -*-
# r1619c_d3b.py : d=3 saturation point k=3n/4, count-only (no pair histogram) ratio series.
# X = #{A: |A|=k, G[A] pseudoforest} exactly enumerated; ratio = E[X^2]/E[X]^2.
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
        (a, b) = edges[i]; (c, dd) = edges[j]
        if len({a, b, c, dd}) < 4: continue
        n1 = (min(a, c), max(a, c)); n2 = (min(b, dd), max(b, dd))
        if n1 in eset or n2 in eset: continue
        eset.discard(edges[i]); eset.discard(edges[j])
        edges[i] = n1; edges[j] = n2; eset.add(n1); eset.add(n2)
    return edges

def pf_masks(n, edges, k):
    adj = [0] * n
    for (a, b) in edges:
        adj[a] |= 1 << b; adj[b] |= 1 << a
    bc = int.bit_count
    res = []
    for cb in combinations(range(n), k):
        mask = 0
        for v in cb: mask |= 1 << v
        e = 0
        for v in cb: e += bc(adj[v] & mask)
        if e > 2 * k: continue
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
            res.append(mask)
    return len(res)

def main():
    rng = Rng(31337)
    plan = [(12, 300), (16, 300), (20, 300), (24, 300), (28, 150)]
    out = {}
    for (n, G) in plan:
        d = 3; k = 3 * n // 4; t0 = time.time()
        Xs = []
        while len(Xs) < G:
            edges = sample_dregular(n, d, rng, 100 * d * n)
            if edges is None: continue
            Xs.append(pf_masks(n, edges, k))
        EX = sum(Xs) / G; EX2 = sum(x * x for x in Xs) / G
        ratio = EX2 / (EX * EX)
        s1 = sum(Xs); s2 = sum(x * x for x in Xs); jk = []
        for i in range(G):
            a = (s1 - Xs[i]) / (G - 1); b = (s2 - Xs[i] ** 2) / (G - 1)
            jk.append(b / (a * a))
        mj = sum(jk) / G; se = ((G - 1) / G * sum((x - mj) ** 2 for x in jk)) ** 0.5
        p0 = EX / comb(n, k)
        rec = dict(n=n, d=d, k=k, graphs=G, EX=round(EX, 3), ratio=round(ratio, 6), se=round(se, 6),
                   C=round((ratio - 1) * n ** 0.5, 5), p0=float('%.4e' % p0), secs=round(time.time() - t0, 1),
                   Xmin=min(Xs), Xmax=max(Xs))
        out['n%d' % n] = rec
        print('n=%d k=%d G=%d EX=%.2f [min %d, max %d] ratio=%.6f +- %.6f C3=(ratio-1)sqrt(n)=%.5f p0=%.3e %.0fs'
              % (n, k, G, EX, min(Xs), max(Xs), ratio, se, rec['C'], p0, rec['secs']), flush=True)
    print('JSON_BEGIN'); print(json.dumps(out)); print('JSON_END')

if __name__ == '__main__':
    main()
