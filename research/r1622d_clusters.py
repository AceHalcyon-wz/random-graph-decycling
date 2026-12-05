# -*- coding: utf-8 -*-
# r1622d_clusters.py : replica-cluster anatomy of the counted family.
# Hypothesis (R1622): X_1 = sum over "clusters" (components of the graph on counted k-sets joined by
# overlap >= k - TMAX) of their sizes; if the number C of clusters is ~Poisson with mean ~ a n^{1/2} and
# the cluster sizes concentrate, then
#        Var(X)/E[X]^2 = Var(C)*mu^2 / (C mu)^2 = 1/E[C],
# i.e. ratio-1 = 1/E[C] ~ n^{-1/2}  ->  the sqrt(n) law is a CLUSTER-COUNT fluctuation law.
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

def counted_sets(n, edges, k):
    adj = [0] * n
    for (a, b) in edges:
        adj[a] |= 1 << b; adj[b] |= 1 << a
    bc = int.bit_count
    out = []
    L = list(range(n))
    for cb in combinations(L, k):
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
        for i in range(k):
            v = cb[i]
            w = adj[v] & mask
            while w:
                lb = w & (-w); u = lb.bit_length() - 1
                if u > v:
                    ri, rj = find(i), find(idx[u])
                    if ri != rj: par[ri] = rj
                w ^= lb
        sz = {}; ed = {}
        for i in range(k):
            r = find(i); sz[r] = sz.get(r, 0) + 1; ed[r] = ed.get(r, 0) + bc(adj[cb[i]] & mask)
        if all(ed[r] <= 2 * sz[r] for r in ed):
            out.append(mask)
    return out

def clusters(ms, k, TMAX):
    m = len(ms)
    par = list(range(m))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for i in range(m):
        for j in range(i + 1, m):
            if (ms[i] & ms[j]).bit_count() >= k - TMAX:
                ri, rj = find(i), find(j)
                if ri != rj: par[ri] = rj
    comp = {}
    for i in range(m):
        r = find(i); comp[r] = comp.get(r, 0) + 1
    return sorted(comp.values(), reverse=True)

def run(n, d, G, rng, TMAX=2):
    k = (2 * n // 3) if d == 4 else (3 * n // 4)
    t0 = time.time()
    Xs = []; Cs = []; sizes_all = []; ratio_num = []
    N = 0; tries = 0
    while N < G and tries < 100 * G:
        tries += 1
        edges = sample_dregular(n, d, rng, 100 * d * n)
        if edges is None: continue
        ms = counted_sets(n, edges, k)
        N += 1
        cl = clusters(ms, k, TMAX)
        Xs.append(len(ms)); Cs.append(len(cl)); sizes_all.extend(cl)
    EX = sum(Xs) / N
    EC = sum(Cs) / N
    VC = sum((c - EC) ** 2 for c in Cs) / N
    ratio = sum(x * x for x in Xs) / N / (EX * EX)
    ms_mean = sum(sizes_all) / len(sizes_all)
    vs_mean = sum((s - ms_mean) ** 2 for s in sizes_all) / len(sizes_all)
    return dict(n=n, d=d, k=k, TMAX=TMAX, graphs=N, EX=EX, EC=EC, fano_C=VC / EC if EC else None,
                sd_C=VC ** 0.5, ratio=ratio, excess=ratio - 1.0, inv_EC=1.0 / EC if EC else None,
                size_mean=ms_mean, size_sd=vs_mean ** 0.5,
                size_var_frac=vs_mean / (ms_mean ** 2) if ms_mean else None,
                frac_single=sum(1 for c in Cs if c == 1) / N,
                varX_from_clusters=(VC * ms_mean ** 2 + EC * vs_mean) / (EX * EX),
                secs=time.time() - t0)

def fmt(r):
    print('n=%2d k=%2d T=%d G=%4d EX=%.3f EC=%.3f sd_C=%.3f fano_C=%.3f | 1/EC=%.5f  excess=%.5f  ratio=%.5f'
          % (r['n'], r['k'], r['TMAX'], r['graphs'], r['EX'], r['EC'], r['sd_C'], r['fano_C'], r['inv_EC'], r['excess'], r['ratio']), flush=True)
    print('      size: mean=%.2f sd=%.2f var/mean^2=%.4f  frac_single=%.3f  Var(X)/EX^2 from clusters=%.5f (%.0fs)'
          % (r['size_mean'], r['size_sd'], r['size_var_frac'], r['frac_single'], r['varX_from_clusters'], r['secs']), flush=True)

def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else 'd4'
    TMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    rng = Rng(int(sys.argv[3]) if len(sys.argv) > 3 else 91001)
    if mode == 'd4':
        plan = [(12, 1200), (15, 700), (18, 500), (21, 250), (24, 120), (27, 45)]
        d = 4
    else:
        plan = [(12, 300), (16, 300), (20, 200), (24, 100)]
        d = 3
    out = {}
    for (n, G) in plan:
        r0 = run(n, d, G, rng, TMAX)
        out['n%d' % n] = r0
        fmt(r0)
    print('JSON_BEGIN'); print(json.dumps(out)); print('JSON_END')

if __name__ == '__main__':
    main()
