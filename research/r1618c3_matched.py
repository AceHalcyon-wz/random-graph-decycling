# -*- coding: utf-8 -*-
# r1618c3_matched.py : matched-E[X] null control via plain bisection on m.
# Same (n,k); tune edge count m of the uniform random graph so E[X] matches CM(4).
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

def sample_gnm(n, m, rng):
    pairs = [(a, b) for a in range(n) for b in range(a + 1, n)]
    N = len(pairs)
    for i in range(m):
        j = i + rng.below(N - i)
        pairs[i], pairs[j] = pairs[j], pairs[i]
    return pairs[:m]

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
        for v in cb:
            e += bc(adj[v] & mask)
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
    return res

def meas(n, k, m, rng, graphs):
    Xs = []; fsum = {}
    for _ in range(graphs):
        edges = sample_gnm(n, m, rng)
        masks = pf_masks(n, edges, k)
        Xs.append(len(masks))
        for m1 in masks:
            for m2 in masks:
                rr = (m1 & m2).bit_count(); fsum[rr] = fsum.get(rr, 0) + 1
    EX = sum(Xs) / graphs
    EX2 = sum(x * x for x in Xs) / graphs
    ratio = EX2 / (EX * EX) if EX > 0 else None
    p0 = EX / comb(n, k)
    prof = {}
    for rr in range(max(0, 2 * k - n), k + 1):
        cr = comb(n, k) * comb(k, rr) * comb(n - k, k - rr)
        fr = fsum.get(rr, 0) / graphs
        pr = fr / cr if cr else None
        prof[rr] = dict(rho=(round(pr / (p0 * p0), 4) if (pr and p0 > 0) else None),
                        contrib=(round(fr / (EX * EX), 4) if EX > 0 else None))
    return EX, ratio, p0, prof

def main():
    rng = Rng(31415)
    targets = {12: 9.90, 15: 16.68, 18: 27.74, 21: 46.95}
    out = {}
    for n, tgt in targets.items():
        k = 2 * n // 3; N = comb(n, 2)
        lo, hi = k, N - 1
        while lo < hi:
            mid = (lo + hi) // 2
            EX, ratio, p0, prof = meas(n, k, mid, rng, 20)
            if EX > tgt: lo = mid + 1
            else: hi = mid
        m = lo
        EX, ratio, p0, prof = meas(n, k, m, rng, 60)
        out['n%d' % n] = dict(n=n, k=k, m=m, EX=round(EX, 3), ratio=(round(ratio, 4) if ratio else None),
                              p0=float('%.4e' % p0), target=tgt, prof=prof)
        print('[MATCH n=%d k=%d m=%d] EX %.2f (target %.2f) ratio %s p0 %.3e'
              % (n, k, m, EX, tgt, ('%.4f' % ratio) if ratio else 'NA', p0), flush=True)
        ks = sorted(prof)
        print('   rho: ' + ' '.join('%d:%.3f' % (r, prof[r]['rho']) for r in ks if prof[r]['rho'] is not None), flush=True)
        print('   con: ' + ' '.join('%d:%.4f' % (r, prof[r]['contrib']) for r in ks if prof[r]['contrib'] is not None), flush=True)
        sys.stdout.flush()
    print('JSON_BEGIN'); print(json.dumps(out)); print('JSON_END')

if __name__ == '__main__':
    main()
