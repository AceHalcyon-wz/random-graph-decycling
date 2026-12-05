# -*- coding: utf-8 -*-
# r1618c_matched.py : (A4) matched-E[X] null controls.
# CM(4) at n=12,15,18,21 has E[X] = 9.83/16.33/26.43/48.63 (r1618a).
# G(n,m) / G(n,p) at p=d/(n-1) sit far above that (EX 59/81 @ n=12), so the naive
# comparison confounds "no degree conditioning" with "far from threshold".
# Here we calibrate m (resp. p) so that E[X] matches CM, then compare rho profiles.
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

def sample_gnm(n, frac_m, rng):
    m = int(round(frac_m * comb(n, 2)))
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

def profile(n, k, frac_m, rng, graphs):
    Xs = []; fsum = {}
    for _ in range(graphs):
        edges = sample_gnm(n, frac_m, rng)
        masks = pf_masks(n, edges, k)
        Xs.append(len(masks))
        for m1 in masks:
            for m2 in masks:
                rr = (m1 & m2).bit_count(); fsum[rr] = fsum.get(rr, 0) + 1
    EX = sum(Xs) / graphs
    EX2 = sum(x * x for x in Xs) / graphs
    p0 = EX / comb(n, k)
    prof = {}
    for rr in range(max(0, 2 * k - n), k + 1):
        cr = comb(n, k) * comb(k, rr) * comb(n - k, k - rr)
        fr = fsum.get(rr, 0) / graphs
        pr = fr / cr if cr else None
        prof[rr] = dict(rho=(round(pr / (p0 * p0), 4) if pr else None),
                        contrib=(round(fr / (EX * EX), 4) if EX > 0 else None))
    return EX, EX2 / (EX * EX), p0, prof

def main():
    rng = Rng(31415)
    targets = {12: 9.83, 15: 16.33, 18: 26.43, 21: 48.63}
    out = {}
    for n, tgt in targets.items():
        k = 2 * n // 3
        # bisect on frac_m in [0.2, 0.75]; E[X] is steeply increasing in m
        lo, hi = 0.15, 0.80
        best = None
        for it in range(14):
            mid = 0.5 * (lo + hi)
            EX, ratio, p0, prof = profile(n, k, mid, rng, 14)
            if best is None or abs(EX - tgt) < abs(best[1] - tgt):
                best = (mid, EX)
            if EX < tgt: lo = mid
            else: hi = mid
        frac = best[0]
        EX, ratio, p0, prof = profile(n, k, frac, rng, 40)
        out['gnm_n%d' % n] = dict(n=n, k=k, frac_m=round(frac, 4), m=int(round(frac * comb(n, 2))),
                                  EX=round(EX, 3), ratio=round(ratio, 4), p0=float('%.4e' % p0),
                                  prof=prof, target=tgt)
        print('[gnm n=%d k=%d frac %.4f m=%d] EX %.2f (target %.2f) ratio %.4f p0 %.3e'
              % (n, k, frac, int(round(frac * comb(n, 2))), EX, tgt, ratio, p0), flush=True)
        ks = sorted(prof)
        print('   rho: ' + ' '.join('%d:%.3f' % (r, prof[r]['rho']) for r in ks if prof[r]['rho'] is not None), flush=True)
        print('   con: ' + ' '.join('%d:%.3f' % (r, prof[r]['contrib']) for r in ks if prof[r]['contrib'] is not None), flush=True)
        sys.stdout.flush()
    print('JSON_BEGIN'); print(json.dumps(out)); print('JSON_END')

if __name__ == '__main__':
    main()
