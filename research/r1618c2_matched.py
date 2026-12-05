# -*- coding: utf-8 -*-
# r1618c2_matched.py : matched-E[X] null control, robust calibration.
# Same (n,k) as the CM(4) run; tune the uniform-graph edge count m so that E[X]
# matches CM(4)'s E[X] (9.83/16.33/26.43/48.63 for n=12/15/18/21).
# Then compare rho(r) profiles: any residual difference is attributable to
# degree regularity alone (same n, same k, same first moment).
import json, sys, time, math
from math import comb, log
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

def profile(n, k, m, rng, graphs):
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
    targets = {12: 9.83, 15: 16.33, 18: 26.43, 21: 48.63}
    out = {}
    for n, tgt in targets.items():
        k = 2 * n // 3
        N = comb(n, 2)
        # coarse scan in log E[X] vs m
        pts = []
        mlo = int(0.55 * k * k / (2.0 * n) * 2)  # ~ mean internal edges near k
        for m in range(max(6, mlo - 8), max(6, mlo - 8) + 17, 2):
            EX, ratio, p0, prof = profile(n, k, m, rng, 15)
            pts.append((m, EX))
            print('  scan n=%d m=%d EX=%.2f' % (n, m, EX), flush=True)
        # interpolate in log space to hit target
        good = [(m, EX) for (m, EX) in pts if EX > 0]
        if not good:
            print('  n=%d: no calibration point with EX>0' % n, flush=True); continue
        # linear fit log EX ~ a*m+b over good points
        xs = [p[0] for p in good]; ys = [log(p[1]) for p in good]
        nn = len(xs); sx = sum(xs); sy = sum(ys)
        sxx = sum(x * x for x in xs); sxy = sum(x * y for x, y in zip(xs, ys))
        den = nn * sxx - sx * sx
        a = (nn * sxy - sx * sy) / den if den else 0.0
        b = (sy - a * sx) / nn
        m_star = int(round((log(tgt) - b) / a)) if a else good[0][0]
        m_star = max(6, min(N - 1, m_star))
        EX, ratio, p0, prof = profile(n, k, astar := m_star, rng, 40)
        out['n%d' % n] = dict(n=n, k=k, m=astar, EX=round(EX, 3), ratio=(round(ratio, 4) if ratio else None),
                              p0=float('%.4e' % p0), target=tgt, scan=pts, prof=prof)
        print('[MATCH n=%d k=%d m=%d] EX %.2f (target %.2f) ratio %s p0 %.3e'
              % (n, k, astar, EX, tgt, ('%.4f' % ratio) if ratio else 'NA', p0), flush=True)
        ks = sorted(prof)
        print('   rho: ' + ' '.join('%d:%.3f' % (r, prof[r]['rho']) for r in ks if prof[r]['rho'] is not None), flush=True)
        print('   con: ' + ' '.join('%d:%.4f' % (r, prof[r]['contrib']) for r in ks if prof[r]['contrib'] is not None), flush=True)
        sys.stdout.flush()
    print('JSON_BEGIN'); print(json.dumps(out)); print('JSON_END')

if __name__ == '__main__':
    main()
