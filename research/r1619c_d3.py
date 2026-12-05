# -*- coding: utf-8 -*-
# r1619c_d3.py : independent-family test of the sqrt(n) law at d=3 saturation point k=3n/4.
# Same estimator as r1618d_ratio.py (exact enumeration of all pf k-subsets, O(X^2) pair overlap
# histogram, jackknife SE), but d and k are parameters.  d=3 pigeonhole: s=3k-2e(A)>=k and
# s<=3(n-k) => k<=3n/4, so k=3n/4 is the b(3)=1/4 threshold point of the SAME (A4) mechanism.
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


def run(n, d, k, graphs, rng, swaps=None):
    if swaps is None: swaps = 100 * d * n
    t0 = time.time()
    Xs = []; fsum = {}
    while len(Xs) < graphs:
        edges = sample_dregular(n, d, rng, swaps)
        if edges is None: continue
        masks = pf_masks(n, edges, k)
        Xs.append(len(masks))
        for m1 in masks:
            for m2 in masks:
                rr = (m1 & m2).bit_count(); fsum[rr] = fsum.get(rr, 0) + 1
    G = len(Xs)
    EX = sum(Xs) / G; EX2 = sum(x * x for x in Xs) / G
    ratio = EX2 / (EX * EX) if EX > 0 else float('nan')
    s1 = sum(Xs); s2 = sum(x * x for x in Xs)
    jk = []
    for i in range(G):
        a = (s1 - Xs[i]) / (G - 1); b = (s2 - Xs[i] ** 2) / (G - 1)
        jk.append(b / (a * a) if a > 0 else float('nan'))
    mj = sum(jk) / G
    var = (G - 1) / G * sum((x - mj) ** 2 for x in jk)
    se = var ** 0.5
    p0 = EX / comb(n, k)
    prof = {}
    for rr in range(max(0, 2 * k - n), k + 1):
        cr = comb(n, k) * comb(k, rr) * comb(n - k, k - rr)
        fr = fsum.get(rr, 0) / G
        prof[rr] = dict(cover=round(fr / EX, 4) if EX > 0 else None,
                        rho=round((fr / cr) / (p0 * p0), 4) if (cr and p0 > 0) else None,
                        contrib=round(fr / (EX * EX), 4) if EX > 0 else None)
    return dict(n=n, d=d, k=k, graphs=G, EX=round(EX, 3), EX2=round(EX2, 2), ratio=round(ratio, 5),
                se=round(se, 5), p0=float('%.4e' % p0) if p0 > 0 else None, prof=prof,
                secs=round(time.time() - t0, 1))

def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else 'pilot'
    rng = Rng(90210)
    if mode == 'pilot':
        plan = [(12, 3, 9, 30), (16, 3, 12, 30), (20, 3, 15, 20)]
    else:
        plan = [(12, 3, 9, 300), (16, 3, 12, 300), (20, 3, 15, 300), (24, 3, 18, 300), (28, 3, 21, 200)]
    out = {}
    for (n, d, k, G) in plan:
        r0 = run(n, d, k, G, rng)
        out['n%d' % n] = r0
        print('n=%d d=%d k=%d G=%d EX=%.3f ratio=%.5f +- %.5f p0=%.3e %.0fs'
              % (n, d, k, r0['graphs'], r0['EX'], r0['ratio'], r0['se'], r0['p0'] or -1, r0['secs']), flush=True)
        ks = sorted(r0['prof'])
        print('   rho: ' + ' '.join('%d:%.3f' % (r, r0['prof'][r]['rho']) for r in ks if r0['prof'][r]['rho'] is not None), flush=True)
        sys.stdout.flush()
    print('JSON_BEGIN'); print(json.dumps(out)); print('JSON_END')

if __name__ == '__main__':
    main()
