# -*- coding: utf-8 -*-
# r1618d2_ratio.py : n=27,30 extension of the (A4) second moment ratio.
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
    for _ in range(4000):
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

def run(n, graphs, rng):
    d = 4; k = 2 * n // 3; t0 = time.time()
    Xs = []; fsum = {}
    while len(Xs) < graphs:
        edges = sample_dregular(n, d, rng, 100 * d * n)
        if edges is None: continue
        masks = pf_masks(n, edges, k)
        Xs.append(len(masks))
        for m1 in masks:
            for m2 in masks:
                rr = (m1 & m2).bit_count(); fsum[rr] = fsum.get(rr, 0) + 1
    G = len(Xs); EX = sum(Xs) / G; EX2 = sum(x * x for x in Xs) / G
    ratio = EX2 / (EX * EX)
    s1 = sum(Xs); s2 = sum(x * x for x in Xs)
    jk = [((s2 - x * x) / (G - 1)) / (((s1 - x) / (G - 1)) ** 2) for x in Xs]
    mj = sum(jk) / G; se = ((G - 1) / G * sum((x - mj) ** 2 for x in jk)) ** 0.5
    p0 = EX / comb(n, k)
    prof = {}
    for rr in range(max(0, 2 * k - n), k + 1):
        cr = comb(n, k) * comb(k, rr) * comb(n - k, k - rr)
        fr = fsum.get(rr, 0) / G
        pr = fr / cr if cr else None
        prof[rr] = dict(rho=(round(pr / (p0 * p0), 4) if pr else None),
                        contrib=(round(fr / (EX * EX), 4) if EX > 0 else None))
    return dict(n=n, k=k, graphs=G, EX=round(EX, 3), ratio=round(ratio, 5), se=round(se, 5),
                p0=float('%.4e' % p0), prof=prof, secs=round(time.time() - t0, 1))

def main():
    rng = Rng(555777)
    plan = [(27, 140), (30, 26)]
    out = {}
    for (n, G) in plan:
        r0 = run(n, G, rng); out['n%d' % n] = r0
        print('n=%d k=%d G=%d EX=%.2f ratio=%.5f +- %.5f p0=%.3e %.0fs'
              % (n, r0['k'], r0['graphs'], r0['EX'], r0['ratio'], r0['se'], r0['p0'], r0['secs']), flush=True)
        ks = sorted(r0['prof'])
        print('   rho: ' + ' '.join('%d:%.3f' % (r, r0['prof'][r]['rho']) for r in ks if r0['prof'][r]['rho'] is not None), flush=True)
        print('   con: ' + ' '.join('%d:%.4f' % (r, r0['prof'][r]['contrib']) for r in ks if r0['prof'][r]['contrib'] is not None), flush=True)
        sys.stdout.flush()
    print('JSON_BEGIN'); print(json.dumps(out)); print('JSON_END')

if __name__ == '__main__':
    main()
