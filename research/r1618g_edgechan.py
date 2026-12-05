# -*- coding: utf-8 -*-
# r1618g_edgechan.py : EXACT edge-count channel rho_e(r).
# Structural law r1618e/f: pf k-subsets are exactly {e(A)=k, all components unicyclic};
# P[e(A)=k]=1.27e-3 at (n,k)=(21,14) and pf is 32% of the e=k class.
# Here: enumerate ALL k-subsets with e(A)=k (no structure test) and compute the
# overlap profile rho_e(r) = p_e(r)/p_e,0^2 exactly, to split
#        rho(r)  =  rho_edge(r) * rho_struct(r).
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

def eqk_masks(n, edges, k):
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
        if e == 2 * k:
            res.append(mask)
    return res

def run(n, graphs, rng):
    d = 4; k = 2 * n // 3; t0 = time.time()
    Xs = []; fsum = {}
    while len(Xs) < graphs:
        edges = sample_dregular(n, d, rng, 100 * d * n)
        if edges is None: continue
        masks = eqk_masks(n, edges, k)
        Xs.append(len(masks))
        for m1 in masks:
            for m2 in masks:
                rr = (m1 & m2).bit_count(); fsum[rr] = fsum.get(rr, 0) + 1
    G = len(Xs); EX = sum(Xs) / G; EX2 = sum(x * x for x in Xs) / G
    ratio = EX2 / (EX * EX)
    pe0 = EX / comb(n, k)
    prof = {}
    for rr in range(max(0, 2 * k - n), k + 1):
        cr = comb(n, k) * comb(k, rr) * comb(n - k, k - rr)
        fr = fsum.get(rr, 0) / G
        pr = fr / cr if cr else None
        prof[rr] = dict(rho=(round(pr / (pe0 * pe0), 4) if pr else None),
                        contrib=(round(fr / (EX * EX), 4) if EX > 0 else None))
    return dict(n=n, k=k, graphs=G, EXe=round(EX, 2), ratio_e=round(ratio, 4),
                pe0=float('%.4e' % pe0), prof=prof, secs=round(time.time() - t0, 1))

def main():
    rng = Rng(246810)
    plan = [(12, 60), (15, 60), (18, 60), (21, 40)]
    out = {}
    for (n, G) in plan:
        r0 = run(n, G, rng); out['n%d' % n] = r0
        print('n=%d k=%d G=%d EX_e=%.2f ratio_e=%.4f pe0=%.3e %.0fs'
              % (n, r0['k'], r0['graphs'], r0['EXe'], r0['ratio_e'], r0['pe0'], r0['secs']), flush=True)
        ks = sorted(r0['prof'])
        print('   rho_e: ' + ' '.join('%d:%.3f' % (r, r0['prof'][r]['rho']) for r in ks if r0['prof'][r]['rho'] is not None), flush=True)
        print('   con_e: ' + ' '.join('%d:%.4f' % (r, r0['prof'][r]['contrib']) for r in ks if r0['prof'][r]['contrib'] is not None), flush=True)
        sys.stdout.flush()
    print('JSON_BEGIN'); print(json.dumps(out)); print('JSON_END')

if __name__ == '__main__':
    main()
