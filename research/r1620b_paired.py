# -*- coding: utf-8 -*-
# r1620b_paired.py : PAIRED estimator of the two (A4) layers on the SAME graphs:
#   X_e  = #{A: |A|=k, e(A)=k}                (edge-number channel)
#   X_pf = #{A: |A|=k, e(A)=k, G[A] pseudoforest}   (structural layer on top)
# ratio_pf = E[X_pf^2]/E[X_pf]^2, ratio_e likewise; delta_eff = 1 - ratio_pf/ratio_e,
# all with a graph-level jackknife (paired => covariance included).
# Per-r overlap histograms for both families allow the exact identity
#   ratio_pf - ratio_e = sum_r w(r) rho_e(r) (rho_u(r)-1),  w(r)=C(k,r)C(n-k,k-r)/C(n,k).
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

def scan_graph(n, edges, k):
    adj = [0] * n
    for (a, b) in edges:
        adj[a] |= 1 << b; adj[b] |= 1 << a
    bc = int.bit_count
    me = []; mp = []
    for cb in combinations(range(n), k):
        mask = 0
        for v in cb: mask |= 1 << v
        e = 0
        for v in cb: e += bc(adj[v] & mask)
        if e > 2 * k: continue
        if e == 2 * k: me.append(mask)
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
            mp.append(mask)
    return me, mp

def run(n, graphs, rng):
    d = 4; k = 2 * n // 3; t0 = time.time()
    Xe = []; Xp = []; fe = {}; fp = {}
    while len(Xe) < graphs:
        edges = sample_dregular(n, d, rng, 100 * d * n)
        if edges is None: continue
        me, mp = scan_graph(n, edges, k)
        Xe.append(len(me)); Xp.append(len(mp))
        for ms, f in ((me, fe), (mp, fp)):
            for m1 in ms:
                for m2 in ms:
                    rr = (m1 & m2).bit_count(); f[rr] = f.get(rr, 0) + 1
    G = len(Xe)
    def stats(X):
        s1 = sum(X); s2 = sum(x * x for x in X); E = s1 / G; E2 = s2 / G
        return E, E2, E2 / (E * E)
    Ee, E2e, re = stats(Xe); Ep, E2p, rp = stats(Xp)
    # graph-level jackknife for re, rp, delta=1-rp/re
    jr = []; jp = []; jd = []
    for i in range(G):
        a = (sum(Xe) - Xe[i]) / (G - 1); b = (sum(x * x for x in Xe) - Xe[i] ** 2) / (G - 1)
        c = (sum(Xp) - Xp[i]) / (G - 1); dd = (sum(x * x for x in Xp) - Xp[i] ** 2) / (G - 1)
        jr.append(b / (a * a)); jp.append(dd / (c * c)); jd.append(1 - (dd / (c * c)) / (b / (a * a)))
    def jse(v):
        m = sum(v) / G; return ((G - 1) / G * sum((x - m) ** 2 for x in v)) ** 0.5
    prof = {}
    w = {r: comb(k, r) * comb(n - k, k - r) / comb(n, k) for r in range(max(0, 2 * k - n), k + 1)}
    for r in sorted(w):
        cre = comb(n, k) * comb(k, r) * comb(n - k, k - r)
        pe = fe.get(r, 0) / G / cre / ((Ee / comb(n, k)) ** 2) if cre else None
        pp = fp.get(r, 0) / G / cre / ((Ep / comb(n, k)) ** 2) if cre else None
        prof[r] = dict(w=round(w[r], 5), rho_e=pe, rho_pf=pp,
                       deficit=(w[r] * (pp - pe) if (pe is not None and pp is not None) else None))
    res = dict(n=n, k=k, graphs=G, EX_e=round(Ee, 2), EX_pf=round(Ep, 2),
               ratio_e=round(re, 5), se_e=round(jse(jr), 5),
               ratio_pf=round(rp, 5), se_pf=round(jse(jp), 5),
               delta_eff=round(1 - rp / re, 5), se_delta=round(jse(jd), 5),
               prof=prof, secs=round(time.time() - t0, 1))
    return res

def main():
    rng = Rng(5150)
    plan = [(18, 600), (21, 600), (24, 200)]
    out = {}
    for (n, G) in plan:
        r0 = run(n, G, rng)
        out['n%d' % n] = r0
        print('n=%d k=%d G=%d EX_e=%.2f ratio_e=%.5f+-%.5f | EX_pf=%.2f ratio_pf=%.5f+-%.5f | delta_eff=%.5f+-%.5f  %.0fs'
              % (n, r0['k'], r0['graphs'], r0['EX_e'], r0['ratio_e'], r0['se_e'], r0['EX_pf'], r0['ratio_pf'], r0['se_pf'],
                 r0['delta_eff'], r0['se_delta'], r0['secs']), flush=True)
        print('   per-r: ' + ' '.join('%d:%.3f/%.3f' % (r, v['rho_e'], v['rho_pf']) for r, v in sorted(r0['prof'].items()) if v['rho_e'] is not None), flush=True)
        print('   deficit per-r: ' + ' '.join('%d:%+.4f' % (r, v['deficit']) for r, v in sorted(r0['prof'].items()) if v['deficit'] is not None), flush=True)
    print('JSON_BEGIN'); print(json.dumps(out)); print('JSON_END')

if __name__ == '__main__':
    main()
