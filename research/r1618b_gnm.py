# -*- coding: utf-8 -*-
# r1618b_gnm.py : (A4) second control (uniform m-edge graph, same m as CM(4)) + n=30 extension.
# G(n,m): isolation test -- does fixing the edge COUNT alone (no degree regularity)
# reproduce the rho<1 bulk suppression?  Lemma says no (only degree conditioning can).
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

def sample_gnm(n, m, rng):
    pairs = [(a, b) for a in range(n) for b in range(a + 1, n)]
    N = len(pairs)
    # partial Fisher-Yates: first m positions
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
    adjs = adj
    for cb in combinations(range(n), k):
        mask = 0
        for v in cb: mask |= 1 << v
        e = 0
        for v in cb:
            e += bc(adjs[v] & mask)
        if e > 2 * k: continue
        idx = {v: i for i, v in enumerate(cb)}
        par = list(range(k))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]; x = par[x]
            return x
        for v in cb:
            w = adjs[v] & mask
            while w:
                lb = w & (-w); u = lb.bit_length() - 1
                if u > v:
                    ri, rj = find(idx[v]), find(idx[u])
                    if ri != rj: par[ri] = rj
                w ^= lb
        ed = {}; sz = {}
        for v in cb:
            r = find(idx[v]); sz[r] = sz.get(r, 0) + 1
            ed[r] = ed.get(r, 0) + bc(adjs[v] & mask)
        if all(ed[r] <= 2 * sz[r] for r in ed):
            res.append(mask)
    return res

def run_point(n, k, model, rng, target_graphs, swaps):
    d = 4; m_edges = d * n // 2
    Xs = []; fsum = {}; graphs = 0; tries = 0; t0 = time.time()
    while graphs < target_graphs and tries < 4 * target_graphs + 8:
        tries += 1
        edges = sample_dregular(n, d, rng, swaps) if model == 'cm' else sample_gnm(n, m_edges, rng)
        if edges is None: continue
        masks = pf_masks(n, edges, k)
        graphs += 1
        Xs.append(len(masks))
        for m1 in masks:
            for m2 in masks:
                rr = (m1 & m2).bit_count()
                fsum[rr] = fsum.get(rr, 0) + 1
    EX = sum(Xs) / len(Xs) if Xs else 0.0
    EX2 = sum(x * x for x in Xs) / len(Xs) if Xs else 0.0
    p0 = EX / comb(n, k)
    prof = {}
    for rr in range(max(0, 2 * k - n), k + 1):
        cr = comb(n, k) * comb(k, rr) * comb(n - k, k - rr)
        fr = fsum.get(rr, 0) / graphs if graphs else 0.0
        p_r = (fr / cr) if cr else None
        rho = (p_r / (p0 * p0)) if (p_r is not None and p0 > 0) else None
        prof[rr] = dict(c=cr, fbar=round(fr, 2),
                        rho=(round(rho, 4) if rho is not None else None),
                        contrib=(round(fr / (EX * EX), 4) if EX > 0 else None))
    return dict(n=n, k=k, model=model, graphs=graphs, EX=round(EX, 3),
                EX2=round(EX2, 2), p0=float('%.4e' % p0) if p0 else None,
                ratio=(round(EX2 / (EX * EX), 4) if EX > 0 else None),
                prof=prof, secs=round(time.time() - t0, 1))

def main():
    rng = Rng(777001)
    plan = [('gnm', n, 30) for n in (12, 15, 18, 21)] + [('cm', 30, 6), ('gnm', 24, 20)]
    out = {}
    for (model, n, tg) in plan:
        k = 2 * n // 3
        r0 = run_point(n, k, model, rng, tg, 400 * n)
        out['%s_n%d' % (model, n)] = r0
        print('[%s n=%d k=%d] graphs %d EX %.2f p0 %.3e ratio %.4f %.1fs'
              % (model, n, k, r0['graphs'], r0['EX'], r0['p0'], r0['ratio'], r0['secs']), flush=True)
        ks = sorted(r0['prof'])
        print('   rho: ' + ' '.join('%d:%.3f' % (r, r0['prof'][r]['rho'])
                                    for r in ks if r0['prof'][r]['rho'] is not None), flush=True)
        print('   con: ' + ' '.join('%d:%.3f' % (r, r0['prof'][r]['contrib'])
                                    for r in ks if r0['prof'][r]['contrib'] is not None), flush=True)
        sys.stdout.flush()
    print('JSON_BEGIN')
    print(json.dumps(out))
    print('JSON_END')

if __name__ == '__main__':
    main()
