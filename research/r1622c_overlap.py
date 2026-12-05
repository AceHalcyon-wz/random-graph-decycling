# -*- coding: utf-8 -*-
# r1622c_overlap.py : EXACT overlap-profile decomposition of the (A4) second-moment excess.
# For the counted family F (k-sets with e(A)=k; 'pf' = every component unicyclic, 'c1' = connected unicyclic):
#   ratio_F = E[X^2]/E[X]^2 = sum_s M_s,   M_s := E[# ordered pairs (A,A') in F with |A n A'| = s] / E[X]^2,
#   w_s = C(k,s) C(n-k,k-s) / C(n,k)   (hypergeometric weight of a uniform ordered pair),
#   ratio_F - 1 = sum_s (M_s - w_s).
# The s=k term is analytic: M_k - w_k = (1-p1)/E X.  Near-diagonal terms (t = k-s small) vs bulk
# terms are separated, so the sign/cancellation structure of the excess becomes visible.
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

def pf_sets(n, edges, k):
    """Return list of (mask, ncomponents) for all k-sets with e(A)=k whose every component is unicyclic."""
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
            out.append((mask, len(sz)))
    return out

def run(n, d, G, rng):
    k = (2 * n // 3) if d == 4 else (3 * n // 4)
    CnK = comb(n, k)
    t0 = time.time()
    fam = ('pf', 'c1')
    hist = {f: {} for f in fam}    # s -> list per graph of ordered-pair counts
    per = {f: [] for f in fam}     # per graph: dict s -> count
    Xg = {f: [] for f in fam}
    N = 0; tries = 0
    while N < G and tries < 100 * G:
        tries += 1
        edges = sample_dregular(n, d, rng, 100 * d * n)
        if edges is None: continue
        sets = pf_sets(n, edges, k)
        N += 1
        for f in fam:
            ms = [m for (m, c) in sets if (c == 1 if f == 'c1' else True)]
            Xg[f].append(len(ms))
            dd = {}
            for i in range(len(ms)):
                for j in range(len(ms)):
                    if i == j:
                        s = k
                    else:
                        s = (ms[i] & ms[j]).bit_count()
                    dd[s] = dd.get(s, 0) + 1
            per[f].append(dd)
    EX = {f: sum(Xg[f]) / N for f in fam}
    w = {s: comb(k, s) * comb(n - k, k - s) / CnK for s in range(0, k + 1)}
    out = dict(n=n, d=d, k=k, graphs=N, EX=EX, ratio={}, excess={}, rows={}, secs=None)
    for f in fam:
        s2 = sum(x * x for x in Xg[f]) / N
        out['ratio'][f] = s2 / (EX[f] ** 2)
        out['excess'][f] = out['ratio'][f] - 1.0
        svals = sorted(set(s for dd in per[f] for s in dd))
        rows = []
        for s in svals:
            M = sum(dd.get(s, 0) for dd in per[f]) / N / (EX[f] ** 2)
            rows.append([s, w[s], M, M - w[s]])
        # bulk window = s < k - 6 ; near-diagonal t=1..6 ; diag s=k
        out['rows'][f] = rows
    out['secs'] = time.time() - t0
    return out

def summarize(r, f, tmax=6):
    k = r['k']; rows = {s: (w, M, c) for (s, w, M, c) in r['rows'][f]}
    tot = sum(c for (s, w, M, c) in r['rows'][f])
    near = [rows[k - t] for t in range(1, tmax + 1) if (k - t) in rows]
    near_sum = sum(x[2] for x in near)
    diag = rows[k][2]
    bulk = tot - near_sum - diag
    print('  [%s] ratio=%.5f excess=%.5f | diag(s=k)=%+.5f  near(t=1..%d)=%+.5f  bulk(%d s-values)=%+.5f'
          % (f, r['ratio'][f], r['excess'][f], diag, tmax, near_sum, len(r['rows'][f]) - tmax - 1, bulk), flush=True)
    for t in range(1, tmax + 1):
        if (k - t) in rows:
            w, M, c = rows[k - t]
            print('      t=%d (s=%d)  w=%.3e  rho=M/w=%.2f  contrib=%+.5f' % (t, k - t, w, M / w if w else 0, c), flush=True)
    # bulk detail at coarse scale
    bl = [(s, w, M, c) for (s, w, M, c) in r['rows'][f] if s <= k - tmax - 1 and abs(c) > 2e-4]
    if bl:
        print('      bulk terms with |contrib|>2e-4: ' + ' '.join('s=%d:%+.4f' % (s, c) for (s, w, M, c) in bl[:40]), flush=True)
    print('      sum(contrib)=%+.5f  vs excess=%+.5f' % (tot, r['excess'][f]), flush=True)

def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else 'd4'
    rng = Rng(int(sys.argv[2]) if len(sys.argv) > 2 else 55101)
    if mode == 'd4':
        plan = [(12, 1500), (15, 800), (18, 500), (21, 250), (24, 120), (27, 45)]
        d = 4
    else:
        plan = [(12, 300), (16, 300), (20, 200), (24, 100)]
        d = 3
    out = {}
    for (n, G) in plan:
        r0 = run(n, d, G, rng)
        out['n%d' % n] = r0
        print('=== n=%d d=%d k=%d G=%d  EX_pf=%.4f EX_c1=%.4f  (%.0fs)'
              % (r0['n'], r0['d'], r0['k'], r0['graphs'], r0['EX']['pf'], r0['EX']['c1'], r0['secs']), flush=True)
        summarize(r0, 'pf'); summarize(r0, 'c1')
    print('JSON_BEGIN'); print(json.dumps(out)); print('JSON_END')

if __name__ == '__main__':
    main()
