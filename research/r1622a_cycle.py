# -*- coding: utf-8 -*-
# r1622a_cycle.py : refine R1621 one level deeper.
# Inside the connected-unicyclic class (c=1) of the pseudoforest family at the saturation point
# k = alpha_1(d) n (d=4: k=2n//3, d=3: k=3n//4), decompose by the length l of the unique cycle:
#     X_1 = sum_l X_{1,l},   ratio_1 = sum_{l,l'} M_{l,l'},   M_{l,l'} := E[X_{1,l} X_{1,l'}]/(E X_1)^2
#     ratio_1 - 1 = sum_l f_l^2 (ratio_l - 1) + 2 sum_{l<l'} f_l f_{l'} (R_{l,l'} - 1)
# and test which l carries the n^{-1/2} law.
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

def cycle_sets(n, edges, k, LMAX):
    """Return triples (c, l) for every k-set with e(A)=2k that is a pseudoforest;
    l = cycle length when c==1 else 0."""
    adj = [0] * n
    for (a, b) in edges:
        adj[a] |= 1 << b; adj[b] |= 1 << a
    bc = int.bit_count
    out = []
    L = list(range(n))
    for cb in combinations(L, k):
        mask = 0
        for v in cb: mask |= 1 << v
        deg = [bc(adj[v] & mask) for v in cb]
        e = 0
        for t in deg: e += t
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
        comps = {}
        for i in range(k):
            r = find(i); comps[r] = comps.get(r, 0) + 1
        if len(comps) > 1:
            out.append((len(comps), 0)); continue
        # connected unicyclic: prune leaves to expose the unique cycle
        nd = deg[:]
        alive = [True] * k
        nbrs = []
        for i in range(k):
            w = adj[cb[i]] & mask; lst = []
            while w:
                lb = w & (-w); u = lb.bit_length() - 1; lst.append(idx[u]); w ^= lb
            nbrs.append(lst)
        q = [i for i in range(k) if nd[i] == 1]
        rem = k
        while q:
            i = q.pop()
            if not alive[i] or nd[i] != 1: continue
            alive[i] = False; rem -= 1
            for j in nbrs[i]:
                if alive[j]:
                    nd[j] -= 1
                    if nd[j] == 1: q.append(j)
        out.append((1, min(rem, LMAX)))
    return out

LMAX = 24

def run(n, d, G, rng, seednote=''):
    k = (2 * n // 3) if d == 4 else (3 * n // 4)
    t0 = time.time()
    Xg = []   # per graph: vector over l (1..LMAX) of X_{1,l}, and total pf count in slot 0
    tries = 0
    while len(Xg) < G and tries < 8 * G:
        tries += 1
        edges = sample_dregular(n, d, rng, 100 * d * n)
        if edges is None: continue
        vec = [0] * (LMAX + 2)
        for (c, l) in cycle_sets(n, edges, k, LMAX):
            if c == 1: vec[l] += 1
        Xg.append(vec)
    N = len(Xg)
    S = [0] * (LMAX + 2)
    for l in range(1, LMAX + 1):
        S[l] = sum(v[l] for v in Xg)
    EX = [s / N for s in S]
    EX1 = sum(EX)
    r1 = sum(sum(v[l] for l in range(1, LMAX + 1)) ** 2 for v in Xg) / N / (EX1 * EX1)
    def jk_ratio_single(l):
        s1 = S[l]
        if s1 < N * 0.0 or s1 == 0: return (float('nan'), float('nan'))
        r = sum(v[l] * v[l] for v in Xg) / N / ((s1 / N) ** 2)
        vals = []
        for i in range(N):
            a = (s1 - Xg[i][l]) / (N - 1)
            b = (sum(v[l] * v[l] for v in Xg) - Xg[i][l] ** 2) / (N - 1)
            if a > 1e-12: vals.append(b / (a * a))
        m = sum(vals) / len(vals)
        return (r, ((len(vals) - 1) / len(vals) * sum((x - m) ** 2 for x in vals)) ** 0.5)
    # full M matrix entries with jackknife for the mixture identity
    M = {}
    for a in range(1, LMAX + 1):
        for b in range(a, LMAX + 1):
            if S[a] == 0 or S[b] == 0: continue
            val = sum(v[a] * v[b] for v in Xg) / N / (EX1 * EX1)
            if val > 1e-5: M[(a, b)] = val
    diag = sum(v for (a, b), v in M.items() if a == b)
    off = sum(v for (a, b), v in M.items() if a != b)
    lmeans = sum(l * EX[l] for l in range(1, LMAX + 1)) / EX1 if EX1 > 0 else float('nan')
    rows = []
    for l in range(1, LMAX + 1):
        if S[l] == 0: continue
        rr, se = jk_ratio_single(l)
        rows.append(dict(l=l, EX=EX[l], f=EX[l] / EX1, ratio=rr, se=se,
                         C=(rr - 1) * n ** 0.5, win=(EX[l] / EX1) ** 2 * (rr - 1)))
    res = dict(n=n, d=d, k=k, graphs=N, EX1=EX1, ratio1=r1, C1=(r1 - 1) * n ** 0.5,
               lmean=lmeans, diag=diag, off=off, total=diag + 2 * off, rows=rows,
               M={('%d,%d' % key): v for key, v in M.items()}, secs=time.time() - t0)
    return res

def fmt(r):
    print('=== n=%d d=%d k=%d G=%d  EX_1=%.4f  ratio_1=%.5f  C_1=(r1-1)sqrt(n)=%.4f  <l>=%.3f  (%.0fs)'
          % (r['n'], r['d'], r['k'], r['graphs'], r['EX1'], r['ratio1'], r['C1'], r['lmean'], r['secs']), flush=True)
    print('    mixture check: diag=%.5f  2*off=%.5f  total=%.5f  (vs ratio_1=%.5f)'
          % (r['diag'], 2 * r['off'], r['total'], r['ratio1']), flush=True)
    for row in r['rows']:
        print('    l=%2d EX=%.3f f=%.4f ratio=%.4f+-%.4f C_l=(r-1)sqrt(n)=%+.4f win=%+.5f'
              % (row['l'], row['EX'], row['f'], row['ratio'], row['se'], row['C'], row['win']), flush=True)

def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else 'd4'
    rng = Rng(int(sys.argv[2]) if len(sys.argv) > 2 else 8801)
    if mode == 'd4':
        plan = [(12, 1200), (15, 800), (18, 600), (21, 400), (24, 150), (27, 50)]
        d = 4
    else:
        plan = [(12, 300), (16, 300), (20, 200), (24, 100)]
        d = 3
    out = {}
    for (n, G) in plan:
        r0 = run(n, d, G, rng)
        out['n%d' % n] = r0
        fmt(r0)
    print('JSON_BEGIN'); print(json.dumps(out)); print('JSON_END')

if __name__ == '__main__':
    main()
