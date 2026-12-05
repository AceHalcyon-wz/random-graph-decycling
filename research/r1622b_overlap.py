# -*- coding: utf-8 -*-
# r1622b_overlap.py : overlap(共现)分解 of the (A4) second-moment excess.
# For the counted family X_1 (k-sets whose induced subgraph is connected unicyclic, e(A)=k, k=2n//3, d=4):
#     ratio_1 = E[X1^2]/E[X1]^2 = (1/(C(n,k)^2 p1^2)) sum_{A,A'} p2(A,A')
#     ratio_1 - 1 = sum_{s} w_s (rho_s - 1),   w_s = C(k,s)C(n-k,k-s)/C(n,k),
#                  rho_s = p2(s)/p1^2,   p1 = P[A counted], p2(s) = P[both counted] for |A n A'|=s.
# The s=k term is analytic: w_k(1/p1 - 1) = (1-p1)/E X1.
# rho_s is estimated by Monte Carlo over random pairs with prescribed overlap (per-window).
import json, sys, time
from math import comb, sqrt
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

def make_pred(n, edges, k):
    adj = [0] * n
    for (a, b) in edges:
        adj[a] |= 1 << b; adj[b] |= 1 << a
    bc = int.bit_count
    def is_c1(A):
        mask = 0
        for v in A: mask |= 1 << v
        e = 0
        for v in A: e += bc(adj[v] & mask)
        if e != 2 * k: return False
        idx = {v: i for i, v in enumerate(A)}
        par = list(range(k))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]; x = par[x]
            return x
        for i, v in enumerate(A):
            w = adj[v] & mask
            while w:
                lb = w & (-w); u = lb.bit_length() - 1
                if u > v:
                    ri, rj = find(i), find(idx[u])
                    if ri != rj: par[ri] = rj
                w ^= lb
        r0 = find(0)
        for i in range(1, k):
            if find(i) != r0: return False
        return True
    return is_c1

def count_sets(n, is_c1, k):
    L = list(range(n)); c = 0
    for cb in combinations(L, k):
        if is_c1(cb): c += 1
    return c

def run(n, d, G, seed, Rpairs, s_list=None):
    rng = Rng(seed)
    k = 2 * n // 3
    CnK = comb(n, k)
    if s_list is None: s_list = list(range(max(2, k - 8), k + 1))
    t0 = time.time()
    X1 = []
    hits = {s: 0 for s in s_list}
    trials = {s: 0 for s in s_list}
    batch_hits = {s: [] for s in s_list}
    batch_tr = {s: [] for s in s_list}
    cur_hits = {s: 0 for s in s_list}; cur_tr = {s: 0 for s in s_list}
    N = 0; tries = 0
    while N < G and tries < 100 * G:
        tries += 1
        edges = sample_dregular(n, d, rng, 100 * d * n)
        if edges is None: continue
        is_c1 = make_pred(n, edges, k)
        x = count_sets(n, is_c1, k)
        X1.append(x); N += 1
        for s in s_list:
            for _ in range(Rpairs):
                A = tuple(sorted(rng_pair(rng, n, k)))
                S = A[:s]
                rest = []
                while len(rest) < k - s:
                    v = rng.below(n)
                    if v not in A: rest.append(v)
                Ap = tuple(sorted(set(S) | set(rest)))
                a = is_c1(A); b = is_c1(Ap)
                cur_tr[s] += 1
                if a and b: cur_hits[s] += 1
        if N % 50 == 0:
            for s in s_list:
                batch_hits[s].append(cur_hits[s]); batch_tr[s].append(cur_tr[s])
                hits[s] += cur_hits[s]; trials[s] += cur_tr[s]
                cur_hits[s] = 0; cur_tr[s] = 0
    for s in s_list:
        hits[s] += cur_hits[s]; trials[s] += cur_tr[s]
    EX1 = sum(X1) / N
    p1 = EX1 / CnK
    ratio = sum(x * x for x in X1) / N / (EX1 * EX1)
    rows = []
    for s in s_list:
        if s == k:
            w = 1.0 / CnK
            rho = 1.0 / p1
            contrib = w * (rho - 1.0)
            rows.append(dict(s=s, w=w, rho=rho, contrib=contrib, hits=hits[s], trials=trials[s], note='analytic'))
            continue
        w = comb(k, s) * comb(n - k, k - s) / CnK
        if hits[s] == 0:
            rows.append(dict(s=s, w=w, rho=float('nan'), contrib=float('nan'), hits=0, trials=trials[s], note='no hit'))
            continue
        p2 = hits[s] / trials[s]
        rho = p2 / (p1 * p1)
        # batch SE on rho (delta method on p2 with Poisson-ish batching)
        bb = [h / t for h, t in zip(batch_hits[s], batch_tr[s]) if t > 0]
        if len(bb) > 1:
            m = sum(bb) / len(bb)
            se_p2 = (sum((x - m) ** 2 for x in bb) / (len(bb) - 1) / len(bb)) ** 0.5
        else:
            se_p2 = p2 / sqrt(hits[s]) if hits[s] > 0 else float('nan')
        rows.append(dict(s=s, w=w, rho=rho, contrib=w * (rho - 1.0), hits=hits[s], trials=trials[s],
                         se_contrib=w * se_p2 / (p1 * p1)))
    tot = sum(r['contrib'] for r in rows if r['contrib'] == r['contrib'])
    tot_se = (sum(r.get('se_contrib', 0.0) ** 2 for r in rows)) ** 0.5
    return dict(n=n, k=k, graphs=N, EX1=EX1, p1=p1, ratio=ratio, excess=ratio - 1.0,
                sum_terms=tot, sum_se=tot_se, diagonal=rows[-1]['contrib'] if rows and rows[-1]['s'] == k else None,
                rows=rows, secs=time.time() - t0)

def rng_pair(rng, n, k):
    # unbiased k-subset of range(n) by rejection on a boolean block (n small)
    seen = set()
    while len(seen) < k:
        seen.add(rng.below(n))
    return list(seen)

def fmt(r):
    print('=== n=%d k=%d G=%d  E X1=%.4f  p1=%.3e  ratio=%.5f  excess=%.5f  (sum_terms=%.5f +- %.5f)  (%.0fs)'
          % (r['n'], r['k'], r['graphs'], r['EX1'], r['p1'], r['ratio'], r['excess'], r['sum_terms'], r['sum_se'], r['secs']), flush=True)
    for row in r['rows']:
        if row['hits'] == 0:
            print('    s=%2d w=%.3e  (no joint hit, trials=%d)' % (row['s'], row['w'], row['trials']), flush=True)
        else:
            print('    s=%2d w=%.3e rho=%9.3f contrib=%+.5f +- %.5f  hits=%d/%d %s'
                  % (row['s'], row['w'], row['rho'], row['contrib'], row.get('se_contrib', float('nan')),
                     row['hits'], row['trials'], row.get('note', '')), flush=True)

def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 18
    G = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    R = int(sys.argv[3]) if len(sys.argv) > 3 else 2000
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 60601
    r = run(n, 4, G, seed, R)
    fmt(r)
    print('JSON_BEGIN'); print(json.dumps(r)); print('JSON_END')

if __name__ == '__main__':
    main()
