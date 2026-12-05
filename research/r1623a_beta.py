# -*- coding: utf-8 -*-
# r1623a_beta.py : beta-scan of the RAW independent-set second moment.
# By the R1622 saturation-line bijection,  X_e^{(d)}(k) = #{A : |A|=k, e(A)=k} = I(G, n-k)
# (independent sets of size m = n-k).  At the saturation point k = d n/(2d-2) this gives m = n b(d),
# b(d) = (d-2)/(2d-2)  (d=3: 1/4, d=4: 1/3).  So the (A4) count IS the independent-set count at size
# fraction beta = b(d).  This script scans beta = k/n as the INDEPENDENT-SET size and measures
#     excess(beta) = E[N^2]/E[N]^2 - 1 ,   N = I(G, beta n),
# looking for a knee / threshold at beta = b(d) (hypothesis: b(d) is the second-moment threshold).
# Estimator: exact enumeration of independent k-sets (DFS) + exact ordered-pair overlap histogram
# (numpy, when N <= 1200) or uniform pair sampling (S pairs) otherwise; jackknife over graphs for SE.
import json, sys, time
from itertools import combinations
import numpy as np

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

def indep_sets(n, adj, k):
    """All k-subsets that are independent, as bitmasks (DFS, size-pruned)."""
    out = []
    def rec(v, need, cur, forbid):
        if need == 0:
            out.append(cur); return
        for u in range(v, n - need + 1):
            bit = 1 << u
            if forbid & bit: continue
            rec(u + 1, need - 1, cur | bit, forbid | adj[u] | bit)
    rec(0, k, 0, 0)
    return out

def pair_hist(masks, k, np_rng, S=300000, exact_cap=1200):
    """Ordered-pair overlap histogram: h[s] = #ordered pairs (A,A') with |A n A'| = s."""
    N = len(masks)
    if N == 0: return np.zeros(k + 1), 0
    arr = np.array(masks, dtype=np.uint64)
    if N <= exact_cap:
        ov = arr[:, None] & arr[None, :]
        pc = np.bitwise_count(ov).astype(np.int64)
        return np.bincount(pc.ravel(), minlength=k + 1).astype(float), N
    i = np_rng.integers(0, N, S); j = np_rng.integers(0, N, S)
    pc = np.bitwise_count(arr[i] & arr[j]).astype(np.int64)
    h = np.bincount(pc, minlength=k + 1).astype(float) * (N * N / S)
    return h, N

def scan(n, d, ks, G, seed, swaps=600):
    rng = Rng(seed); np_rng = np.random.default_rng(seed * 7 + 1)
    res = {k: {"N": [], "pairs": None, "hists": []} for k in ks}
    t0 = time.time()
    for g in range(G):
        edges = sample_dregular(n, d, rng, swaps)
        if edges is None: continue
        adj = [0] * n
        for (a, b) in edges:
            adj[a] |= 1 << b; adj[b] |= 1 << a
        for k in ks:
            masks = indep_sets(n, adj, k)
            h, N = pair_hist(masks, k, np_rng)
            res[k]["hists"].append(h); res[k]["N"].append(N)
    out = []
    for k in ks:
        Ns = np.array(res[k]["N"], dtype=float); Hs = np.array(res[k]["hists"], dtype=float)
        Gm = len(Ns)
        if Ns.sum() <= 0:
            print("n=%2d d=%d k=%2d beta=%.4f  DEGENERATE (EN=0)" % (n, d, k, k / n)); sys.stdout.flush(); continue
        r = float(Hs.sum() / Gm / (Ns.sum() / Gm) ** 2)
        # jackknife
        vals = []
        for t in range(Gm):
            m = np.ones(Gm, bool); m[t] = False
            vals.append(float(Hs[m].sum(axis=0).sum() / (Gm - 1) / (Ns[m].sum() / (Gm - 1)) ** 2))
        vals = np.array(vals)
        se = float(np.sqrt((Gm - 1) / Gm * ((vals - vals.mean()) ** 2).sum()))
        out.append({"n": n, "d": d, "k": k, "beta": k / n, "G": Gm,
                    "EN": float(Ns.mean()), "ENmin": float(Ns.min()), "ENmax": float(Ns.max()),
                    "ratio": r, "se": se, "excess": r - 1.0, "sqrtn_excess": (r - 1.0) * np.sqrt(n)})
        print("n=%2d d=%d k=%2d beta=%.4f G=%3d EN=%9.2f [%6.1f,%6.1f] ratio=%.6f+-%.6f excess=%+.6f C=(e)sqrt(n)=%+.4f  %5.1fs"
              % (n, d, k, k / n, Gm, Ns.mean(), Ns.min(), Ns.max(), r, se, r - 1.0, (r - 1.0) * np.sqrt(n), time.time() - t0))
        sys.stdout.flush()
    return out

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "d4"
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 31337
    allr = []
    if mode == "d4":
        plan = [(12, 400), (15, 400), (18, 300), (21, 300), (24, 200)]
        for (n, G) in plan:
            k0 = max(2, int(round(n * 0.18)))
            k1 = min(n - 1, int(round(n * 0.42)))
            allr += scan(n, 4, list(range(k0, k1 + 1)), G, seed)
    elif mode == "d3":
        plan = [(12, 400), (16, 300), (20, 200), (24, 150)]
        for (n, G) in plan:
            k0 = max(2, int(round(n * 0.12)))
            k1 = min(n - 1, int(round(n * 0.36)))
            allr += scan(n, 3, list(range(k0, k1 + 1)), G, seed)
    json.dump(allr, open("logs/r1623a_beta_%s.json" % mode, "w"), indent=1)
    print("saved logs/r1623a_beta_%s.json  rows=%d" % (mode, len(allr)))
