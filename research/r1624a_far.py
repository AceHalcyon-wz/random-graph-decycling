# -*- coding: utf-8 -*-
# r1623b_sectors.py : (1) high-precision raw-excess series at the (A4) point beta = b(d) (and neighbours),
# (2) EXACT 3-sector decomposition of the raw independent-set second moment:
#     for B an independent m-set (m = beta n) put A = complement of B ; e(A) = |A| identically (R1622 bijection), so the
#     components of A have excess e_i - s_i summing to zero.  Sectors:
#        c1   : A connected unicyclic           (the R1621 dominant class)
#        pfm  : all components unicyclic, >=2   (multi-component pseudoforest)
#        anom : some component bicyclic+ (hence some tree component balancing)
#     identity:  ratio_raw = sum_{s,t} M_st,  M_st = E[N_s N_t]/E[N]^2   (exact, closed by construction).
import json, sys, time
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

def sector_of(n, adj, mask_B):
    """Classify A = V minus B for independent B: returns ('c1'|'pfm'|'anom', ncomps, pos_excess)."""
    full = (1 << n) - 1
    A = full ^ mask_B
    verts = [v for v in range(n) if (A >> v) & 1]
    seen = 0; ncomp = 0; pos = 0; alluni = True
    for s in verts:
        if (seen >> s) & 1: continue
        ncomp += 1
        # BFS inside A
        stack = [s]; seen |= 1 << s; comp = 0; degsum = 0
        while stack:
            v = stack.pop(); comp += 1
            nb = adj[v] & A
            degsum += int(nb).bit_count()
            while nb:
                low = nb & -nb; u = low.bit_length() - 1; nb ^= low
                if not ((seen >> u) & 1):
                    seen |= 1 << u; stack.append(u)
        e_i = degsum // 2
        ex = e_i - comp
        if ex > 0: alluni = False; pos += ex
        elif ex < 0: alluni = False
    if alluni:
        return ("c1" if ncomp == 1 else "pfm"), ncomp, 0
    return "anom", ncomp, pos

def run(n, d, m, G, seed, swaps=800, exact_cap=1200, S=400000):
    rng = Rng(seed); np_rng = np.random.default_rng(seed * 7919 + n * 13 + d)
    t0 = time.time()
    Ns = []; secs = []; hists = []; secmat = []
    ncomp_anom = []; pos_anom = []; ncomp_pfm = []
    for g in range(G):
        edges = sample_dregular(n, d, rng, swaps)
        if edges is None: continue
        adj = [0] * n
        for (a, b) in edges:
            adj[a] |= 1 << b; adj[b] |= 1 << a
        masks = indep_sets(n, adj, m)
        N = len(masks)
        tags = []
        for msk in masks:
            st, nc, pos = sector_of(n, adj, msk)
            tags.append(st)
            if st == "anom": ncomp_anom.append(nc); pos_anom.append(pos)
            if st == "pfm": ncomp_pfm.append(nc)
        idx = {"c1": 0, "pfm": 1, "anom": 2}
        cnt = [0, 0, 0]
        for t in tags: cnt[idx[t]] += 1
        Ns.append(N); secs.append(cnt)
        mat = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]
        h = np.zeros(n + 1)
        arr = None
        if N > 0:
            arr = np.array(masks, dtype=np.uint64)
            codes = np.array([idx[t] for t in tags], dtype=np.int64)
            if N <= exact_cap:
                ov = np.bitwise_count(arr[:, None] & arr[None, :]).astype(np.int64)
                h = np.bincount(ov.ravel(), minlength=n + 1).astype(float)[:n + 1]
                if N * N <= 4_000_000:
                    for a in range(3):
                        for b in range(3):
                            mat[a][b] = int(((codes == a)[:, None] & (codes == b)[None, :]).sum())
                        # (only needed for the sector matrix; done small N)
                else:
                    i = np_rng.integers(0, N, S); j = np_rng.integers(0, N, S)
                    ca = codes[i]; cb = codes[j]
                    for a in range(3):
                        for b in range(3):
                            mat[a][b] = int(((ca == a) & (cb == b)).sum()) * (N * N / S)
            else:
                i = np_rng.integers(0, N, S); j = np_rng.integers(0, N, S)
                pc = np.bitwise_count(arr[i] & arr[j]).astype(np.int64)
                h = np.bincount(pc, minlength=n + 1).astype(float) * (N * N / S)
                ca = codes[i]; cb = codes[j]
                for a in range(3):
                    for b in range(3):
                        mat[a][b] = int(((ca == a) & (cb == b)).sum()) * (N * N / S)
        hists.append(h); secmat.append(mat)
    Gm = len(Ns)
    Ns = np.array(Ns, dtype=float); secs = np.array(secs, dtype=float)
    if Ns.sum() <= 0:
        print("n=%2d d=%d m=%2d  DEGENERATE" % (n, d, m)); sys.stdout.flush(); return None
    Hsum = np.array(hists); SM = np.array(secmat, dtype=float)
    exc = Hsum.sum(axis=1).sum(axis=0) / Gm / (Ns.sum() / Gm) ** 2
    # jackknife on raw excess
    def ratio_del(t):
        k_ = np.ones(Gm, bool); k_[t] = False
        return Hsum[k_].sum() / (Gm - 1) / (Ns[k_].sum() / (Gm - 1)) ** 2
    vals = np.array([ratio_del(t) for t in range(Gm)])
    se = float(np.sqrt((Gm - 1) / Gm * ((vals - vals.mean()) ** 2).sum()))
    EX = Ns.mean()
    out = {"n": n, "d": d, "m": m, "beta": m / n, "G": Gm,
           "EX": float(EX), "ratio": float(exc), "se": se, "excess": float(exc - 1.0),
           "sqrtn_excess": float((exc - 1.0) * np.sqrt(n)),
           "EX_s": [float(secs[:, i].mean()) for i in range(3)],
           "M": (SM.mean(axis=0) / EX ** 2).tolist(),
           "hist": Hsum.sum(axis=0).tolist(),
           "ncomp_anom_mean": float(np.mean(ncomp_anom)) if ncomp_anom else 0.0,
           "pos_anom_mean": float(np.mean(pos_anom)) if pos_anom else 0.0,
           "anom_frac": float(len(ncomp_anom)) / max(1, (Gm * EX)),
           "ncomp_pfm_mean": float(np.mean(ncomp_pfm)) if ncomp_pfm else 0.0}
    out["pg"] = {"N": Ns.tolist(), "cnt": secs.tolist(), "mat": SM.tolist()}
    print("n=%2d d=%d m=%2d beta=%.4f G=%3d EX=%9.2f [c1 %8.2f pfm %7.2f anom %8.2f] ratio=%.5f+-%.5f excess=%+.5f  %5.1fs"
          % (n, d, m, m / n, Gm, EX, out["EX_s"][0], out["EX_s"][1], out["EX_s"][2], exc, se, exc - 1.0, time.time() - t0))
    sys.stdout.flush()
    return out

if __name__ == "__main__":
    # CLI: r1624a_far.py n G seed [outjson]
    n = int(sys.argv[1]); G = int(sys.argv[2]); seed = int(sys.argv[3]) if len(sys.argv) > 3 else 771000 + 101 * n
    outjson = sys.argv[4] if len(sys.argv) > 4 else ("logs/r1624a_far.json")
    d = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    swaps = int(sys.argv[6]) if len(sys.argv) > 6 else 800
    if d == 4:
        m = n // 3
    elif d == 3:
        m = n // 4
    else:
        m = n // 3
    rr = run(n, d, m, G, seed, swaps=swaps)
    if rr is not None:
        rr["swaps"] = swaps
    try:
        old = json.load(open(outjson, encoding="utf-8"))
    except Exception:
        old = []
    if rr is not None:
        old = [r for r in old if not (r["n"] == n and r["d"] == d)]
        old.append(rr)
        old.sort(key=lambda r: (r["d"], r["n"]))
    json.dump(old, open(outjson, "w"), separators=(",", ":"))
    print("saved", outjson, "rows=%d" % len(old))
