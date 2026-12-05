"""R2200: exact (k,e) profile of pseudoforest vertex families, the
single-tilt sandwich for (L), and the deterministic degree bound on the
complement of a maximum pseudoforest.

For one graph G(n,c/n) (n <= 24, exhaustive over vertex subsets):

  excess(A) = e(G[A]) - |A|            (superset sum of edge indicators)
  Z(A)      = max_{B subset A} excess(B)   (SOS max transform)
  A pseudoforest  <=>  Z(A) <= 0
  hist[k][j] = #{A : |A|=k, e(G[A])=j, pseudoforest}

At K = k_max:
  c_t   = hist[K][K-t]     (t = number of tree components of G[A],
                            because e(A) = |A| - t(A))
  t_max, e_min = K - t_max, N_K = sum_t c_t, c_top = c_{t_max}
  mu^(lam)(A) ~ lam^{e(A)} ,  Delta(lam) = E_{mu^(lam)}[e] - e_min

Checks / outputs
  * exact identity  log(N_K/c_top) = int_0^1 Delta(u)/u du   (finite n)
  * lower bound     Delta(lam)*log(1/lam) <= log(N_K/c_top)
  * deterministic   J(B) := sum_B (deg-1) - e(B) = r(G) + t(A)
                    and t(A) >= i(G) for every maximum pseudoforest
                    hence mean degree over B >= 1 + (r+i(G))/(n-K)
Bit convention of the reshape index: coordinate i <-> vertex i <-> flat
bit (n-1-i).  pc (popcount) is convention free.
"""
import json
import os

import numpy as np
from mpmath import mp, mpf, log as mlog

mp.dps = 40

OUT = os.path.join("decycling_results", "finiten")
os.makedirs(OUT, exist_ok=True)


def er_edges(n, c, seed):
    rng = np.random.default_rng(seed)
    p = c / n
    iu, ju = np.triu_indices(n, 1)
    keep = rng.random(iu.size) < p
    return np.stack([iu[keep], ju[keep]], axis=1)


def profile(n, edges):
    N = 1 << n
    pc = np.bitwise_count(np.arange(N, dtype=np.int64)).astype(np.int16)
    ex = np.zeros((2,) * n, dtype=np.int16)
    for a, b in edges:
        ii = [slice(None)] * n
        ii[a] = slice(1, 2)
        ii[b] = slice(1, 2)
        ex[tuple(ii)] += 1
    ex = ex.reshape(-1)
    ex -= pc
    Z = ex.copy().reshape((2,) * n)
    for i in range(n):
        i1 = [slice(None)] * n
        i1[i] = slice(1, 2)
        i0 = [slice(None)] * n
        i0[i] = slice(0, 1)
        np.maximum(Z[tuple(i1)], Z[tuple(i0)], out=Z[tuple(i1)])
    Z = Z.reshape(-1)
    pf = Z <= 0
    del Z
    hist = np.zeros((n + 1, edges.shape[0] + 1), dtype=np.int64)
    sel = np.flatnonzero(pf)
    np.add.at(hist, (pc[sel].astype(np.int64),
                     (ex[sel] + pc[sel]).astype(np.int64)), 1)
    return hist, pf, pc, ex


def analyse(n, c, seed, lam_list):
    edges = er_edges(n, c, seed)
    m = int(edges.shape[0])
    hist, pf, pc, ex = profile(n, edges)
    deg = np.zeros(n, dtype=np.int64)
    for a, b in edges:
        deg[a] += 1
        deg[b] += 1
    K = int(np.nonzero(hist.sum(axis=1) > 0)[0].max())
    row = hist[K]
    ct = {K - int(j): int(row[j]) for j in np.nonzero(row)[0]}
    tmax = max(ct)
    NK = int(sum(ct.values()))
    ctop = ct[tmax]
    emin = K - tmax
    # maximum pseudoforests
    sel = np.flatnonzero(pf & (pc == K))
    rG = m - n
    dsum = 0
    idbad = 0
    tmin = None
    for A in sel:
        A = int(A)
        B = ((1 << n) - 1) ^ A
        eA = int(ex[A] + pc[A])
        eB = int(ex[B] + pc[B])
        sb = sum(int(deg[b]) for b in range(n) if (B >> (n - 1 - b)) & 1)
        J = sb - (n - K) - eB
        if J != rG + (K - eA):
            idbad += 1
        dsum += sb
        t = K - eA
        tmin = t if tmin is None else min(tmin, t)
        if t > tmax:
            idbad += 10 ** 6
    nb = n - K
    dbar_B = dsum / (len(sel) * nb) if nb else 0.0
    iso = int(np.sum(deg == 0))
    d1 = int(np.sum(deg <= 1))
    ts = sorted(ct)
    cs = [ct[t] for t in ts]
    out = {
        "n": n, "c": c, "seed": int(seed), "m": m, "n_maxpf": int(len(sel)),
        "K": K, "NK": NK, "t_max": int(tmax), "t_min_maxpf": int(tmin),
        "c_top": int(ctop), "e_min": int(emin), "deg_mean_B": dbar_B,
        "deg_bound_B": 1.0 + (rG + iso) / nb if nb else None,
        "n_isolated": iso, "n_deg_le1": d1,
        "K_over_n": K / n, "t_max_over_n": tmax / n, "t_max_minus_iso": tmax - iso,
        "profile": {int(t): int(ct[t]) for t in ts},
        "id_violations": idbad,
        "lam": [],
    }
    logratio = float(mlog(mpf(NK) / mpf(ctop)))
    out["log_NK_over_ctop"] = logratio
    for lam in lam_list:
        lamq = mpf(lam)
        w = [mpf(cs[i]) * lamq ** (-int(ts[i])) for i in range(len(ts))]
        tot = sum(w)
        Et = sum(w[i] * int(ts[i]) for i in range(len(ts))) / tot
        Delta = (mpf(K) - Et) - emin
        lo = mlog(1 / lamq)
        out["lam"].append({
            "lam": str(lam), "Delta": float(Delta),
            "lower": float(Delta * lo),
            "lower_ok": bool(Delta * lo <= mpf(logratio) + mpf('1e-25')),
            "delta_ok": bool(lo == 0 or Delta <= mpf(logratio) / lo + mpf('1e-25')),
        })
    return out


def main():
    lam_list = ["0.25", "0.5", "0.75", "1"]
    rows = []
    for c in (3, 4):
        for n in (20, 22, 24):
            for seed in range(3):
                r = analyse(n, c, 20261105 + 100 * seed + n, lam_list)
                rows.append(r)
                print(json.dumps(r, ensure_ascii=False), flush=True)
    p = os.path.join(OUT, "r2200_teprofile.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(rows, f, ensure_ascii=False, indent=1)
    print("saved", len(rows), p)


if __name__ == "__main__":
    main()
