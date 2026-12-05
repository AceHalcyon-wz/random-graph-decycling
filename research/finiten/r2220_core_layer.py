"""R2220: boundary identity for the max-pseudoforest layer index (2-core transfer).

Setup.  G = G(n, c/n).  C2 = 2-core, F = V \\ C2 (fringe).  Every component of
G[F] is either an isolated vertex of G or a tree with exactly one edge into C2.
Write
    Att  = set of core vertices carrying >=1 fringe tree,
    m_a  = # fringe trees attached at a in C2,
    eta  = # core-fringe edges = sum_a m_a,
    nu   = # F-F edges,  i_F = # isolated vertices of G (all of them lie in F).

Lemma (PROVED, elementary, exhaustive gate below).  For every maximum
pseudoforest A of G, A = F u A_c with A_c = A n C2 a maximum pseudoforest of C2
(R1160-A), and
    e_G(A) = e_{C2}(A_c) + nu + sum_{a in A_c} m_a ,
    t_G(A) := |A| - e_G(A) = t_{C2}(A_c) + kappa_B(A_c) + i_F ,
    kappa_B(A_c) := sum_{a in C2 \\ A_c} m_a .
Consequently the layer polynomial transfers as
    F_K^{(G)}(lam) = lam^{nu} * sum_{A_c in PF_{K'}(C2)} lam^{e(A_c)} prod_{a in A_c} lam^{m_a},
i.e. it is the *vertex-weighted* pseudoforest polynomial of the core, not a
scalar multiple of the core's layer polynomial; at lam = 1 it degenerates to the
count bijection N_K(G) = N_{K'}(C2) of R1160-A.

Stress test of the queue-head premise.  Since t >= i(G) and i(G) ~ Poisson(e^{-c} n),
    t_max(G)/n >= i(G)/n -> e^{-c}   in probability,
hence e_min(G) = K - t_max(G) <= K - e^{-c} n : the minimum edge layer sits at
distance Theta(n) below K, not O(1).  So "F_K has <= t_max+1 = O(1) terms" is a
finite-n reading only.  t_max(C2) is recorded separately.
"""
import json
import os
import sys
import time
from collections import Counter

import numpy as np

OUT = "decycling_results/finiten"


def sample_er(n, c, rng):
    m = int(rng.binomial(n * (n - 1) // 2, c / n))
    if n <= 500:
        allp = [(u, v) for u in range(n) for v in range(u + 1, n)]
        idx = rng.choice(len(allp), size=m, replace=False)
        return [allp[i] for i in idx]
    seen, out = set(), []
    while len(out) < m:
        u = int(rng.integers(0, n)); v = int(rng.integers(0, n))
        if u == v:
            continue
        if u > v:
            u, v = v, u
        if (u, v) in seen:
            continue
        seen.add((u, v)); out.append((u, v))
    return out


def peel(n, edges):
    adj = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v); adj[v].append(u)
    deg = np.fromiter((len(a) for a in adj), dtype=np.int64, count=n)
    alive = np.ones(n, dtype=bool)
    stack = list(np.nonzero(deg <= 1)[0])
    while stack:
        v = stack.pop()
        if not alive[v]:
            continue
        alive[v] = False
        for w in adj[v]:
            if alive[w]:
                deg[w] -= 1
                if deg[w] <= 1:
                    stack.append(w)
    return alive


def _subsets(n, b):
    if b == 0:
        yield 0
        return
    if b > n:
        return
    x = (1 << b) - 1
    lim = 1 << n
    while x < lim:
        yield x
        u = x & -x
        v = x + u
        x = (((v ^ x) >> 2) // u) | v


def is_pf(mask, n, edges):
    par = list(range(n)); sz = [1] * n

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x

    for u, v in edges:
        if (mask >> u) & 1 and (mask >> v) & 1:
            ru, rv = find(u), find(v)
            if ru != rv:
                if sz[ru] < sz[rv]:
                    ru, rv = rv, ru
                par[rv] = ru; sz[ru] += sz[rv]
    ec = Counter(); vc = Counter()
    for u, v in edges:
        if (mask >> u) & 1 and (mask >> v) & 1:
            ec[find(u)] += 1
    for x in range(n):
        if (mask >> x) & 1:
            vc[find(x)] += 1
    for r, vv in vc.items():
        if ec.get(r, 0) > vv:
            return False
    return True


def top_layer(nloc, edges, emasks):
    """Exhaustive: scan complement size b upward; return (K, [(mask,e),...])."""
    ALL = (1 << nloc) - 1
    for b in range(0, nloc + 1):
        hits = []
        for B in _subsets(nloc, b):
            A = ALL & ~B
            k = nloc - b
            e = 0
            for em in emasks:
                if A & em == em:
                    e += 1
            if e > k:
                continue
            if is_pf(A, nloc, edges):
                hits.append((A, e))
        if hits:
            return nloc - b, hits
    return 0, []


def run_case(n, c, seed, want_graph_layer=True):
    rng = np.random.default_rng(seed)
    edges = sample_er(n, c, rng)
    m = len(edges)
    alive = peel(n, edges)
    core = [v for v in range(n) if alive[v]]
    nc = len(core)
    cidx = {v: i for i, v in enumerate(core)}
    mvec = Counter()
    nu = 0; eta = 0
    for u, v in edges:
        au, av = alive[u], alive[v]
        if au and av:
            continue
        if au or av:
            eta += 1
            mvec[cidx[u if au else v]] += 1
        else:
            nu += 1
    nF = n - nc
    iF = nF - nu - eta
    res = dict(n=n, c=c, seed=seed, m=m, n_core=nc, n_fringe=nF,
               eta=eta, nu=nu, i_F=iF, i_G=int(iF),
               att_core_vertices=len(mvec))
    ce = [(cidx[u], cidx[v]) for u, v in edges if alive[u] and alive[v]]
    cem = [(1 << u) | (1 << v) for u, v in ce]
    Kc, hits = top_layer(nc, ce, cem)
    if not hits:
        res["core"] = None
        return res
    tc = Counter(Kc - e for _, e in hits)
    res["core"] = dict(K=Kc, N=len(hits),
                       tmax=max(tc), tmin=min(tc),
                       thist={int(k): int(v) for k, v in sorted(tc.items())},
                       ehist={int(k): int(v) for k, v in sorted(Counter(e for _, e in hits).items())})
    pred_t = []
    kB_hist = Counter()
    for A, e in hits:
        kA = sum(mv for a, mv in mvec.items() if (A >> a) & 1)
        kB = eta - kA
        kB_hist[kB] += 1
        pred_t.append(Kc - e + kB + iF)
    res["core"]["kappa_B_hist"] = {int(k): int(v) for k, v in sorted(kB_hist.items())}
    res["pred_t_hist"] = {int(k): int(v) for k, v in sorted(Counter(pred_t).items())}
    if want_graph_layer:
        em = [(1 << u) | (1 << v) for u, v in edges]
        Kg, ghits = top_layer(n, edges, em)
        tg = Counter(Kg - e for _, e in ghits)
        res["graph"] = dict(K=Kg, N=len(ghits), tmax=max(tg), tmin=min(tg),
                            thist={int(k): int(v) for k, v in sorted(tg.items())})
        res["chk_N"] = (len(ghits) == len(hits))
        res["chk_K"] = (Kg == Kc + nF)
        res["chk_t_hist"] = (res["pred_t_hist"] == res["graph"]["thist"])
        res["chk_tmax"] = (res["graph"]["tmax"] == max(pred_t))
    return res


def bulk(n, c, seed):
    rng = np.random.default_rng(seed)
    edges = sample_er(n, c, rng)
    alive = peel(n, edges)
    nc = int(alive.sum())
    nu = eta = 0
    for u, v in edges:
        au, av = alive[u], alive[v]
        if au and av:
            continue
        if au or av:
            eta += 1
        else:
            nu += 1
    nF = n - nc
    iso = nF - nu - eta
    return dict(n=n, c=c, seed=seed, m=len(edges), n_core=nc, eta=eta, nu=nu,
                i_G=iso, i_over_n=iso / n, eta_over_n=eta / n,
                nc_over_n=nc / n)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "exact"
    os.makedirs(OUT, exist_ok=True)
    if mode == "exact":
        rows = []
        t0 = time.time()
        for c in (3, 4):
            for n in (22, 26, 30, 34):
                for seed in (1, 2):
                    if (c, n, seed) == (4, 34, 2):
                        continue
                    r = run_case(n, c, seed)
                    rows.append(r)
                    s = (f"c={c} n={n} s={seed} m={r['m']} nc={r['n_core']} "
                         f"eta={r['eta']} nu={r['nu']} i_F={r['i_F']}")
                    if r.get("core"):
                        s += f" | C2 N={r['core']['N']} K={r['core']['K']} tmax={r['core']['tmax']}"
                    if r.get("graph"):
                        s += (f" | G N={r['graph']['N']} K={r['graph']['K']} tmax={r['graph']['tmax']}"
                              f" | chk N={r['chk_N']} K={r['chk_K']} thist={r['chk_t_hist']}"
                              f" tmax={r['chk_tmax']}")
                    print(s, flush=True)
        with open(os.path.join(OUT, "r2220_core_layer.json"), "w") as f:
            json.dump(rows, f, indent=1)
        ok = sum(1 for r in rows if r.get("chk_t_hist"))
        tot = sum(1 for r in rows if "chk_t_hist" in r)
        print(f"identity gate {ok}/{tot}; elapsed {time.time()-t0:.1f}s")
    else:
        rows = []
        for c in (3, 4, 6):
            for n in (1000, 2000, 4000, 8000, 16000, 32000):
                for seed in (1, 2, 3):
                    rows.append(bulk(n, c, seed))
        with open(os.path.join(OUT, "r2220_eta_scaling.json"), "w") as f:
            json.dump(rows, f, indent=1)
        for c in (3, 4, 6):
            for n in (1000, 8000, 32000):
                sel = [r for r in rows if r["c"] == c and r["n"] == n]
                print(f"c={c} n={n} eta/n={np.mean([r['eta_over_n'] for r in sel]):.5f} "
                      f"i/n={np.mean([r['i_over_n'] for r in sel]):.5f} "
                      f"nc/n={np.mean([r['nc_over_n'] for r in sel]):.5f}", flush=True)
