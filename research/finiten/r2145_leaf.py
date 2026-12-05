"""R2145: leaf--extension duality for induced pseudoforests.

Statement under test (exact, per graph G, every k):
    sum_{A in Ak} h(A)  ==  sum_{A' in A_{k+1}} ell(A')
with  Ak      = {A subset V : G[A] is a pseudoforest}   (induced)
      h(A)    = #{v not in A : deg_A(v) <= 1}           (extendable exterior)
      ell(A') = #{v in A'    : deg_{A'}(v) <= 1}        (low-degree interior)

Consequence: <h>_k = (N_{k+1}/N_k) * <ell>_{k+1}, hence
    R_k := log(N_k/N_{k+1}) = log(<ell>_{k+1} / <h>_k).

Machine: all subsets at once.  Pseudoforest test via the max-zeta form
    G[A] pseudoforest  <=>  max_{B subset A} (e(B)-|B|) <= 0
"""
import sys
import numpy as np


def analyze(n, edges):
    adj = np.zeros(n, dtype=np.int64)
    for a, b in edges:
        adj[a] |= np.int64(1) << np.int64(b)
        adj[b] |= np.int64(1) << np.int64(a)
    M = 1 << n
    masks = np.arange(M, dtype=np.int64)
    pc = np.bitwise_count(masks).astype(np.int16)

    e = np.zeros(M, dtype=np.int16)
    for h in range(n):
        hb = 1 << h
        sel = np.flatnonzero((masks >= hb) & (masks < 2 * hb))
        sub = masks[sel] - hb
        e[sel] = e[sub] + np.bitwise_count(adj[h] & sub)
    g = (e - pc).astype(np.int16)
    for v in range(n):
        hb = 1 << v
        sel = np.flatnonzero(masks & hb)
        g[sel] = np.maximum(g[sel], g[sel ^ hb])
    pf = g <= 0

    hc = np.zeros(M, dtype=np.int32)
    ec = np.zeros(M, dtype=np.int32)
    for v in range(n):
        hb = 1 << v
        low = np.bitwise_count(adj[v] & masks) <= 1
        inv = (masks & hb) != 0
        hc += (low & ~inv)
        ec += (low & inv)

    Nk = np.bincount(pc[pf], minlength=n + 1).astype(np.int64)
    Hk = np.bincount(pc[pf], weights=hc[pf].astype(np.float64),
                     minlength=n + 1).astype(np.int64)
    Ek = np.bincount(pc[pf], weights=ec[pf].astype(np.float64),
                     minlength=n + 1).astype(np.int64)
    kmax = int(np.max(np.flatnonzero(Nk > 0)))
    return dict(n=n, Nk=Nk, Hk=Hk, Ek=Ek, kmax=kmax)


def report(name, r, verbose=False):
    n, Nk, Hk, Ek, kmax = r['n'], r['Nk'], r['Hk'], r['Ek'], r['kmax']
    bad = [(k, int(Hk[k]), int(Ek[k + 1])) for k in range(kmax)
           if Hk[k] != Ek[k + 1]]
    hmin = None
    gmin = None
    gminabs = None
    Rmax = -np.inf
    mono = 0
    prev = None
    rows = []
    for k in range(1, kmax):          # k=0 handled separately (h = #isolated)
        nb = int(Nk[k])
        if nb == 0:
            continue
        hbar = Hk[k] / nb
        gbar = (k + 1) * Nk[k + 1] / nb          # exact: <g>_k = (k+1) N_{k+1}/N_k
        ellbar = Ek[k + 1] / Nk[k + 1]
        frac = hbar / (n - k)
        fracg = gbar / (n - k)
        R = np.log(Nk[k] / Nk[k + 1])
        hmin = frac if hmin is None else min(hmin, frac)
        gmin = fracg if gmin is None else min(gmin, fracg)
        gminabs = gbar if gminabs is None else min(gminabs, gbar)
        if prev is not None and R < prev:
            mono += 1
        prev = R
        Rmax = max(Rmax, R)
        rows.append((k, nb, int(Nk[k + 1]), hbar, gbar, ellbar, frac, fracg, R))
    print(f'--- {name}: n={n} kmax={kmax} identity_mismatch={len(bad)} '
          f'min<h>/(n-k)={hmin:.4f} min<g>/(n-k)={gmin:.4f} min<g>={gminabs:.3f} '
          f'maxR={Rmax:.3f} R_monotone_viol={mono}', flush=True)
    if bad:
        print('   MISMATCH', bad[:8], flush=True)
    if verbose:
        for (k, nb, nb1, hbar, gbar, ellbar, frac, fracg, R) in rows:
            print(f'   k={k:3d} N_k={nb:8d} N_k+1={nb1:8d} <h>={hbar:8.3f} '
                  f'<g>={gbar:8.3f} <ell>={ellbar:8.3f} '
                  f'frac_h={frac:7.4f} frac_g={fracg:7.4f} R={R:6.3f}', flush=True)
    return len(bad), hmin, gmin, Rmax


def er_edges(n, c, seed):
    rng = np.random.default_rng(seed)
    m = rng.binomial(n * (n - 1) // 2, c / n)
    idx = rng.choice(n * (n - 1) // 2, size=m, replace=False)
    # decode index -> pair
    out = []
    for t in idx:
        # inversion by bisection over row lengths
        lo, hi = 0, n - 1
        while lo < hi:
            mid = (lo + hi + 1) // 2
            if mid * (2 * n - mid - 1) // 2 <= t:
                lo = mid
            else:
                hi = mid - 1
        base = lo * (2 * n - lo - 1) // 2
        out.append((int(lo), int(lo + 1 + (t - base))))
    return out


def named():
    G = {}
    G['C5'] = (5, [(i, (i + 1) % 5) for i in range(5)])
    G['C6'] = (6, [(i, (i + 1) % 6) for i in range(6)])
    G['C7'] = (7, [(i, (i + 1) % 7) for i in range(7)])
    G['W4'] = (5, [(0, 1), (1, 2), (2, 3), (3, 0)] + [(i, 4) for i in range(4)])
    G['K4'] = (4, [(i, j) for i in range(4) for j in range(i + 1, 4)])
    G['K33'] = (6, [(a, 3 + b) for a in range(3) for b in range(3)])
    G['prism'] = (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3),
                      (0, 3), (1, 4), (2, 5)])
    G['Q3'] = (8, [(i, i ^ (1 << b)) for i in range(8) for b in range(3)
                   if i < (i ^ (1 << b))])
    G['Petersen'] = (10, [(i, (i + 1) % 5) for i in range(5)] +
                     [(i, 5 + i) for i in range(5)] +
                     [(5 + i, 5 + (i + 2) % 5) for i in range(5)])
    return G


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'gate'
    tot_bad = 0
    worst = None
    if mode in ('gate', 'all'):
        # exhaustive n<=5
        for n in range(2, 6):
            pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
            for s in range(1 << len(pairs)):
                edges = [pairs[i] for i in range(len(pairs)) if s >> i & 1]
                r = analyze(n, edges)
                b = sum(1 for k in range(r['kmax']) if r['Hk'][k] != r['Ek'][k + 1])
                tot_bad += b
        print(f'exhaustive n<=5 done, cumulative mismatches={tot_bad}', flush=True)
    if mode in ('gate', 'all'):
        rng = np.random.default_rng(20261101)
        for n in (6, 7, 8, 9):
            for t in range(40):
                m = int(rng.integers(n, min(n * (n - 1) // 2, 2 * n) + 1))
                idx = rng.choice(n * (n - 1) // 2, size=m, replace=False)
                pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
                edges = [pairs[i] for i in idx]
                r = analyze(n, edges)
                tot_bad += sum(1 for k in range(r['kmax']) if r['Hk'][k] != r['Ek'][k + 1])
        print(f'random n=6..9 done, cumulative mismatches={tot_bad}', flush=True)
    if mode in ('named', 'all'):
        for nm, (n, E) in named().items():
            r = analyze(n, E)
            b, hmm, gmm, Rm = report(nm, r, verbose=(n <= 6))
            tot_bad += b
    if mode in ('er', 'all'):
        for n in (16, 18, 20):
            for c in (3, 4, 6, 10):
                for seed in (1, 2):
                    E = er_edges(n, c, 1000 * n + 10 * c + seed)
                    r = analyze(n, E)
                    b, hmm, gmm, Rm = report(f'ER n={n} c={c} s={seed}', r)
                    tot_bad += b
                    if worst is None or hmm < worst[0]:
                        worst = (hmm, f'ER n={n} c={c} s={seed}', Rm)
    if mode in ('prof', 'all'):
        for (n, c, seed) in ((20, 3, 1), (20, 6, 2), (20, 10, 1), (18, 10, 2)):
            E = er_edges(n, c, 1000 * n + 10 * c + seed)
            r = analyze(n, E)
            report(f'PROF ER n={n} c={c} s={seed}', r, verbose=True)
    print(f'TOTAL identity mismatches = {tot_bad}', flush=True)
    if worst:
        print('worst min-fraction:', worst, flush=True)
