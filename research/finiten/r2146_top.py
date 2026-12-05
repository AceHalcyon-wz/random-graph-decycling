"""R2146: top-layer readings at n=22/24 (ER and regular).

Uses the R2145 leaf/extension quantities:
  Nk   = # induced pseudoforests of size k
  Hk   = sum over A in Ak of h(A)   (exterior vertices with deg_A <= 1)
  Ek   = sum over A in Ak of ell(A)  (interior vertices with deg <= 1)
  gbar_k = (k+1) N_{k+1} / N_k       (average number of extensions)

Reports, for the top layer k = kmax-1:
  log N_kmax, N_{kmax-1}/N_{kmax}, R_top = log(N_{kmax-1}/N_{kmax}),
  gbar_top, gbar_top/kmax, lexp = log(ell)_{kmax}, hexp = <h>_{kmax-1}
plus the beta^* targets.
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
    for h in range(n):                     # masks with highest bit h are [hb, 2hb)
        hb = 1 << h
        e[hb:2 * hb] = e[0:hb] + np.bitwise_count(adj[h] & masks[0:hb])
    g = (e - pc).astype(np.int16)
    del e
    for v in range(n):                     # subset max-zeta, vectorised by bit blocks
        hb = 1 << v
        gr = g.reshape(-1, 2 * hb)
        np.maximum(gr[:, hb:], gr[:, :hb], out=gr[:, hb:])
    pf = g <= 0
    del g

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
    return Nk, Hk, Ek, kmax


def top_report(name, n, edges, beta_star=None):
    Nk, Hk, Ek, kmax = analyze(n, edges)
    k = kmax - 1
    if Nk[k] == 0:
        print(f'{name}: degenerate', flush=True)
        return None
    ratio = Nk[k] / Nk[kmax]
    R = np.log(ratio)
    gbar = kmax / ratio
    lexp = Ek[kmax] / Nk[kmax]
    hexp = Hk[k] / Nk[k]
    lN = np.log(Nk[kmax])
    tgt = beta_star if beta_star else float('nan')
    print(f'{name}: n={n} m={len(edges)} kmax={kmax} logNkmax={lN:.3f} '
          f'N_{kmax-1}/N_{kmax}={ratio:.4f} Rtop={R:.3f} gbar_top={gbar:.3f} '
          f'gbar/kmax={gbar/kmax:.2e} <ell>={lexp:.2f} <h>={hexp:.3f} '
          f'need gbar>=kmax*exp(-beta*)={kmax*np.exp(-tgt) if beta_star else float("nan"):.2e}',
          flush=True)
    return dict(n=n, m=len(edges), kmax=kmax, lNk=lN, ratio=ratio, R=R,
                gbar=gbar, lexp=lexp, hexp=hexp, Nk=Nk.tolist())


def er_edges(n, c, seed):
    rng = np.random.default_rng(seed)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    m = min(len(pairs), rng.binomial(len(pairs), min(1.0, c / n)))
    idx = rng.choice(len(pairs), size=m, replace=False)
    return [pairs[i] for i in idx]


BETA = {3: 44.0, 4: 23.14, 6: 15.97, 8: 16.53, 10: 12.97}

if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'n22'
    out = []
    if mode in ('n22', 'all'):
        for c in (3, 4, 6, 10):
            for s in (1, 2, 3):
                E = er_edges(22, c, 2200 + 10 * c + s)
                out.append(top_report(f'ER22 c={c} s={s}', 22, E, BETA[c]))
    if mode in ('n24', 'all'):
        for c in (3, 4, 6, 10):
            for s in (1, 2):
                E = er_edges(24, c, 2400 + 10 * c + s)
                out.append(top_report(f'ER24 c={c} s={s}', 24, E, BETA[c]))
    if mode in ('reg', 'all'):
        import networkx as nx
        for d in (3, 4):
            for s in (1, 2, 3):
                G = nx.random_regular_graph(d, 20, seed=100 * d + s)
                E = [tuple(sorted(e)) for e in G.edges()]
                out.append(top_report(f'REG20 d={d} s={s}', 20, E, None))
    if mode in ('reg2',):
        import networkx as nx
        for n in (22, 24):
            for d in (3, 4):
                for s in (1, 2, 3):
                    G = nx.random_regular_graph(d, n, seed=10000 + 100 * d + n + s)
                    E = [tuple(sorted(e)) for e in G.edges()]
                    out.append(top_report(f'REG{n} d={d} s={s}', n, E, None))
    if mode in ('n24b',):
        for c in (6, 10):
            for s in (3, 4, 5):
                E = er_edges(24, c, 2400 + 10 * c + s)
                out.append(top_report(f'ER24 c={c} s={s}', 24, E, BETA[c]))
    print('done', len(out), flush=True)
