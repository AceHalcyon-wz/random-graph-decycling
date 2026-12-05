"""R2147: anatomy of the dead (h = 0) near-maximal level.

For k = kmax-1, split A_k into
  leaf images (= {h>0}, proved equal), and dead sets (h = 0).
For every dead set decide whether it is still extendable (tree channel, via the
exact criterion d - tau_touch <= 1) or isolated (g = 0).
"""
import sys
import numpy as np
sys.path.insert(0, 'research/finiten')
from r2146_top import er_edges
from r2147_topstruct import analyze_full


def comps(adj, A, n):
    rem = A
    out = []
    while rem:
        seed = rem & (-rem)
        comp = 0
        front = seed
        while front:
            comp |= front
            nxt = 0
            f = front
            while f:
                b = f & (-f)
                v = b.bit_length() - 1
                nxt |= adj[v]
                f ^= b
            front = nxt & A & ~comp
        rem &= ~comp
        ec = sum(bin(adj[v] & comp).count('1') for v in range(n) if (comp >> v) & 1) // 2
        out.append((comp, ec))
    return out


def classify(n, adj, pc, pf, hc, kmax):
    k = kmax - 1
    idx = [int(i) for i in np.flatnonzero(pf & (pc == k))]
    dead = [A for A in idx if hc[A] == 0]
    ext_dead = 0
    iso = 0
    gsum = 0
    for A in dead:
        cs = comps(adj, A, n)
        chi = [ec - bin(c).count('1') + 1 for (c, ec) in cs]
        ci = {}
        for j, (c, ec) in enumerate(cs):
            for v in range(n):
                if (c >> v) & 1:
                    ci[v] = j
        ga = 0
        for v in range(n):
            if (A >> v) & 1:
                continue
            nb = adj[v] & A
            if nb == 0:
                continue
            d = bin(nb).count('1')
            S = set()
            f = nb
            while f:
                b = f & (-f)
                y = b.bit_length() - 1
                S.add(ci[y])
                f ^= b
            tau = sum(1 for j in S if chi[j] == 0)
            if d - tau <= 1:
                ga += 1
        gsum += ga
        if ga:
            ext_dead += 1
        else:
            iso += 1
    return len(idx), len(dead), ext_dead, iso, gsum


if __name__ == '__main__':
    cases = ((20, 3, 1), (22, 3, 1), (22, 10, 1), (24, 3, 1), (24, 6, 1),
             (24, 10, 1), (24, 10, 5))
    for (n, c, s) in cases:
        E = er_edges(n, c, 1000 * n + 100 * c + s)
        adj, pc, pf, hc, Nk = analyze_full(n, E)
        kmax = int(np.max(np.flatnonzero(Nk > 0)))
        tot, dead, ext_dead, iso, gsum = classify(n, adj, pc, pf, hc, kmax)
        print(f'ER n={n} c={c} s={s}: kmax={kmax} N_kmax={int(Nk[kmax])} '
              f'N_kmax-1={tot} dead={dead} ({dead/tot:.3f}) | '
              f'dead&extendable={ext_dead} dead_isolated={iso} '
              f'sum g over dead={gsum} | R_top={np.log(tot/Nk[kmax]):.3f}',
              flush=True)
    print('done', flush=True)
