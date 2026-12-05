# -*- coding: utf-8 -*-
"""R1737: ER 2-core chain/kernel statistics (degree-2 chains; linear time).

Decomposition used:  2-core = (branch vertices, core-degree >= 3) + (maximal paths
of core-degree-2 vertices = "chains").  Contracting each chain to one edge gives the
"kernel" multigraph on the branch vertices.  Reported: n2, m2, n_branch, m_kernel,
#chains, total degree-2 vertices, chain-length histogram (length = #degree-2 vertices
on the chain), mean, and the classical Geom(q) prediction q = lam e^{-lam}/(1-e^{-lam}).
"""
from __future__ import annotations
import json, os, sys, time
import numpy as np

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def er_edges(n, c, rng):
    m = int(rng.poisson(c * n / 2))
    u = rng.integers(0, n, size=m)
    v = rng.integers(0, n, size=m)
    keep = u != v
    return u[keep].astype(np.int64), v[keep].astype(np.int64)


def csr(n, u, v):
    src = np.concatenate([u, v]); dst = np.concatenate([v, u])
    order = np.argsort(src, kind='stable')
    src, dst = src[order], dst[order]
    ptr = np.zeros(n + 1, dtype=np.int64)
    cnt = np.bincount(src, minlength=n)
    ptr[1:] = np.cumsum(cnt)
    return ptr, dst


def kcore(n, u, v, kmin):
    ptr, nbr = csr(n, u, v)
    deg = np.diff(ptr).copy()
    alive = np.ones(n, dtype=bool)
    q = list(np.where(deg < kmin)[0])
    inq = np.zeros(n, dtype=bool); inq[q] = True
    head = 0
    while head < len(q):
        x = q[head]; head += 1
        if not alive[x]:
            continue
        alive[x] = False
        for j in range(ptr[x], ptr[x + 1]):
            y = nbr[j]
            if alive[y]:
                deg[y] -= 1
                if deg[y] < kmin and not inq[y]:
                    inq[y] = True; q.append(y)
        deg[x] = 0
    keep = alive[u] & alive[v]
    return alive, u[keep], v[keep]


def main():
    rep = []
    for c in (2.5, 3.0, 4.0):
        rho = 0.5
        for _ in range(500):
            rho = 1 - np.exp(-c * rho)
        lam = c * rho
        q = lam * np.exp(-lam) / (1 - np.exp(-lam))
        print('c=%.1f rho=%.4f lam=%.4f  Geom q=%.4f  1/q=%.2f' % (c, rho, lam, q, 1 / q),
              flush=True)
        for n in (20000, 100000):
            t0 = time.time()
            rng = np.random.default_rng(int(100 * c) + n)
            u, v = er_edges(n, c, rng)
            a2, u2, v2 = kcore(n, u, v, 2)
            n2 = int(a2.sum()); m2 = len(u2)
            ptr, nbr = csr(n, u2, v2)
            deg = np.diff(ptr)
            branch = a2 & (deg >= 3)
            d2 = a2 & (deg == 2)
            nbr_branch = int(branch.sum())
            # chains: maximal paths of d2 vertices, bounded by branch vertices
            seen = np.zeros(n, dtype=bool)
            lens = []
            cyc = 0
            for s in np.where(d2)[0]:
                if seen[s]:
                    continue
                # walk to one end
                cur = s; prev = -1
                while True:
                    nxt = -1
                    for j in range(ptr[cur], ptr[cur + 1]):
                        y = nbr[j]
                        if y != prev and d2[y]:
                            nxt = y; break
                    if nxt < 0:
                        break
                    prev, cur = cur, nxt
                    if cur == s:
                        break
                # cur is an end (or we looped); walk and count
                cnt = 0; prev = -1; cur2 = cur
                while True:
                    seen[cur2] = True
                    cnt += 1
                    nxt = -1
                    for j in range(ptr[cur2], ptr[cur2 + 1]):
                        y = nbr[j]
                        if y != prev and d2[y] and not seen[y]:
                            nxt = y; break
                    if nxt < 0:
                        break
                    prev, cur2 = cur2, nxt
                lens.append(cnt)
            lens = np.array(lens) if lens else np.zeros(0, dtype=int)
            t1 = time.time()
            s = dict(n=n, c=c, n2=n2, m2=m2, n_branch=nbr_branch,
                     m_kernel=m2 - int(lens.sum()),     # each chain loses (len-1) edges? see below
                     deg2_vertices=int(d2.sum()), chains=int(len(lens)),
                     mean_len=float(lens.mean()) if len(lens) else 0.0,
                     max_len=int(lens.max()) if len(lens) else 0,
                     frac1=float((lens == 1).mean()) if len(lens) else 0.0,
                     secs=round(t1 - t0, 2))
            rep.append(s)
            print('   n=%6d %.2fs n2/n=%.4f m2/n=%.4f branch/n=%.4f d2/n=%.4f '
                  '#ch/n=%.4f meanL=%.3f maxL=%d frac1=%.3f'
                  % (n, t1 - t0, n2 / n, m2 / n, nbr_branch / n, d2.sum() / n,
                     len(lens) / n, s['mean_len'], s['max_len'], s['frac1']), flush=True)
    os.makedirs(OUT, exist_ok=True)
    json.dump(rep, open(os.path.join(OUT, 'r1737_er_chains.json'), 'w'), indent=1, default=str)


if __name__ == '__main__':
    main()
