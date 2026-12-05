# -*- coding: utf-8 -*-
"""R1744-B (finite-n part): direct measurement of the deficit-relaxation gap.

For a graph G on n vertices, k a size, define
    N_k = #{A : |A| = k, G[A] is a pseudoforest}                (the target count)
    R_k = #{A : |A| = k, e(G[A]) <= k}                          (R1743-A relaxation)
Then N_k <= R_k, and R1744-B predicts (1/n) log R_{kmax} -> Phi_c(kappa_q) while
(L) predicts (1/n) log N_{kmax} -> 0.  This script measures both exactly, for
n up to ~34, by enumerating the *complement* B (|B| = n-k is tiny) and using

    e(G[A]) = e(G) - sum_{b in B} deg(b) + e(G[B]).

Pseudoforest test on A: peel vertices of degree <= 1 inside A; the残余 must be
2-regular (then every component of G[A] carries exactly one cycle).
"""
from __future__ import annotations
import json, os, sys, time
from itertools import combinations
from math import log

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def sample_er(n, c, rng):
    p = c / n
    es = []
    for u in range(n):
        for v in range(u + 1, n):
            if rng.random() < p:
                es.append((u, v))
    return es


def bits(x):
    return bin(x).count('1')


def is_pf(mask, adj):
    """pseudoforest test: iterative peel of deg<=1, remainder must be 2-regular."""
    cur = mask
    stack = []
    m = mask
    while m:
        v = (m & -m).bit_length() - 1
        if bits(adj[v] & cur) <= 1:
            stack.append(v)
        m &= m - 1
    while stack:
        v = stack.pop()
        if not (cur >> v) & 1:
            continue
        if bits(adj[v] & cur) <= 1:
            cur &= ~(1 << v)
            nb = adj[v] & cur
            while nb:
                u = (nb & -nb).bit_length() - 1
                if bits(adj[u] & cur) <= 1:
                    stack.append(u)
                nb &= nb - 1
    m = cur
    while m:
        v = (m & -m).bit_length() - 1
        if bits(adj[v] & cur) != 2:
            return False
        m &= m - 1
    return True


def census(n, es, kmax_lo=None):
    """exact N_k and R_k for k = n-1, n-2, ... down to kmax_lo (stop at first N_k>0)."""
    m = len(es)
    adj = [0] * n
    deg = [0] * n
    for (u, v) in es:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
        deg[u] += 1
        deg[v] += 1
    full = (1 << n) - 1
    rows = []
    for beta in range(0, n):
        k = n - beta
        if kmax_lo is not None and k < kmax_lo:
            break
        N = R = 0
        if beta == 0:
            A = full
            eA = m
            R += (eA <= k)
            N += (eA <= k and is_pf(A, adj))
        else:
            for B in combinations(range(n), beta):
                bm = 0
                for x in B:
                    bm |= 1 << x
                dB = 0
                for x in B:
                    dB += deg[x]
                eB = 0
                for i in range(beta):
                    for j in range(i + 1, beta):
                        if (adj[B[i]] >> B[j]) & 1:
                            eB += 1
                eA = m - dB + eB
                if eA <= k:
                    R += 1
                    if is_pf(full & ~bm, adj):
                        N += 1
        rows.append(dict(k=k, beta=beta, N=N, R=R))
        if N > 0:
            break
    return rows


def main():
    import random
    rep = dict(runs=[])
    t0 = time.time()
    for n in (16, 20, 24, 28, 32, 34):
        for seed in (1, 2):
            rng = random.Random(1000 * n + seed)
            es = sample_er(n, 3.0, rng)
            lo = int(0.75 * n)
            rows = census(n, es, lo)
            kmax = rows[-1]['k']
            Nk = rows[-1]['N']
            Rk = rows[-1]['R']
            rec = dict(n=n, seed=seed, m=len(es), k_max=kmax, N=Nk, R=Rk,
                       logN=log(max(Nk, 1)) / n, logR=log(max(Rk, 1)) / n,
                       gap=log(max(Rk, 1) / max(Nk, 1)) / n, rows=rows)
            rep['runs'].append(rec)
            print('n=%-3d seed=%d m=%-3d k_max=%-3d N=%-4d R=%-8d'
                  '  logN/n=%.4f  logR/n=%.4f  gap/n=%.4f  [%.1fs]'
                  % (n, seed, len(es), kmax, Nk, Rk, rec['logN'], rec['logR'],
                     rec['gap'], time.time() - t0), flush=True)
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1744b_deficit_finite.json')
    json.dump(rep, open(p, 'w'), indent=1)
    print('saved ->', p)

    # least squares slope of log R vs n and of log(R/N) vs n
    xs = [r['n'] for r in rep['runs']]
    for key in ('logR', 'gap'):
        ys = [r[key] * r['n'] for r in rep['runs']]
        nn = len(xs)
        sx, sy = sum(xs), sum(ys)
        sxx = sum(x * x for x in xs)
        sxy = sum(x * y for x, y in zip(xs, ys))
        slope = (nn * sxy - sx * sy) / (nn * sxx - sx * sx)
        print('per-vertex slope of %-5s vs n : %.4f' % (key, slope))


if __name__ == '__main__':
    main()
