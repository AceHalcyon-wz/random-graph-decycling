# -*- coding: utf-8 -*-
"""R1170-B（高效位掩码版）：真实 ER 实例上核对
  (a) gbar_k >= (n-k)*P_emp(deg_A(v)<=1)
  (b) 精确边缘律 P(deg_A(v)=j)=C(k,j)p^j(1-p)^(k-j)
  (c) 顶层 gbar / Lambda，对照 k_max*exp(-R_n) 与严格下界
"""
import itertools, math, sys
from fractions import Fraction

import numpy as np


def make_adj(n, c, seed):
    rng = np.random.default_rng(seed)
    p = c / n
    adj = [0] * n
    m = 0
    for u in range(n):
        for v in range(u + 1, n):
            if rng.random() < p:
                adj[u] |= 1 << v; adj[v] |= 1 << u; m += 1
    return adj, m, p


def comp_edges(adj, A, start):
    """从 start 出发的连通分量（bitmask）与内部边数。"""
    comp = 0
    frontier = 1 << start
    while frontier:
        comp |= frontier
        nxt = 0
        f = frontier
        while f:
            b = f & -f; x = b.bit_length() - 1; f ^= b
            nxt |= adj[x]
        frontier = nxt & A & ~comp
    e = 0
    c = comp
    while c:
        b = c & -c; x = b.bit_length() - 1; c ^= b
        e += bin(adj[x] & comp).count('1')
    return comp, e // 2


def pf_ok(adj, A):
    rem = A
    while rem:
        b = rem & -rem; s = b.bit_length() - 1
        comp, e = comp_edges(adj, A, s)
        if e > bin(comp).count('1'):
            return False
        rem &= ~comp
    return True


def run(n, c, seed, ks):
    adj, m, p = make_adj(n, c, seed)
    full = (1 << n) - 1
    N = {}
    dlow_sum = {}
    degcnt = {}
    for k in ks:
        cnt = 0; dlow = 0; dc = {}
        for A in itertools.combinations(range(n), k):
            Am = 0
            for x in A:
                Am |= 1 << x
            if not pf_ok(adj, Am):
                continue
            cnt += 1
            for v in range(n):
                if Am >> v & 1:
                    continue
                d = bin(adj[v] & Am).count('1')
                if d <= 1:
                    dlow += 1
                dc[(k, d)] = dc.get((k, d), 0) + 1
        N[k] = cnt; dlow_sum[k] = dlow; degcnt[k] = dc
        print('   k=%d N_k=%d  sum_low=%d' % (k, cnt, dlow), flush=True)
    kstar = max(k for k in ks if N[k] > 0)
    print('n=%d seed=%d m=%d p=%.5f  k_max=%d  R_n(up to k=26)=%.4f'
          % (n, seed, m, p, kstar, math.log(N[kstar - 1] / N[kstar])))
    # (a)
    for k in ks:
        if N[k] == 0 or N.get(k + 1, 0) == 0:
            continue
        gbar = (k + 1) * N[k + 1] / N[k]
        lo = dlow_sum[k] / N[k]
        flag = 'OK' if gbar >= lo - 1e-12 else '*** VIOLATION ***'
        print('  (a) k=%2d gbar=%.4f  (n-k)P_low=%.4f   %s' % (k, gbar, lo, flag))
    # (b)
    for k in ks:
        if N[k] == 0:
            continue
        dc = degcnt[k]
        tot = sum(v for (kk, j), v in dc.items() if kk == k)
        if tot == 0:
            continue
        bad = 0.0
        for j in range(0, k + 1):
            emp = dc.get((k, j), 0) / tot
            pred = math.comb(k, j) * p ** j * (1 - p) ** (k - j)
            bad = max(bad, abs(emp - pred))
        print('  (b) k=%2d  max|emp-Binom(k,p)| = %.3e' % (k, bad))
    # (c)
    km = kstar - 1
    gbar_top = kstar * N[kstar] / N[km]
    lam_top = math.log((n - km) / gbar_top)
    lo_top = dlow_sum[km] / N[km]
    Rs = [math.log(N[k] / N[k + 1]) for k in ks if N.get(k + 1, 0)]
    print('  (c) gbar_top=%.4f (claim k_max*exp(-R_max)=%.4f; rigorous >= %.4f)'
          % (gbar_top, kstar * math.exp(-max(Rs)), lo_top))
    print('      R_top=%.4f  R_max=%.4f  Lambda_top=%.4f  cap=%.4f'
          % (math.log(N[km] / N[kstar]), max(Rs), lam_top,
             3 * 0.8652 - math.log(1 + 3 * 0.8652)))
    s = 0.0
    for k in ks:
        if N[k] > 0 and N.get(k + 1, 0) > 0:
            s += math.log((n - k) / ((k + 1) * N[k + 1] / N[k]))
    print('      sum_Lambda(partial, k in %s) = %.4f  (full need %.4f)' % (ks, s, 0.3954105 * n))
    return N


if __name__ == '__main__':
    for seed in (0, 1, 2, 3):
        run(26, 3.0, seed, [21, 22, 23, 24, 25, 26])
        print()
