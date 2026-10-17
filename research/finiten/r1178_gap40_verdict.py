# -*- coding: utf-8 -*-
"""GAP-40 判决（R1178）：度-2 外点计数的分布（n=24..40）
量：对每个最大拟森林 A（C_2 归约枚举全部），
   S=V\\A,  cnt2 = #{u in S : deg_A(u)=2}（deg 在整图 G 上算）
报告：逐实例 cnt2、零比例、中位数、cnt2/n 均值，及 e(A,S)/n。
判据（R1177-B）：若 whp cnt2 >= c n (c>0) 则 N_kmax >= 2^{cn} => ¬(L) => theta_RS 非真值。
"""
import itertools, math, statistics as st
import numpy as np


def gen(n, c, seed):
    rng = np.random.default_rng(seed); p = c / n
    adj = [0] * n
    iu, iv = np.triu_indices(n, 1); msk = rng.random(len(iu)) < p
    for u, v in zip(iu[msk].tolist(), iv[msk].tolist()):
        adj[u] |= 1 << v; adj[v] |= 1 << u
    return adj


def peel(n, adj, A):
    R = A
    while True:
        ch = False; r = R
        while r:
            b = r & -r; x = b.bit_length() - 1; r ^= b
            if bin(adj[x] & R).count('1') <= 1: R &= ~(1 << x); ch = True
        if not ch: return R


def pf_ok(n, adj, A):
    R = peel(n, adj, A); r = R
    while r:
        b = r & -r; x = b.bit_length() - 1; r ^= b
        if bin(adj[x] & R).count('1') != 2: return False
    return True


def run(n, c, seeds):
    out = []
    for seed in seeds:
        adj = gen(n, c, seed)
        full = (1 << n) - 1
        core = peel(n, adj, full)
        fr = full & ~core
        idx = [i for i in range(n) if core >> i & 1]
        km = -1; best = []
        for k in range(len(idx), -1, -1):
            cd = []
            for S in itertools.combinations(idx, k):
                Am = 0
                for x in S: Am |= 1 << x
                if pf_ok(n, adj, Am): cd.append(Am)
            if cd: km = k; best = cd; break
        kG = km + bin(fr).count('1')
        for AmK in best:
            A = AmK | fr
            S = full & ~A
            c2 = 0; es = 0; s = S
            while s:
                b = s & -s; x = b.bit_length() - 1; s ^= b
                d = bin(adj[x] & A).count('1'); es += d
                if d == 2: c2 += 1
            out.append((n, seed, kG, len(best), bin(S).count('1'), c2, es))
    return out


if __name__ == '__main__':
    import sys
    ns = [int(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1 else ['24', '28', '32'])]
    T = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    allc2 = {}; alln = {}
    for n in ns:
        rows = run(n, 3.0, range(T))
        c2s = [r[5] for r in rows]; es = [r[6] for r in rows]
        print('n=%2d  #max-set=%3d  cnt2: mean=%.3f  median=%.1f  max=%d  zero-frac=%.2f  cnt2/n=%.5f  e(A,S)/n=%.4f'
              % (n, len(rows), np.mean(c2s), st.median(c2s), max(c2s),
                 sum(1 for x in c2s if x == 0) / len(c2s), np.mean(c2s) / n, np.mean(es) / n), flush=True)
        allc2[n] = c2s
    print()
    print('汇总 cnt2/n（各实例）：')
    for n in ns:
        print('  n=%2d : %s' % (n, [round(x / n, 4) for x in allc2[n]]))
