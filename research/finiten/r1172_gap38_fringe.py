# -*- coding: utf-8 -*-
"""GAP-38（R1172，2-核归约版）：在 C_2 上枚举全部最大伪森林（R1160-A 双射：A = fringe ⊔ A_K），
量 TV(A)/n、alpha=1-TV/|A| 与 hangB/总fringe 的 n-趋势；对边数涨落做回归校正（D-28）。
判据：alpha-路线活 <=> TV <= 0.0761n；严格地板 TV >= 0.0596n；hangB 判据 <= 0.098（对比 |B|/|C2|=0.1745）。
"""
import itertools, math, sys
import numpy as np


def gen(n, c, seed):
    rng = np.random.default_rng(seed)
    p = c / n
    adj = [0] * n
    iu, iv = np.triu_indices(n, 1)
    msk = rng.random(len(iu)) < p
    m = 0
    for u, v in zip(iu[msk].tolist(), iv[msk].tolist()):
        adj[u] |= 1 << v; adj[v] |= 1 << u; m += 1
    return adj, m


def peel_verts(n, adj, A):
    """A 的 2-核（迭代剥度<=1）。"""
    R = A
    while True:
        ch = False; r = R
        while r:
            b = r & -r; x = b.bit_length() - 1; r ^= b
            if bin(adj[x] & R).count('1') <= 1:
                R &= ~(1 << x); ch = True
        if not ch:
            return R


def pf_ok(n, adj, A):
    R = peel_verts(n, adj, A)
    r = R
    while r:
        b = r & -r; x = b.bit_length() - 1; r ^= b
        if bin(adj[x] & R).count('1') != 2:
            return False
    return True


def comps(n, adj, A):
    out = []; rem = A
    while rem:
        b = rem & -rem; s = b.bit_length() - 1
        comp = 0; frontier = 1 << s
        while frontier:
            comp |= frontier; nxt = 0; f = frontier
            while f:
                bb = f & -f; x = bb.bit_length() - 1; f ^= bb
                nxt |= adj[x]
            frontier = nxt & A & ~comp
        out.append(comp); rem &= ~comp
    return out


def tree_vertices(n, adj, A):
    tv = 0
    for cm in comps(n, adj, A):
        e = 0; c = cm
        while c:
            b = c & -c; x = b.bit_length() - 1; c ^= b
            e += bin(adj[x] & cm).count('1')
        v = bin(cm).count('1')
        if e // 2 == v - 1:
            tv += v
    return tv


def run(n, c, seed):
    adj, m = gen(n, c, seed)
    full = (1 << n) - 1
    core = peel_verts(n, adj, full)
    idx = [i for i in range(n) if core >> i & 1]
    fringe_mask = full & ~core
    n2 = len(idx)
    cadj = [0] * n
    for i in idx:
        for j in idx:
            if adj[i] >> j & 1:
                cadj[i] |= 1 << j
    # C_2 上的最大伪森林
    kmax_c = -1; best = []
    for k in range(n2, -1, -1):
        cand = []
        for S in itertools.combinations(idx, k):
            Am = 0
            for x in S:
                Am |= 1 << x
            if pf_ok(n, adj, Am):
                cand.append(Am)
        if cand:
            kmax_c = k; best = cand; break
    kG = kmax_c + bin(fringe_mask).count('1')
    Nmax = len(best)
    tvs = []; frees = hb = ha = 0
    Bsizes = []
    for AmK in best:
        A = AmK | fringe_mask
        tvs.append(tree_vertices(n, adj, A))
        B = core & ~AmK
        Bsizes.append(bin(B).count('1'))
        fr = fringe_mask
        while fr:
            b = fr & -fr; x = b.bit_length() - 1; fr ^= b
            # x 在 G 中的分量（全顶点集）与核心的交
            comp = 0; frontier = 1 << x
            while frontier:
                comp |= frontier; nxt = 0; f = frontier
                while f:
                    bb = f & -f; y = bb.bit_length() - 1; f ^= bb
                    nxt |= adj[y]
                frontier = nxt & full & ~comp
            cc = comp & core
            if cc == 0:
                frees += 1
            elif (B >> ((cc & -cc).bit_length() - 1)) & 1:
                hb += 1
            else:
                ha += 1
    tot_fr = frees + ha + hb
    return dict(n=n, seed=int(seed), m=m, n2=n2, k=kG, N=Nmax,
                tv=float(np.mean(tvs)), tvmin=int(min(tvs)), tvmax=int(max(tvs)),
                free=frees / Nmax, ha=ha / Nmax, hb=hb / Nmax,
                fr=tot_fr / Nmax, B=np.mean(Bsizes) / max(n2, 1))


if __name__ == '__main__':
    ns = [int(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1 else ['24', '26', '28', '30', '32'])]
    nseeds = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    print('n seed   m  n2   kmax  #max    TV/n    [min,max]   alpha    free/n   ha/n   hb/n   hangB/fringe  |B|/n2')
    agg = {}
    for n in ns:
        for s in range(nseeds):
            try:
                r = run(n, 3.0, s)
            except Exception as e:
                print(n, s, 'FAIL', e); continue
            agg.setdefault(n, []).append(r)
            print('%2d %4d %3d %3d %5d %5d  %7.5f [%4d,%4d] %8.5f %8.5f %6.4f %6.4f  %8.4f %8.4f' % (
                n, r['seed'], r['m'], r['n2'], r['k'], r['N'], r['tv'] / n, r['tvmin'], r['tvmax'],
                1 - r['tv'] / r['k'], r['free'] / n, r['ha'] / n, r['hb'] / n,
                (r['hb'] / r['fr']) if r['fr'] else float('nan'), r['B']), flush=True)
        rs = agg.get(n, [])
        if len(rs) >= 3:
            x = np.array([(r['m'] - 1.5 * n) / n for r in rs]); y = np.array([r['tv'] / n for r in rs])
            b1 = np.polyfit(x, y, 1); res = y - np.polyval(b1, x)
            se = res.std(ddof=1) / math.sqrt(len(y))
            a = np.array([1 - r['tv'] / r['k'] for r in rs])
            print('  ==> n=%d (seeds %d): TV/n 原始 %.4f±%.4f ; m-校正(w=1.5) 截距 %.4f±%.4f ; alpha %.4f±%.4f ; 门=0.0761 / 0.9125'
                  % (n, len(rs), y.mean(), y.std(ddof=1) / math.sqrt(len(y)), b1[1], se, a.mean(), a.std(ddof=1) / math.sqrt(len(a))), flush=True)
