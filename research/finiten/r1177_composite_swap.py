# -*- coding: utf-8 -*-
"""R1177（路线 (b) 判决实验）：复合单交换定理的可构造性
定理（R1177-A，本轮给出）：A 最大拟森林、U ⊆ V\\A 满足
  (i) 每个 u∈U 有 deg_A(u)=2；(ii) 每个 u 满足 R1171-A 的 (a) 或 (b)；
  (iii) 各 u 的 {u}∪N_A(u) 与其"被触及分量"两两不交；
则对每个 u 取一个 A-邻居 y(u)（2 种选择），A\\{y(u)}∪U 均为**互异**的最大拟森林
⟹ N_{k_max} ≥ 2^{|U|}。故判据：|U|/n 是否 Θ(1)。
量：|S|, #{deg_A=2}, #{admissible}, #{greedy 分离子集}，对全部最大 A 取均值。
"""
import itertools, math, sys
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


def comps(n, adj, A):
    out = []; rem = A
    while rem:
        b = rem & -rem; s = b.bit_length() - 1
        comp = 0; fr = 1 << s
        while fr:
            comp |= fr; nx = 0; f = fr
            while f:
                bb = f & -f; x = bb.bit_length() - 1; f ^= bb
                nx |= adj[x]
            fr = nx & A & ~comp
        out.append(comp); rem &= ~comp
    return out


def analyze(n, adj, A):
    """返回 (|S|, #deg2, #adm, #sep) 与合规复合交换验证。"""
    S = ((1 << n) - 1) & ~A
    cs = comps(n, adj, A)
    cid = {}
    for i, c in enumerate(cs):
        t = c
        while t:
            b = t & -t; x = b.bit_length() - 1; t ^= b; cid[x] = i
    # 每分量是否为树 (e = v-1) / 单环 (e = v)
    cyc = {}
    for i, c in enumerate(cs):
        e = 0; t = c
        while t:
            b = t & -t; x = b.bit_length() - 1; t ^= b
            e += bin(adj[x] & c).count('1')
        e //= 2; v = bin(c).count('1')
        cyc[i] = (e == v)          # True 表示单环分量
    deg2 = 0; adm = []             # adm: (u, frozenset({y1,y2}), frozenset(触及分量))
    u = S
    while u:
        b = u & -u; x = b.bit_length() - 1; u ^= b
        nb = [y for y in range(n) if adj[x] >> y & 1 and A >> y & 1]
        if len(nb) != 2: continue
        deg2 += 1
        c1, c2 = cid[nb[0]], cid[nb[1]]
        if c1 != c2:
            if cyc[c1] and cyc[c2]:      # 情形 (i)：两个不同单环分量
                adm.append((x, tuple(nb), frozenset({c1, c2})))
        else:
            # 情形 (ii)：同一单环分量；R1171-A(b) 要求被删的 y 在该分量的圈上
            oncyc = [y for y in nb if (adj[y] & A & ((1 << n) - 1)) and _on_cycle(n, adj, A, y, cs[c1])]
            if cyc[c1] and oncyc:
                adm.append((x, tuple(nb), frozenset({c1})))
    # 贪心取"分离"子集：{u}∪N_A(u) 互不交 且 触及分量互不交
    adm.sort(key=lambda t: t[1])
    used_v = set(); used_c = set(); sep = []
    for (x, nb, cc) in adm:
        if cc & used_c: continue
        if set(nb) & used_v: continue
        sep.append((x, nb, cc)); used_v |= set(nb); used_c |= cc
    # 验证：复合交换（每个 u 取 y1 或 max(2) 个选择）全部合法且互异
    okall = True; seen = set()
    k = len(sep)
    for bits in range(1 << min(k, 10)):
        yy = [sep[i][1][(bits >> i) & 1] for i in range(min(k, 10))]
        Ap = A
        for y in yy: Ap &= ~(1 << y)
        for i in range(min(k, 10)): Ap |= 1 << sep[i][0]
        if not pf_ok(n, adj, Ap): okall = False; break
        seen.add(Ap)
    distinct = (len(seen) == (1 << min(k, 10))) if okall else False
    return bin(S).count('1'), deg2, len(adm), k, okall, distinct


def _on_cycle(n, adj, A, y, comp):
    """y 是否在 G[A] 的分量 comp 的 2-核（= 圈）上。"""
    return (peel(n, adj, comp) >> y) & 1


def run(n, c, seeds):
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
        agg = []
        for AmK in best:
            agg.append(analyze(n, adj, AmK | fr))
        A_ = np.array(agg, dtype=float)
        print('n=%2d s=%d kmax=%3d #max=%4d | Nmax=%d  |S|/n=%.4f  deg2/n=%.4f  adm/n=%.4f  sep/n=%.4f  comp_ok=%s distinct=%s'
              % (n, seed, kG, len(best), len(best), A_[:, 0].mean() / n, A_[:, 1].mean() / n,
                 A_[:, 2].mean() / n, A_[:, 3].mean() / n, bool(A_[:, 4].all()), bool(A_[:, 5].all())), flush=True)


if __name__ == '__main__':
    ns = [int(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1 else ['18', '20', '22'])]
    cnt = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    for n in ns:
        run(n, 3.0, range(cnt))
