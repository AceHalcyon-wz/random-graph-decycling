#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
research/r2465/series_expansion.py

本轮主结果：桶级 tau_alpha 的「串约化 / Tutte 型展开」精确恒等式。

记 alpha 为无自环边多重集（每边重数 <=2），终端 u,v,w 互异。
把 alpha 的极大「度 2 非终端链」压成一条边，得到骨架 bar_alpha；每段 sigma_i 长 L_i。
则
    tau_alpha = sum_{S subseteq E(bar_alpha)} tau_{bar_alpha - S} * prod_{i in S} (2^{L_i} - 2).
（长度 1 的段给 2^1-2=0，自动从求和中消失。）

等价读法：tau_alpha 是各段变量 x_i = 2^{L_i}-2 的多项式，其系数恰为骨架各子多重图的 tau 值。
推论（归纳）：tau_alpha >= 0 对一切 alpha 成立  <=>  对一切「串约化核」（无非终端度 2 顶点）成立。
"""
import sys, itertools, json, os, time, random
from collections import defaultdict

CLS = ('n', 'a', 'b', 'c', 'e')
A_SET = {'n', 'b', 'c'}
B_SET = {'n', 'a', 'c'}
PHI = {}
for _P in CLS:
    for _Q in CLS:
        PHI[(_P, _Q)] = ((1 if _P in A_SET else 0) * (1 if _Q in B_SET else 0)
                         + (1 if _Q in A_SET else 0) * (1 if _P in B_SET else 0)
                         - (1 if _P == 'n' else 0) - (1 if _Q == 'n' else 0))


# ---------- 引擎 ----------
def _uf_forest(nv, elist):
    par = list(range(nv))
    for (a, b) in elist:
        ra, rb = a, b
        while par[ra] != ra:
            ra = par[ra]
        while par[rb] != rb:
            rb = par[rb]
        if ra == rb:
            return False
        par[ra] = rb
    return True


def _uf_comp(nv, elist):
    par = list(range(nv))
    for (a, b) in elist:
        ra, rb = a, b
        while par[ra] != ra:
            ra = par[ra]
        while par[rb] != rb:
            rb = par[rb]
        if ra != rb:
            par[ra] = rb
    out = []
    for i in range(nv):
        r = i
        while par[r] != r:
            r = par[r]
        out.append(r)
    return out


def _adj(nv, elist):
    g = [[] for _ in range(nv)]
    for (a, b) in elist:
        g[a].append(b)
        g[b].append(a)
    return g


def _bfs_forest(nv, elist):
    for (a, b) in elist:
        if a == b:
            return False
    g = _adj(nv, elist)
    seen = [False] * nv
    ncomp = 0
    for s in range(nv):
        if not seen[s]:
            ncomp += 1
            st = [s]
            seen[s] = True
            while st:
                x = st.pop()
                for y in g[x]:
                    if not seen[y]:
                        seen[y] = True
                        st.append(y)
    return len(elist) == nv - ncomp


def _bfs_comp(nv, elist):
    g = _adj(nv, elist)
    lab = [-1] * nv
    c = 0
    for s in range(nv):
        if lab[s] < 0:
            st = [s]
            lab[s] = c
            while st:
                x = st.pop()
                for y in g[x]:
                    if lab[y] < 0:
                        lab[y] = c
                        st.append(y)
            c += 1
    return lab


def _cls_from_comp(comp, u, v, w):
    cu, cv, cw = comp[u], comp[v], comp[w]
    if cu == cv == cw:
        return 'e'
    if cu == cv:
        return 'a'
    if cv == cw:
        return 'b'
    if cu == cw:
        return 'c'
    return 'n'


_CACHE = {}


def graph_data(nv, edges, engine='A'):
    key = (nv, tuple(edges), engine)
    if key in _CACHE:
        return _CACHE[key]
    fchk = _uf_forest if engine == 'A' else _bfs_forest
    cfun = _uf_comp if engine == 'A' else _bfs_comp
    m = len(edges)
    data = []
    for mask in range(1 << m):
        F = [edges[i] for i in range(m) if (mask >> i) & 1]
        G = [edges[i] for i in range(m) if not ((mask >> i) & 1)]
        if not fchk(nv, F) or not fchk(nv, G):
            continue
        data.append((mask, cfun(nv, F), cfun(nv, G)))
    _CACHE[key] = data
    return data


def tau(nv, edges, terms, engine='A'):
    u, v, w = terms
    data = graph_data(nv, edges, engine)
    tot = 0
    N = defaultdict(int)
    for (mask, cf, cg) in data:
        cF = _cls_from_comp(cf, u, v, w)
        cG = _cls_from_comp(cg, u, v, w)
        tot += PHI[(cF, cG)]
        N[(cF, cG)] += 1
    return tot, N, data


def splits_of(nv, edges, terms, engine='A'):
    u, v, w = terms
    data = graph_data(nv, edges, engine)
    out = []
    for (mask, cf, cg) in data:
        out.append((mask, _cls_from_comp(cf, u, v, w), _cls_from_comp(cg, u, v, w)))
    return out


# ---------- 串约化 ----------
def series_reduce(nv, edges, terms):
    """返回 (skeleton_nv, skeleton_edges, seg_lengths, terms_in_skeleton, seg_edge_paths)"""
    m = len(edges)
    inc = [[] for _ in range(nv)]
    for i, (a, b) in enumerate(edges):
        assert a != b, 'loopless required'
        inc[a].append(i)
        inc[b].append(i)
    deg = [len(inc[v]) for v in range(nv)]
    special = [False] * nv
    for v in range(nv):
        if deg[v] == 0:
            continue
        if v in terms:
            special[v] = True
        elif deg[v] != 2:
            special[v] = True
    used = [False] * m
    segs = []  # (s, t, [edge indices])

    def other(i, v):
        a, b = edges[i]
        return b if a == v else a

    def trace(s):
        for i in inc[s]:
            if used[i]:
                continue
            path = [i]
            used[i] = True
            cur = other(i, s)
            while not special[cur]:
                nxt = None
                for j in inc[cur]:
                    if not used[j]:
                        nxt = j
                        break
                if nxt is None:
                    break
                used[nxt] = True
                path.append(nxt)
                cur = other(nxt, cur)
            segs.append((s, cur, path))

    for v in range(nv):
        if special[v]:
            trace(v)
    # 剩余未用边：不含特殊顶点的纯圈分量
    while True:
        rem = [i for i in range(m) if not used[i]]
        if not rem:
            break
        i = rem[0]
        a, b = edges[i]
        special[a] = True
        trace(a)
    # 骨架
    sv = [v for v in range(nv) if special[v]]
    idx = {v: k for k, v in enumerate(sv)}
    sk_edges = []
    sk_len = []
    sk_paths = []
    for (s, t, path) in segs:
        sk_edges.append((idx[s], idx[t]))
        sk_len.append(len(path))
        sk_paths.append(path)
    sk_terms = tuple(idx[t] for t in terms)
    return len(sv), sk_edges, sk_len, sk_terms, sk_paths


def expansion(nv, edges, terms, engine='A'):
    """返回 (tau_alpha, 多项式系数表 {S: coeff}, 段长)"""
    snv, sedges, slen, sterms, _ = series_reduce(nv, edges, terms)
    k = len(sedges)
    coeffs = {}
    for r in range(k + 1):
        for S in itertools.combinations(range(k), r):
            Sset = set(S)
            sub = [sedges[i] for i in range(k) if i not in Sset]
            t, _, _ = tau(snv, sub, sterms, engine)
            coeffs[S] = t
    # 多项式求值
    val = 0
    for S, c in coeffs.items():
        if c == 0:
            continue
        p = 1
        for i in S:
            p *= (2 ** slen[i] - 2)
        val += c * p
    return val, coeffs, slen, (snv, sedges, sterms)


# ---------- 图构造 ----------
def cycle(l):
    return l, [(i, (i + 1) % l) for i in range(l)]


def theta(l1, l2, l3):
    nv = 2
    edges = []
    pos = {}
    for i, L in enumerate((l1, l2, l3)):
        chain = [0]
        for _ in range(L - 1):
            chain.append(nv)
            nv += 1
        chain.append(1)
        for j in range(L):
            edges.append((chain[j], chain[j + 1]))
        for d, x in enumerate(chain):
            pos[(i, d)] = x
    return nv, edges, pos


# ---------- 复核：修正项 ----------
def recheck_forest():
    import networkx as nx
    bad = 0
    tot = 0
    rng = random.Random(2465)
    for trial in range(400):
        nv = rng.randint(4, 8)
        edges = []
        for x in range(1, nv):
            edges.append((rng.randint(0, x - 1), x))
        terms = tuple(rng.sample(range(nv), 3))
        t, _, _ = tau(nv, edges, terms, 'A')
        t2, _, _ = tau(nv, edges, terms, 'B')
        if t != t2:
            bad += 1
            continue
        tot += 1
        comp = _uf_comp(nv, edges)
        cl = _cls_from_comp(comp, *terms)
        m = len(edges)
        G = nx.Graph()
        G.add_nodes_from(range(nv))
        G.add_edges_from(edges)
        u, v, w = terms
        if cl in ('n', 'a', 'b'):
            pred = 0
        elif cl == 'c':
            pred = 2 * (2 ** m - 2 ** (m - nx.shortest_path_length(G, u, w)))
        else:
            du = nx.single_source_shortest_path_length(G, u)
            dv = nx.single_source_shortest_path_length(G, v)
            dw = nx.single_source_shortest_path_length(G, w)
            med = None
            for x in range(nv):
                if (du[x] + dv[x] == nx.shortest_path_length(G, u, v)
                        and dv[x] + dw[x] == nx.shortest_path_length(G, v, w)
                        and du[x] + dw[x] == nx.shortest_path_length(G, u, w)):
                    med = x
                    break
            q = dv[med]
            pred = 0 if q == 0 else 2 ** (q + 1) - 4
        if pred != t:
            bad += 1
            if bad <= 5:
                print('  FOREST MISMATCH', nv, edges, terms, 'pred', pred, 'tau', t, 'cl', cl)
    return tot, bad


def recheck_cycle():
    bad = 0
    tot = 0
    for l in range(3, 14):
        nv, edges = cycle(l)
        for pu in range(l):
            for pv in range(l):
                if pv == pu:
                    continue
                for pw in range(l):
                    if pw == pu or pw == pv:
                        continue
                    terms = (pu, pv, pw)
                    t, _, _ = tau(nv, edges, terms, 'A')
                    u, v, w = terms
                    # 弧 u-v 不含 w 的那条
                    def arc(p, q, r):
                        d1 = (q - p) % l
                        d2 = (p - q) % l
                        inside = ((r - p) % l) < d1
                        return d2 if inside else d1
                    a = arc(u, v, w)
                    b = arc(v, w, u)
                    pred = 2 * (2 ** a - 2) * (2 ** b - 2)
                    tot += 1
                    if pred != t:
                        bad += 1
                        if bad <= 5:
                            print('  CYCLE MISMATCH', l, terms, 'pred', pred, 'tau', t, 'a,b', a, b)
    return tot, bad


def recheck_doubled_edge():
    """修正后：tau_{2h} = 2*Phi_{cl h,cl h} = 4*[h=uw]"""
    bad_old = 0
    bad_new = 0
    tot = 0
    for nv in range(3, 7):
        for h in itertools.combinations(range(nv), 2):
            for terms in itertools.permutations(range(nv), 3):
                edges = [h, h]
                t, _, _ = tau(nv, edges, terms, 'A')
                u, v, w = terms
                isuw = (h == (min(u, w), max(u, w)))
                old = 2 if isuw else 0
                new = 4 if isuw else 0
                tot += 1
                if old != t:
                    bad_old += 1
                if new != t:
                    bad_new += 1
    return tot, bad_old, bad_new


def recheck_fourbit():
    bad2 = 0
    bad1 = 0
    tot = 0
    rng = random.Random(31)
    for trial in range(300):
        nv = rng.randint(3, 7)
        allp = list(itertools.combinations(range(nv), 2))
        k = rng.randint(1, min(2 * nv - 2, 2 * len(allp)))
        edges = [allp[rng.randrange(len(allp))] for _ in range(k)]
        if len(edges) > 12:
            continue
        terms = tuple(rng.sample(range(nv), 3))
        t, _, _ = tau(nv, edges, terms, 'A')
        sp = splits_of(nv, edges, terms, 'A')
        m = len(edges)
        u, v, w = terms
        tot4 = 0
        for (mask, cF, cG) in sp:
            F = [edges[i] for i in range(m) if (mask >> i) & 1]
            G = [edges[i] for i in range(m) if not ((mask >> i) & 1)]
            cf = _uf_comp(nv, F)
            cg = _uf_comp(nv, G)
            p = 1 if cf[u] != cf[v] else 0
            pp = 1 if cf[v] != cf[w] else 0
            r = 1 if cf[u] != cf[w] else 0
            q = 1 if cg[u] != cg[v] else 0
            qp = 1 if cg[v] != cg[w] else 0
            s = 1 if cg[u] != cg[w] else 0
            tot4 += (p * qp + pp * q) - (p * pp * r + q * qp * s)
        tot += 1
        if 2 * tot4 != t:
            bad2 += 1
        if tot4 != t:
            bad1 += 1
    return tot, bad2, bad1


def recheck_petersen():
    edges = [(i, (i + 1) % 5) for i in range(5)]
    edges += [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    edges += [(i, 5 + i) for i in range(5)]
    nv = 10
    res = {}
    for eng in ('A', 'B'):
        vals = defaultdict(int)
        nz_unordered = set()
        for terms in itertools.permutations(range(nv), 3):
            t, _, _ = tau(nv, edges, terms, eng)
            if t != 0:
                vals[t] += 1
                nz_unordered.add(tuple(sorted(terms)))
        res[eng] = (dict(vals), len(nz_unordered))
    return res


# ---------- 主验证 ----------
def main():
    t0 = time.time()
    print('=== A. 修正项复核 ===', flush=True)
    tot, bad = recheck_forest()
    print('  R2449-A(i) 森林闭式（中位点判据修正后）：实例 %d 失配 %d' % (tot, bad), flush=True)
    tot, bad = recheck_cycle()
    print('  R2450-A(i) 单圈闭式（弧定义修正后）：实例 %d 失配 %d' % (tot, bad), flush=True)
    tot, bo, bn = recheck_doubled_edge()
    print('  R2450-A(ii) 单加倍边：实例 %d；旧式 2*[h=uw] 失配 %d；新式 4*[h=uw] 失配 %d'
          % (tot, bo, bn), flush=True)
    tot, b2, b1 = recheck_fourbit()
    print('  R2456-A(i) 四比特：实例 %d；带因子2 失配 %d；不带因子2 失配 %d' % (tot, b2, b1), flush=True)
    pr = recheck_petersen()
    for eng in ('A', 'B'):
        print('  Petersen 引擎%s：非零有序三元组取值分布 %s；非零无序三元组数 %d'
              % (eng, pr[eng][0], pr[eng][1]), flush=True)

    print('=== B. 串约化 Tutte 型展开恒等式 ===', flush=True)
    rng = random.Random(20261204)
    ntot = 0
    nfail = 0
    maxdiff = 0
    nseg_hist = defaultdict(int)
    examples = []
    for trial in range(500):
        nv = rng.randint(3, 8)
        allp = list(itertools.combinations(range(nv), 2))
        k = rng.randint(1, min(2 * nv - 2, 2 * len(allp)))
        edges = [allp[rng.randrange(len(allp))] for _ in range(k)]
        if len(edges) > 12:
            continue
        terms = tuple(rng.sample(range(nv), 3))
        try:
            snv, sedges, slen, sterms, _ = series_reduce(nv, edges, terms)
        except Exception as e:
            continue
        if len(sedges) > 8:
            continue
        t_direct, _, _ = tau(nv, edges, terms, 'A')
        t_direct2, _, _ = tau(nv, edges, terms, 'B')
        if t_direct != t_direct2:
            nfail += 1
            print('  ENGINE MISMATCH', nv, edges, terms, flush=True)
            continue
        t_exp, coeffs, slen2, sk = expansion(nv, edges, terms, 'A')
        ntot += 1
        nseg_hist[len(sedges)] += 1
        d = abs(t_exp - t_direct)
        maxdiff = max(maxdiff, d)
        if d != 0:
            nfail += 1
            if nfail <= 6:
                print('  EXPANSION FAIL', nv, edges, terms, 'direct', t_direct, 'exp', t_exp,
                      'skeleton', sk, 'len', slen2, flush=True)
        if len(examples) < 4 and len(set(slen2)) > 1:
            examples.append((nv, edges, terms, sk, slen2, t_direct))
    print('  实例 %d  失败 %d  最大残差 %d' % (ntot, nfail, maxdiff), flush=True)
    print('  段数分布:', dict(sorted(nseg_hist.items())), flush=True)
    for ex in examples:
        print('  例: nv=%d edges=%s terms=%s' % (ex[0], ex[1], ex[2]), flush=True)
        print('      骨架=%s 段长=%s tau=%d' % (ex[3], ex[4], ex[5]), flush=True)

    print('=== C. theta 族的 phi-多项式系数符号 ===', flush=True)
    for (l1, l2, l3) in [(2, 2, 2), (3, 3, 3), (2, 3, 4), (4, 4, 4), (1, 3, 5), (3, 2, 6)]:
        nv, edges, pos = theta(l1, l2, l3)
        # 终端各占一条路的内部点
        for (p1, p2, p3) in [(1, 1, 1), (1, 2, 1), (2, 1, 3), (1, 1, 2)]:
            if not (0 < p1 < l1 and 0 < p2 < l2 and 0 < p3 < l3):
                continue
            u, v, w = pos[(0, p1)], pos[(1, p2)], pos[(2, p3)]
            terms = (u, v, w)
            t_direct, _, _ = tau(nv, edges, terms, 'A')
            t_exp, coeffs, slen, sk = expansion(nv, edges, terms, 'A')
            neg = {S: c for S, c in coeffs.items() if c < 0}
            print('  theta(%d,%d,%d) 终端位置(%d,%d,%d)：骨架边数 %d 段长 %s tau=%d 展开值=%d 负系数数=%d'
                  % (l1, l2, l3, p1, p2, p3, len(sk[1]), slen, t_direct, t_exp, len(neg)), flush=True)
            if neg:
                print('     负系数:', dict(list(neg.items())[:6]), flush=True)

    print('=== D. 归纳推论：骨架全部子图 tau>=0 则整族 tau>=0 ===', flush=True)
    # 对每个小骨架，枚举全部子多重图，验证 tau>=0；再对同骨架的随机段长验证 tau>=0
    rng2 = random.Random(99)
    tested = 0
    allpos = 0
    for trial in range(120):
        snv = rng2.randint(3, 6)
        allp = list(itertools.combinations(range(snv), 2))
        k = rng2.randint(1, min(2 * snv - 2, 2 * len(allp)))
        sedges = [allp[rng2.randrange(len(allp))] for _ in range(k)]
        sterms = tuple(rng2.sample(range(snv), 3))
        # 骨架的每个子多重图
        ok = True
        for r in range(len(sedges) + 1):
            for S in itertools.combinations(range(len(sedges)), r):
                Sset = set(S)
                sub = [sedges[i] for i in range(len(sedges)) if i not in Sset]
                tt, _, _ = tau(snv, sub, sterms, 'A')
                if tt < 0:
                    ok = False
                    break
            if not ok:
                break
        tested += 1
        if ok:
            allpos += 1
    print('  骨架数 %d；全部子图 tau>=0 的骨架数 %d' % (tested, allpos), flush=True)

    print('=== E. 串约化核上的 tau 扫描（非终端度 != 2） ===', flush=True)
    rng3 = random.Random(7)
    ncore = 0
    nneg = 0
    minv = 0
    for trial in range(3000):
        nv = rng3.randint(3, 7)
        allp = list(itertools.combinations(range(nv), 2))
        k = rng3.randint(1, min(2 * nv - 2, 2 * len(allp)))
        edges = [allp[rng3.randrange(len(allp))] for _ in range(k)]
        if len(edges) > 12:
            continue
        terms = tuple(rng3.sample(range(nv), 3))
        deg = [0] * nv
        for (a, b) in edges:
            deg[a] += 1
            deg[b] += 1
        if any(deg[x] == 2 and x not in terms for x in range(nv)):
            continue
        ncore += 1
        tt, _, _ = tau(nv, edges, terms, 'A')
        if tt < 0:
            nneg += 1
            if nneg <= 5:
                print('  CORE NEG', nv, edges, terms, tt, flush=True)
        minv = min(minv, tt)
    print('  串约化核实例 %d  负值 %d  最小 tau %d' % (ncore, nneg, minv), flush=True)
    print('=== DONE %.1fs ===' % (time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
