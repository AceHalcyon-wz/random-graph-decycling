#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
research/r2465/tau_engine.py

桶级 tau_alpha 精确引擎 + 已归档闭式复核 + 新恒等式验证 + 新族探索。

对象：alpha 为边多重集（每边重数 <=2），S_alpha 为有序分裂 (F,G)，F+G=alpha，F,G 皆森林。
tau_alpha = sum_{(F,G)} Phi_{cl F, cl G}，cl 为三终端 u,v,w 在该色类中的连通型：
n 全分离；a 仅 u~v；b 仅 v~w；c 仅 u~w；e 全连通。
Phi_{PQ} = [P in A][Q in B] + [Q in A][P in B] - [P=n] - [Q=n]，A={n,b,c}，B={n,a,c}。

两个独立引擎：
  A: 并查集判森林 + 并查集算连通型
  B: BFS 判森林(边数=点数-分量数) + BFS 算连通型
"""
import sys, itertools, json, os, time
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
_pos = sum(1 for v in PHI.values() if v > 0)
_zer = sum(1 for v in PHI.values() if v == 0)
_neg = sum(1 for v in PHI.values() if v < 0)
assert (_pos, _zer, _neg) == (9, 14, 2)
assert PHI[('n', 'e')] == -1 and PHI[('e', 'n')] == -1 and PHI[('c', 'c')] == 2


# ---------------- 引擎 A：并查集 ----------------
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


# ---------------- 引擎 B：BFS ----------------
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


# ---------------- 图级缓存：每个掩码的森林性与分量 ----------------
_GRAPH_CACHE = {}


def graph_data(nv, edges, engine='A'):
    key = (nv, tuple(edges), engine)
    if key in _GRAPH_CACHE:
        return _GRAPH_CACHE[key]
    fchk = _uf_forest if engine == 'A' else _bfs_forest
    cfun = _uf_comp if engine == 'A' else _bfs_comp
    m = len(edges)
    full = (1 << m) - 1
    data = []
    for mask in range(1 << m):
        F = [edges[i] for i in range(m) if (mask >> i) & 1]
        G = [edges[i] for i in range(m) if not ((mask >> i) & 1)]
        if not fchk(nv, F) or not fchk(nv, G):
            continue
        data.append((mask, cfun(nv, F), cfun(nv, G)))
    _GRAPH_CACHE[key] = data
    return data


def enumerate_splits(nv, edges, terms, engine='A'):
    u, v, w = terms
    data = graph_data(nv, edges, engine)
    N = defaultdict(int)
    splits = []
    for (mask, cf, cg) in data:
        cF = _cls_from_comp(cf, u, v, w)
        cG = _cls_from_comp(cg, u, v, w)
        N[(cF, cG)] += 1
        splits.append((mask, cF, cG))
    tau = sum(PHI[k] * N[k] for k in N)
    return N, tau, splits


def tau_A(nv, edges, terms):
    return enumerate_splits(nv, edges, terms, 'A')


def tau_B(nv, edges, terms):
    return enumerate_splits(nv, edges, terms, 'B')


# ---------------- 恒等式族 ----------------
def identity_residuals(nv, edges, terms, N, tau, splits):
    out = {}
    u, v, w = terms
    out['cell5'] = 2 * (N[('n', 'c')] + N[('a', 'b')] + N[('a', 'c')] + N[('b', 'c')]
                        + N[('c', 'c')] - N[('n', 'e')]) - tau
    A = sum(1 for (_, cF, cG) in splits if cF in ('n', 'b', 'c') and cG in ('n', 'a', 'c'))
    B = sum(1 for (_, cF, cG) in splits if cF == 'n')
    out['AB'] = 2 * (A - B) - tau
    P = sum(1 for (_, cF, cG) in splits if cF in ('b', 'c') and cG in ('n', 'a', 'c'))
    Q = sum(1 for (_, cF, cG) in splits if cF == 'n' and cG in ('b', 'e'))
    out['PQ_new'] = 2 * (P - Q) - tau
    P2 = sum(1 for (_, cF, cG) in splits if cG in ('b', 'c') and cF in ('n', 'a', 'c'))
    Q2 = sum(1 for (_, cF, cG) in splits if cG == 'n' and cF in ('b', 'e'))
    out['PQ_transpose'] = 2 * (P2 - Q2) - tau
    P3 = sum(1 for (_, cF, cG) in splits if cF in ('a', 'c') and cG in ('n', 'b', 'c'))
    Q3 = sum(1 for (_, cF, cG) in splits if cF == 'n' and cG in ('a', 'e'))
    out['PQ_uw'] = 2 * (P3 - Q3) - tau
    m = len(edges)
    tot4 = 0
    for (mask, cF, cG) in splits:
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
    out['fourbit'] = 2 * tot4 - tau
    V = set()
    for (a, b) in edges:
        V.add(a); V.add(b)
    out['trivial_zero_ok'] = (0 if len(edges) >= 2 * len(V) - 1 else 1)
    return out


# ---------------- 图构造 ----------------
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


# ---------------- 复核 ----------------
def check_forest_formula():
    import networkx as nx
    bad = 0
    tot = 0
    rng = __import__('random').Random(2465)
    for trial in range(300):
        nv = rng.randint(4, 8)
        edges = []
        for x in range(1, nv):
            edges.append((rng.randint(0, x - 1), x))
        terms = tuple(rng.sample(range(nv), 3))
        N, tau, splits = tau_A(nv, edges, terms)
        _, tau2, _ = tau_B(nv, edges, terms)
        if tau != tau2:
            bad += 1
            continue
        tot += 1
        comp = _uf_comp(nv, edges)
        cl = _cls_from_comp(comp, *terms)
        m = len(edges)
        G = nx.Graph()
        G.add_nodes_from(range(nv))
        G.add_edges_from(edges)
        if cl in ('n', 'a', 'b'):
            pred = 0
        elif cl == 'c':
            pred = 2 * (2 ** m - 2 ** (m - nx.shortest_path_length(G, terms[0], terms[2])))
        else:
            u, v, w = terms
            du = nx.single_source_shortest_path_length(G, u)
            dv = nx.single_source_shortest_path_length(G, v)
            dw = nx.single_source_shortest_path_length(G, w)
            med = None
            for x in range(nv):
                if (du[x] + dv[x] == nx.shortest_path_length(G, u, v)
                        and dv[x] + dw[x] == nx.shortest_path_length(G, v, w)):
                    med = x
                    break
            q = dv[med]
            pred = 0 if q == 0 else 2 ** (q + 1) - 4
        if pred != tau:
            bad += 1
            if bad <= 5:
                print('  FOREST MISMATCH', nv, edges, terms, 'pred', pred, 'tau', tau, 'cl', cl)
    return tot, bad


def check_cycle_formula():
    bad = 0
    tot = 0
    for l in range(3, 13):
        nv, edges = cycle(l)
        for pu in range(l):
            for pv in range(l):
                if pv == pu:
                    continue
                for pw in range(l):
                    if pw == pu or pw == pv:
                        continue
                    terms = (pu, pv, pw)
                    N, tau, _ = tau_A(nv, edges, terms)
                    a = (pv - pu) % l
                    b = (pw - pv) % l
                    pred = 2 * (2 ** a - 2) * (2 ** b - 2)
                    tot += 1
                    if pred != tau:
                        bad += 1
                        if bad <= 5:
                            print('  CYCLE MISMATCH', l, terms, 'pred', pred, 'tau', tau)
    return tot, bad


def check_doubled_edge():
    bad = 0
    tot = 0
    for nv in range(3, 7):
        for h in itertools.combinations(range(nv), 2):
            for terms in itertools.permutations(range(nv), 3):
                edges = [h, h]
                N, tau, _ = tau_A(nv, edges, terms)
                pred = 2 if (h == (min(terms[0], terms[2]), max(terms[0], terms[2]))) else 0
                tot += 1
                if pred != tau:
                    bad += 1
                    if bad <= 5:
                        print('  DBL MISMATCH', nv, h, terms, pred, tau)
    return tot, bad


def check_block_decomp():
    bad = 0
    tot = 0
    rng = __import__('random').Random(77)
    for trial in range(300):
        nv1 = rng.randint(3, 5)
        e1 = []
        for x in range(1, nv1):
            e1.append((rng.randint(0, x - 1), x))
        for _ in range(rng.randint(0, 2)):
            a, b = rng.sample(range(nv1), 2)
            e1.append((a, b))
        nv2 = rng.randint(2, 4)
        e2 = []
        for x in range(1, nv2):
            e2.append((rng.randint(0, x - 1), x))
        for _ in range(rng.randint(0, 2)):
            a, b = rng.sample(range(nv2), 2)
            e2.append((a, b))
        cut = rng.randint(0, nv1 - 1)
        e2r = []
        for (a, b) in e2:
            a2 = cut if a == 0 else nv1 + a - 1
            b2 = cut if b == 0 else nv1 + b - 1
            e2r.append((a2, b2))
        nv = nv1 + nv2 - 1
        edges = e1 + e2r
        terms = tuple(rng.sample(range(nv1), 3))
        N, tau, _ = tau_A(nv, edges, terms)
        _, tau1, _ = tau_A(nv1, e1, terms)
        V2 = len(graph_data(nv, e2r, 'A'))
        pred = V2 * tau1
        tot += 1
        if pred != tau:
            bad += 1
            if bad <= 5:
                print('  BLOCK MISMATCH', nv, edges, terms, 'pred', pred, 'tau', tau)
    return tot, bad


def check_trivial_zero_and_K4():
    bad = 0
    tot = 0
    nv = 4
    edges = list(itertools.combinations(range(4), 2))
    for terms in itertools.permutations(range(4), 3):
        N, tau, _ = tau_A(nv, edges, terms)
        tot += 1
        if tau != 0:
            bad += 1
    nv = 5
    edges = list(itertools.combinations(range(5), 2))
    for terms in itertools.permutations(range(5), 3):
        N, tau, _ = tau_A(nv, edges, terms)
        tot += 1
        if tau != 0:
            bad += 1
    rng = __import__('random').Random(5)
    for trial in range(200):
        nv = rng.randint(3, 6)
        allp = list(itertools.combinations(range(nv), 2))
        k = rng.randint(2 * nv - 1, min(2 * nv + 2, 2 * len(allp)))
        if k > 2 * len(allp):
            continue
        edges = []
        for _ in range(k):
            edges.append(allp[rng.randrange(len(allp))])
        if len(edges) < 2 * nv - 1:
            continue
        terms = tuple(rng.sample(range(nv), 3))
        N, tau, _ = tau_A(nv, edges, terms)
        tot += 1
        if tau != 0:
            bad += 1
            if bad <= 5:
                print('  TRIVIAL-ZERO MISMATCH', nv, edges, terms, tau)
    return tot, bad


def check_theta222():
    nv, edges, pos = theta(2, 2, 2)
    bad = 0
    tot = 0
    nonzero = []
    for terms in itertools.permutations(range(nv), 3):
        N, tau, _ = tau_A(nv, edges, terms)
        tot += 1
        if tau != 0:
            nonzero.append((terms, tau))
    path_of = {}
    for i in range(3):
        for d in range(3):
            path_of[pos[(i, d)]] = i
    nzs = set(t for t, _ in nonzero)
    for terms in itertools.permutations(range(nv), 3):
        ps = set(path_of[x] for x in terms)
        interior = all(x not in (0, 1) for x in terms)
        should = (len(ps) == 3 and interior)
        if should != (terms in nzs):
            bad += 1
    for terms, tau in nonzero:
        if tau != 4:
            bad += 1
    return tot, bad, nonzero


def check_petersen():
    edges = [(i, (i + 1) % 5) for i in range(5)]
    edges += [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    edges += [(i, 5 + i) for i in range(5)]
    nv = 10
    vals = defaultdict(int)
    for terms in itertools.permutations(range(nv), 3):
        N, tau, _ = tau_A(nv, edges, terms)
        if tau != 0:
            vals[tau] += 1
    return dict(vals)


def check_R2464_witness():
    edges = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (2, 4)]
    nv = 5
    terms = (3, 1, 4)
    N, tau, splits = tau_A(nv, edges, terms)
    out = {'tau': tau, '|S|': len(splits)}
    A = sum(1 for (_, cF, cG) in splits if cF in ('n', 'b', 'c') and cG in ('n', 'a', 'c'))
    B = sum(1 for (_, cF, cG) in splits if cF == 'n')
    Bstar = sum(1 for (_, cF, cG) in splits if cF == 'n' and cG in ('b', 'e'))
    AminusB = sum(1 for (_, cF, cG) in splits if cF in ('b', 'c') and cG in ('n', 'a', 'c'))
    out['|A|'] = A; out['|B|'] = B; out['|B*|'] = Bstar; out['|A\\B|'] = AminusB
    m = len(edges)
    srcs = [s for s in splits if s[1] == 'n' and s[2] in ('b', 'e')]
    tset = set(s[0] for s in splits if s[1] in ('b', 'c') and s[2] in ('n', 'a', 'c'))
    adj = defaultdict(set)
    for (mask, cF, cG) in srcs:
        Gidx = [i for i in range(m) if not ((mask >> i) & 1)]
        for r in range(1, 1 << len(Gidx)):
            newmask = mask
            for j in range(len(Gidx)):
                if (r >> j) & 1:
                    newmask |= (1 << Gidx[j])
            if newmask in tset:
                adj[mask].add(newmask)
    match = {}
    def aug(x, seen):
        for y in adj[x]:
            if y in seen:
                continue
            seen.add(y)
            if y not in match or aug(match[y], seen):
                match[y] = x
                return True
        return False
    cnt = 0
    for x in list(adj.keys()):
        if aug(x, set()):
            cnt += 1
    out['pure_move_max_matching'] = cnt
    out['pure_move_reachable_targets'] = sum(len(v) for v in adj.values())
    out['srcs_with_no_target'] = sum(1 for x in srcs if len(adj.get(x[0], ())) == 0)
    def mask_of_F(F):
        mk = 0
        for i, e in enumerate(edges):
            if e in F:
                mk |= (1 << i)
        return mk
    b, d, e_, f = (0, 2), (0, 4), (1, 2), (2, 4)
    for name, F in [('F={b,e}', frozenset([b, e_])), ('F={b,d}', frozenset([b, d])),
                    ('F={b,f}', frozenset([b, f])), ('F={(0,1),b}', frozenset([(0, 1), b]))]:
        mk = mask_of_F(F)
        if mk not in adj:
            out[name] = 'src not in B*'
        else:
            out[name] = sorted(sorted(edges[i] for i in range(m) if (y >> i) & 1) for y in adj[mk])
    return out


def main():
    t0 = time.time()
    print('=== 0. PHI 25 格表自检 ===', flush=True)
    print('  正格 %d 零格 %d 负格 %d  (R2311-A(ii): 9/14/2)' % (_pos, _zer, _neg), flush=True)

    print('=== 1. 森林闭式 R2449-A(i) ===', flush=True)
    tot, bad = check_forest_formula()
    print('  实例 %d  失配 %d' % (tot, bad), flush=True)

    print('=== 2. 单圈闭式 R2450-A(i) ===', flush=True)
    tot, bad = check_cycle_formula()
    print('  实例 %d  失配 %d' % (tot, bad), flush=True)

    print('=== 3. 单加倍边 R2450-A(ii) ===', flush=True)
    tot, bad = check_doubled_edge()
    print('  实例 %d  失配 %d' % (tot, bad), flush=True)

    print('=== 4. 块分解 R2451-A(i) ===', flush=True)
    tot, bad = check_block_decomp()
    print('  实例 %d  失配 %d' % (tot, bad), flush=True)

    print('=== 5. 平凡零 + K4 R2453-A ===', flush=True)
    tot, bad = check_trivial_zero_and_K4()
    print('  实例 %d  失配 %d' % (tot, bad), flush=True)

    print('=== 6. theta(2,2,2) R2452-A(i) ===', flush=True)
    tot, bad, nz = check_theta222()
    print('  实例 %d  失配 %d  非零 %d' % (tot, bad, len(nz)), flush=True)
    print('  非零三元组:', sorted(set(t for t, _ in nz)), flush=True)

    print('=== 7. Petersen R2455-A(i) ===', flush=True)
    vals = check_petersen()
    print('  非零取值分布:', dict(vals), ' 合计', sum(vals.values()), flush=True)

    print('=== 8. R2464-A 见证桶 ===', flush=True)
    w = check_R2464_witness()
    for k, v in w.items():
        print('  %s = %s' % (k, v), flush=True)

    print('=== 9. 恒等式族全桶核对 ===', flush=True)
    rng = __import__('random').Random(2026)
    ntot = 0
    nfail = 0
    maxres = defaultdict(int)
    for trial in range(400):
        nv = rng.randint(3, 7)
        allp = list(itertools.combinations(range(nv), 2))
        k = rng.randint(1, min(2 * nv - 2, 2 * len(allp)))
        edges = []
        for _ in range(k):
            edges.append(allp[rng.randrange(len(allp))])
        if len(edges) > 13:
            continue
        terms = tuple(rng.sample(range(nv), 3))
        N, tau, splits = tau_A(nv, edges, terms)
        N2, tau2, splits2 = tau_B(nv, edges, terms)
        if tau != tau2 or len(splits) != len(splits2):
            nfail += 1
            print('  ENGINE MISMATCH', nv, edges, terms, tau, tau2, flush=True)
            continue
        res = identity_residuals(nv, edges, terms, N, tau, splits)
        ntot += 1
        for kk, vv in res.items():
            if kk == 'trivial_zero_ok':
                if vv == 0 and tau != 0:
                    nfail += 1
                    print('  TRIVIAL ZERO FAIL', nv, edges, terms, tau, flush=True)
                continue
            maxres[kk] = max(maxres[kk], abs(vv))
            if vv != 0:
                nfail += 1
                if nfail <= 8:
                    print('  IDENTITY FAIL', kk, nv, edges, terms, vv, flush=True)
    print('  桶数 %d  失败 %d' % (ntot, nfail), flush=True)
    print('  各恒等式最大残差:', dict(maxres), flush=True)

    print('=== 10. 判别性 control ===', flush=True)
    ctl = 0
    nv, edges = cycle(6)
    for terms in [(0, 1, 2), (0, 2, 4), (0, 1, 3), (0, 3, 1), (1, 4, 2)]:
        N, tau, _ = tau_A(nv, edges, terms)
        u, v, w = terms
        a_int = ((v - u) % 6) - 1
        b_int = ((w - v) % 6) - 1
        wrong = 2 * (2 ** a_int - 2) * (2 ** b_int - 2)
        if wrong != tau:
            ctl += 1
    nv, edges, pos = theta(2, 2, 2)
    for terms in itertools.permutations(range(nv), 3):
        N, tau, splits = tau_A(nv, edges, terms)
        Pw = sum(1 for (_, cF, cG) in splits if cF in ('a', 'c') and cG in ('n', 'a', 'c'))
        Qw = sum(1 for (_, cF, cG) in splits if cF == 'n' and cG in ('b', 'e'))
        if 2 * (Pw - Qw) != tau:
            ctl += 1
    nv, edges, pos = theta(3, 3, 3)
    for terms in itertools.permutations(range(nv), 3):
        N, tau, splits = tau_A(nv, edges, terms)
        m = len(edges)
        tot4 = 0
        u, v, w = terms
        for (mask, cF, cG) in splits:
            F = [edges[i] for i in range(m) if (mask >> i) & 1]
            G = [edges[i] for i in range(m) if not ((mask >> i) & 1)]
            cf = _uf_comp(nv, F); cg = _uf_comp(nv, G)
            p = 1 if cf[u] != cf[v] else 0
            pp = 1 if cf[v] != cf[w] else 0
            r = 1 if cf[u] != cf[w] else 0
            q = 1 if cg[u] != cg[v] else 0
            qp = 1 if cg[v] != cg[w] else 0
            s = 1 if cg[u] != cg[w] else 0
            tot4 += (p * qp + pp * q) - (p * pp * r + q * qp * s)
        if 4 * tot4 != tau:
            ctl += 1
    print('  被拒错解数 %d（应 > 0）' % ctl, flush=True)
    print('=== DONE %.1fs ===' % (time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
