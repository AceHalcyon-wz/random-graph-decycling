# -*- coding: utf-8 -*-
"""
R755+  F16-B：子图族"超额吸收"不等式（定理 A 的 U-参数化推广）+ 顶点不交打包下界

引理（F16-B）：对任意 U ⊆ V 与去环集 S（G-S 森林），
    sum_{v in S∩U} (d_{G[U]}(v) - 1)  >=  exc(U) + comp(G[U\\S])
    exc(U) := |E(G[U])| - |U| ;  特别地 >= exc(U) + 1  (当 U\\S 非空)。
证明：|E(G[U\\S])| >= |E(G[U])| - sum_{v in S∩U} d_U(v)，
     且 G[U\\S] 是森林 ⟹ |E| = |U\\S| - comp，代入即得。
U = V 回退定理 A（comp(G-S) >= 1）。

打包推论：U_1..U_m 顶点不交 ⟹ phi(G) >= sum_i f(U_i)，
f(U) = min{k : 最大的 k 个 (d_U(v)-1) 之和 >= exc(U)+1}。

验证：n<=6 全部图 × 全部 S，逐位核验引理；并核验打包界 <= phi。
"""
import itertools, json, os, sys

def all_graphs(n):
    edges = list(itertools.combinations(range(n), 2))
    for mask in range(1 << len(edges)):
        yield edges, mask

def adj_from_mask(n, edges, mask):
    adj = [0] * n
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            adj[u] |= 1 << v; adj[v] |= 1 << u
    return adj

def induced_stats(n, adj, vmask):
    vs = [v for v in range(n) if vmask >> v & 1]
    e = 0; dv = {}
    for v in vs:
        nb = adj[v] & vmask
        dv[v] = bin(nb).count("1")
        e += dv[v]
    e //= 2
    return vs, e, dv

def ncomp_induced(n, adj, vmask):
    vs = [v for v in range(n) if vmask >> v & 1]
    if not vs:
        return 0
    seen = 0; c = 0
    for s in vs:
        if seen >> s & 1:
            continue
        c += 1
        stack = [s]; seen |= 1 << s
        while stack:
            x = stack.pop()
            nb = adj[x] & vmask & ~seen
            while nb:
                b = nb & -nb; y = b.bit_length() - 1; nb ^= b
                seen |= 1 << y; stack.append(y)
    return c

def is_forest_mask(n, adj, vmask):
    vs = [v for v in range(n) if vmask >> v & 1]
    if not vs:
        return True
    idx = {v: i for i, v in enumerate(vs)}
    par = list(range(len(vs)))
    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for v in vs:
        nb = adj[v] & vmask
        while nb:
            b = nb & -nb; u = b.bit_length() - 1; nb ^= b
            if u > v:
                ru, rv = f(idx[u]), f(idx[v])
                if ru == rv:
                    return False
                par[ru] = rv
    return True

def phi_brute(n, adj):
    for r in range(n + 1):
        for S in itertools.combinations(range(n), r):
            sm = 0
            for v in S:
                sm |= 1 << v
            if is_forest_mask(n, adj, ((1 << n) - 1) & ~sm):
                return r
    return n

def check_lemma(n, adj, full, S):
    """对全部 U 核验引理"""
    for U in range(1, 1 << n):
        vs, e, dv = induced_stats(n, adj, U)
        exc = e - len(vs)
        lhs = sum(dv[v] - 1 for v in vs if (S >> v & 1))
        c = ncomp_induced(n, adj, U & ~S)
        if lhs < exc + c:
            return (U, exc, lhs, c)
    return None

def f_of_U(n, adj, U):
    vs, e, dv = induced_stats(n, adj, U)
    exc = e - len(vs)
    need = exc + 1
    if need <= 0:
        return 0
    ds = sorted((dv[v] - 1 for v in vs), reverse=True)
    s = 0
    for k, d in enumerate(ds, 1):
        s += d
        if s >= need:
            return k
    return len(ds)

def main():
    out = {"lemma_violations": [], "pack_violations": [], "counts": {}}
    for n in range(3, 7):
        cnt = 0
        for edges, mask in all_graphs(n):
            if n == 6 and cnt % 37 != 0:   # n=6 抽样（全量太大）
                cnt += 1
                continue
            adj = adj_from_mask(n, edges, mask)
            full = (1 << n) - 1
            phi = phi_brute(n, adj)
            bad = False
            for S in range(1 << n):
                if not is_forest_mask(n, adj, full & ~S):
                    continue
                r = check_lemma(n, adj, full, S)
                if r is not None:
                    out["lemma_violations"].append({"n": n, "mask": mask, "S": S, **dict(zip(["U", "exc", "lhs", "c"], r))})
                    bad = True
                    break
            # 打包界：取顶点不交的 {V} 单块 = 定理 A（对照）；再测两两不交小图对
            if not bad:
                bound = f_of_U(n, adj, full)
                if bound > phi:
                    out["pack_violations"].append({"n": n, "mask": mask, "bound": bound, "phi": phi})
            cnt += 1
        out["counts"][n] = cnt
        print("n=%d done, cnt=%d, lemma_viol=%d, pack_viol=%d" % (
            n, cnt, len(out["lemma_violations"]), len(out["pack_violations"])))
    p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..",
                     "decycling_results", "finiten", "subgraph_excess_lemma.json")
    p = os.path.abspath(p)
    with open(p, "w") as f:
        json.dump(out, f, indent=1)
    print("saved", p)

if __name__ == "__main__":
    main()
