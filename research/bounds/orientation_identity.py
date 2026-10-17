# -*- coding: utf-8 -*-
"""
R744/R745  F16-A / F16-C：去环数与伪森林去环数的"定向"恒等式（暴力枚举钉死）

F16-A（E0 侧）：
    E0(G) := min{|S| : G-S 为伪森林}  =  min over orientations sigma of #{v : outdeg_sigma(v) >= 2}
    证明：G-S 伪森林 <=> G-S 存在 outdeg<=1 的定向（Hakimi/Frank 定向定理）；
    任何 G 的定向 sigma 限制在 A=V\S（S={v:outdeg>=2}）上 outdeg<=1 ⟹ A 伪森林。
    故双向。

F16-C（phi 侧）：
    phi(G) = min{|S| : 存在 G 的无环定向，使 V\S 上 outdeg<=1}
    （无环定向 + outdeg<=1 在 A 上 <=> 每个 A 顶点有 <=1 个"父"且无有向圈 <=> G[A] 森林）

验证路径：n<=5 全部 2^{n(n-1)/2} 个图 × 全部 2^m 定向，逐位比对；n=6 随机抽样。
"""
import itertools, json, os, sys, random

def all_graphs(n):
    edges = list(itertools.combinations(range(n), 2))
    m = len(edges)
    for mask in range(1 << m):
        yield edges, mask

def adj_from_mask(n, edges, mask):
    adj = [0] * n
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
    return adj

def _restrict(n, adj, vmask):
    """返回限制在 vmask 上的邻接表（list of bitmask over vmask 内顶点）"""
    nb = [adj[i] & vmask for i in range(n)]
    for i in range(n):
        if not (vmask >> i & 1):
            nb[i] = 0
    return nb

def is_forest(n, adj, verts):
    """verts: active vertex list; 判 G[verts] 无圈（并查集 + 边计数）"""
    if not verts:
        return True
    idx = {v: i for i, v in enumerate(verts)}
    parent = list(range(len(verts)))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for v in verts:
        nb = adj[v]
        while nb:
            b = nb & -nb
            u = b.bit_length() - 1
            nb ^= b
            if u not in idx:
                continue
            if u > v:
                ru, rv = find(idx[u]), find(idx[v])
                if ru == rv:
                    return False
                parent[ru] = rv
    return True

def is_pseudoforest(n, adj, verts):
    """每个连通分量 <=1 环 <=> 逐分量 边数<=点数"""
    if not verts:
        return True
    vs = set(verts)
    seen = set()
    for s in verts:
        if s in seen:
            continue
        comp = []
        stack = [s]
        seen.add(s)
        while stack:
            x = stack.pop()
            comp.append(x)
            nb = adj[x]
            while nb:
                b = nb & -nb
                y = b.bit_length() - 1
                nb ^= b
                if y in vs and y not in seen:
                    seen.add(y)
                    stack.append(y)
        cs = set(comp)
        e = 0
        for v in comp:
            nb = adj[v] & (sum(1 << z for z in comp))
            while nb:
                b = nb & -nb
                u = b.bit_length() - 1
                nb ^= b
                if u > v:
                    e += 1
        if e > len(comp):
            return False
    return True

def phi_brute(n, adj):
    best = n
    for r in range(n + 1):
        for S in itertools.combinations(range(n), r):
            if r >= best:
                break
            Sset = set(S)
            verts = [v for v in range(n) if v not in Sset]
            if is_forest(n, adj, verts):
                best = r
                break
        if best == r:
            break
    return best

def e0_brute(n, adj):
    for r in range(n + 1):
        for S in itertools.combinations(range(n), r):
            Sset = set(S)
            verts = [v for v in range(n) if v not in Sset]
            if is_pseudoforest(n, adj, verts):
                return r
    return n

def min_outdeg2_over_orientations(n, adj, edges, mask):
    """min over orientations of #{v: outdeg>=2}"""
    act = [i for i, (u, v) in enumerate(edges) if mask >> i & 1]
    m = len(act)
    best = n
    for om in range(1 << m):
        od = [0] * n
        for k, i in enumerate(act):
            u, v = edges[i]
            od[v if (om >> k & 1) else u] += 1
        c = sum(1 for x in od if x >= 2)
        if c < best:
            best = c
            if best == 0:
                break
    return best

def phi_via_acyclic_orientation(n, adj, edges, mask):
    """min |S| s.t. 存在 G 的定向，使 V\S 上 outdeg<=1 且 V\S 上无有向圈"""
    act = [i for i, (u, v) in enumerate(edges) if mask >> i & 1]
    m = len(act)
    best = n
    for S in range(1 << n):
        cS = bin(S).count("1")
        if cS >= best:
            continue
        ok = False
        for om in range(1 << m):
            od = [0] * n
            arcs = []  # (tail, head)
            for k, i in enumerate(act):
                u, v = edges[i]
                if om >> k & 1:
                    t, h = v, u
                else:
                    t, h = u, v
                od[t] += 1
                if not (S >> t & 1) and not (S >> h & 1):
                    arcs.append((t, h))
            if any(od[v] >= 2 for v in range(n) if not (S >> v & 1)):
                continue
            # V\S 上有向图无圈？
            color = {}
            bad = False
            succ = {}
            for t, h in arcs:
                succ.setdefault(t, []).append(h)
            for s in succ:
                if color.get(s, 0) == 0:
                    stack = [(s, iter(succ.get(s, [])))]
                    color[s] = 1
                    while stack:
                        node, it = stack[-1]
                        adv = False
                        for w in it:
                            if color.get(w, 0) == 1:
                                bad = True
                                break
                            if color.get(w, 0) == 0:
                                color[w] = 1
                                stack.append((w, iter(succ.get(w, []))))
                                adv = True
                                break
                        if bad:
                            break
                        if not adv:
                            color[node] = 2
                            stack.pop()
                if bad:
                    break
            if not bad:
                ok = True
                break
        if ok:
            best = cS
    return best

def main():
    out = {"n": {}, "mismatch": []}
    for n in range(1, 6):
        cnt = 0
        for edges, mask in all_graphs(n):
            adj = adj_from_mask(n, edges, mask)
            p = phi_brute(n, adj)
            e0 = e0_brute(n, adj)
            md = min_outdeg2_over_orientations(n, adj, edges, mask)
            pa = phi_via_acyclic_orientation(n, adj, edges, mask)
            cnt += 1
            if md != e0 or pa != p:
                out["mismatch"].append({"n": n, "mask": mask, "phi": p, "pa": pa, "e0": e0, "minout2": md})
        out["n"][n] = cnt
        print("n=%d graphs=%d mismatches=%d" % (n, cnt, len(out["mismatch"])))
    # n=6 随机抽样
    n = 6
    edges = list(itertools.combinations(range(n), 2))
    random.seed(0)
    bad = 0
    for _ in range(400):
        mask = random.getrandbits(len(edges))
        adj = adj_from_mask(n, edges, mask)
        p = phi_brute(n, adj); e0 = e0_brute(n, adj)
        md = min_outdeg2_over_orientations(n, adj, edges, mask)
        pa = phi_via_acyclic_orientation(n, adj, edges, mask)
        if md != e0 or pa != p:
            bad += 1
            out["mismatch"].append({"n": 6, "mask": mask, "phi": p, "pa": pa, "e0": e0, "minout2": md})
    print("n=6 random 400: mismatches=%d" % bad)
    out["total_mismatch"] = len(out["mismatch"])
    p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "decycling_results", "finiten", "orientation_identity.json")
    p = os.path.abspath(p)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as f:
        json.dump(out, f, indent=1)
    print("saved", p)

if __name__ == "__main__":
    main()
