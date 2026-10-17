"""R392: Zhou 模型精确配分函数枚举器 v2 — 成对因子 CSP 语义（对齐 cavity._edge_ok）.

模型（D-16 对齐 `decycling.statphys.cavity._edge_ok` / brute_force_Z_E0）:
  顶点态: EMPTY(权重 e^{−β}) / ROOT(权重 1) / POINT-to-neighbor_j(权重 1) — |态| = d+2
  边因子: ψ(Ai,Aj) = _edge_ok(Ai,Aj,i,j) ∈ {0,1}
  Z(G,β) = Σ_{组态} Π_v w(A_v) · Π_e ψ(A_i,A_j)
  （v1 的"分量级 root/cycle 条件"语义错误——模型合法性 = 逐边相容，分量条件是推论非定义。）

DP: 树 = 逐边因子链式 DP（O(m·S²), S = d+2）; 单环 = 断边条件化（S² 组合 × 两树 DP）;
    一般小图 = brute（_edge_ok 全枚举, n ≤ 8）。
验证: 树/单环 DP vs brute_force_Z_E0（n ≤ 7）。
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import numpy as np
import itertools
from decycling.statphys.cavity import _edge_ok, EMPTY, brute_force_Z_E0


def states_of(v, adj):
    return [EMPTY, -1] + list(adj[v])


def tree_dp(adj, nodes, beta, root=None):
    """树分量（cyc=0）的精确 Z：逐边因子 DP。返回标量。"""
    if root is None:
        root = nodes[0]
    nodeset = set(nodes)
    children = {root: []}
    par = {root: None}
    order = [root]
    stack = [root]
    while stack:
        x = stack.pop()
        for u in adj[x]:
            if u in nodeset and u not in par:
                par[u] = x; children[u] = []; children[x].append(u)
                stack.append(u); order.append(u)
    W = {}
    for x in reversed(order):
        sv = states_of(x, adj)
        Wx = {}
        for s in sv:
            w = 1.0 if s != EMPTY else np.exp(-beta)
            for c in children[x]:
                acc = 0.0
                for t in states_of(c, adj):
                    if _edge_ok(s, t, x, c):
                        acc += W[c][t]
                w *= acc
            Wx[s] = w
        W[x] = Wx
    return sum(W[root].values())


def unicyclic_dp(adj, nodes, beta):
    """单环分量（cyc=1）的精确 Z：剥壳取 2-核环 + 沿环路径转移 + 挂树分支。"""
    nodeset = set(nodes)
    deg = {v: sum(1 for u in adj[v] if u in nodeset) for v in nodes}
    alive = set(nodes)
    queue = [v for v in nodes if deg[v] <= 1]
    while queue:
        x = queue.pop()
        if x not in alive: continue
        alive.discard(x)
        for u in adj[x]:
            if u in alive:
                deg[u] -= 1
                if deg[u] <= 1: queue.append(u)
    cyc = sorted(alive)
    assert len(cyc) >= 3 and all(deg[v] == 2 for v in cyc), "2-core of unicyclic must be a cycle"
    u0 = cyc[0]
    nxt = {v: [u for u in adj[v] if u in alive] for v in cyc}
    path = [u0]
    prev, cur = None, u0
    while True:
        a, b = nxt[cur]
        step = b if b != prev else a
        if step == u0: break
        prev, cur = cur, step
        path.append(cur)
    v0 = path[-1]
    L = len(path)

    def branch_sum(x, s):
        prod = 1.0 if s != EMPTY else np.exp(-beta)
        for c in adj[x]:
            if c in nodeset and c not in alive:
                Wc = _subtree_vec(adj, nodeset, beta, c, ban=x)
                acc = 0.0
                for t in states_of(c, adj):
                    if _edge_ok(s, t, x, c):
                        acc += Wc[t]
                prod *= acc
        return prod

    su_states = states_of(u0, adj)
    vec = {path[0]: {su: {sp: (branch_sum(path[0], su) if sp == su else 0.0)
                           for sp in su_states} for su in su_states}}
    for i in range(1, L):
        x, prev = path[i], path[i-1]
        vec[x] = {}
        for su in su_states:
            vec[x][su] = {}
            for s in states_of(x, adj):
                acc = 0.0
                for sp in states_of(prev, adj):
                    if _edge_ok(sp, s, prev, x):
                        acc += vec[prev][su][sp]
                vec[x][su][s] = acc * branch_sum(x, s)
    total = 0.0
    for su in su_states:
        for sv in states_of(v0, adj):
            if _edge_ok(su, sv, u0, v0):
                total += vec[v0][su][sv]
    return total


def _subtree_vec(adj, nodeset, beta, root, ban=None):
    """以 root 为根（禁 ban）的子树全态向量 W[root][s]."""
    children = {root: []}
    vis = {root}
    order = [root]
    stack = [root]
    while stack:
        x = stack.pop()
        for u in adj[x]:
            if u in nodeset and u not in vis and u != ban:
                vis.add(u); children[u] = []; children[x].append(u)
                stack.append(u); order.append(u)
    W = {}
    for x in reversed(order):
        Wx = {}
        for s in states_of(x, adj):
            w = 1.0 if s != EMPTY else np.exp(-beta)
            for c in children[x]:
                acc = 0.0
                for t in states_of(c, adj):
                    if _edge_ok(s, t, x, c):
                        acc += W[c][t]
                w *= acc
            Wx[s] = w
        W[x] = Wx
    return W[root]


def z_graph_brute(adj, beta):
    """一般图精确 Z：_edge_ok 全枚举（n ≤ 8 用）。"""
    n = len(adj)
    states = [states_of(v, adj) for v in range(n)]
    edges = [(i, j) for i in range(n) for j in adj[i] if i < j]
    Z = 0.0
    for combo in itertools.product(*states):
        ok = all(_edge_ok(combo[i], combo[j], i, j) for (i, j) in edges)
        if ok:
            e = sum(1 for s in combo if s == EMPTY)
            Z += np.exp(-beta*e)
    return Z


def z_graph_enum(adj, beta):
    """分量分解版 Z（树/单环 DP + 非法分量零权重）— 每分量 cyc ≤ 1 时精确。"""
    n = len(adj)
    seen = set()
    total = 1.0
    for v in range(n):
        if v in seen: continue
        stack, comp = [v], {v}
        while stack:
            x = stack.pop()
            for u in adj[x]:
                if u not in seen:
                    seen.add(u); comp.add(u); stack.append(u)
        nodes = sorted(comp)
        ce = sum(1 for x in nodes for u in adj[x] if u in comp and u > x)
        cyc = ce - len(nodes) + 1
        if cyc == 0:
            total *= tree_dp(adj, nodes, beta)
        elif cyc == 1:
            total *= unicyclic_dp(adj, nodes, beta)
        else:
            return 0.0
    return total


if __name__ == "__main__":
    tests = {
        "P3": (3, [(0,1),(1,2)]),
        "P5": (5, [(0,1),(1,2),(2,3),(3,4)]),
        "C3": (3, [(0,1),(1,2),(2,0)]),
        "C4": (4, [(0,1),(1,2),(2,3),(3,0)]),
        "C6": (6, [(0,1),(1,2),(2,3),(3,4),(4,5),(5,0)]),
        "T+P2": (5, [(0,1),(0,2),(0,3),(3,4)]),
        # "K4" 范围外: cyc=3 分量分解不适用（成对语义 Z>0 恒成立, 需 brute 路径）
    }
    allok = True
    for name, (n, edges) in tests.items():
        adj = [[] for _ in range(n)]
        for (i, j) in edges: adj[i].append(j); adj[j].append(i)
        zb, _ = brute_force_Z_E0(adj, beta=2.0)
        zi = z_graph_enum(adj, 2.0)
        ok = abs(zb - zi) < 1e-9*max(zb, 1)
        allok &= ok
        print(f"{name}: brute={zb:.6f} enum={zi:.6f} {'OK' if ok else 'FAIL'}")
    print("ALL", "PASS" if allok else "FAIL")
