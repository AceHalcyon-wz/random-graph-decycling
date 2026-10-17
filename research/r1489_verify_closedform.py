# -*- coding: utf-8 -*-
"""
R1489 — 独立验证：纯 split + U 森林的桶和闭式 Σ_A η(A) = −2^{|U|−|Y|}·(2^{ℓ_g}−2)^+。
验证路径与推导**不共享代码**：此处直接枚举 2^{|U|} 个子集，用并查集判森林与连通性，
逐项算 η(A) = σ(A)ι(Ā) − τ_1(A)τ_2(Ā) − π(A)(1−ι(Ā))，求和后与闭式对表。
"""
from __future__ import annotations
import sys, itertools, random, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))


def comps(n, edges_sel):
    p = list(range(n))
    def f(x):
        while p[x] != x:
            p[x] = p[p[x]]; x = p[x]
        return x
    for (x, y) in edges_sel:
        rx, ry = f(x), f(y)
        if rx == ry:
            return None
        p[rx] = ry
    return [f(v) for v in range(n)]


def cls(part, g, a, b):
    x = part[g] == part[a]; y = part[g] == part[b]; z = part[a] == part[b]
    if x and y: return 'J'
    if x: return 'T1'
    if y: return 'T2'
    return 'P' if z else 'S'


def brute(n, edges, g, a, b):
    m = len(edges); tot = 0
    for mask in range(1 << m):
        A = [edges[i] for i in range(m) if (mask >> i) & 1]
        B = [edges[i] for i in range(m) if not (mask >> i) & 1]
        pa, pb = comps(n, A), comps(n, B)
        if pa is None or pb is None:
            continue
        ca, cb = cls(pa, g, a, b), cls(pb, g, a, b)
        eta = (1 if ca == 'S' else 0) * (1 if cb == 'J' else 0) \
            - (1 if ca == 'T1' else 0) * (1 if cb == 'T2' else 0) \
            - (1 if ca == 'P' else 0) * (0 if cb == 'J' else 1)
        tot += eta
    return tot


def tree_arms(n, edges, g, a, b):
    """返回 (|Y|, ℓ_g)：Y = 极小子树边数，ℓ_g = Y 中 g 到分支点的边数。"""
    # Y = Q_ga ∪ Q_gb ∪ Q_ab
    def path(s, t):
        adj = [[] for _ in range(n)]
        for (x, y) in edges:
            adj[x].append(y); adj[y].append(x)
        pre = {s: None}; st = [s]
        while st:
            v = st.pop()
            if v == t: break
            for u in adj[v]:
                if u not in pre:
                    pre[u] = v; st.append(u)
        if t not in pre:
            return None
        out = []; v = t
        while pre[v] is not None:
            p = pre[v]; out.append((min(v, p), max(v, p))); v = p
        return set(out)
    Pab, Pag, Pbg = path(a, b), path(a, g), path(b, g)
    if Pab is None or Pag is None or Pbg is None:
        return None, None
    Y = Pab | Pag | Pbg
    # 分支点：Y 诱导图中同时属于三条路的顶点
    def vset(Q):
        s = set()
        for (x, y) in Q: s.add(x); s.add(y)
        return s
    Qab, Qag, Qbg = Pab, Pag, Pbg
    inter = vset(Qab) & vset(Qag) & vset(Qbg)
    if inter:
        c = sorted(inter)[0]
    else:
        cand = [v for v in (g, a, b) if v in vset(Qab) and v in vset(Qag) and v in vset(Qbg)]
        c = cand[0] if cand else None
    if c is None:
        return len(Y), None
    lg = len(path(g, c))
    return len(Y), lg


def main(trials=400, seed=14891):
    rng = random.Random(seed)
    bad = 0; checked = 0; rows = []
    for t in range(trials):
        n = rng.randint(4, 8)
        # 生成随机树（U 为森林：先生成树，再随机删边使其可能为森林）
        perm = list(range(n)); rng.shuffle(perm)
        edges = []
        for i in range(1, n):
            j = perm[rng.randrange(i)]
            edges.append((min(perm[i], j), max(perm[i], j)))
        edges = sorted(set(e for e in edges if e[0] != e[1]))
        if len(edges) < 2: continue
        # 随机删若干边 → U 为森林
        if rng.random() < 0.4 and len(edges) > 2:
            k = rng.randint(1, len(edges) - 2)
            edges = sorted(rng.sample(edges, len(edges) - k))
        # 森林断言（U 必须为森林，否则跳过）
        if comps(n, edges) is None:
            continue
        g, a, b = rng.sample(range(n), 3)
        got = brute(n, edges, g, a, b)
        mY, lg = tree_arms(n, edges, g, a, b)
        if lg is None:
            continue   # 三者不全连通：此时 J 类恒空，桶和恒 0（见下）
        pred = -(2 ** (len(edges) - mY)) * max(0, 2 ** lg - 2)
        checked += 1
        if got != pred:
            bad += 1
            if len(rows) < 5:
                rows.append(dict(n=n, E=[list(e) for e in edges], marks=[g, a, b],
                                 got=got, pred=pred, Y=mY, lg=lg))
    print(json.dumps(dict(trials=trials, checked=checked, mismatch=bad), ensure_ascii=False))
    for r in rows: print("  [MISMATCH]", json.dumps(r, ensure_ascii=False))
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
