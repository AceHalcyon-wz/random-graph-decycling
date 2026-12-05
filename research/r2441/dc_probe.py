# -*- coding: utf-8 -*-
"""
R2441 (probe 2b): 交叉项 B = z(G-e)^T Φ z(G/e) 的取号普查 (即 (DC)/CP).

修正: 收缩后终端标号必须显式跟踪 (terms2 = 终端在收缩映射下的像).
恒等式: z(G) = z(G-e) + t*z(G/e) (同一 (u,v,w) 标号下), 故
  Q(G) = Q(G-e) + t*B + t^2*Q(G/e),   B = z(G-e)^T Φ z(G/e).
(DC) <=> B >= 0 逐系数;  (M) <=> t*B + t^2*Q(G/e) >= 0 逐系数.
全部整数精确算术.
"""
import json
import os
import random
from itertools import combinations

PHI = [
    [0, 0, 0, 1, -1],
    [0, 0, 1, 1, 0],
    [0, 1, 0, 1, 0],
    [1, 1, 1, 2, 0],
    [-1, 0, 0, 0, 0],
]
IDX = {(0, 0, 0): 0, (1, 0, 0): 1, (0, 1, 0): 2, (0, 0, 1): 3, (1, 1, 1): 4}


def find(par, x):
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x


def addp(p, q):
    r = [0] * max(len(p), len(q))
    for i, a in enumerate(p):
        r[i] += a
    for i, b in enumerate(q):
        r[i] += b
    return r


def mulp(p, q):
    if not p or not q:
        return []
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                if b:
                    r[i + j] += a * b
    return r


def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def nonneg(p):
    return all(c >= 0 for c in p)


def shifts(p, k):
    return [0] * k + list(p)


def zvec(n, edges, terms):
    """z=(n,a,b,c,e) 五类多项式, 终端 = terms=(u,v,w), 显式标号."""
    m = len(edges)
    tu, tv, tw = terms
    z = [[0] * (n + 1) for _ in range(5)]
    for mask in range(1 << m):
        par = list(range(n))
        ok = True
        pc = 0
        for i in range(m):
            if (mask >> i) & 1:
                pc += 1
                x, y = edges[i]
                rx, ry = find(par, x), find(par, y)
                if rx == ry:
                    ok = False
                    break
                par[rx] = ry
        if not ok:
            continue
        cu, cv, cw = find(par, tu), find(par, tv), find(par, tw)
        key = (1 if cu == cv else 0, 1 if cv == cw else 0, 1 if cu == cw else 0)
        z[IDX[key]][pc] += 1
    return [trim(v) for v in z]


def Qof(z):
    n, a, b, c, e = z
    r = addp(addp(addp(mulp(a, b), mulp(a, c)), addp(mulp(b, c), mulp(c, c))),
             addp(mulp(c, n), [-x for x in mulp(n, e)]))
    return trim(r)


def bilin(z, y):
    r = []
    for i in range(5):
        for j in range(5):
            cf = PHI[i][j]
            if cf and z[i] and y[j]:
                p = mulp(z[i], y[j])
                if cf != 1:
                    p = [cf * x for x in p]
                r = addp(r, p)
    return trim(r)


def contract(edges, terms, e):
    """G/e: 合并 e=(x,y) 到 x (y 被删), 去自环; 必须保留平行边多重数.
    返回 (新边, 新终端, 新顶点数)."""
    x, y = e
    verts = sorted({v for f in edges for v in f} | set(terms) | {x, y})
    mp = {}
    idx = 0
    for t in verts:
        if t == y:
            continue
        mp[t] = idx
        idx += 1
    mp[y] = mp[x]
    es = []
    for (a, b) in edges:
        if tuple(sorted((a, b))) == tuple(sorted((x, y))):
            continue
        u, v = mp[a], mp[b]
        if u == v:
            continue
        es.append((min(u, v), max(u, v)))
    return sorted(es), tuple(mp[t] for t in terms), idx


def analyze_graph(n, edges, terms, tag, rep):
    edges = [tuple(sorted(f)) for f in edges]
    zG = zvec(n, edges, terms)
    rep["graphs"] += 1
    for e in edges:
        ed1 = [f for f in edges if f != e]
        ed2, terms2, n2 = contract(edges, terms, e)
        if len(ed1) > 18 or len(ed2) > 18:
            rep["skipped_large"] += 1
            continue
        u = zvec(n, ed1, terms)
        v = zvec(n2, ed2, terms2)
        # 终端互异性守门: 收缩不得合并两终端, 否则五类语义退化, 单列
        if len(set(terms2)) < 3:
            rep["degenerate_terminal_merge"] += 1
            continue
        B = bilin(u, v)
        Qu = Qof(u)
        Qv = Qof(v)
        dT = addp(shifts(B, 1), shifts(Qv, 2))
        QG = Qof(zG)
        recon = addp(addp(Qu, shifts(B, 1)), shifts(Qv, 2))
        rep["pairs"] += 1
        if trim(QG) != trim(recon):
            rep["recon_mismatch"] += 1
            if len(rep["recon_witness"]) < 6:
                rep["recon_witness"].append({"tag": tag, "terms": list(terms), "e": list(e),
                                             "Q": trim(QG), "recon": trim(recon)})
        if not nonneg(Qu):
            rep["Qu_fail"] += 1
            if len(rep["Qu_w"]) < 6:
                rep["Qu_w"].append({"tag": tag, "e": list(e), "terms": list(terms), "Qu": trim(Qu)})
        if not nonneg(Qv):
            rep["Qv_fail"] += 1
            if len(rep["Qv_w"]) < 6:
                rep["Qv_w"].append({"tag": tag, "e": list(e), "terms": list(terms), "Qv": trim(Qv)})
        if not nonneg(B):
            rep["B_fail"] += 1
            if len(rep["B_w"]) < 10:
                rep["B_w"].append({"tag": tag, "n": n, "terms": list(terms),
                                   "edges": [list(f) for f in edges], "e": list(e),
                                   "B": trim(B), "Qu": trim(Qu), "Qv": trim(Qv)})
        if not nonneg(dT):
            rep["M_fail"] += 1
            if len(rep["M_w"]) < 10:
                rep["M_w"].append({"tag": tag, "n": n, "terms": list(terms),
                                   "edges": [list(f) for f in edges], "e": list(e),
                                   "dT": trim(dT), "B": trim(B), "Qv": trim(Qv)})


def main():
    random.seed(20261122)
    rep = {"graphs": 0, "pairs": 0, "skipped_large": 0, "degenerate_terminal_merge": 0,
           "recon_mismatch": 0, "Qu_fail": 0, "Qv_fail": 0, "B_fail": 0, "M_fail": 0,
           "recon_witness": [], "Qu_w": [], "Qv_w": [], "B_w": [], "M_w": []}

    def K(n):
        return list(combinations(range(n), 2))

    named = [("K4", 4, K(4)), ("K4-e", 4, [f for f in K(4) if f != (2, 3)]),
             ("K5", 5, K(5))]
    for e in [(0, 1), (0, 3), (3, 4)]:
        named.append((f"K5-{e}", 5, [f for f in K(5) if f != e]))
    named.append(("K6", 6, K(6)))
    for e in [(0, 3), (3, 4), (0, 5)]:
        named.append((f"K6-{e}", 6, [f for f in K(6) if f != e]))
    named += [
        ("K33", 6, [(i, 3 + j) for i in range(3) for j in range(3)]),
        ("K34", 7, [(i, 3 + j) for i in range(3) for j in range(4)]),
        ("Q3", 8, [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4),
                   (0, 4), (1, 5), (2, 6), (3, 7)]),
        ("W5", 6, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)] + [(5, i) for i in range(5)]),
        ("Petersen", 10, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (5, 7), (7, 9), (9, 6),
                          (6, 8), (8, 5), (0, 5), (1, 6), (2, 7), (3, 8), (4, 9)]),
        ("C5", 5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]),
        ("C6+3", 6, [(i, (i + 1) % 6) for i in range(6)] + [(0, 2), (2, 4), (4, 0)]),
        ("theta222", 6, [(0, 1), (0, 3), (1, 2), (2, 3), (0, 5), (4, 5), (3, 4)]),
        ("dumbbell", 8, [(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (4, 5), (5, 6), (6, 4)]),
    ]
    termsets = [(0, 1, 2)]
    for tag, n, edges in named:
        for tm in termsets:
            analyze_graph(n, edges, tm, tag, rep)

    for n, cnt, mlo, mhi in [(6, 25, 6, 14), (7, 30, 8, 17), (8, 24, 10, 18), (9, 16, 12, 18)]:
        allp = list(combinations(range(n), 2))
        for _ in range(cnt):
            m = random.randint(mlo, min(mhi, len(allp)))
            es = sorted(random.sample(allp, m))
            tm = tuple(random.sample(range(n), 3))
            analyze_graph(n, es, tm, f"rand{n}", rep)

    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..",
                     "decycling_results", "finiten")
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "r2441_dc_probe.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps({k: rep[k] for k in ["graphs", "pairs", "skipped_large",
                                          "degenerate_terminal_merge", "recon_mismatch",
                                          "Qu_fail", "Qv_fail", "B_fail", "M_fail"]},
                     ensure_ascii=False, indent=1))
    print("B witnesses:", json.dumps(rep["B_w"][:2], ensure_ascii=False)[:2000])
    print("M witnesses:", json.dumps(rep["M_w"][:2], ensure_ascii=False)[:2000])


if __name__ == "__main__":
    main()
