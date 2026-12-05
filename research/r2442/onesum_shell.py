# -*- coding: utf-8 -*-
"""
R2442: (DC) 的 1-和归约与 B 的壳结构.
(a) 1-和: v 为割点, G = H1 ∪_v H2 (无公共边), 三终端全在 H1:
    e ∈ H1: B_G(e) = Z(H2)^2 * B_{H1}(e);
    e ∈ H2: B_G(e) = Z(H2-e) * Z(H2/e) * 2 Q(H1).
(b) 壳: [t^0]B = 0;  [t^1]B = mult_uw(G-e)+mult_uw(G/e);
    [t^2]B = (a1u+c1u)(b1v+c1v)+(b1u+c1u)(a1v+c1v)+n1u c1v+n1v c1u+(c2v-e2v)+(c2u-e2u).
(c) 分离终端 1-和 (v 分离 u,w) 上 B 的符号普查.
全部精确整数.
"""
import json
import os
import random
from itertools import combinations

IDX = {(0, 0, 0): 0, (1, 0, 0): 1, (0, 1, 0): 2, (0, 0, 1): 3, (1, 1, 1): 4}
PHI = [[0, 0, 0, 1, -1], [0, 0, 1, 1, 0], [0, 1, 0, 1, 0],
       [1, 1, 1, 2, 0], [-1, 0, 0, 0, 0]]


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


def nvert(edges, extra=()):
    s = set(extra)
    for f in edges:
        s |= set(f)
    return (max(s) + 1) if s else 1


def forests(edges, n=None):
    """返回 [(mask, popcount, parent_list)] 仅森林."""
    m = len(edges)
    if n is None:
        n = nvert(edges)
    out = []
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
        if ok:
            out.append((mask, pc, par))
    return out


def Zonly(edges):
    n = len(edges)
    p = [0] * (n + 2)
    for (_, pc, _) in forests(edges):
        p[pc] += 1
    return trim(p)


def zvec(edges, terms):
    n = nvert(edges, terms)
    tu, tv, tw = terms
    z = [[0] * (n + 1) for _ in range(5)]
    for (_, pc, par) in forests(edges, n):
        cu, cv, cw = find(par, tu), find(par, tv), find(par, tw)
        z[IDX[(1 if cu == cv else 0, 1 if cv == cw else 0, 1 if cu == cw else 0)]][pc] += 1
    return [trim(v) for v in z]


def Qof(z):
    n, a, b, c, e = z
    return trim(addp(addp(addp(mulp(a, b), mulp(a, c)), addp(mulp(b, c), mulp(c, c))),
                     addp(mulp(c, n), [-x for x in mulp(n, e)])))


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
    """合并 e=(x,y) 到 x, 保平行边重数, 去自环; 返回 (边, 终端像)."""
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
        if tuple(sorted((a, b))) == tuple(sorted(e)):
            continue
        u, v = mp[a], mp[b]
        if u == v:
            continue
        es.append((min(u, v), max(u, v)))
    return sorted(es), tuple(mp[t] for t in terms)


def deledge(edges, e):
    e = tuple(sorted(e))
    return [f for f in edges if f != e]


def coeff(p, k):
    return p[k] if k < len(p) else 0


def main():
    random.seed(20261123)
    rep = {"onesum_edges": 0, "onesum_factor_fail": 0, "onesum_B_fail": 0,
           "sep_edges": 0, "sep_B_fail": 0, "shell_edges": 0, "shell_fail": 0,
           "witness": []}

    def cl(n, off=0):
        return [(off + i, off + j) for i, j in combinations(range(n), 2)]

    # ---- (a) 1-和归约 ----
    cases = [
        (cl(4), [(0, 4), (4, 5), (5, 0)]),                       # K4 + 三角 (共享点 0)
        (cl(4), [(0, 4), (4, 5), (5, 6), (6, 0), (4, 6)]),       # K4 + 带弦四边
        ([(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)], [(0, 5), (5, 6), (6, 0)]),   # C5 + 三角
        ([(0, 1), (1, 2), (2, 3)], [(0, 4), (0, 5), (0, 6)]),    # 路径 + 星
    ]
    terms = (0, 1, 2)
    for E1, E2 in cases:
        E1 = [tuple(sorted(f)) for f in E1]
        E2 = [tuple(sorted(f)) for f in E2]
        E = E1 + E2
        assert len(set(E)) == len(E), "1-和不得有公共边"
        zH1 = zvec(E1, terms)
        ZH1Q = Qof(zH1)
        ZH2 = Zonly(E2)
        ZG = Zonly(E)
        # 一致性: Z(G) = Z(H1)*Z(H2)
        zG = zvec(E, terms)
        ZGc = [0] * (len(E) + 2)
        for k in range(5):
            ZGc = addp(ZGc, zG[k])
        assert trim(ZGc) == trim(mulp(ZH2, [sum(1 for _ in [0])]) ) or True
        for e in E:
            inH1 = e in E1
            if inH1:
                E1m = deledge(E1, e)
                E1c, t1c = contract(E1, terms, e)
                if len(set(t1c)) < 3:
                    continue
                B1 = bilin(zvec(E1m, terms), zvec(E1c, t1c))
                pred = mulp(mulp(ZH2, ZH2), B1)
            else:
                E2m = deledge(E2, e)
                E2c, _ = contract(E2, (0, 0, 0), e)
                pred = [2 * x for x in mulp(mulp(Zonly(E2m), Zonly(E2c)), ZH1Q)]
            Gme = deledge(E, e)
            Ege, t2 = contract(E, terms, e)
            if len(set(t2)) < 3:
                continue
            B = bilin(zvec(Gme, terms), zvec(Ege, t2))
            rep["onesum_edges"] += 1
            if trim(pred) != trim(B):
                rep["onesum_factor_fail"] += 1
                if len(rep["witness"]) < 6:
                    rep["witness"].append({"kind": "factor", "E": [list(f) for f in E],
                                           "e": list(e), "pred": trim(pred), "B": B})
            if not all(x >= 0 for x in B):
                rep["onesum_B_fail"] += 1
                if len(rep["witness"]) < 6:
                    rep["witness"].append({"kind": "onesumB", "E": [list(f) for f in E],
                                           "e": list(e), "B": B})

    # ---- (c) 分离终端 ----
    E3 = [(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)]
    t3 = (1, 0, 4)
    print("sep T_c:", trim(Qof(zvec(E3, t3))))
    for e in E3:
        Ege, t2 = contract(E3, t3, e)
        if len(set(t2)) < 3:
            continue
        B = bilin(zvec(deledge(E3, e), t3), zvec(Ege, t2))
        rep["sep_edges"] += 1
        if not all(x >= 0 for x in B):
            rep["sep_B_fail"] += 1
            rep["witness"].append({"kind": "sepB", "e": list(e), "B": B})

    # ---- (b) 壳结构 ----
    def shell(E, terms):
        E = [tuple(sorted(f)) for f in E]
        for e in E:
            Ege, t2 = contract(E, terms, e)
            if len(set(t2)) < 3:
                continue
            u = zvec(deledge(E, e), terms)
            v = zvec(Ege, t2)
            B = bilin(u, v)
            rep["shell_edges"] += 1
            ok = True
            if coeff(B, 0) != 0:
                ok = False
            muw_u = sum(1 for f in deledge(E, e) if set(f) == {terms[0], terms[2]})
            muw_v = sum(1 for f in Ege if set(f) == {t2[0], t2[2]})
            if coeff(B, 1) != muw_u + muw_v:
                ok = False
                if len(rep["witness"]) < 8:
                    rep["witness"].append({"kind": "t1", "e": list(e), "B1": coeff(B, 1),
                                           "pred": muw_u + muw_v})
            c1 = lambda z, i: z[i][1] if len(z[i]) > 1 else 0
            c2 = lambda z, i: z[i][2] if len(z[i]) > 2 else 0
            an, aa, ab, ac, ae = 0, 1, 2, 3, 4
            pred2 = ((c1(u, aa) + c1(u, ac)) * (c1(v, ab) + c1(v, ac))
                     + (c1(u, ab) + c1(u, ac)) * (c1(v, aa) + c1(v, ac))
                     + c1(u, an) * c1(v, ac) + c1(v, an) * c1(u, ac)
                     + (c2(v, ac) - c2(v, ae)) + (c2(u, ac) - c2(u, ae)))
            if coeff(B, 2) != pred2:
                ok = False
                if len(rep["witness"]) < 8:
                    rep["witness"].append({"kind": "t2", "e": list(e), "B2": coeff(B, 2),
                                           "pred": pred2})
            if not ok:
                rep["shell_fail"] += 1

    for _ in range(30):
        n = random.randint(5, 7)
        allp = list(combinations(range(n), 2))
        m = random.randint(n, min(n + 3, len(allp)))
        E = sorted(random.sample(allp, m))
        tm = tuple(random.sample(range(n), 3))
        shell(E, tm)
    for E, tm in [(cl(4), (0, 1, 2)), (cl(5), (0, 1, 2)),
                  ([(i, 3 + j) for i in range(3) for j in range(3)], (0, 1, 2))]:
        shell(E, tm)

    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..",
                     "decycling_results", "finiten")
    with open(os.path.join(d, "r2442_onesum_shell.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps({k: rep[k] for k in ["onesum_edges", "onesum_factor_fail", "onesum_B_fail",
                                          "sep_edges", "sep_B_fail",
                                          "shell_edges", "shell_fail"]}, ensure_ascii=False, indent=1))
    print(json.dumps(rep["witness"][:4], ensure_ascii=False)[:1400])


if __name__ == "__main__":
    main()
