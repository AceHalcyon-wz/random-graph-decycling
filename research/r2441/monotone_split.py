# -*- coding: utf-8 -*-
"""
R2441: 加边单调性 (M) 的精确增量分解与两项拆分判别.

对象: 有限简单图 H (n 顶点), 三终端 u=0,v=1,w=2.
五类计数 z=(n,a,b,c,e):
  n = 全分离;  a = 仅 u~v;  b = 仅 v~w;  c = 仅 u~w;  e = 三终端全连通.
T_c(H) = Z_{u≁v} Z_{v≁w} - Z_1 Z = ab+ac+bc+c^2+cn-ne = Q(z)  (两个独立引擎对撞).

对非边 g=xy:
  Y_P = sum_{F forest of H, x≁y in F} t^{|F|} 1[ cl(F+g) = P ]
  z(H+g) = z(H) + t*Y
  ΔT := T_c(H+g) - T_c(H) = t*B + t^2*QY,  B := z^T Φ Y,  QY := Q(Y)
  Φ 为 Q 的矩阵: Q(z) = (1/2) z^T Φ z.

判别:
  (S1) B ⪰_coeff 0 ?
  (S2) QY ⪰_coeff 0 ?
  (S3) ΔT ⪰_coeff 0 ?   ((M) 本身)
所有算术为精确整数 (t 的多项式, 系数为 Python int).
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
CLASS_KEYS = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)]
IDX = {k: i for i, k in enumerate(CLASS_KEYS)}


def find(par, x):
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x


def poly_add(p, q):
    r = [0] * max(len(p), len(q))
    for i, a in enumerate(p):
        r[i] += a
    for i, b in enumerate(q):
        r[i] += b
    return r


def poly_mul(p, q):
    if not p or not q:
        return []
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a == 0:
            continue
        for j, b in enumerate(q):
            if b:
                r[i + j] += a * b
    return r


def poly_nonneg(p):
    return all(c >= 0 for c in p)


def poly_t(deg):
    """t^deg as poly"""
    return [1] + [0] * deg


def poly_shift(p, k):
    return [0] * k + list(p)


def trim(p):
    while p and p[-1] == 0:
        p.pop()
    return p


def class_bits(n, par, u=0, v=1, w=2):
    cu = find(par, u)
    cv = find(par, v)
    cw = find(par, w)
    key = (1 if cu == cv else 0, 1 if cv == cw else 0, 1 if cu == cw else 0)
    return IDX[key]


def forest_data(n, edges, extra=None):
    """枚举全部边子集, 返回 [(mask, popcount, parent_list)] 仅对森林."""
    m = len(edges)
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
        if not ok:
            continue
        if extra is not None:
            x, y = extra
            if find(par, x) == find(par, y):
                continue
            out.append((mask, pc, par))
        else:
            out.append((mask, pc, par))
    return out


def class_vector(n, edges, data=None):
    """z=(n,a,b,c,e) 为 t 多项式列表 (长度 = 最大度数+1)."""
    if data is None:
        data = forest_data(n, edges)
    maxdeg = 0
    for (_, pc, _) in data:
        maxdeg = max(maxdeg, pc)
    z = [[0] * (maxdeg + 1) for _ in range(5)]
    for (mask, pc, par) in data:
        z[class_bits(n, par)][pc] += 1
    for k in range(5):
        trim(z[k])
    return z


def Tc_direct(n, edges):
    """引擎 1: Z_{u≁v} Z_{v≁w} - Z_1 Z."""
    data = forest_data(n, edges)
    zv = [0] * (n + 1)
    z1 = [0] * (n + 1)
    zt = [0] * (n + 1)
    for (mask, pc, par) in data:
        zt[pc] += 1
        cu, cv, cw = find(par, 0), find(par, 1), find(par, 2)
        if cu != cv:
            zv[pc] += 1
        if cu != cv and cv != cw and cu != cw:
            z1[pc] += 1   # 类 n: 三终端两两分离 (即 Z_1)
    # Z_{v≁w}
    zw = [0] * (n + 1)
    for (mask, pc, par) in data:
        cv, cw = find(par, 1), find(par, 2)
        if cv != cw:
            zw[pc] += 1
    p1 = poly_mul(trim(zv), trim(zw))
    p2 = poly_mul(trim(z1), trim(zt))
    r = poly_add(p1, [-c for c in p2])
    return trim(r), trim(zt), trim(z1)


def Q_of(z):
    n, a, b, c, e = z
    t1 = poly_mul(a, b)
    t2 = poly_mul(a, c)
    t3 = poly_mul(b, c)
    t4 = poly_mul(c, c)
    t5 = poly_mul(c, n)
    t6 = poly_mul(n, e)
    r = poly_add(poly_add(poly_add(t1, t2), poly_add(t3, t4)), poly_add(t5, [-x for x in t6]))
    return trim(r)


def bilin(z, Y):
    """B = z^T Φ Y"""
    r = []
    for i in range(5):
        for j in range(5):
            coef = PHI[i][j]
            if coef == 0 or not z[i] or not Y[j]:
                continue
            p = poly_mul(z[i], Y[j])
            if coef != 1:
                p = [coef * x for x in p]
            r = poly_add(r, p)
    return trim(r)


def merge_vector(n, edges, xy, data=None):
    """Y_P = sum_{F x≁y} t^{|F|} 1[cl(F+xy)=P]."""
    if data is None:
        data = forest_data(n, edges)
    maxdeg = 0
    for (_, pc, _) in data:
        maxdeg = max(maxdeg, pc)
    Y = [[0] * (maxdeg + 1) for _ in range(5)]
    x, y = xy
    for (mask, pc, par) in data:
        if find(par, x) == find(par, y):
            continue
        # 复制并合并
        p2 = list(par)
        rx, ry = find(p2, x), find(p2, y)
        p2[rx] = ry
        Y[class_bits(n, p2)][pc] += 1
    for k in range(5):
        trim(Y[k])
    return Y


def coprimes(p, q):
    """转成 iterable of (deg, coef) 比较用"""
    return tuple(p)


def analyze(n, edges, triple, report):
    u, v, w = triple
    data = forest_data(n, edges)
    z = class_vector(n, edges, data)
    oklocal = True
    # 若三终端不是 0,1,2 则重算: 用重标号
    if (u, v, w) != (0, 1, 2):
        mp = {u: 0, v: 1, w: 2}
        nxt = 3
        for t in range(n):
            if t not in mp:
                mp[t] = nxt
                nxt += 1
        e2 = [(mp[x], mp[y]) for (x, y) in edges]
        data = forest_data(n, e2)
        z = class_vector(n, e2, data)
        edges_loc = e2
    else:
        edges_loc = edges
    q = Q_of(z)
    tdir, Zt, Z1 = Tc_direct(n, edges_loc)
    if coprimes(q, tdir) != coprimes(tdir, q):
        report["engine_mismatch"].append({"n": n, "edges": edges_loc, "Q": q, "direct": tdir})
        return
    Eset = set(tuple(sorted(e)) for e in edges_loc)
    allpairs = [tuple(sorted(p)) for p in combinations(range(n), 2)]
    report["instances"] += 1
    for g in allpairs:
        if g in Eset:
            continue
        Y = merge_vector(n, edges_loc, g, data)
        B = bilin(z, Y)
        QY = Q_of(Y)
        # 预测 ΔT
        pred = poly_add(poly_shift(B, 1), poly_shift(QY, 2))
        # 直接: T_c(H+g)
        Eg = edges_loc + [g]
        tg, _, _ = Tc_direct(n, Eg)
        AT = poly_add(tg, [-c for c in q])
        if trim(list(pred)) != trim(list(AT)):
            report["delta_mismatch"].append({"n": n, "edges": edges_loc, "g": list(g),
                                             "pred": trim(list(pred)), "direct": trim(list(AT))})
            continue
        report["pairs"] += 1
        if not poly_nonneg(B):
            report["B_fail"] += 1
            if len(report["B_witness"]) < 12:
                report["B_witness"].append({"n": n, "edges": edges_loc, "g": list(g),
                                            "B": trim(list(B)), "QY": trim(list(QY)),
                                            "dT": trim(list(AT))})
        if not poly_nonneg(QY):
            report["QY_fail"] += 1
            if len(report["QY_witness"]) < 12:
                report["QY_witness"].append({"n": n, "edges": edges_loc, "g": list(g),
                                             "QY": trim(list(QY)), "B": trim(list(B)),
                                             "dT": trim(list(AT))})
        if not poly_nonneg(AT):
            report["M_fail"] += 1
            if len(report["M_witness"]) < 12:
                report["M_witness"].append({"n": n, "edges": edges_loc, "g": list(g),
                                            "dT": trim(list(AT)), "B": trim(list(B)), "QY": trim(list(QY))})
        # 记录 max |neg| 余量信息
        report["neg_deg_profile"]["B"].append(sum(1 for c in B if c < 0))
        report["neg_deg_profile"]["QY"].append(sum(1 for c in QY if c < 0))


def main():
    random.seed(20261121)
    report = {
        "instances": 0, "pairs": 0,
        "B_fail": 0, "QY_fail": 0, "M_fail": 0,
        "B_witness": [], "QY_witness": [], "M_witness": [],
        "engine_mismatch": [], "delta_mismatch": [],
        "neg_deg_profile": {"B": [], "QY": []},
        "scope": {},
    }
    # n=4 全部标号图
    n = 4
    allp = list(combinations(range(n), 2))
    cnt = 0
    for mask in range(1 << len(allp)):
        edges = [allp[i] for i in range(len(allp)) if (mask >> i) & 1]
        for triple in combinations(range(n), 3):
            analyze(n, edges, triple, report)
            cnt += 1
    report["scope"]["n4_labeled_pairs"] = cnt
    # n=5 随机图
    for trial in range(60):
        n = 5
        allp = list(combinations(range(n), 2))
        m = random.randint(3, 9)
        edges = sorted(random.sample(allp, m))
        for triple in combinations(range(n), 3):
            analyze(n, edges, triple, report)
    # n=6,7 随机
    for n, trials, mlo, mhi in [(6, 30, 5, 11), (7, 20, 6, 12)]:
        allp = list(combinations(range(n), 2))
        for _ in range(trials):
            m = random.randint(mlo, min(mhi, len(allp)))
            edges = sorted(random.sample(allp, m))
            for triple in list(combinations(range(n), 3))[:6]:
                analyze(n, edges, triple, report)
    # 具名图
    named = {}
    named["K4"] = (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])
    named["K5"] = (5, list(combinations(range(5), 2)))
    named["C5"] = (5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)])
    named["C6"] = (6, [(i, (i + 1) % 6) for i in range(6)])
    named["W4"] = (5, [(0, 1), (1, 2), (2, 3), (3, 0)] + [(4, i) for i in range(4)])
    named["Theta222"] = (6, [(0, 1), (0, 3), (1, 2), (2, 3), (0, 5), (4, 5), (3, 4)])
    named["K33"] = (6, [(i, 3 + j) for i in range(3) for j in range(3)])
    named["P"] = (10, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (5, 7), (7, 9), (9, 6), (6, 8), (8, 5),
                       (0, 5), (1, 6), (2, 7), (3, 8), (4, 9)])
    for nm, (n, edges) in named.items():
        for triple in list(combinations(range(n), 3))[:8]:
            analyze(n, edges, triple, report)
    # 汇总
    out = dict(report)
    out["neg_deg_profile"] = {
        k: {"count": len(v), "nonzero": sum(1 for x in v if x > 0), "max": (max(v) if v else 0)}
        for k, v in report["neg_deg_profile"].items()
    }
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..",
                     "decycling_results", "finiten")
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "r2441_monotone_split.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print(json.dumps({k: out[k] for k in
                      ["instances", "pairs", "B_fail", "QY_fail", "M_fail",
                       "engine_mismatch", "delta_mismatch", "neg_deg_profile", "scope"]},
                     ensure_ascii=False, indent=1))
    print("B witnesses:", json.dumps(out["B_witness"][:3], ensure_ascii=False))
    print("QY witnesses:", json.dumps(out["QY_witness"][:3], ensure_ascii=False))


if __name__ == "__main__":
    main()
