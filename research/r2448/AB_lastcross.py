# -*- coding: utf-8 -*-
"""R2448: 桶级 tau 的无权化改述 tau = 2(A-B) 与 last-crossing 映射的有效性/纤维核对.
A_alpha = #{(F,G): F uplus G = alpha, u≁_F v, v≁_G w}
B_alpha = #{(F,G): F uplus G = alpha, cl(F) = n}
断言: tau_alpha = 2 (A_alpha - B_alpha).
映射 psi: 对 cl(F)=n 且 v~_G w 的分裂, 取 G 中 v-w 唯一路径上"最后一条跨入 C_w 的边" h,
        psi(F,G) = (F+h, G-h). 核对: F+h 森林, u≁_{F+h} v, G-h 森林, v≁_{G-h} w.
"""
import sys
import os
import json
import random
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "r2442"))
from onesum_shell import zvec, Qof, forests, find, PHI  # noqa

IDX = {(0, 0, 0): 0, (1, 0, 0): 1, (0, 1, 0): 2, (0, 0, 1): 3, (1, 1, 1): 4}


def cls_of(par, terms):
    u, v, w = terms
    cu, cv, cw = find(par, u), find(par, v), find(par, w)
    return IDX[(1 if cu == cv else 0, 1 if cv == cw else 0, 1 if cu == cw else 0)]


def comp_map(n, mask, edges):
    par = list(range(n))
    for i in range(len(edges)):
        if (mask >> i) & 1:
            x, y = edges[i]
            rx, ry = find(par, x), find(par, y)
            if rx != ry:
                par[rx] = ry
    return [find(par, t) for t in range(n)]


def main():
    random.seed(20261207)
    rep = {"graphs": 0, "buckets": 0, "tau_fail": 0, "psi_cases": 0, "psi_invalid": 0,
           "hard_cases": 0, "inj_hard": 0, "collisions": 0, "image_in_B": 0, "wit": []}
    cases = []
    n = 5
    allp = list(combinations(range(n), 2))
    for mask in range(1 << len(allp)):
        E = [allp[i] for i in range(len(allp)) if (mask >> i) & 1]
        if len(E) <= 7:
            cases.append((E, (0, 1, 2)))
    for _ in range(60):
        n2 = random.randint(5, 6)
        ap = list(combinations(range(n2), 2))
        m = random.randint(3, min(len(ap), 8))
        cases.append((sorted(random.sample(ap, m)), tuple(random.sample(range(n2), 3))))

    for E0, tm in cases:
        E = [tuple(sorted(f)) for f in E0]
        n = max([max(f) for f in E] + list(tm)) + 1
        m = len(E)
        fs = forests(E, n)
        u_, v_, w_ = tm
        # 按桶聚合 A, B, tau
        agg = {}
        for (m1, pc1, p1) in fs:
            c1 = cls_of(p1, tm)
            for (m2, pc2, p2) in fs:
                c2 = cls_of(p2, tm)
                key = 0
                for i in range(m):
                    key = key * 3 + (((m1 >> i) & 1) + ((m2 >> i) & 1))
                d = agg.setdefault(key, {"A": 0, "B": 0, "tau": 0})
                # A: u≁_F v and v≁_G w
                uv_ok = find(p1, u_) != find(p1, v_)
                vw_ok = find(p2, v_) != find(p2, w_)
                if uv_ok and vw_ok:
                    d["A"] += 1
                if c1 == 0:
                    d["B"] += 1
                d["tau"] += PHI[c1][c2]
        rep["graphs"] += 1
        for key, d in agg.items():
            rep["buckets"] += 1
            if d["tau"] != 2 * (d["A"] - d["B"]):
                rep["tau_fail"] += 1
                if len(rep["wit"]) < 5:
                    rep["wit"].append({"kind": "tau", "E": [list(f) for f in E],
                                       "tm": list(tm), "d": d})
        # psi 有效性: 仅在 cl(F)=n 且 v~_G w 的分裂上核对
        for (m1, pc1, p1) in fs:
            if cls_of(p1, tm) != 0:
                continue
            for (m2, pc2, p2) in fs:
                key = 0
                for i in range(m):
                    key = key * 3 + (((m1 >> i) & 1) + ((m2 >> i) & 1))
                if find(p2, v_) == find(p2, w_):
                    rep["hard_cases"] += 1
                    # G 中 v-w 唯一路径
                    # 构建 G 的邻接 (mask m2)
                    adj = {t: [] for t in range(n)}
                    for i in range(m):
                        if (m2 >> i) & 1:
                            x, y = E[i]
                            adj[x].append((y, i))
                            adj[y].append((x, i))
                    # BFS v->w
                    par = {v_: None}
                    stack = [v_]
                    while stack:
                        x = stack.pop()
                        for (y, i) in adj[x]:
                            if y not in par:
                                par[y] = (x, i)
                                stack.append(y)
                    if w_ not in par:
                        continue
                    path = []
                    cur = w_
                    while par[cur] is not None:
                        px, pi = par[cur]
                        path.append((px, cur, pi))
                        cur = px
                    path.reverse()  # v ... w
                    # F 的分量标号
                    cmF = comp_map(n, m1, E)
                    cw = cmF[w_]
                    # 取最后一条跨入 C_w 的边
                    h = None
                    for k in range(len(path) - 1, -1, -1):
                        px, py, pi = path[k]
                        if cmF[px] != cw and cmF[py] == cw:
                            h = (px, py, pi)
                            break
                    if h is None:
                        # 路径全在 C_w 内?
                        rep["psi_invalid"] += 1
                        continue
                    rep["psi_cases"] += 1
                    # 像
                    m1p = m1 | (1 << h[2])
                    m2p = m2 & ~(1 << h[2])
                    # 森林性
                    def ok(mask):
                        pp = list(range(n))
                        for i in range(m):
                            if (mask >> i) & 1:
                                x, y = E[i]
                                rx, ry = find(pp, x), find(pp, y)
                                if rx == ry:
                                    return None
                                pp[rx] = ry
                        return pp
                    p1p = ok(m1p)
                    p2p = ok(m2p)
                    good = (p1p is not None and p2p is not None
                            and find(p1p, u_) != find(p1p, v_)
                            and find(p2p, v_) != find(p2p, w_))
                    if good and cls_of(p1p, tm) == 0:
                        rep["image_in_B"] += 1
                    if not good:
                        rep["psi_invalid"] += 1
                        if len(rep["wit"]) < 8:
                            rep["wit"].append({"kind": "psi", "E": [list(f) for f in E],
                                               "tm": list(tm), "h": list(h)})
    d = os.path.join(HERE, "..", "..", "decycling_results", "finiten")
    with open(os.path.join(d, "r2448_AB_lastcross.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps({k: rep[k] for k in ["graphs", "buckets", "tau_fail", "psi_cases",
                                          "psi_invalid", "hard_cases"]}, ensure_ascii=False, indent=1))
    print(json.dumps(rep["wit"][:4], ensure_ascii=False)[:900])


if __name__ == "__main__":
    main()
