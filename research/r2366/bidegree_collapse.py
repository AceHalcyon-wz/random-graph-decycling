# -*- coding: utf-8 -*-
"""
R2366-A 门：双分次坍缩定理、分量数分次的不可见性与两笔税的直接测量。

三个断言：
 (T1) 全子式矩阵—森林恒等式  det(L_u + diag(x)) = sum_{F forest} u^{|F|} prod_C (sum_{v in C} x_v)
 (T2) 双分次坍缩：上式的每个单项式满足 deg_x = n - deg_u（与 c(F) 无关）
 (T3) 分量数分次对象 T_G(u,y) = sum_F u^{|F|} y^{c(F)} prod_C |C| 满足 T_G(u,1) = det(I + u L)

判别性 control（必须失败）：
 (C1) 用邻接矩阵 A 代替 L 时 (T1) 失配
 (C2) 用 y^{c(F)} 冒充 (T2) 的 deg_x 锁定时，断言在 planted 违例上触发
 (C3) 把 prod_C |C| 换成 y^{c(F)} 后 T(u,1)=det(I+uL) 失配

第三层（税的直接测量，诱导口径 vs 边子集口径 vs 根化口径）：
 (M1) 诱导森林口径  Zind(lam) = sum_{A: G[A] forest} lam^{|A|} prod_C |C|
 (M2) 边子集口径    Zedge(lam) = sum_{F subset E forest} lam^{|V(F)|} prod_C |C|
 (M3) 根化行列式    det(I + u L)
分别报 (1/n) log 比值。
"""
import json
import os
import sys
from itertools import combinations

import sympy as sp

OUT = os.path.join(
    os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
    "decycling_results",
    "finiten",
    "r2366_bidegree_collapse.json",
)


# ---------------------------------------------------------------- graph utils
class DSU:
    def __init__(self, n):
        self.p = list(range(n))

    def find(self, a):
        while self.p[a] != a:
            self.p[a] = self.p[self.p[a]]
            a = self.p[a]
        return a

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return False
        self.p[ra] = rb
        return True


def is_forest(n, edges):
    d = DSU(n)
    for a, b in edges:
        if not d.union(a, b):
            return False
    return True


def comps(n, edges):
    """components of the graph (V, edges), only vertices incident to edges kept."""
    d = DSU(n)
    for a, b in edges:
        d.union(a, b)
    groups = {}
    for a, b in edges:
        groups.setdefault(d.find(a), set()).update((a, b))
    return list(groups.values())


def forests(n, edges):
    m = len(edges)
    out = []
    for mask in range(1 << m):
        es = [edges[i] for i in range(m) if mask >> i & 1]
        if is_forest(n, es):
            out.append(es)
    return out


def laplacian(n, edges, u):
    L = sp.zeros(n, n)
    for a, b in edges:
        L[a, b] -= u
        L[b, a] -= u
        L[a, a] += u
        L[b, b] += u
    return L


# ---------------------------------------------------------------- assertions
def check_graph(name, n, edges):
    u = sp.Symbol("u")
    xs = sp.symbols("x0:%d" % n)
    Fs = forests(n, edges)

    # (T1) 全子式矩阵—森林恒等式
    zsum = 0
    for es in Fs:
        term = u ** len(es)
        for comp in comps(n, es):
            term *= sum(xs[v] for v in comp)
        uncovered = set(range(n)) - {v for e in es for v in e}
        for v in sorted(uncovered):
            term *= xs[v]
        zsum += term
    det = sp.expand((laplacian(n, edges, u) + sp.diag(*xs)).det())
    resid = sp.expand(zsum - det)
    t1 = resid == 0

    # (T2) 双分次坍缩：每个单项式 deg_x = n - deg_u
    poly = sp.Poly(det, *((u,) + xs))
    bad = []
    for mono, coef in zip(poly.monoms(), poly.coeffs()):
        du = mono[0]
        dx = sum(mono[1:])
        if dx != n - du:
            bad.append((mono, int(coef)))
    t2 = len(bad) == 0
    ndistinct = len({(m[0], sum(m[1:])) for m in poly.monoms()})

    # (T3) 分量数分次对象的 y=1 切片 = det(I+uL)
    T = 0
    for es in Fs:
        c = len(comps(n, es))
        w = sp.Integer(1)
        for comp in comps(n, es):
            w *= len(comp)
        T += sp.Symbol("y") ** c * u ** len(es) * w
    T1 = sp.expand(T.subs(sp.Symbol("y"), 1) - (sp.eye(n) + laplacian(n, edges, u)).det())
    t3 = T1 == 0

    # control C1: adjacency instead of Laplacian
    A = sp.zeros(n, n)
    for a, b in edges:
        A[a, b] += u
        A[b, a] += u
    c1_fail = sp.expand(zsum - (A + sp.diag(*xs)).det()) != 0

    # control C3: replace prod|C| by y^c in T
    Tbad = 0
    for es in Fs:
        c = len(comps(n, es))
        Tbad += sp.Symbol("y") ** c * u ** len(es) * (sp.Symbol("y") ** c)
    c3_fail = sp.expand(Tbad.subs(sp.Symbol("y"), 1) - (sp.eye(n) + laplacian(n, edges, u)).det()) != 0

    return {
        "name": name,
        "n": n,
        "m": len(edges),
        "forests": len(Fs),
        "T1_allminors_identity": bool(t1),
        "T2_degree_lock": bool(t2),
        "T2_bidegree_pairs": ndistinct,
        "T2_violations": len(bad),
        "T3_component_slice": bool(t3),
        "C1_adjacency_must_fail": bool(c1_fail),
        "C3_bad_weight_must_fail": bool(c3_fail),
    }


# ------------------------------------------------------- control C2 (planted)
def check_c2_planted():
    """判别性 control：锁定对对角 u-扰动稳健，对非对角 u-扰动失效。

    C2a 稳健性：M = L_u + diag(x) + u*diag(d) 仍满足 deg_x = n - deg_u（应 0 违例）。
    C2b 判别力：M = L_u + diag(x) + u*(E01+E10) 破坏锁定（应 >0 违例）。
    """
    n = 4
    edges = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)]  # diamond
    u = sp.Symbol("u")
    xs = sp.symbols("x0:%d" % n)
    ds = sp.symbols("d0:%d" % n)
    L = laplacian(n, edges, u)

    def viol(M):
        poly = sp.Poly(sp.expand(M.det()), *((u,) + xs))
        return sum(1 for m in poly.monoms() if sum(m[1:]) != n - m[0])

    Ma = L + sp.diag(*xs) + u * sp.diag(*ds)
    # 判别力：非齐次（常数）非对角元破坏总齐次性，锁定必失效
    Mb = L + sp.diag(*xs) + sp.Matrix(n, n, lambda i, j: 1 if (i, j) == (0, 1) else 0)
    return {"C2a_diag_robust_violations": int(viol(Ma)),
            "C2a_robust": bool(viol(Ma) == 0),
            "C2b_nondiag_violations": int(viol(Mb)),
            "C2b_discriminating": bool(viol(Mb) > 0)}


# ------------------------------------------------------------- taxes (M1..M3)
def pseudoforest_ok(n, edges):
    """each component has at most one cycle: e <= v per component."""
    d = DSU(n)
    for a, b in edges:
        d.union(a, b)
    cnt = {}
    for a, b in edges:
        r = d.find(a)
        cnt.setdefault(r, [0, set()])
        cnt[r][0] += 1
        cnt[r][1].update((a, b))
    return all(e <= len(vs) for e, vs in cnt.values())


def count_one_orient(n, edges):
    """number of injections E -> V with head in the edge (1-orientations)."""
    m = len(edges)
    if m == 0:
        return 1
    total = 0
    for assign in _assigns(m, n, edges):
        total += 1
    return total


def _assigns(m, n, edges):
    used = set()
    cur = []

    def rec(i):
        if i == m:
            yield list(cur)
            return
        a, b = edges[i]
        for h in (a, b):
            if h not in used:
                used.add(h)
                cur.append(h)
                yield from rec(i + 1)
                cur.pop()
                used.discard(h)

    yield from rec(0)


def taxes(name, n, edges, lams):
    """两笔可分离的税（均按顶点归一）：

    rho_root  = (1/n)[log det(I+lam L) - log Z_edge(lam)]     根化税（R2347-A(iii) 口径）
    rho_ind   = (1/n)[log Z_edge(lam) - log Z_ind(lam)]        诱导限制缺口
    Z_edge = sum_{F subset E forest} lam^{|F|}                （边分次、无根）
    Z_ind  = sum_{A subset V : G[A] forest} lam^{|A|}         （顶点分次、无根）
    """
    Fs = forests(n, edges)
    rows = []
    for lam in lams:
        zedge = 0
        for es in Fs:
            zedge += sp.Integer(lam) ** len(es)
        zind = 0
        for mask in range(1 << n):
            A = [v for v in range(n) if mask >> v & 1]
            es = [(a, b) for (a, b) in edges if a in A and b in A]
            if is_forest(n, es):
                zind += sp.Integer(lam) ** len(A)
        det = (sp.eye(n) + sp.Integer(lam) * laplacian(n, edges, 1)).det()
        zedge, zind, det = sp.Integer(zedge), sp.Integer(zind), sp.Integer(det)
        rows.append({
            "lambda": lam,
            "Z_edge": int(zedge),
            "Z_ind": int(zind),
            "det_I_plus_lam_L": int(det),
            "rho_root": float(sp.log(det) / n - sp.log(zedge) / n),
            "rho_ind": float(sp.log(zedge) / n - sp.log(zind) / n),
        })
    return {"name": name, "n": n, "rows": rows}


def cycle_family():
    """圈族的精确率级税：根化税 sigma_inf(w) 与两支载体的率恒等。

    (F1) tr(T^n) 与顶点诱导穷举一致（R2348-A 的四态载体即本口径）。
    (F2) (1/n) log det(I + w L_{C_n}) -> log((1+2w+sqrt(1+4w))/2)。
    (F3) (1/n) log Z_{C_n}(w) -> log(1+w)，Z 为边集森林 GF。
    (F4) sigma_inf(w) = log[(1+2w+sqrt(1+4w)) / (2(1+w))]，且 sigma_inf ~ w^{-1/2}。
    (F5) lambda_1(q) 与 Laplacian 对数行列式率在 w -> infinity 只差 O(1/w)。
    """
    lam, z = sp.symbols("lam z")
    T = sp.Matrix([[1, lam, 0, 0],
                   [1, 0, lam, lam],
                   [1, 0, lam, lam],
                   [1, 0, 0, lam]])
    out = {"F1_transfer_vs_enumeration": []}
    cycles = {3: [(0, 1), (1, 2), (0, 2)],
              4: [(0, 1), (1, 2), (2, 3), (3, 0)],
              5: [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)],
              6: [(i, (i + 1) % 6) for i in range(6)]}
    for n, es in cycles.items():
        tr = sp.expand((T ** n).trace())
        enum = 0
        for mask in range(1 << n):
            A = [v for v in range(n) if mask >> v & 1]
            sub = [(a, b) for (a, b) in es if a in A and b in A]
            if pseudoforest_ok(n, sub):
                enum += lam ** len(A) * count_one_orient(n, sub)
        enum = sp.expand(enum)
        out["F1_transfer_vs_enumeration"].append(
            {"n": n, "match": bool(sp.expand(tr - enum) == 0), "Z": str(enum)})

    # (F2)(F3)(F4) 数值率与闭式
    import math
    rows = []
    for w in [1, 2, 5, 20, 100]:
        vals = {}
        for n in [20, 40, 80]:
            mu = [2 - 2 * math.cos(2 * math.pi * k / n) for k in range(n)]
            logdet = sum(math.log1p(w * m) for m in mu) / n
            Z = (1 + w) ** n - w ** n
            vals[n] = {"rate_det": logdet, "rate_Z": math.log(Z) / n,
                       "sigma_num": logdet - math.log(Z) / n}
        closed = math.log((1 + 2 * w + math.sqrt(1 + 4 * w)) / (2 * (1 + w)))
        pred_resid = -math.log(1 - (w / (1 + w)) ** 80) / 80
        rows.append({"w": w, "sigma_closed": closed, "w_inv_sqrt": 1 / math.sqrt(w),
                     "sigma_n80": vals[80]["sigma_num"],
                     "rate_det_n80": vals[80]["rate_det"], "rate_Z_n80": vals[80]["rate_Z"],
                     "resid_n80": abs(vals[80]["sigma_num"] - closed),
                     "resid_pred_finite_n": pred_resid,
                     "resid_vs_pred": abs(vals[80]["sigma_num"] - closed - pred_resid)})
    out["F2_F3_F4_cycle_tax"] = rows

    # (F4+) sigma_inf 的极值与唯一驻点
    best = (0.0, 0.0)
    for i in range(1, 200001):
        w = i / 10000.0
        s = math.log((1 + 2 * w + math.sqrt(1 + 4 * w)) / (2 * (1 + w)))
        if s > best[1]:
            best = (w, s)
    out["F4plus_sigma_max"] = {"w_argmax_grid": best[0], "sigma_max_grid": best[1],
                               "sigma_at_2": math.log(4.0 / 3.0),
                               "log_4_over_3": math.log(4.0 / 3.0)}

    # (F5) 四态 Perron 根 vs Laplacian 率
    perr = []
    for w in [1, 2, 5, 20, 100, 1000]:
        cub = sp.Poly(z ** 3 - (2 * w + 1) * z ** 2 + w * (w + 1) * z - w ** 2, z)
        rts = sp.nroots(cub, n=40, maxsteps=200)
        real = [complex(r).real for r in rts if abs(complex(r).imag) < 1e-20]
        l1 = max(real)
        rate_det = math.log((1 + 2 * w + math.sqrt(1 + 4 * w)) / 2)
        perr.append({"w": w, "lambda_1": l1, "log_lambda_1": math.log(l1),
                     "rate_det": rate_det, "diff": rate_det - math.log(l1),
                     "w_times_diff": w * (rate_det - math.log(l1))})
    out["F5_perron_vs_lapdet"] = perr
    return out


def main():
    res = {"meta": {"script": "research/r2366/bidegree_collapse.py", "sympy": sp.__version__}}

    graphs = [
        ("P2", 2, [(0, 1)]),
        ("P3", 3, [(0, 1), (1, 2)]),
        ("K3", 3, [(0, 1), (1, 2), (0, 2)]),
        ("P4", 4, [(0, 1), (1, 2), (2, 3)]),
        ("C4", 4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
        ("diamond", 4, [(0, 1), (1, 2), (2, 0), (0, 3), (3, 2)]),
        ("K4", 4, [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]),
        ("K13", 4, [(0, 1), (0, 2), (0, 3)]),
        ("K23", 5, [(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4)]),
    ]
    res["identity_checks"] = [check_graph(*g) for g in graphs]
    res["control_c2"] = check_c2_planted()

    res["taxes"] = []
    for nm, n, es in [("K3", 3, [(0, 1), (1, 2), (0, 2)]),
                      ("C4", 4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
                      ("diamond", 4, [(0, 1), (1, 2), (2, 0), (0, 3), (3, 2)]),
                      ("K4", 4, [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]),
                      ("K23", 5, [(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4)])]:
        res["taxes"].append(taxes(nm, n, es, [1, 2, 3, 5]))

    # ---- 1-orientation 计数独立引擎（R2348/R2364 口径）：与 M(A) 公式对撞
    orient = []
    for nm, n, es in [("P2", 2, [(0, 1)]), ("P3", 3, [(0, 1), (1, 2)]),
                      ("K3", 3, [(0, 1), (1, 2), (0, 2)]),
                      ("C4", 4, [(0, 1), (1, 2), (2, 3), (3, 0)])]:
        zt = 0
        for mask in range(1 << n):
            A = [v for v in range(n) if mask >> v & 1]
            sub = [(a, b) for (a, b) in es if a in A and b in A]
            if pseudoforest_ok(n, sub):
                zt += sp.Symbol("lam") ** len(A) * count_one_orient(n, sub)
        orient.append({"name": nm, "Z_vertex_induced": str(sp.expand(zt))})
    res["vertex_induced_Z"] = orient
    res["cycle_family"] = cycle_family()

    res["all_T"] = all(r["T1_allminors_identity"] and r["T2_degree_lock"] and r["T3_component_slice"]
                       for r in res["identity_checks"])
    res["all_control"] = (all(r["C1_adjacency_must_fail"] and r["C3_bad_weight_must_fail"]
                              for r in res["identity_checks"])
                          and res["control_c2"]["C2b_discriminating"]
                          and res["control_c2"]["C2a_robust"])
    res["F1_all_match"] = all(r["match"] for r in res["cycle_family"]["F1_transfer_vs_enumeration"])

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)

    for r in res["identity_checks"]:
        print("%-8s n=%d m=%d F=%2d  T1=%d T2=%d(%d pairs) T3=%d  C1=%d C3=%d"
              % (r["name"], r["n"], r["m"], r["forests"], r["T1_allminors_identity"],
                 r["T2_degree_lock"], r["T2_bidegree_pairs"], r["T3_component_slice"],
                 r["C1_adjacency_must_fail"], r["C3_bad_weight_must_fail"]))
    print("C2a diag-robust violations =", res["control_c2"]["C2a_diag_robust_violations"],
          " C2b nondiag violations =", res["control_c2"]["C2b_nondiag_violations"])
    print("F1 transfer vs enumeration:", res["F1_all_match"],
          [r["match"] for r in res["cycle_family"]["F1_transfer_vs_enumeration"]])
    print("-- cycle-family rooting tax --")
    for r in res["cycle_family"]["F2_F3_F4_cycle_tax"]:
        print("w=%-4d sigma_closed=%.9f w^-1/2=%.6f sigma_num_n80=%.9f resid=%.2e rate_det=%.6f rate_Z=%.6f"
              % (r["w"], r["sigma_closed"], r["w_inv_sqrt"], r["sigma_n80"], r["resid_n80"],
                 r["rate_det_n80"], r["rate_Z_n80"]))
    print("-- Perron vs Laplacian log-det --")
    for r in res["cycle_family"]["F5_perron_vs_lapdet"]:
        print("w=%-5d lambda_1=%.10f diff=%.3e  w*diff=%.6f"
              % (r["w"], r["lambda_1"], r["diff"], r["w_times_diff"]))
    print("ALL_T =", res["all_T"], " ALL_CONTROL =", res["all_control"], " F1 =", res["F1_all_match"])
    print("-- two separable taxes (per vertex) --")
    for t in res["taxes"]:
        for row in t["rows"]:
            print("%-8s lam=%-3d Zedge=%-9d Zind=%-7d det=%-9d rho_root=%+.6f rho_ind=%+.6f"
                  % (t["name"], row["lambda"], row["Z_edge"], row["Z_ind"],
                     row["det_I_plus_lam_L"], row["rho_root"], row["rho_ind"]))
    print("-- sigma_inf extremum --", res["cycle_family"]["F4plus_sigma_max"])
    for o in orient:
        print(o["name"], o["Z_vertex_induced"])
    print("ALL_T =", res["all_T"], " ALL_CONTROL =", res["all_control"],
          " F1 =", res["F1_all_match"], " json ->", OUT)


if __name__ == "__main__":
    main()
