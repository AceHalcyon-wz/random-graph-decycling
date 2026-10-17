# -*- coding: utf-8 -*-
"""R1244 附：争议实例的暴力仲裁（sympy 多项式，逐森林分类，独立于划分 DP 实现）。

对给定 (顶点数, 边表, 终端四元组, 新边 g)，逐子集枚举森林并分类：
  X=[u~v]、Y=[a~b]、cross=D∧[(a~u∧b~v)∨(a~v∧b~u)]、BAD=D∧¬cross（D=¬X∧¬Y）。
所有其它边权 = t（符号），新边 g 权 = w。输出 Δ(w) = Z_{¬X}Z_{¬Y} − Z_BAD·Z 的
(Δ_0, B, Δ_1) 系数（关于 w）。"""
import sympy as sp

t, w = sp.symbols("t w")


def dsu_find(par, x):
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x


def main():
    cases = {
        # (n, H 边表, (u,v), (a,b), g)
        "G1_C4interleaved": (4, [(0, 1), (1, 3), (3, 2), (2, 0)], (0, 3), (1, 2), None),
        "G2_path_g02": (4, [(0, 1), (1, 2), (2, 3)], (0, 3), (1, 2), (0, 2)),
        "G3_path_g13": (4, [(0, 1), (1, 2), (2, 3)], (0, 3), (1, 2), (1, 3)),
        "G4_C4_diag": (4, [(0, 1), (1, 2), (2, 3), (3, 0)], (0, 1), (2, 3), (0, 2)),
        "G5_C6": (6, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)], (5, 1), (2, 3), None),
        "G6_path5_g02": (5, [(0, 1), (1, 2), (2, 3), (3, 4)], (0, 4), (1, 2), (0, 2)),
    }
    for name, (n, edges, (u, v), (a, b), g) in cases.items():
        all_edges = list(edges) + ([g] if g is not None else [])
        m = len(all_edges)
        weight_of = [t] * len(edges) + ([w] if g is not None else [])
        Z = sp.Integer(0)
        Znx = sp.Integer(0)
        Zny = sp.Integer(0)
        Zbad = sp.Integer(0)
        cnt = 0
        for mask in range(1 << m):
            chosen = [all_edges[i] for i in range(m) if (mask >> i) & 1]
            par = list(range(n))
            ok = True
            for (x, y) in chosen:
                rx, ry = dsu_find(par, x), dsu_find(par, y)
                if rx == ry:
                    ok = False
                    break
                par[ry] = rx
            if not ok:
                continue
            cnt += 1
            wt = sp.Integer(1)
            for i in range(m):
                if (mask >> i) & 1:
                    wt *= weight_of[i]
            fu, fv, fa, fb = (dsu_find(par, z) for z in (u, v, a, b))
            X = (fu == fv)
            Y = (fa == fb)
            Z += wt
            if not X:
                Znx += wt
            if not Y:
                Zny += wt
            if (not X) and (not Y):
                cross = ((fa == fu) and (fb == fv)) or ((fa == fv) and (fb == fu))
                if not cross:
                    Zbad += wt
        Delta = sp.expand(Znx * Zny - Zbad * Z)
        poly = sp.Poly(Delta, w)
        d0 = poly.coeff_monomial(1)
        B = poly.coeff_monomial(w)
        d1 = poly.coeff_monomial(w ** 2)
        print(f"{name}: #forests={cnt}")
        print(f"  Delta0 = {sp.factor(d0)}")
        print(f"  B      = {sp.factor(B)}")
        print(f"  Delta1 = {sp.factor(d1)}")
        print(f"  N(t)   = {sp.factor(Delta.subs(w, 0)) if g is not None else sp.factor(Delta)}")


if __name__ == "__main__":
    main()