# -*- coding: utf-8 -*-
"""R1244 附 2：R1232(c) 最小实例的 (CTP) 层分解精确复算（独立实现）。

R = 路 v0-v-a-b-vm（边 0-1,1-2,2-3,3-4）；耳 P = v0-x-vm（边 0-5=e1、5-4=e2）；
G = C6；终端对 (u,v)=(x,v)=(5,1) 与 (a,b)=(2,3)。全部边权 = t（符号精确）。

按 R1229(a) 层分解：Δ(G) = Σ_S Δ_S + CT，S ⊆ {e1,e2}；层量 x_S = t^{|S|}·Z^{[S]}_{¬X}（商图语义）：
  S=∅：x 孤立 ⇒ ¬X 恒真；w_∅ = y_∅（BAD ⟺ ¬Y）。
  S={e1}：x~z ⟺ v0~z；S={e2}：x~z ⟺ vm~z。
  S={e1,e2}：仅取 F_R 中 v0≁vm（否则成环，排除）；x 合并 C_{v0}∪C_{vm}。
输出 Δ_S 与 CT = Δ(C6) − Σ_S Δ_S，并与文档 R1233(a) 的声称对表。"""
import sympy as sp

t = sp.symbols("t")
z = sp.symbols("z")
n = 6
R = [(0, 1), (1, 2), (2, 3), (3, 4)]
e1, e2 = (0, 5), (5, 4)
u, v, a, b = 5, 1, 2, 3  # x, v, a, b


def find(par, x):
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x


def forests_of(edges, extra_mask_edges=None):
    """枚举给定边表（+ 可选附加边）的森林；返回 (F 的连通关系函数, 权重指数)。"""
    pass


def layer_sums(S_edges):
    """返回该层 (x,y,z,w) 四量之和（全部连通性在 F = F_R ∪ S 上判定；层排除照 R1229）。"""
    xsum = ysum = zsum = wsum = sp.Integer(0)
    for mask in range(1 << len(R)):
        ch = [R[i] for i in range(len(R)) if (mask >> i) & 1]
        par = list(range(n))
        ok = True
        for (p_, q_) in ch:
            rp, rq = find(par, p_), find(par, q_)
            if rp == rq:
                ok = False
                break
            par[rq] = rp
        if not ok:
            continue
        # 层排除：S 为全路段且 v0~vm（否则 F 成环）
        if set(S_edges) == {e1, e2} and find(par, 0) == find(par, 4):
            continue
        # 在 F = F_R ∪ S 上继续并查（耳边加入；x 为新顶点）
        for (p_, q_) in S_edges:
            rp, rq = find(par, p_), find(par, q_)
            if rp != rq:
                par[rq] = rp
        wt = t ** (len(ch) + len(S_edges))
        fu = find(par, u)   # x 所在分量
        fv, fa, fb = find(par, v), find(par, a), find(par, b)
        X = (fu == fv)
        Y = (fa == fb)
        zsum += wt
        if not X:
            xsum += wt
        if not Y:
            ysum += wt
        if (not X) and (not Y):
            cross = ((fa == fu) and (fb == fv)) or ((fa == fv) and (fb == fu))
            if not cross:
                wsum += wt
    return sp.expand(xsum), sp.expand(ysum), sp.expand(zsum), sp.expand(wsum)


def main():
    layers = [(), (e1,), (e2,), (e1, e2)]
    tot = sp.Integer(0)
    Sx = Sy = Sz = Sw = sp.Integer(0)
    for S in layers:
        x, y, zz, w = layer_sums(list(S))
        dS = sp.expand(x * y - zz * w)
        tot += dS
        Sx += x; Sy += y; Sz += zz; Sw += w
        print(f"S={S}: Δ_S = {sp.factor(dS)}")
    # 一致性门：层和必须等于 C6 上的直接量
    Z = sp.expand((1 + t) ** 6 - t ** 6)
    Znx = sp.expand(1 + 6 * t + 14 * t ** 2 + 16 * t ** 3 + 8 * t ** 4)
    Zny = sp.expand((1 + t) ** 5 - t ** 5)
    Zbad = sp.expand(1 + 5 * t + 9 * t ** 2 + 6 * t ** 3)
    print("门：Σx=Z_{¬X}?", sp.expand(Sx - Znx) == 0, "| Σy=Z_{¬Y}?", sp.expand(Sy - Zny) == 0,
          "| Σz=Z?", sp.expand(Sz - Z) == 0, "| Σw=Z_BAD?", sp.expand(Sw - Zbad) == 0)
    # Δ(G) = 直接 C6 复算（与前两处独立实现一致）
    Delta_G = sp.expand(t ** 3 * (1 + t) ** 3 * (1 + 2 * t) ** 2)
    CT = sp.expand(Delta_G - tot)
    print("Δ(C6) =", sp.factor(Delta_G))
    print("Σ_S Δ_S =", sp.factor(tot))
    print("CT = Δ(G) − Σ_S Δ_S =", sp.factor(CT))
    print("CT at t=1,2,3:", [CT.subs(t, tt) for tt in (1, 2, 3)])
    print("CT ≥ 0 系数级：", all(c >= 0 for c in sp.Poly(CT, t).all_coeffs()))
    # 文档声称对表
    doc = sp.expand(t ** 3 + 7 * t ** 4 + 20 * t ** 5 + 31 * t ** 6 + 30 * t ** 7 + 20 * t ** 8 + 8 * t ** 9)
    print("文档声称 Δ(C6) − t^8(1+t)^2 =", sp.factor(doc - t ** 8 * (1 + t) ** 2))
    print("正确 Δ(C6) − t^8(1+t)^2 =", sp.factor(Delta_G - t ** 8 * (1 + t) ** 2),
          " 值 t=3:", (Delta_G - t ** 8 * (1 + t) ** 2).subs(t, 3))


if __name__ == "__main__":
    main()