# -*- coding: utf-8 -*-
"""R2448 文档更新."""
import io
import os
import shutil

DOC = r"d:\Users\15272\Desktop\AI4MATH\随机图去环数.md"
BAK = r"d:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_20261121_pre-R2448.md"
src = io.open(DOC, "r", encoding="utf-8", newline="").read()
n0 = src.count("\n") + (0 if src.endswith("\n") else 1)
b0 = len(src.encode("utf-8"))
os.makedirs(os.path.dirname(BAK), exist_ok=True)
shutil.copy2(DOC, BAK)
assert os.path.exists(BAK)

anchor = "exact=$(\\Delta\\text{行},\\Delta B)=(+12,+4254)$"
assert src.count(anchor) == 1

R = r"""[R2448-A]
object=桶级 $\tau$ 的无权化改述 $\tau=2(A-B)$、last-crossing 映射的有效性与泄漏定量；状态 PROVED 加 COMPUTATIONALLY_VERIFIED 加 GAP
exact=(i) 无权化改述（PROVED）：令 $v_{uv}(P),v_{vw}(P)\in\{0,1\}$ 为类 $P$ 中 $u\sim v$、$v\sim w$ 的指示，则由 $z^{\top}\Phi z=2(Z_AZ_B-Z_1Z)$ 的对称极化逐项展开得 $\Phi_{PQ}=(1-v_{uv}(P))(1-v_{vw}(Q))+(1-v_{uv}(Q))(1-v_{vw}(P))-\mathbf1[P=n]-\mathbf1[Q=n]$。对分裂集 $\mathrm{Sp}(\alpha)=\{(F,G):F\uplus G=\alpha,\ F,G\ \text{森林}\}$ 置 $A_\alpha=\#\{u\nsim_Fv,\ v\nsim_Gw\}$、$B_\alpha=\#\{\mathrm{cl}(F)=n\}$；交换对合 $(F,G)\mapsto(G,F)$ 使两个对称项相等、两个 $n$-项相等，故 $\tau_\alpha=2(A_\alpha-B_\alpha)$，于是 $\mathcal K\iff\forall\alpha:A_\alpha\ge B_\alpha$——目标由带号加权计数变为两个显式分裂族的纯计数比较。
exact=(ii) last-crossing 引理（PROVED）：设 $\mathrm{cl}(F)=n$ 且 $v\sim_Gw$；取 $G$ 的唯一 $v$–$w$ 路上最后一条跨入 $F$-分量 $C_w$ 的边 $h=(p_j,p_{j+1})$（$p_{j+1}\in C_w$、$p_j\notin C_w$；存在性由 $p_0=v\in C_v\ne C_w$ 保证），则 $F+h$ 是森林（合并两个不同分量、不成圈）、$u\nsim_{F+h}v$（被合并的分量对为 $\{C_{p_j},C_w\}$，永不为 $\{C_u,C_v\}$）、$G-h$ 是森林且 $v\nsim_{G-h}w$（$h$ 落在唯一路上）。故 $\psi:(F,G)\mapsto(F+h,G-h)$ 是 $B_\alpha\setminus A_\alpha\to A_\alpha$ 的良定义映射。
exact=(iii) 泄漏（新、定量）：$\psi$ 的像可重新落回 $B_\alpha$——当 $p_j\notin C_u\cup C_v$ 时 $\mathrm{cl}(F+h)=n$；1028 图 / 418794 桶上 185822 个硬例中泄漏 19449（$10.47\%$）。故单靠 last-crossing 不足，残余义务精确为：(a) 选边规则须使 $p_j\in C_u\cup C_v$（跨入边触及终端的两个分量之一），(b) 该规则下 $\psi$ 在 $B_\alpha\setminus A_\alpha$ 上单射。
exact=(iv) 迁移与对照：本条把 R2313-A 的 last-crossing 技术从 Kahn 星形设定搬到 $T_{\rm c}$ 的桶级设定；对照点是 R2313-A 的余域按总度分级、像不可能与原像碰撞，而桶无分级——泄漏正是无分级的代价，与 R2373-A 的「恒等加单边交换非单射」同源。
exact=(v) 门（COMPUTATIONALLY_VERIFIED）：$\tau=2(A-B)$ 在 418794 桶零失配；$\psi$ 有效性 185822/185822 零失败；泄漏计数 19449。脚本 research/r2448/AB_lastcross.py 与 decycling_results/finiten/r2448_AB_lastcross.json。
exact=(vi) 适用与残余：$A_\alpha\ge B_\alpha$ 未证（即 $\mathcal K$ 与 $T_{\rm c}\in\mathbb N[x_e]$ 未证），故 $(L)$／P1a 未证；$\psi$ 的有效性不依赖 $\alpha$ 的结构，对一切桶可用。
exact=$(\Delta\text{行},\Delta B)=(+%d,+%d)$"""
src = src.replace(anchor, anchor + "\n" + R, 1)

old = "exact=最新 R = R2447-A。"
assert src.count(old) == 1
src = src.replace(old, "exact=最新 R = R2448-A。", 1)

old2 = "exact=下一动作：① 证非森林 $\\alpha$ 的 $\\tau_\\alpha\\ge0$（R2447-A(i)(iii) 已把 $\\mathcal K$ 化为该桶级不等式，(ii) 把负值域压到 $\\mathrm{cl}(\\alpha)=e$）；"
new2 = "exact=下一动作：① 证 $A_\\alpha\\ge B_\\alpha$（R2448-A(i) 已把 $\\mathcal K$ 化为该纯计数比较；(ii) 给良定义 last-crossing 映射，(iii) 把残余精确到「选边触及 $C_u\\cup C_v$ 加单射」）；"
assert src.count(old2) == 1
src = src.replace(old2, new2, 1)

old3 = "exact=已证／已否：R2447-A 给桶级精确分解"
new3 = "exact=已证／已否：R2448-A 把桶级目标无权化为 $A_\\alpha\\ge B_\\alpha$ 并给 last-crossing 映射（$185822$ 硬例零失败、泄漏 $10.47\\%$）；R2447-A 给桶级精确分解"
assert src.count(old3) == 1
src = src.replace(old3, new3, 1)

q = "exact=队首（R2447-A 后）："
i = src.find(q)
assert i >= 0 and src.count(q) == 1
j = src.find("\n", i)
newq = ("exact=队首（R2448-A 后）：① 证 $A_\\alpha\\ge B_\\alpha$：在 last-crossing 映射（R2448-A(ii)）上加「选边触及 $C_u\\cup C_v$」规则消除 $10.47\\%$ 泄漏，再证其单射；"
        "② 把该映射局部化到含三终端的 2-连通块；③ 算 $\\Delta_{\\rm top}(7)$、证 $\\delta_{\\rm H}=o(n/\\log n)$；④ GAP-4／GAP-2 与三个未构造构件。"
        "禁止再用 $h$-向量非负性、单负块、ULC、低阶幂和加纯约束族、固定划分跨边单调性、coalescent 五类逐项非负、"
        "把 $s_0$ 当 $s_{\\min}$ 定标、按 $T_{\\rm c}$ 零点分类缩减定义域、掩码对桶键（D-377）。")
src = src[:i] + newq + src[j:]

n1 = src.count("\n") + (0 if src.endswith("\n") else 1)
b1 = len(src.encode("utf-8"))
dl, db = n1 - n0, b1 - b0
src = src.replace("exact=$(\\Delta\\text{行},\\Delta B)=(+0,+0)$",
                  "exact=$(\\Delta\\text{行},\\Delta B)=(+%d,+%d)$" % (dl, db), 1)
with io.open(DOC, "w", encoding="utf-8", newline="\n") as f:
    f.write(src)
txt = io.open(DOC, "r", encoding="utf-8", newline="").read()
assert "\r" not in txt and "\t" not in txt and "\u007c" not in txt
assert txt.count("$") % 2 == 0
print("delta_lines", dl, "delta_bytes", db, "total_lines", txt.count("\n") + 1)
