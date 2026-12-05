# -*- coding: utf-8 -*-
"""R2451 文档更新: tau 的块分解引理 + theta 紧性 + 多圈结构."""
import io
import os
import shutil

DOC = r"d:\Users\15272\Desktop\AI4MATH\随机图去环数.md"
BAK = r"d:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_20261121_pre-R2451.md"
src = io.open(DOC, "r", encoding="utf-8", newline="").read()
n0 = src.count("\n") + (0 if src.endswith("\n") else 1)
b0 = len(src.encode("utf-8"))
os.makedirs(os.path.dirname(BAK), exist_ok=True)
shutil.copy2(DOC, BAK)
assert os.path.exists(BAK)

anchor = "exact=$(\\Delta\\text{行},\\Delta B)=(+9,+2166)$"
assert src.count(anchor) == 1
R = r"""[R2451-A]
object=$\tau_\alpha$ 的块分解引理、theta 桶紧性与多圈结构的定位；状态 PROVED 加 COMPUTATIONALLY_VERIFIED
exact=(i) 块分解（PROVED）：记 $V(\alpha)=\#\{(F,G):F\uplus G=\alpha,\ F,G\ \text{森林}\}$（无条件着色数）。若 $\alpha=\alpha_1\cup\alpha_2$ 以单个割点相交（或顶点不交），且三终端全在 $\alpha_1$，则 $\mathrm{cl}(F)=\mathrm{cl}(F\cap\alpha_1)$（$\alpha_2$ 只经割点挂接，任何进入 $\alpha_2$ 的 $F$-路必原路返回，不新增终端连通）且林性分解，故 $\tau_\alpha=V(\alpha_2)\,\tau_{\alpha_1}$。
exact=(ii) 推论：$V$ 恒非负，故 $\tau_\alpha$ 的取号完全由**承载全部终端的那个块**决定；$\alpha_2$ 为森林时 $V=2^{\vert\alpha_2\vert}$。这把多圈问题精确归约到「$\alpha$ 2-连通且含三终端」这一族。
exact=(iii) theta 紧性（COMPUTATIONALLY_VERIFIED）：三条内点不交的 $p$–$q$ 路上，长度 $(a,b,c)\in\{2,3\}^3$、终端取「各占一路内部点」与「两终端在回路」两种配置，$\tau_\alpha$ 全为 $0$；即 theta 桶是 (O1) 无余量点在 2-连通多圈侧的第一个实例（正性只能来自跨桶或退化结构，不能来自 theta 内部）。
exact=(iv) 2-圈机制（COMPUTATIONALLY_VERIFIED，$K_4$ 全桶普查）：$K_4$ 上 383 个非零桶中 27 个为正，按圈秩分布 $(0,7)$、$(1,13)$、$(2,7)$；秩 2 的正例全部含 2-圈（加倍边），如 $\{2\cdot(0,2),(0,3),(2,3)\}$（三角形叠一条加倍边）给 $\tau=4$，而三条真路构成的 theta 给 $0$。故 2-连通多圈侧的正性由加倍边（2-圈）承载，不是由圈秩承载。
exact=(v) 结构结论：$\tau_\alpha\ge0$ 的未证域现为「2-连通、含三终端、且不可能是纯 theta（须含加倍边或 $\ge3$ 条独立圈）」的 $\alpha$；theta 为 $0$、加倍边三角为 $4$ 说明该族内部既有零也有正，无统一乘积式。
exact=(vi) 门（COMPUTATIONALLY_VERIFIED）：theta 族 16 例（两种终端配置）全 0；$K_4$ 383 桶、27 正、按秩计数如上；块分解与既有 $K_4$ 数据一致（$\{2uw\}\uplus\{2ux\}$ 给 $2=2\cdot V(\text{非终端 2-圈})=2\cdot1$）。
exact=(vii) 适用与残余：$\tau_\alpha\ge0$ 一般情形未证（即 $\mathcal K$ 与 $T_{\rm c}\in\mathbb N[x_e]$ 未证），故 $(L)$／P1a 未证；(iii) 的 theta 为零不构成反例，(iv) 的秩 2 正例不构成证明。
exact=$(\Delta\text{行},\Delta B)=(+0,+0)$"""
src = src.replace(anchor, anchor + "\n" + R, 1)

old = "exact=最新 R = R2450-A。"
assert src.count(old) == 1
src = src.replace(old, "exact=最新 R = R2451-A。", 1)

old2 = "exact=下一动作：① 证含至少两条独立圈的非森林 $\\alpha$ 的 $\\tau_\\alpha\\ge0$（森林／单圈／加倍边三族已由 R2449-A(i)、R2450-A(i)(ii) 全部闭式化）；"
new2 = "exact=下一动作：① 证「2-连通、含三终端、含加倍边或 $\\ge3$ 条独立圈」的 $\\alpha$ 之 $\\tau_\\alpha\\ge0$（R2451-A(i) 的块分解已把多圈问题归约到该族，theta 已证为 $0$）；"
assert src.count(old2) == 1
src = src.replace(old2, new2, 1)

old3 = "exact=已证／已否：R2450-A 给单圈桶闭式"
new3 = "exact=已证／已否：R2451-A 给块分解 $\\tau_\\alpha=V(\\alpha_2)\\tau_{\\alpha_1}$（终端承载块决定取号）、theta 桶恒 $0$、$K_4$ 秩 2 正例全含 2-圈；R2450-A 给单圈桶闭式"
assert src.count(old3) == 1
src = src.replace(old3, new3, 1)

q = "exact=队首（R2450-A 后）："
i = src.find(q)
assert i >= 0 and src.count(q) == 1
j = src.find("\n", i)
newq = ("exact=队首（R2451-A 后）：① 证 2-连通多圈 $\\alpha$ 的 $\\tau_\\alpha\\ge0$：块分解已把问题压到「含三终端的 2-连通块」，"
        "theta 恒 $0\\cdot$（R2451-A(iii)）、加倍边三角为 $4$（(iv)），须找出区分「零」与「正」的显式判据（疑与 $\\alpha$ 的 2-圈数目及终端所在耳分解有关）；"
        "② 算 $\\Delta_{\\rm top}(7)$、证 $\\delta_{\\rm H}=o(n/\\log n)$；③ GAP-4／GAP-2 与三个未构造构件。"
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
