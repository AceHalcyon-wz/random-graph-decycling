# -*- coding: utf-8 -*-
"""R2452 文档更新: 修正 theta 紧性 + 判据候选否证."""
import io
import os
import shutil

DOC = r"d:\Users\15272\Desktop\AI4MATH\随机图去环数.md"
BAK = r"d:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_20261121_pre-R2452.md"
src = io.open(DOC, "r", encoding="utf-8", newline="").read()
n0 = src.count("\n") + (0 if src.endswith("\n") else 1)
b0 = len(src.encode("utf-8"))
os.makedirs(os.path.dirname(BAK), exist_ok=True)
shutil.copy2(DOC, BAK)
assert os.path.exists(BAK)

# 1. 修正 R2451-A(iii)
old3 = r"""exact=(iii) theta 紧性（COMPUTATIONALLY_VERIFIED）：三条内点不交的 $p$–$q$ 路上，长度 $(a,b,c)\in\{2,3\}^3$、终端取「各占一路内部点」与「两终端在回路」两种配置，$\tau_\alpha$ 全为 $0$；即 theta 桶是 (O1) 无余量点在 2-连通多圈侧的第一个实例（正性只能来自跨桶或退化结构，不能来自 theta 内部）。"""
new3 = r"""exact=(iii) theta 情形（已由 R2452-A(i) 修正）：原「theta 桶恒 $0$」只在测过的两种终端配置下成立；$\theta(2,2,2)$ 全序三元组扫描显示恰在中位三点处为 $4$，余为 $0$。"""
assert src.count(old3) == 1
src = src.replace(old3, new3, 1)

# 2. 追加 R2452-A
anchor = "exact=$(\\Delta\\text{行},\\Delta B)=(+10,+2687)$"
assert src.count(anchor) == 1
R = r"""[R2452-A]
object=theta 情形的完全终端扫描、判据候选的否证与多圈精确数据；状态 COMPUTATIONALLY_VERIFIED 加 修正 加 no-go
exact=(i) theta 完全扫描（修正 R2451-A(iii)）：$\theta(2,2,2)$（$p=0$、$q=5$、三中位点 $1,2,3$）对全部 $60$ 个有序三元组终端：$\tau=4$ 恰在 $\{u,v,w\}=\{1,2,3\}$ 的 $6$ 个排列上，其余 $54$ 个为 $0$。故「theta 桶恒 $0$」为假，正性只在三终端各占一条路的**内部点**（避开两个度 $3$ 汇点）时出现。识别：$K_{2,3}$ 以三侧顶点为终端即此构型，故 R2451-A(iv) 的表观「秩 2 加倍边正例」与本条同源。
exact=(ii) 判据候选的否证（no-go）：「三终端在 $\alpha$ 中的度均为 $2$（避开汇点）」是 $\tau>0$ 的必要条件——假。$C_6$ 加弦 $(0,3)$（度列 $3,2,2,2,2,3$）的非零终端三元组为 $(0,2,4)\mapsto8$、$(0,2,5)\mapsto24$，其中 $0$ 为度 $3$ 汇点。故终端位置判据不能只看度数。
exact=(iii) 数据（COMPUTATIONALLY_VERIFIED）：$C_5$ 加弦 $(0,2)$ 全部 $10$ 个三元组给 $0$；$K_4-e$ 全部 $4$ 个给 $0$；$K_4$ 全部给 $0$；哑铃（两三角共点）给 $0$；$C_6$ 加弦 $(0,3)$ 中 $2$ 个三元组给 $8$ 与 $24$。故 2-连通多圈族内零与正并存，且正值随弧长指数增长（$8,24$），与单圈闭式 $2(2^a-2)(2^b-2)$ 的量级一致。
exact=(iv) 结构判定：$\tau$ 的取号不由圈秩、也不由终端度数决定，而由终端在 $\alpha$ 的耳分解（ear decomposition）中相对于各耳的**位置型**决定；theta 的「内部点型」给出正，汇点型与同耳叠置型给出零。这是下一轮判据的形式（型分类而非图分类）。
exact=(v) 不受影响项：R2451-A(i) 的块分解 $\tau_\alpha=V(\alpha_2)\tau_{\alpha_1}$ 与 (ii) 的归约仍成立；(iv) 中「秩 2 正例全含 2-圈」的读法作废，仅保留「$K_4$ 通胀 27 个正桶中秩 2 者全含 2-圈或终端外置」这一事实陈述。
exact=(vi) 残余：$\tau_\alpha\ge0$ 一般情形未证（即 $\mathcal K$ 与 $T_{\rm c}\in\mathbb N[x_e]$ 未证），故 $(L)$／P1a 未证；(i)–(iii) 均为精确枚举，不含浮点。
exact=$(\Delta\text{行},\Delta B)=(+0,+0)$"""
src = src.replace(anchor, anchor + "\n" + R, 1)

old = "exact=最新 R = R2451-A。"
assert src.count(old) == 1
src = src.replace(old, "exact=最新 R = R2452-A。", 1)

old2 = "exact=下一动作：① 证「2-连通、含三终端、含加倍边或 $\\ge3$ 条独立圈」的 $\\alpha$ 之 $\\tau_\\alpha\\ge0$（R2451-A(i) 的块分解已把多圈问题归约到该族，theta 已证为 $0$）；"
new2 = "exact=下一动作：① 以「终端在耳分解中的位置型」分类证 2-连通多圈 $\\alpha$ 的 $\\tau_\\alpha\\ge0$（R2452-A(iv) 已把判据形式定为型分类；theta 内部点型 $=4$、汇点型 $=0$，$C_6$ 加弦给 $8,24$）；"
assert src.count(old2) == 1
src = src.replace(old2, new2, 1)

old3b = "exact=已证／已否：R2451-A 给块分解"
new3b = "exact=已证／已否：R2452-A 给 theta 的完全终端扫描（$\\tau=4$ 仅在中位三点）并否证「终端度 $2$ 必要」判据，把判据形式改为耳分解位置型；R2451-A 给块分解"
assert src.count(old3b) == 1
src = src.replace(old3b, new3b, 1)

q = "exact=队首（R2451-A 后）："
i = src.find(q)
assert i >= 0 and src.count(q) == 1
j = src.find("\n", i)
newq = ("exact=队首（R2452-A 后）：① 以耳分解位置型分类 2-连通多圈 $\\alpha$ 并证 $\\tau_\\alpha\\ge0$：可解族为 theta（内部点型 $4$、其余 $0$，R2452-A(i)）与 $C_6$ 加弦（$8,24$），"
        "须先给出「型」的严格定义（终端在耳上的相对序与所属耳），再做型级求和；② 算 $\\Delta_{\\rm top}(7)$、证 $\\delta_{\\rm H}=o(n/\\log n)$；③ GAP-4／GAP-2 与三个未构造构件。"
        "禁止再用 $h$-向量非负性、单负块、ULC、低阶幂和加纯约束族、固定划分跨边单调性、coalescent 五类逐项非负、"
        "把 $s_0$ 当 $s_{\\min}$ 定标、按 $T_{\\rm c}$ 零点分类缩减定义域、掩码对桶键（D-377）、以终端度数作判据（R2452-A(ii)）。")
src = src[:i] + newq + src[j:]

# 3. §11.2
a112 = "exact=旧值→替代（R2449-A）："
i = src.find(a112)
assert i >= 0 and src.count(a112) == 1
SEC = ("exact=旧值→替代（R2452-A）：R2451-A(iii) 原写「theta 桶恒 $0$」；替代为「$\\theta(2,2,2)$ 全 $60$ 有序三元组中恰在三个中位点处 $\\tau=4$，余 $0$」；"
       "R2451-A(iv) 的「秩 2 正例全含 2-圈」作废，改为「$K_4$ 通胀秩 2 正桶全含 2-圈或终端外置」。\n")
src = src[:i] + SEC + src[i:]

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
