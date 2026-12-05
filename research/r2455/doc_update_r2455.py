# -*- coding: utf-8 -*-
"""R2455: 否证 3-连通消没猜想 (Petersen 反例) + 新数据."""
import io
import os
import shutil

DOC = r"d:\Users\15272\Desktop\AI4MATH\随机图去环数.md"
BAK = r"d:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_20261121_pre-R2455.md"
src = io.open(DOC, "r", encoding="utf-8", newline="").read()
n0 = src.count("\n") + (0 if src.endswith("\n") else 1)
b0 = len(src.encode("utf-8"))
os.makedirs(os.path.dirname(BAK), exist_ok=True)
shutil.copy2(DOC, BAK)
assert os.path.exists(BAK)

anchor = "exact=$(\\Delta\\text{行},\\Delta B)=(+10,+2606)$"
assert src.count(anchor) == 1
R = r"""[R2455-A]
object=3-连通消没猜想的否证（Petersen 反例）与 2-连通正例补充；状态 FALSE 加 COMPUTATIONALLY_VERIFIED
exact=(i) 否证（显式反例）：Petersen 图（$10$ 点、$15$ 边、$3$-连通、$\vert E\vert=15\le2n-2=18$ 故不受 R2453-A(i) 平凡判据约束）在 $120$ 个终端三元组中 $44$ 个给 $\tau\ne0$，取值集合为 $\{680,1204\}$，全为正。故 R2453-A(v) 的「3-连通 $\Rightarrow\tau\equiv0$」为假。
exact=(ii) 补充数据（COMPUTATIONALLY_VERIFIED）：三棱柱 $C_3\times K_2$（$6$ 点 $9$ 边、$3$-连通）全部 $20$ 个三元组给 $0$；$\theta(2,2,2)$ 加弦 $(1,2)$（$2$-连通、非 $3$-连通、$7$ 边）$20$ 个中 $4$ 个给 $64$ 或 $72$。
exact=(iii) 判读：零与非零在 $2$-连通与 $3$-连通两侧都出现，故任何「按连通度分类」的判据都不成立；与 R2452-A(iv) 的结论一致（判据须是终端在耳分解中的位置型，而非图的连通度）。同时 (i)(ii) 的全部观测值非负，继续支持 $\tau\ge0$。
exact=(iv) 量级：Petersen 的 $\tau$ 达 $680,1204$（约 $2^{10}$），远超「无余量」量级，说明 $3$-连通侧的正性是稳健的而非边界效应；这与 (O1) 无余量只发生在特定同址构型相容。
exact=(v) 修正（§11.2 同步）：R2453-A(v) 登记为猜想，本条以显式反例（Petersen，$44/120$ 个三元组）将其判否；R2453-A(iv) 的「非平凡域压到 2-割域」据此作废——非平凡域回到「$\vert E\vert\le2n-2$ 且终端位置型可正」的更宽集合。
exact=(vi) 残余：$\tau_\alpha\ge0$ 仍未证（即 $\mathcal K$ 与 $T_{\rm c}\in\mathbb N[x_e]$ 未证），故 $(L)$／P1a 未证；R2454-A(ii) 的 $52$ 态传递公式不受影响（它对任意 $2$-割有效）。
exact=$(\Delta\text{行},\Delta B)=(+0,+0)$"""
src = src.replace(anchor, anchor + "\n" + R, 1)

old = "exact=最新 R = R2454-A。"
assert src.count(old) == 1
src = src.replace(old, "exact=最新 R = R2455-A。", 1)

old2 = "exact=下一动作：① 用 R2454-A(ii) 的 $52$ 态传递证 $\\tau_\\alpha\\ge0$（非平凡域已压到 2-割、$\\vert E\\vert\\le2n-2$）；"
new2 = "exact=下一动作：① 用 R2454-A(ii) 的 $52$ 态传递证 $\\tau_\\alpha\\ge0$（非平凡域为「$\\vert E\\vert\\le2n-2$」加终端位置型，3-连通侧亦有非零，见 R2455-A(i)）；"
assert src.count(old2) == 1
src = src.replace(old2, new2, 1)

old3 = "exact=已证／已否：R2454-A 给二和 $52$ 态传递公式"
new3 = "exact=已证／已否：R2455-A 以 Petersen（$44/120$ 三元组给 $680$ 或 $1204$）否证 3-连通消没猜想，并给三棱柱全零与 $\\theta$ 加弦 $64/72$；R2454-A 给二和 $52$ 态传递公式"
assert src.count(old3) == 1
src = src.replace(old3, new3, 1)

q = "exact=队首（R2454-A 后）："
i = src.find(q)
assert i >= 0 and src.count(q) == 1
j = src.find("\n", i)
newq = ("exact=队首（R2455-A 后）：① 证 $\\langle N_\\beta,\\mathcal T N_\\gamma\\rangle\\ge0$（$52$ 态、R2454-A(ii)）并处理 $3$-连通侧的非零（Petersen $680/1204$ 说明 $3$-连通不可略）："
        "把 $3$-连通 $\\alpha$ 按其 $2$-割分解的空缺补以耳添加，仍用 $52$ 态但记录耳端点的四连通位；"
        "② 算 $\\Delta_{\\rm top}(7)$、证 $\\delta_{\\rm H}=o(n/\\log n)$；③ GAP-4／GAP-2 与三个未构造构件。"
        "禁止再用 $h$-向量非负性、单负块、ULC、低阶幂和加纯约束族、固定划分跨边单调性、coalescent 五类逐项非负、"
        "把 $s_0$ 当 $s_{\\min}$ 定标、按 $T_{\\rm c}$ 零点分类缩减定义域、掩码对桶键（D-377）、以终端度数作判据（R2452-A(ii)）、"
        "不含成圈修正的朴素 join 卷积（R2454-A(iii)）、按连通度分类（R2455-A(iii)）。")
src = src[:i] + newq + src[j:]

# §11.2
a112 = "exact=旧值→替代（R2452-A）："
i = src.find(a112)
assert i >= 0 and src.count(a112) == 1
SEC = ("exact=旧值→替代（R2455-A）：R2453-A(v) 的「3-连通 $\\Rightarrow\\tau\\equiv0$」被 Petersen 图否证（$44/120$ 个终端三元组给 $680$ 或 $1204$，全正）；"
       "R2453-A(iv) 的「非平凡域压到 2-割域」随之作废，非平凡域恢复为 $\\vert E\\vert\\le2n-2$ 且终端位置型可正的集合。R2453-A(i) 的平凡判据不受影响。\n")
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
print("delta_lines", dl, "delta_bytes", db)
