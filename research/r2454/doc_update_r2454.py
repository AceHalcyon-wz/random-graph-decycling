# -*- coding: utf-8 -*-
"""R2454 文档更新: 二和分拆格传递（带成圈修正项）."""
import io
import os
import shutil

DOC = r"d:\Users\15272\Desktop\AI4MATH\随机图去环数.md"
BAK = r"d:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_20261121_pre-R2454.md"
src = io.open(DOC, "r", encoding="utf-8", newline="").read()
n0 = src.count("\n") + (0 if src.endswith("\n") else 1)
b0 = len(src.encode("utf-8"))
os.makedirs(os.path.dirname(BAK), exist_ok=True)
shutil.copy2(DOC, BAK)
assert os.path.exists(BAK)

anchor = "exact=$(\\Delta\\text{行},\\Delta B)=(+10,+2558)$"
assert src.count(anchor) == 1
R = r"""[R2454-A]
object=二和的分拆格传递公式、成圈修正项与编码税的统一定位；状态 PROVED 加 COMPUTATIONALLY_VERIFIED
exact=(i) 状态与计数（PROVED）：对 $2$-割 $\{x,y\}$ 取五点集 $\{u,v,w,x,y\}$ 的分拆作状态（Bell$(5)=52$，$\theta(2,2,2)$ 实测非零态 $38$ 个），记 $N_H(\pi,\sigma)=\#\{(F,G):F\uplus G=E(H),\ F,G\ \text{森林},\ \mathrm{part}_F=\pi,\ \mathrm{part}_G=\sigma\}$，则 $\tau_H=\sum_{\pi,\sigma}N_H(\pi,\sigma)\Phi_{\mathrm{cl}\pi,\mathrm{cl}\sigma}$。
exact=(ii) 传递公式（PROVED）：$\alpha=\beta\cup_{\{x,y\}}\gamma$ 时 $N_\alpha(\pi,\sigma)=\sum_{\pi_1\vee\pi_2=\pi,\ \sigma_1\vee\sigma_2=\sigma}\mathbf1[\neg(\pi_1(x)=\pi_1(y)\wedge\pi_2(x)=\pi_2(y))]\cdot\mathbf1[\neg(\sigma_1(x)=\sigma_1(y)\wedge\sigma_2(x)=\sigma_2(y))]\cdot N_\beta(\pi_1,\sigma_1)N_\gamma(\pi_2,\sigma_2)$，$\vee$ 为分拆格 join。
exact=(iii) 成圈修正的必要性（PROVED，编码税）：林性**不能**跨 $2$-割分解——两侧同时把 $x$ 与 $y$ 连上即成一圈；去掉 (ii) 中两个 $\mathbf1[\cdot]$ 因子的朴素 join 卷积在 $\theta(2,2,2)$ 全 $60$ 个有序三元组上有 $48$ 个失配（如 $\tau$ 应为 $0$ 却给 $-6$、$-8$），加入后 $60/60$ 全对。故 $2$-割传递不是分拆格上的同态，修正项恰为「跨割闭合的圈」。
exact=(iv) 统一性：该修正项是两副本条件（两侧各自连通才被剔除），与 R2446-A 的"总次数对角"现象、R2451-A 的"并集成环"同构——三处编码税是同一现象在不同坐标（两图副本、并集多重集、$2$-割状态）的投影。
exact=(v) 推论：$2$-割域上 $\tau_\alpha\ge0$ 化为有限维（$\le52^2$）双线性型 $\langle N_\beta,\mathcal T N_\gamma\rangle\ge0$，$\mathcal T$ 由 (ii) 显式给出；这使 theta（两块路状 $\beta,\gamma$）与 $C_6$ 加弦（两块各自含弦）都可用同一 $\mathcal T$ 一次算出，无需按构型分类。
exact=(vi) 门（COMPUTATIONALLY_VERIFIED）：$\theta(2,2,2)=\text{路径}\cup_{0,5}\text{两路}$，全 $60$ 个有序终端三元组上传递值与直接 $2^m$ 枚举零失配；朴素卷积 $48$ 失配作为判别性对照保留。
exact=(vii) 适用与残余：$\tau_\alpha\ge0$ 未证（即 $\mathcal K$ 与 $T_{\rm c}\in\mathbb N[x_e]$ 未证），故 $(L)$／P1a 未证；(v) 只给可计算形式，不给正性证明。
exact=$(\Delta\text{行},\Delta B)=(+0,+0)$"""
src = src.replace(anchor, anchor + "\n" + R, 1)

old = "exact=最新 R = R2453-A。"
assert src.count(old) == 1
src = src.replace(old, "exact=最新 R = R2454-A。", 1)

old2 = "exact=下一动作：① 在 2-割域上用 R2174-A 的二和传递算子证 $\\tau_\\alpha\\ge0$（R2453-A(iv) 已把非平凡域压到「2-连通、有 2-割、$\\vert E\\vert\\le2n-2$」，(i) 排除稠密，(ii)(iii) 排除 3-连通）；"
new2 = "exact=下一动作：① 用 R2454-A(ii) 的 $52$ 态传递证 $\\tau_\\alpha\\ge0$（非平凡域已压到 2-割、$\\vert E\\vert\\le2n-2$）；须证双线性型 $\\langle N_\\beta,\\mathcal T N_\\gamma\\rangle\\ge0$，可先对角化 $\\mathcal T$ 的对称部分并定出 $N$ 的可达锥；"
assert src.count(old2) == 1
src = src.replace(old2, new2, 1)

old3 = "exact=已证／已否：R2453-A 给平凡零判据"
new3 = "exact=已证／已否：R2454-A 给二和 $52$ 态传递公式与成圈修正项（朴素卷积 $48/60$ 失配、修正后 $60/60$），并把三处编码税统一为同一现象；R2453-A 给平凡零判据"
assert src.count(old3) == 1
src = src.replace(old3, new3, 1)

q = "exact=队首（R2453-A 后）："
i = src.find(q)
assert i >= 0 and src.count(q) == 1
j = src.find("\n", i)
newq = ("exact=队首（R2454-A 后）：① 证 $\\langle N_\\beta,\\mathcal T N_\\gamma\\rangle\\ge0$（$52$ 态、R2454-A(ii)）：先算 $\\mathcal T$ 在对称化内积下的谱，"
        "再定 $N$ 的可达锥；若不可行，改证「$\\mathcal T$ 在可达锥上非负」的锥级判别（Farkas 型）。"
        "② 证或否证 3-连通消没猜想（R2453-A(v)）。③ 算 $\\Delta_{\\rm top}(7)$、证 $\\delta_{\\rm H}=o(n/\\log n)$；④ GAP-4／GAP-2 与三个未构造构件。"
        "禁止再用 $h$-向量非负性、单负块、ULC、低阶幂和加纯约束族、固定划分跨边单调性、coalescent 五类逐项非负、"
        "把 $s_0$ 当 $s_{\\min}$ 定标、按 $T_{\\rm c}$ 零点分类缩减定义域、掩码对桶键（D-377）、以终端度数作判据（R2452-A(ii)）、"
        "不含成圈修正的朴素 join 卷积（R2454-A(iii)）。")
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
print("delta_lines", dl, "delta_bytes", db)
