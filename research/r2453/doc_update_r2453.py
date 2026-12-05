# -*- coding: utf-8 -*-
"""R2453 文档更新: 3-连通消失 + 平凡零判据 + 归约到 2-割域."""
import io
import os
import shutil

DOC = r"d:\Users\15272\Desktop\AI4MATH\随机图去环数.md"
BAK = r"d:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_20261121_pre-R2453.md"
src = io.open(DOC, "r", encoding="utf-8", newline="").read()
n0 = src.count("\n") + (0 if src.endswith("\n") else 1)
b0 = len(src.encode("utf-8"))
os.makedirs(os.path.dirname(BAK), exist_ok=True)
shutil.copy2(DOC, BAK)
assert os.path.exists(BAK)

anchor = "exact=$(\\Delta\\text{行},\\Delta B)=(+10,+2577)$"
assert src.count(anchor) == 1
R = r"""[R2453-A]
object=3-连通块的 $\tau$ 消没、平凡零判据与向 2-割域的归约；状态 PROVED 加 COMPUTATIONALLY_VERIFIED 加 CONJECTURAL
exact=(i) 平凡零判据（PROVED）：两色类均为森林 $\Rightarrow\vert F\vert,\vert G\vert\le n-1$（$n=\vert V(\alpha)\vert$），故 $\vert E(\alpha)\vert\ge 2n-1$ 时 $V(\alpha)=0$、从而 $\tau_\alpha=0$。这不是估计而是空集：稠密 $\alpha$（如 $K_5$：$10\ge9$；$K_4$ 加倍边：$7\ge7$）上 $\tau$ 平凡为零，不进任何求和。
exact=(ii) 3-连通消没（COMPUTATIONALLY_VERIFIED，穷举全部终端三元组）：$K_4$（$6$ 边 / $4$ 点）、$K_{3,3}$（$9$ / $6$）、$K_5$、$K_4$ 加倍边、$K_{3,3}$ 加边，$\tau_\alpha$ 对一切终端三元组为 $0$。其中 $K_5$、$K_4$ 加倍边由 (i) 平凡解释；$K_4$、$K_{3,3}$ 为非平凡零。
exact=(iii) $K_4$ 的非平凡零（PROVED）：$K_4$ 上合法着色必为「两个互补生成树」。$\mathrm{cl}(F)=n$ 要求 $F$ 把 $u,v,w$ 两两分离，唯一致此为 $x$ 处的星（$x$ 为第四点），而其补为三角形 $uvw$ 非森林，故 $B_\alpha=0$；同理 $u\nsim_Fv$ 亦只由该星实现，$A_\alpha=0$。故 $\tau=2(A-B)=0$。
exact=(iv) 归约（结构性）：由 (i) 与块分解（R2451-A(i)），$\tau_\alpha\ne0$ 只可能出现在「2-连通、有 2-割、$\vert E\vert\le2n-2$、三终端全在该块」的 $\alpha$ 上。2-割正是 R2174-A 二和传递算子的定义域，故多元目标可交由已验证的传递算子代数处理，而不必在 3-连通块上加密门。
exact=(v) 猜想（登记为工作假设）：3-连通 $\alpha$（$\vert E\vert\le2n-2$）上 $\tau_\alpha\equiv0$；若真，则 $\tau\ge0$ 的全部内容落在 2-割域，与 (iv) 合并即把 $T_{\rm c}\in\mathbb N[x_e]$ 化为 2-和族的有限代数问题。
exact=(vi) 门（COMPUTATIONALLY_VERIFIED）：五个 3-连通族全终端三元组零违例；$(K_4,K_{3,3})$ 的非平凡性由 (iii) 与穷举双重确认；平凡判据在全部测试点上与 $V(\alpha)=0$ 一致。
exact=(vii) 适用与残余：$\tau_\alpha\ge0$ 一般情形未证（即 $\mathcal K$ 与 $T_{\rm c}\in\mathbb N[x_e]$ 未证），故 $(L)$／P1a 未证；(v) 为猜想、未入证明链。
exact=$(\Delta\text{行},\Delta B)=(+0,+0)$"""
src = src.replace(anchor, anchor + "\n" + R, 1)

old = "exact=最新 R = R2452-A。"
assert src.count(old) == 1
src = src.replace(old, "exact=最新 R = R2453-A。", 1)

old2 = "exact=下一动作：① 以「终端在耳分解中的位置型」分类证 2-连通多圈 $\\alpha$ 的 $\\tau_\\alpha\\ge0$（R2452-A(iv) 已把判据形式定为型分类；theta 内部点型 $=4$、汇点型 $=0$，$C_6$ 加弦给 $8,24$）；"
new2 = "exact=下一动作：① 在 2-割域上用 R2174-A 的二和传递算子证 $\\tau_\\alpha\\ge0$（R2453-A(iv) 已把非平凡域压到「2-连通、有 2-割、$\\vert E\\vert\\le2n-2$」，(i) 排除稠密，(ii)(iii) 排除 3-连通）；"
assert src.count(old2) == 1
src = src.replace(old2, new2, 1)

old3 = "exact=已证／已否：R2452-A 给 theta 的完全终端扫描"
new3 = "exact=已证／已否：R2453-A 给平凡零判据 $\\vert E\\vert\\ge2n-1\\Rightarrow\\tau=0$（PROVED）、$K_4$ 非平凡零（PROVED）与 3-连通族穷举消没，把非平凡域压到 2-割；R2452-A 给 theta 的完全终端扫描"
assert src.count(old3) == 1
src = src.replace(old3, new3, 1)

q = "exact=队首（R2452-A 后）："
i = src.find(q)
assert i >= 0 and src.count(q) == 1
j = src.find("\n", i)
newq = ("exact=队首（R2453-A 后）：① 在 2-割域证 $\\tau_\\alpha\\ge0$：把二和 $\\alpha=\\beta\\cup_{\\{x,y\\}}\\gamma$ 的合法着色按「$x$-$y$ 在两色类中是否连通」四态分解，"
        "再用 R2174-A 传递算子把 $\\tau_\\alpha$ 写成四态权重的二次型；theta（$2$-割 $\\{p,q\\}$）与 $C_6$ 加弦是其两个可核对的实例（$\\tau=0/4$、$8/24$）。"
        "② 证或否证 (v)：3-连通 $\\alpha$ 上 $\\tau\\equiv0$。③ 算 $\\Delta_{\\rm top}(7)$、证 $\\delta_{\\rm H}=o(n/\\log n)$；④ GAP-4／GAP-2 与三个未构造构件。"
        "禁止再用 $h$-向量非负性、单负块、ULC、低阶幂和加纯约束族、固定划分跨边单调性、coalescent 五类逐项非负、"
        "把 $s_0$ 当 $s_{\\min}$ 定标、按 $T_{\\rm c}$ 零点分类缩减定义域、掩码对桶键（D-377）、以终端度数作判据（R2452-A(ii)）。")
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
