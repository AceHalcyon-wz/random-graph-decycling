# -*- coding: utf-8 -*-
"""R2450 文档更新: 单圈与加倍边桶的闭式."""
import io
import os
import shutil

DOC = r"d:\Users\15272\Desktop\AI4MATH\随机图去环数.md"
BAK = r"d:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_20261121_pre-R2450.md"
src = io.open(DOC, "r", encoding="utf-8", newline="").read()
n0 = src.count("\n") + (0 if src.endswith("\n") else 1)
b0 = len(src.encode("utf-8"))
os.makedirs(os.path.dirname(BAK), exist_ok=True)
shutil.copy2(DOC, BAK)
assert os.path.exists(BAK)

anchor = "exact=$(\\Delta\\text{行},\\Delta B)=(+11,+3093)$"
assert src.count(anchor) == 1
R = r"""[R2450-A]
object=非森林首族（单圈与加倍边）桶的闭式；状态 PROVED 加 COMPUTATIONALLY_VERIFIED
exact=(i) 单圈（PROVED）：设 $\alpha=C_\ell$，三终端把圈分成三段弧长 $a,b,c$（$a$ 为 $u\to v$、$b$ 为 $v\to w$、$c$ 为 $w\to u$），则 $\tau_{C_\ell}=2(2^a-2)(2^b-2)$，**与 $c$ 无关**。证法：圈上子集的终端类由「整含哪些弧」决定，且须计入传递性 $uv=A\vee(B\wedge C)$、$vw=B\vee(A\wedge C)$、$uw=C\vee(A\wedge B)$；对三段弧各取（整含／全空／真非空）三态（权重 $1,1,2^{L}-2$）枚举并剔除 $F$ 或 $G$ 整圈的两种，求和精确坍缩为乘积式。
exact=(ii) 加倍边（PROVED）：$\alpha=\{2h\}$ 只有唯一合法分裂（两副本各取一份），故 $\tau_{2h}=\Phi_{\mathrm{cl}h,\mathrm{cl}h}=2\cdot\mathbf1[h=uw]$（$h=uv,vw$ 或触及非终端给 $0$）。
exact=(iii) 结构读法：(i) 是 (O1) 无余量点在非森林侧的第一个实例——$\tau$ 常为 $0$（$a=1$ 或 $b=1$），正性只在两段相关弧都可真分裂时出现；乘积形态说明非森林侧的 $\tau$ 沿圈的弧分解，且只依赖 $u\to v$、$v\to w$ 两弧（与 $\Phi$ 的支撑只含 $uv,vw$ 不入 $uw$ 精确对应）。
exact=(iv) 推论：$T_{\rm c}\in\mathbb N[x_e]$ 现已在「森林」「单圈」「加倍边」三类桶上全部无条件成立；未证域收缩为**含至少两条独立圈的非森林 $\alpha$**（即 $\alpha$ 的 2-核双圈连通且 $\vert E\vert\ge\vert V\vert+1$）。
exact=(v) 门（COMPUTATIONALLY_VERIFIED）：单圈闭式在 $3\le\ell\le12$ 的全部 $220$ 个 $(a,b,c)$ 上与 $2^m$ 全子集分裂引擎零失配；加倍边四例与唯一分裂口径一致。
exact=(vi) 适用与残余：多圈 $\alpha$ 的 $\tau\ge0$ 未证（即 $\mathcal K$ 与 $T_{\rm c}\in\mathbb N[x_e]$ 未证），故 $(L)$／P1a 未证；(i)(ii) 只闭两族，不构成一般证明。
exact=$(\Delta\text{行},\Delta B)=(+0,+0)$"""
src = src.replace(anchor, anchor + "\n" + R, 1)

old = "exact=最新 R = R2449-A。"
assert src.count(old) == 1
src = src.replace(old, "exact=最新 R = R2450-A。", 1)

old2 = "exact=下一动作：① 证非森林 $\\alpha$ 的 $A_\\alpha\\ge B_\\alpha$（森林情形已由 R2449-A(i) 完全分类并给出闭式，零集已刻画）；"
new2 = "exact=下一动作：① 证含至少两条独立圈的非森林 $\\alpha$ 的 $\\tau_\\alpha\\ge0$（森林／单圈／加倍边三族已由 R2449-A(i)、R2450-A(i)(ii) 全部闭式化）；"
assert src.count(old2) == 1
src = src.replace(old2, new2, 1)

old3 = "exact=已证／已否：R2449-A 给森林桶的完整闭式分类"
new3 = "exact=已证／已否：R2450-A 给单圈桶闭式 $\\tau_{C_\\ell}=2(2^a-2)(2^b-2)$（与第三弧无关）与加倍边 $\\tau_{2h}=2\\cdot\\mathbf1[h=uw]$，未证域收缩为多圈 $\\alpha$；R2449-A 给森林桶的完整闭式分类"
assert src.count(old3) == 1
src = src.replace(old3, new3, 1)

q = "exact=队首（R2449-A 后）："
i = src.find(q)
assert i >= 0 and src.count(q) == 1
j = src.find("\n", i)
newq = ("exact=队首（R2450-A 后）：① 证多圈 $\\alpha$ 的 $\\tau_\\alpha\\ge0$：单圈闭式 $2(2^a-2)(2^b-2)$ 已把正性化为两弧真分裂的乘积（R2450-A(i)），"
        "下一步推广到「两圈共享一条弧」的 theta 与哑铃族（两圈各给一份乘积因子，共享弧的状态须合并计数）；"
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
