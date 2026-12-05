# -*- coding: utf-8 -*-
"""R2447 文档更新: 桶级分解 + 结构定理 + 桥接 + 路线重估 + D-377."""
import io
import os
import shutil

DOC = r"d:\Users\15272\Desktop\AI4MATH\随机图去环数.md"
BAK = r"d:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_20261121_pre-R2447b.md"
src = io.open(DOC, "r", encoding="utf-8", newline="").read()
n0 = src.count("\n") + (0 if src.endswith("\n") else 1)
b0 = len(src.encode("utf-8"))
os.makedirs(os.path.dirname(BAK), exist_ok=True)
shutil.copy2(DOC, BAK)
assert os.path.exists(BAK)

anchor = "exact=$(\\Delta\\text{行},\\Delta B)=(+10,+2477)$"
assert src.count(anchor) == 1

R = r"""[R2447-A]
object=桶级精确分解、连通性结构定理、$\mathcal K$ 的多元系数级充分目标与路线重估；状态 PROVED 加 COMPUTATIONALLY_VERIFIED 加 CONJECTURAL
exact=(i) 桶级精确分解（PROVED）：对边多重集 $\alpha$（每边多重度 $\alpha_h\in\{0,1,2\}$）令 $\tau_\alpha=\sum_{(F,G):F\uplus G=\alpha}\Phi_{\mathrm{cl}F,\mathrm{cl}G}$；按有序森林对的唯一并集分组得 $2T_{\rm c}=\sum_\alpha\tau_\alpha x^\alpha$，即 $\tau_\alpha=[x^\alpha]2T_{\rm c}$；等价地 $T_{\rm c}\in\mathbb N[x_e]\iff\tau_\alpha\ge0\ \forall\alpha$。
exact=(ii) 结构定理（PROVED，纯连通性单调）：子多重集 $G'\subseteq\alpha$ 的终端连通对必含于 $\alpha$ 的连通对，故 $\mathrm{cl}(G')$ 取 $\mathrm{cl}(\alpha)$ 的下集；于是 $\mathrm{cl}(\alpha)\in\{n,a,b\}\Rightarrow\tau_\alpha=0$，$\mathrm{cl}(\alpha)=c\Rightarrow\tau_\alpha=N^{nc}_\alpha+N^{cn}_\alpha+2N^{cc}_\alpha\succeq0$（显式非负），负值只可能出现在 $\mathrm{cl}(\alpha)=e$ 的桶。
exact=(iii) 桥接（PROVED，一行）：$x_e\equiv t$ 特化给 $T_{\rm c}(t)=\frac12\sum_\alpha\tau_\alpha t^{\vert\alpha\vert}$，故 $\tau_\alpha\ge0\ \forall\alpha\Rightarrow T_{\rm c}\succeq_{\rm coeff}0\Rightarrow\mathcal K\Rightarrow(L)$；这把 R2333-A(i) 的多元门（63006 例）从更强的经验事实升为 $\mathcal K$ 的显式充分目标，并把 (ii) 的负值域压到 $\mathrm{cl}(\alpha)=e$。
exact=(iv) 普查（COMPUTATIONALLY_VERIFIED）：$n\le6$ 扫描 1093 图 / 160607 桶，与稠密档 112 图（$K_4$、$K_4$ 加倍边、$K_5$、$K_5-e$、$K_{3,3}$、$W_5$、$\theta_{222}$、$C_6+3$ 弦、$n=6,7$ 随机 $m=9..12$）/ 34604113 个森林对 / 805038 桶：$\tau_\alpha\ge0$ 零违例、$\min\tau=0$；(ii) 的两条断言在 1093 图上零违例。
exact=(v) 紧点刻画（CONJECTURAL 加证据）：$\alpha$ 为森林时 $\tau_\alpha=2N^{nc}_\alpha$，故 $\mathrm{cl}(\alpha)=e$ 的森林桶 $\tau\equiv0$——(O1) 无余量点的边级实例，也是 R2380-A 森林恒零的两副本影子；1093 图扫描中森林桶 20947 个、非零 9020 个全为 $\mathrm{cl}=c$ 型，与断言一致。
exact=(vi) 路线重估（显式登记，证据驱动）：(DC) 是 $\mathcal K$ 的严格强化（R2441-A(iv)），其两副本多元形式已被 R2446-A 以显式见证 $-8$、$-1$ 否证；而 $T_{\rm c}$ 自身的多元形式在 63006 加 805038 个桶上零反例。故 $\mathcal K$ 侧队首由 (DC) 两副本比较改为 $T_{\rm c}\in\mathbb N[x_e]$（桶级 $\tau_\alpha\ge0$），(DC)／(M) 降为并行诊断工具并保留其壳 $0/1/2$ 闭合与 1-和归约。
exact=(vii) 陷阱 D-377：桶键必须是多重度向量（三进制 $\sum_i\alpha_i3^i$）；误用掩码对 $m_1\vert(m_2\ll m)$ 作键时每桶退化为单一分裂、$\tau$ 恰等于单个 $\Phi$，会伪造大量负桶与恒等式失配（本轮首轮 362188 个「负桶」与 (ii)(iii) 失配全属该编码错，已作废）。
exact=(viii) 适用与残余：非森林 $\alpha$ 的 $\tau_\alpha\ge0$ 未证（(v) 亦为猜想）；(iii) 只把目标换到多元系数级、不构成证明；$\mathcal K$／$(L)$／P1a 未证。
exact=$(\Delta\text{行},\Delta B)=(+%d,+%d)$"""
src = src.replace(anchor, anchor + "\n" + R % (0, 0), 1)

old = "exact=最新 R = R2446-A。"
assert src.count(old) == 1
src = src.replace(old, "exact=最新 R = R2447-A。", 1)

old2 = "exact=下一动作：① 攻壳 $k\\ge3$，且只能用总次数分级（R2446-A(ii)(iii) 已否证两副本分离分级与全多元分级）；"
new2 = "exact=下一动作：① 证非森林 $\\alpha$ 的 $\\tau_\\alpha\\ge0$（R2447-A(i)(iii) 已把 $\\mathcal K$ 化为该桶级不等式，(ii) 把负值域压到 $\\mathrm{cl}(\\alpha)=e$）；"
assert src.count(old2) == 1
src = src.replace(old2, new2, 1)

old3 = "exact=已证／已否：R2446-A 否证两条分级加强"
new3 = "exact=已证／已否：R2447-A 给桶级精确分解 $2T_{\\rm c}=\\sum_\\alpha\\tau_\\alpha x^\\alpha$、连通性结构定理（负值仅在 $\\mathrm{cl}(\\alpha)=e$ 桶）与桥接 $\\tau_\\alpha\\ge0\\Rightarrow\\mathcal K$，据此把 $\\mathcal K$ 侧队首改为多元桶级不等式；R2446-A 否证两条分级加强"
assert src.count(old3) == 1
src = src.replace(old3, new3, 1)

q = "exact=队首（R2446-A 后）："
i = src.find(q)
assert i >= 0 and src.count(q) == 1
j = src.find("\n", i)
newq = ("exact=队首（R2447-A 后）：① 证 $T_{\\rm c}\\in\\mathbb N[x_e]$（等价桶级 $\\tau_\\alpha\\ge0$）——非森林 $\\alpha$ 是唯一未证域，"
        "$\\mathrm{cl}(\\alpha)=e$ 是唯一可能负的桶（R2447-A(ii)），森林 $\\alpha$ 猜想恒非负（(v)）；机制须是桶内 $\\Phi$ 的符号配对（坏对 $(n,e)$ 对好对 $(n,c)$／$(a,b)$／$(c,c)$）的显式注入；"
        "② 把 $\\tau_\\alpha\\ge0$ 局部化到含三终端的 2-连通块；③ 算 $\\Delta_{\\rm top}(7)$、证 $\\delta_{\\rm H}=o(n/\\log n)$；④ GAP-4／GAP-2 与三个未构造构件。"
        "禁止再用 $h$-向量非负性、单负块、ULC、低阶幂和加纯约束族、固定划分跨边单调性、coalescent 五类逐项非负、"
        "把 $s_0$ 当 $s_{\\min}$ 定标、按 $T_{\\rm c}$ 零点分类缩减定义域、掩码对桶键（D-377）。")
src = src[:i] + newq + src[j:]

a_d = "exact=D-376（R2441-A）："
i = src.find(a_d)
assert i >= 0 and src.count(a_d) == 1
j = src.find("\n", i)
D377 = ("\nexact=D-377（R2447-A）：桶级分解的键必须是边多重度向量 $\\alpha_h\\in\\{0,1,2\\}$（三进制 $\\sum_i\\alpha_i3^i$）；"
        "用有序掩码对 $m_1\\vert(m_2\\ll m)$ 作键时每个键唯一确定一个分裂，$\\tau$ 退化为单个 $\\Phi\\in\\{0,\\pm1,2\\}$，"
        "于是负桶恒等于 $(n,e)$／$(e,n)$ 对、$\\Sigma$ 恒等式出现伪失配（本轮首轮 362188 负桶、927/1190 失配）；"
        "凡以桶为单位的取号断言，须先断言键是多重度向量并核对 $2T_{\\rm c}=\\sum_\\alpha\\tau_\\alpha t^{\\vert\\alpha\\vert}$。")
src = src[:j] + D377 + src[j:]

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
