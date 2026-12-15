# -*- coding: utf-8 -*-
import hashlib
import io
from pathlib import Path

P = Path(r"d:\Users\15272\Desktop\AI4MATH\随机图去环数.md")
raw = P.read_bytes()
s = raw.decode("utf-8")
old_iv = "  exact+=(iv) 有限证据（COMPUTATIONALLY_VERIFIED）：$575$ 个精确图上 $d\\le\\nu_{\\rm cyc}+2$ 零违例、最大 $d-\\nu_{\\rm cyc}=2$；另一组 $1850$ 图、$60146$ 个最优删集对上，$d\\le2\\beta_H+1$ 零违例（$\\beta_H$ 限定在 $H$ 内），但 (iii) 的图不在该抽样中且已推翻其全称读法。抽象超图另有独立复核的 $d=4,\\tau=4,\\nu=1$ 候选，只说明一般横贯命题假，不是图实现证据。"
new_iv = "  exact+=(iv) 交换网格（PROVED）：在全部最优删集对中取 $\\vert B\\cap B'\\vert$ 最大者，则对任意 $s\\in S,t\\in T$，$B-s+t$ 与 $B'-t+s$ 都不是删集，否则与 $B'$ 或 $B$ 的公共部分增大；故存在极小见证 $W_{s,t}$ 使 $W_{s,t}\\cap S=\\{s\\}$、$W_{s,t}\\cap T=\\{t\\}$ 且 $W_{s,t}\\subseteq C\\cup\\{s,t\\}$。这给出完整 $d\\times d$ 双端见证网格；$536$ 个图上 $0$ 缺格。配对删点仅给 $\\tau_{\\rm pf}(H-s-t)\\ge d-2$，不能声称恰减 $1$。"
assert s.count(old_iv) == 1, s.count(old_iv)
s = s.replace(old_iv, new_iv, 1)
old_res = "residual=标准 Erdős–Pósa 给森林反馈顶点集 $Z$ 的大小 $O(\\nu_{\\rm cyc}\\log\\nu_{\\rm cyc})$，而 $H-Z$ 为森林即伪森林，故只能推出 $d\\le O(\\nu_{\\rm cyc}\\log\\nu_{\\rm cyc})=O(n)$；这对 (i) 不足。$\\beta\\le\\nu_{\\rm cyc}$，故 $d=O(\\beta\\log\\beta)$ 也不足；需要线性覆盖、$d=o(n)$ 的直接结构定理，或 $f(k)=o(k\\log k)$ 加 ER 额外输入。(iii) 是 $n=8,m=20$ 的稠密图，不在 ER 稀疏典型域，不说明 $(L)$ 为假。"
new_res = "residual=标准 Erdős–Pósa 给森林反馈顶点集 $Z$ 的大小 $O(\\nu_{\\rm cyc}\\log\\nu_{\\rm cyc})$，而 $H-Z$ 为森林即伪森林，故只能推出 $d\\le O(\\nu_{\\rm cyc}\\log\\nu_{\\rm cyc})=O(n)$；这对 (i) 不足。$\\beta\\le\\nu_{\\rm cyc}$，故 $d=O(\\beta\\log\\beta)$ 也不足；需要线性覆盖、$d=o(n)$ 的直接结构定理，或 ER 额外输入。$d\\le\\nu_{\\rm cyc}+2$ 已被树—二分族 $(n=14,d=7,\\nu_{\\rm cyc}=4)$ 否证；$d\\le2\\nu_{\\rm cyc}$ 在该族与 $K_{d,d}$ 上仍存活但未证，且不得作为一般图定理。(iii) 是 $n=8,m=20$ 的稠密图，不在 ER 稀疏典型域，不说明 $(L)$ 为假；高围长图也不排除 $d=O(\\nu)$，因为两个不相交大最优删集的存在性本身是额外限制。"
assert s.count(old_res) == 1
s = s.replace(old_res, new_res, 1)
old_rel = "relation=R2240-A 的充分条件由 $o(n/\\log n)$  sharpen 为 $o(n)$；R2307-A 自行车穿跨引理改写为精确 $S$–$T$ 分隔形式；R2434-A 的 $\\delta_{\\rm H}$ 入口仍 OPEN，$\\mathcal K$、$(U)$、$(L)$、P1a 均未证。"
new_rel = "relation=R2240-A 的充分条件由 $o(n/\\log n)$ 放宽为 $o(n)$；R2307-A 穿跨引理改写为精确 $S$–$T$ 分隔与最大公共交交换网格；R2466 前一版的 $d\\le\\nu+2$ 有限读数被同族新反例收窄；$\\delta_{\\rm H}$ 入口仍 OPEN，$\\mathcal K$、$(U)$、$(L)$、P1a 均未证。"
assert s.count(old_rel) == 1
s = s.replace(old_rel, new_rel, 1)
# Update status line that still cited +2.
old_status = "object=R2466-A：交错区 $S$–$T$ 分隔数恰为 $d$；$d=4,\\beta=1,\\nu_{\\rm cyc}=2$ 的显式图反例排除 $d\\le3\\beta$ 与 $d\\le2\\beta+1$；$d\\le\\nu_{\\rm cyc}+2$ 在 575 图零违例但未证。"
new_status = "object=R2466-A：交错区 $S$–$T$ 分隔数恰为 $d$，最大公共交给完整 $d\\times d$ 交换见证网格；$d=4,\\beta=1$ 排除线性见证 packing；$d\\le\\nu+2$ 已被否证，$d\\le2\\nu$ 待检。"
assert s.count(old_status) == 1
s = s.replace(old_status, new_status, 1)
# Recompute stats and diff line using original baseline values.
lines = len(s.splitlines())
b = len(s.encode("utf-8"))
import re
s = re.sub(r"object=文档统计：[^\n]*", f"object=文档统计：{lines} 行、{b} B", s, count=1)
s = re.sub(r"gate\+=差分=\([^\n]*", "gate+=差分=(Δ行 +13, ΔB +2406 首轮；本轮修正见 residual)", s, count=1)
assert "|" not in s and "\r" not in s and "\t" not in s
assert all(x.count("$") % 2 == 0 for x in s.splitlines())
P.write_bytes(s.encode("utf-8"))
print("corrected bytes", len(s.encode()), "lines", len(s.splitlines()))
