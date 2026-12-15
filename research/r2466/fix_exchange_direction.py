# -*- coding: utf-8 -*-
import re
from pathlib import Path

P = Path(r"d:\Users\15272\Desktop\AI4MATH\随机图去环数.md")
s = P.read_text(encoding="utf-8")
old = ("  exact+=(iv) 交换网格（PROVED）：在全部最优删集对中取 $\\vert B\\cap B'\\vert$ 最大者，则对任意 $s\\in S,t\\in T$，"
       "$B-s+t$ 与 $B'-t+s$ 都不是删集，否则与 $B'$ 或 $B$ 的公共部分增大；故存在极小见证 $W_{s,t}$ 使 "
       "$W_{s,t}\\cap S=\\{s\\}$、$W_{s,t}\\cap T=\\{t\\}$ 且 $W_{s,t}\\subseteq C\\cup\\{s,t\\}$。"
       "这给出完整 $d\\times d$ 双端见证网格；$536$ 个图上 $0$ 缺格。配对删点仅给 $\\tau_{\\rm pf}(H-s-t)\\ge d-2$，不能声称恰减 $1$。")
new = ("  exact+=(iv) 交换规避引理（PROVED，方向已复核）：在全部最优删集对中取 $\\vert B\\cap B'\\vert$ 最大者，则对任意 $s\\in S,t\\in T$，"
       "$B-s+t$ 不是删集，否则与 $B'$ 的公共部分增大；故存在极小见证 $W_{s,t}\\subseteq C\\cup\\{s\\}\\cup(T\\setminus\\{t\\})$，"
       "满足 $W_{s,t}\\cap S=\\{s\\}$、$s\\in W_{s,t}$、$t\\notin W_{s,t}$；对称地，$B'-t+s$ 给含 $t$、避开 $s$、"
       "在 $T$ 中唯一的见证。因此每个 $s$ 的私有见证族 $\\mathcal W_s$ 满足 $\\bigcap_{W\\in\\mathcal W_s}(W\\cap T)=\\varnothing$，"
       "即单个 $t$ 不能击中全部 $\\mathcal W_s$。不得把 $W_{s,t}$ 误读为同时含 $s,t$ 且双侧唯一；"
       "旧版“完整 $d\\times d$ 双端网格”作废。配对删点仅给 $\\tau_{\\rm pf}(H-s-t)\\ge d-2$，不能声称恰减 $1$。")
assert s.count(old) == 1, s.count(old)
s = s.replace(old, new, 1)
old2 = "object=R2466-A：交错区 $S$–$T$ 分隔数恰为 $d$，最大公共交给完整 $d\\times d$ 交换见证网格；$d=4,\\beta=1$ 排除线性见证 packing；$d\\le\\nu+2$ 已被否证，$d\\le2\\nu$ 待检。"
new2 = "object=R2466-A：交错区 $S$–$T$ 分隔数恰为 $d$，最大公共交给双侧私有见证族的逐点规避性质；$d=4,\\beta=1$ 排除线性见证 packing；$d\\le\\nu+2$ 已被否证，$d\\le2\\nu$ 待检。"
assert s.count(old2) == 1
s = s.replace(old2, new2, 1)
old3 = "R2307-A 穿跨引理改写为精确 $S$–$T$ 分隔与最大公共交交换网格"
new3 = "R2307-A 穿跨引理改写为精确 $S$–$T$ 分隔与最大公共交交换规避族"
assert s.count(old3) == 1
s = s.replace(old3, new3, 1)
lines = len(s.splitlines())
b = len(s.encode("utf-8"))
s = re.sub(r"object=文档统计：[^\n]*", f"object=文档统计：{lines} 行、{b} B", s, count=1)
P.write_bytes(s.encode("utf-8"))
print("bytes", b, "lines", lines)
