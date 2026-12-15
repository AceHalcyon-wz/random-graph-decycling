# -*- coding: utf-8 -*-
import re
from pathlib import Path
P = Path(r"d:\Users\15272\Desktop\AI4MATH\随机图去环数.md")
s = P.read_text(encoding="utf-8")
anchor = "relation=R2240-A 的充分条件由 $o(n/\\log n)$ 放宽为 $o(n)$；"
assert s.count(anchor) == 1
insert = ("exact+=(v) 直径—计数分离（PROVED-逻辑）：R2240-A 的球覆盖以全部最大集位于单一半径 $d$ 的球内为前提；一般有多个相距很远的簇时，"
          "$N_K\\le Q\\binom Kd\\binom{n-K}d$，$Q$ 为簇数。故 $\\delta_{\\rm H}=\\Theta(n)$ 不蕴含 $N_K$ 指数，"
          "也不与 $(L)$ 矛盾；反之 $\\delta_{\\rm H}=o(n)$ 只是充分条件而非必要条件。"
          "ER 精确样本 $n\\le36$ 中已有多例 $\\delta_{\\rm H}=2E_0$（两删集不相交），故不能把“存在两个相距 $\\Theta(n)$ 的最大集”"
          "当作稀有或已排除结构；真正计数义务是 $\\log Q=o(n)$ 加每簇 $d=o(n)$，而不是单独控制直径。\n")
s = s.replace(anchor, insert + anchor, 1)
old = "object=主靶：$\\delta_{\\rm H}=o(n)$ 的结构证明（R2466-A(i) 已把原 $o(n/\\log n)$ 条件放宽）与桶级 $\\tau_\\alpha\\ge0$ 并行；$(U)$ 侧仍为 GAP-4／GAP-2。"
new = "object=主靶：最大解集的“簇数×每簇体积”计数（R2466-A(v)：直径界只是充分分支）与桶级 $\\tau_\\alpha\\ge0$ 并行；$(U)$ 侧仍为 GAP-4／GAP-2。"
assert s.count(old) == 1
s = s.replace(old, new, 1)
oldq = "① 最大伪森林对称差的简单环 packing 界 $d\\le C\\nu_{\\rm cyc}+C'$——先证或在稀疏大图中否证 $d=O(\\nu_{\\rm cyc})$；标准 EP 的 $O(\\nu\\log\\nu)$ 只给 $O(n)$，不足以走 R2466-A(i)；② 若线性界失败，改证 ER-whp $d=o(n)$，不得把一般图反例外推为 $(L)$ 失败；"
newq = "① 最大解集的簇数 $Q$ 与簇内直径分别计数，不把 $\\delta_{\\rm H}=o(n)$ 当必要条件；简单环 packing 只在单簇内使用，标准 EP 的 $O(\\nu\\log\\nu)$ 不足以走 R2466-A(i)；② 回到桶级 $\\tau_\\alpha\\ge0$ 的非单射／代数机制；"
assert s.count(oldq) == 1
s = s.replace(oldq, newq, 1)
lines = len(s.splitlines()); b = len(s.encode())
s = re.sub(r"object=文档统计：[^\n]*", f"object=文档统计：{lines} 行、{b} B", s, count=1)
P.write_bytes(s.encode())
print(lines, b)
