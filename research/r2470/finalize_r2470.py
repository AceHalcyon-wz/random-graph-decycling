# -*- coding: utf-8 -*-
import re
from pathlib import Path

P = Path(r"d:\Users\15272\Desktop\AI4MATH\随机图去环数.md")
s = P.read_text(encoding="utf-8")
old = "object=R2469-A：$K$ 在顶点／单边改变下跳变 $\\le1$，Azuma 给 $K/n$ 集中；P1a 只剩 $\\liminf K/n\\ge\\kappa_q$ 的构造，不需 $N_K$ 次指数。R2468-A 已分离密度与顶层熵。"
new = "object=R2469-A：$K$ 在顶点／单边改变下跳变 $\\le1$，Azuma 给 $K/n$ 集中；P1a 化为确定 $\\mathbb EK/n$ 的极限。$\\liminf K/n\\ge\\kappa_q$ 仅是 $\\theta_*=\\theta_{RS}$ 假设下的构造义务，不需 $N_K$ 次指数。"
assert s.count(old) == 1
s = s.replace(old, new, 1)
oldq = "exact=队首（R2466-A 后）：① 最大解集的簇数 $Q$ 与簇内直径分别计数，不把 $\\delta_{\\rm H}=o(n)$ 当必要条件；简单环 packing 只在单簇内使用，标准 EP 的 $O(\\nu\\log\\nu)$ 不足以走 R2466-A(i)；② 回到桶级 $\\tau_\\alpha\\ge0$ 的非单射／代数机制；③ 串约化核上的 $\\tau_\\beta\\ge0$ 与骨架表族闭合；④ $\\Delta_{\\rm top}(7)$；⑤ GAP-4／GAP-2。禁止桶级纯移动单射及 R2464-A 已列七族规则。"
newq = "exact=队首（R2470 口径校正后）：① 密度 P1a：确定 $\\mathbb EK/n$ 的极限并给出匹配的诱导伪森林构造；$\\kappa_q$ 仅在 $\\theta_{RS}$ 精确时为目标，禁止把 $N_K=e^{o(n)}$ 当密度必要条件；② 判定 $\\theta_{RS}$ 与 $\\theta_*$ 的关系，或将 E′ 的局部稳定条件严格化；③ $(L)$ 作为独立顶层熵弧，按簇数与簇内体积计数，标准 EP 的 $O(\\nu\\log\\nu)$ 不足以走 R2466-A(i)；④ 桶级 $\\tau_\\alpha\\ge0$、串约化核与 GAP-4／GAP-2 并行。禁止桶级纯移动单射及 R2464-A 已列七族规则。"
assert s.count(oldq) == 1
s = s.replace(oldq, newq, 1)
anchor = "relation=R2468-A 的直接推论；为 P1a 提供独立于顶层熵与 Kahn 的构造性靶形。R2240-A/R2466-A 的 Hamming 计数只在需要 $N_K$ 时相关。"
add = anchor + "\nsource=文献范围：arXiv:2603.03076v2 的最大诱导树集中于 $p\\gg n^{-1/2}\\log^{3/2}n$，arXiv:2101.08190 的最大诱导森林二点集中于稠密 $p$ 常数；二者均不覆盖固定 $c/n$ 的线性 $K$，不得引用为 P1a 进展。在线顶点序贪心在 $n\\le20,c=3,4$ 的删除比例 $0.1$–$0.5$，无竞争力，不作为新机制。"
assert s.count(anchor) == 1
s = s.replace(anchor, add, 1)
lines = len(s.splitlines()); b = len(s.encode("utf-8"))
s = re.sub(r"object=文档统计：[^\n]*", f"object=文档统计：{lines} 行、{b} B", s, count=1)
assert "|" not in s and "\r" not in s and "\t" not in s
assert all(x.count("$") % 2 == 0 for x in s.splitlines())
P.write_bytes(s.encode("utf-8"))
print(lines, b)
