# -*- coding: utf-8 -*-
import re
from pathlib import Path

ROOT = Path(r"d:\Users\15272\Desktop\AI4MATH")
P = ROOT / "随机图去环数.md"
R = ROOT / "README.md"
s = P.read_text(encoding="utf-8")

repls = [
("exact=(i) 定义：P1a 的密度陈述为 $\\varphi(G_n)/n\\to1-\\theta_{RS}$（或同一显式基态常数）；由 $0\\le\\varphi-E_0=o(n)$，等价于 $K/n=k_{\\max}/n\\to\\kappa_q=1-\\theta_{RS}$。",
 "exact=(i) 定义：P1a 的密度陈述为 $E_0/n$ 与 $\\varphi/n$ 的上下极限合拢到同一常数 $\\theta_*$；由 $0\\le\\varphi-E_0=o(n)$，等价于 $K/n=k_{\\max}/n$ 的上下极限合拢到 $\\kappa_*=1-\\theta_*$。$\\kappa_q=1-\\theta_{RS}$ 只是“$\\theta_{RS}$ 为真值”工作假设下的候选值，不是已证等式；E′ 只给条件性下界 $\\theta_*\\ge\\theta_{RS}$，SA 上界 $0.1404$ 与 $u_\\infty$ 仍允许 $\\theta_*>\\theta_{RS}$。"),
("object=根：P1a 密度陈述为 $\\varphi(G)/n\\to1-\\theta_{RS}$，等价于 $K/n\\to\\kappa_q$（R2468-A）；$K/n$ 的接触与集中仍 GAP。",
 "object=根：P1a 密度陈述为 $E_0/n$ 与 $\\varphi/n$ 的上下极限合拢到 $\\theta_*$，等价于 $K/n$ 的上下极限合拢到 $\\kappa_*=1-\\theta_*$；$\\kappa_q$ 仅为 $\\theta_{RS}$ 精确时的候选（R2468-A/R2470 修正）。$K/n$ 的接触与集中仍 GAP。"),
("exact+=(iii) P1a 单侧化（PROVED-归约）：由 $E_0\\le\\varphi\\le E_0+o(n)$，密度 P1a 等价于 $K/n\\to\\kappa_q$。条件于 E′ 的局部稳定，$\\limsup K/n\\le\\kappa_q$；现有上界 $u_\\infty$ 只给 $\\liminf K/n\\ge1-u_\\infty$。故剩余的构造性密度义务是 $\\liminf K/n\\ge\\kappa_q$，即对每个 $\\varepsilon>0$ whp 存在大小至少 $(\\kappa_q-\\varepsilon)n$ 的诱导伪森林。$N_K$ 的大小、$\\delta_{\\rm H}$ 与 $(L)$ 均不进入这一存在性陈述。",
 "exact+=(iii) P1a 单侧化（PROVED-归约）：由 $E_0\\le\\varphi\\le E_0+o(n)$，密度 P1a 等价于 $K/n$ 的上下极限合拢。若采用 $\\theta_*=\\theta_{RS}$ 工作假设，条件于 E′ 的局部稳定有 $\\limsup K/n\\le\\kappa_q$，剩余构造义务是 $\\liminf K/n\\ge\\kappa_q$，即对每个 $\\varepsilon>0$ whp 存在大小至少 $(\\kappa_q-\\varepsilon)n$ 的诱导伪森林；若 $\\theta_*>\\theta_{RS}$，该目标过强，应把 $\\kappa_q$ 换成 $\\kappa_*$。现有上界 $u_\\infty$ 无条件给 $\\liminf K/n\\ge1-u_\\infty$。$N_K$ 的大小、$\\delta_{\\rm H}$ 与 $(L)$ 均不进入这一存在性陈述。"),
("object=最新 R = R2469-A。P1a 未达成；$K/n$ 已证指数集中，剩余为 $\\mathbb EK/n\\to\\kappa_q$ 的单侧构造；$(U)$、$(L)$ 未证。",
 "object=最新 R = R2469-A（R2470 口径修正）。P1a 未达成；$K/n$ 已证指数集中，剩余为确定其极限并使上下密度合拢；$\\kappa_q$ 仅为候选值。$(U)$、$(L)$ 未证。"),
("object=主靶：构造 $(\\kappa_q-\\varepsilon)n$ 大小的诱导伪森林（P1a 密度下界），并确定 $\\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $\\tau$ 为独立顶层熵／Kahn 弧。",
 "object=主靶：确定 $\\mathbb EK/n$ 的极限并构造匹配的诱导伪森林；在 $\\theta_{RS}$ 精确假设下目标尺寸为 $(\\kappa_q-\\varepsilon)n$，否则为未知 $\\kappa_*$。$N_K=e^{o(n)}$ 与桶级 $\\tau$ 为独立顶层熵／Kahn 弧。"),
("object=下一动作：① 用 2-核度剖面、剥叶／环装配或 min-sum 解码构造 $(\\kappa_q-\\varepsilon)n$ 伪森林并证 whp；② 给 $\\mathbb EK/n$ 的匹配下界；③ 桶级 $\\tau_\\alpha\\ge0$ 与 $(U)$ 并行。",
 "object=下一动作：① 用 2-核度剖面、剥叶／环装配或 min-sum 解码改进 $K/n$ 的构造性下界并证 whp；② 判定 $\\theta_{RS}$ 是否为真值，或给出 $\\theta_*$ 的新显式候选；③ 桶级 $\\tau_\\alpha\\ge0$ 与 $(U)$ 并行。"),
("exact=有熵危机的参数点（ER $c\\in[4,5.4]$、M2 $d\\ge5$）上，$$P1a\\iff F(e^{β^*})=F_{\\rm Bethe}(β^*)",
 "exact=有熵危机的参数点（ER $c\\in[4,5.4]$、M2 $d\\ge5$）上，在 $\\theta_{RS}$ 精确且采用自由能值合拢口径时，$$F(e^{β^*})=F_{\\rm Bethe}(β^*)"),
]
for old, new in repls:
    assert s.count(old) == 1, (s.count(old), old[:90])
    s = s.replace(old, new, 1)
lines = len(s.splitlines()); b = len(s.encode())
s = re.sub(r"object=文档统计：[^\n]*", f"object=文档统计：{lines} 行、{b} B", s, count=1)
P.write_bytes(s.encode())

r = R.read_text(encoding="utf-8")
old = "密度 P1a 等价于 $K/n\\to\\kappa_q$，不是 $N_K=e^{o(n)}$；$gap=0$／$(L)$ 是自由能值与顶层熵的更强独立条件。直接缺口为 $K/n$ 的接触与集中；"
new = "密度 P1a 是 $K/n$ 的上下极限合拢到 $\\kappa_*$（$\\kappa_q$ 仅为 $\\theta_{RS}$ 精确时的候选），不是 $N_K=e^{o(n)}$；$gap=0$／$(L)$ 是自由能值与顶层熵的更强独立条件。直接缺口为确定 $K/n$ 的极限；"
assert r.count(old) == 1
r = r.replace(old, new, 1)
R.write_text(r, encoding="utf-8", newline="\n")
print("fixed target semantics", lines, b)
