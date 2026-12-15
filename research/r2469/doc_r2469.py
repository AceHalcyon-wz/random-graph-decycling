# -*- coding: utf-8 -*-
import hashlib
import re
import shutil
from pathlib import Path

ROOT = Path(r"d:\Users\15272\Desktop\AI4MATH")
P = ROOT / "随机图去环数.md"
raw = P.read_bytes(); s = raw.decode()
base_lines = len(s.splitlines()); base_bytes = len(raw)
BACK = ROOT / "logs/backups/随机图去环数.md_pre-r2469_20261206"
shutil.copy2(P, BACK)
assert hashlib.sha256(BACK.read_bytes()).digest() == hashlib.sha256(raw).digest()

R = r"""[R2469-A]
object=$K$ 的顶点／边 Lipschitz 集中与 P1a 的单侧化：密度目标只需构造足够大的伪森林，不需 $N_K=e^{o(n)}$；状态 PROVED;COMPUTATIONALLY_VERIFIED。
domain=任意有限简单图；$K=k_{\max}$ 为最大诱导伪森林大小，$K_{\rm f}$ 为最大诱导森林大小，$E_0=n-K$、$\varphi=n-K_{\rm f}$；ER 率级陈述另限 $c>1$ 固定。
exact=(i) 顶点 Lipschitz（PROVED，两行）：删去顶点 $v$ 的全部关联边后，$G-v$ 的任意伪森林仍是 $G$ 的伪森林，故 $K(G-v)\le K(G)$；反之若 $A$ 是 $G$ 的最大伪森林且 $v\in A$，则 $A\setminus\{v\}$ 是 $G-v$ 的伪森林，若 $v\notin A$ 则 $A$ 已是 $G-v$ 的伪森林，故 $K(G)\le K(G-v)+1$。于是 $0\le K(G)-K(G-v)\le1$；$K_{\rm f}$ 同理。逐顶点暴露 $n$ 个星邻接得 Azuma 型 $\Pr[\vert K-\mathbb EK\vert\ge\varepsilon n]\le2e^{-\varepsilon^2n/2}$（常数随鞅约定可改），故 $K/n-\mathbb EK/n\to0$ whp；不需要 $(L)$、$N_K$ 或解空间连通。
  exact+=(ii) 单边 Lipschitz（PROVED）：加边 $e=uv$ 时 $K(G+e)\le K(G)\le K(G+e)+1$。下界由旧合法集仍合法；上界取 $G+e$ 的最大伪森林 $A$，若 $G[A]$ 伪森林则 $K(G)\ge K(G+e)$，否则 $e$ 必在 $G[A]$ 的某个超额分量中，删去 $u$ 后必恢复每分量 $e_C\le v_C$（至少删去一条边且可能分裂分量），故 $K(G)\ge\vert A\vert-1$。删边情形反向。门：$n\le6$ 的 $12093$ 次单边切换与逐顶点删除，最大跳变 $1$；decycling_results/finiten/r2469_lipschitz.json。
  exact+=(iii) P1a 单侧化（PROVED-归约）：由 $E_0\le\varphi\le E_0+o(n)$，密度 P1a 等价于 $K/n\to\kappa_q$。条件于 E′ 的局部稳定，$\limsup K/n\le\kappa_q$；现有上界 $u_\infty$ 只给 $\liminf K/n\ge1-u_\infty$。故剩余的构造性密度义务是 $\liminf K/n\ge\kappa_q$，即对每个 $\varepsilon>0$ whp 存在大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林。$N_K$ 的大小、$\delta_{\rm H}$ 与 $(L)$ 均不进入这一存在性陈述。
residual=(i) 的集中只把 P1a 化为 $\mathbb EK/n$ 的极限，不定出该极限；(iii) 的上侧仍条件于 E′，无条件版本使用 $\ell_{\rm LP}$ 或 $\ell(2\text{核})$。不得把“存在近最大伪森林”与“最大层次指数多个解”混为一谈。$(U)$、$(L)$、P1a 未证。
relation=R2468-A 的直接推论；为 P1a 提供独立于顶层熵与 Kahn 的构造性靶形。R2240-A/R2466-A 的 Hamming 计数只在需要 $N_K$ 时相关。
"""
anchor = "[S2.5] 三枚障碍与同源核"
assert s.count(anchor) == 1
s = s.replace(anchor, R + anchor, 1)
s = re.sub(r"object=最新 R = R2468-A。[^\n]*",
           lambda m: r"object=最新 R = R2469-A。P1a 未达成；$K/n$ 已证指数集中，剩余为 $\mathbb EK/n\to\kappa_q$ 的单侧构造；$(U)$、$(L)$ 未证。", s, count=1)
s = re.sub(r"object=主靶：[^\n]*",
           lambda m: r"object=主靶：构造 $(\kappa_q-\varepsilon)n$ 大小的诱导伪森林（P1a 密度下界），并确定 $\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $\tau$ 为独立顶层熵／Kahn 弧。", s, count=1)
s = re.sub(r"object=R2468-A：[^\n]*",
           lambda m: r"object=R2469-A：$K$ 在顶点／单边改变下跳变 $\le1$，Azuma 给 $K/n$ 集中；P1a 只剩 $\liminf K/n\ge\kappa_q$ 的构造，不需 $N_K$ 次指数。R2468-A 已分离密度与顶层熵。", s, count=1)
s = re.sub(r"object=下一动作：[^\n]*",
           lambda m: r"object=下一动作：① 用 2-核度剖面、剥叶／环装配或 min-sum 解码构造 $(\kappa_q-\varepsilon)n$ 伪森林并证 whp；② 给 $\mathbb EK/n$ 的匹配下界；③ 桶级 $\tau_\alpha\ge0$ 与 $(U)$ 并行。", s, count=1)
lines = len(s.splitlines()); b = len(s.encode())
s = re.sub(r"object=文档统计：[^\n]*", f"object=文档统计：{lines} 行、{b} B", s, count=1)
assert "|" not in s and "\r" not in s and "\t" not in s
assert all(x.count("$") % 2 == 0 for x in s.splitlines())
P.write_bytes(s.encode())
print("R2469", lines-base_lines, b-base_bytes, lines, b)
