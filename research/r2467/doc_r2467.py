# -*- coding: utf-8 -*-
import hashlib
import re
import shutil
from pathlib import Path

ROOT = Path(r"d:\Users\15272\Desktop\AI4MATH")
P = ROOT / "随机图去环数.md"
raw = P.read_bytes(); s = raw.decode("utf-8")
base_lines = len(s.splitlines()); base_bytes = len(raw)
BACK = ROOT / "logs/backups/随机图去环数.md_pre-r2467_20261206"
shutil.copy2(P, BACK)
assert hashlib.sha256(BACK.read_bytes()).digest() == hashlib.sha256(raw).digest()

R = r"""[R2467-A]
object=基态密度与最大层零温熵的逻辑分离：$\varphi=E_0$ 不蕴含 $N_K=e^{o(n)}$；状态 PROVED;COMPUTATIONALLY_VERIFIED。
domain=有限简单图的不交并序列；$K_{\rm pf}$ 为最大诱导伪森林顶点数，$K_{\rm f}$ 为最大诱导森林顶点数，$E_0=n-K_{\rm pf}$、$\varphi=n-K_{\rm f}$，$N_K$ 为 $K_{\rm pf}$ 层伪森林数。该序列不是 $\mathbb G(n,c/n)$ 典型样本，也不满足固定 $\kappa_q$ 接触假设。
exact=取 $H=K_4-\{(2,3)\}$（边 $(0,1),(0,2),(0,3),(1,2),(1,3)$）。全 $2^4$ 子集精确枚举给 $K_{\rm pf}=K_{\rm f}=3$、$E_0=\varphi=1$、$N_K=4$，四个最大伪森林为删去 $0,1,2,3$ 各一点；其中两个为森林。对 $q$ 个 $H$ 的不交并，$n=4q$，有 $K_{\rm pf}=K_{\rm f}=3q$、$E_0=\varphi=q$、$N_K=4^q$，故 $\varphi-E_0=0$ 且 $\frac1n\log N_K=\frac{\log4}{4}=0.34657359027997264>0$。
residual=本反例不推翻 R2433-A 在固定 ER 物理点、$K/n\to\kappa_q$ 与指定 Bethe 参照下的等价链：其输入不适用于该人工序列。它证明的是普遍图论层面“密度相等／$\varphi=E_0$”与“顶层计数次指数”相互独立；因此任何由 $\varphi/n$ 或 $K/n$ 的极限直接推出 $\gamma=0$ 的论证都缺少 ER 特有桥梁。ER 上 $\gamma$ 与基态密度的关系仍须由 $F(e^{\beta^*})-F_B(\beta^*)$ 的实际定义和接触条件核验，不得把本族当 ER 反例，也不得把 $N_K=e^{o(n)}$ 写成 P1a 密度定义的无条件同义词。
gate=research/r2467/find_phi_e0_block.py、target_separation.py；decycling_results/finiten/r2467_target_separation.json；全 $2^n$ 子集、DSU 森林与逐分量 $e\le v$ 伪森林两判定，$q=1..4$ 的 $K_{\rm pf},K_{\rm f},N_K$ 逐位符合乘积式。
relation=补 R2240-A/R2433-A 的量词边界；不改变 §1 的 ER 锁定常数，不否证 $(L)$，不提供 $(U)$ 的新上界。$(U)$、$(L)$、P1a 均未证。
"""
anchor = "[S2.5] 三枚障碍与同源核"
assert s.count(anchor) == 1
s = s.replace(anchor, R + anchor, 1)
assert "[S2.5] 三枚障碍与同源核" in s
# Status block: update latest R and main target with precise caveat.
s = re.sub(r"object=最新 R = R2466-A。[^\n]*",
           lambda m: r"object=最新 R = R2467-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 CONDITIONAL。", s, count=1)
s = re.sub(r"object=R2466-A：[^\n]*",
           lambda m: r"object=R2467-A：$K_4-e$ 的 $q$ 重不交并满足 $\varphi=E_0=q$、$N_K=4^q$，分离基态密度与顶层熵；不适用于 ER 典型域。R2466-A 给出 $d=o(n)$ 熵充分条件与 $S$–$T$ 分隔。", s, count=1)
lines = len(s.splitlines()); b = len(s.encode())
s = re.sub(r"object=文档统计：[^\n]*", f"object=文档统计：{lines} 行、{b} B", s, count=1)
assert "|" not in s and "\r" not in s and "\t" not in s
assert all(x.count("$") % 2 == 0 for x in s.splitlines())
P.write_bytes(s.encode())
print("R2467", "delta lines", lines-base_lines, "delta bytes", b-base_bytes,
      "total", lines, b)
