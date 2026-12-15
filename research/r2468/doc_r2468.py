# -*- coding: utf-8 -*-
import hashlib
import re
import shutil
from pathlib import Path

ROOT = Path(r"d:\Users\15272\Desktop\AI4MATH")
P = ROOT / "随机图去环数.md"
README = ROOT / "README.md"
raw = P.read_bytes(); s = raw.decode("utf-8")
base_lines = len(s.splitlines()); base_bytes = len(raw)
BACK = ROOT / "logs/backups/随机图去环数.md_pre-r2468_20261206"
shutil.copy2(P, BACK)
assert hashlib.sha256(BACK.read_bytes()).digest() == hashlib.sha256(raw).digest()

R = r"""[R2468-A]
object=P1a 密度目标与 $(L)$ 顶层熵目标的正式分离；R2433-A 的“P1a iff gap=0”收窄为自由能值等式，不是基态密度的必要条件；状态 PROVED-逻辑;FALSE-作为普遍等价。
exact=(i) 定义：P1a 的密度陈述为 $\varphi(G_n)/n\to1-\theta_{RS}$（或同一显式基态常数）；由 $0\le\varphi-E_0=o(n)$，等价于 $K/n=k_{\max}/n\to\kappa_q=1-\theta_{RS}$。$(L)$ 则是 $\frac1n\log N_K\to0$（或 $\limsup=0$），是同一最大层的计数熵条件。二者一个约束 $K$ 的位置，一个约束该层的高度，不是同一量词。
  exact+=(ii) 反例：R2467-A 的 $q$ 重 $K_4-e$ 并满足 $K/n=3/4$、$\varphi/n=E_0/n=1/4$、$N_K=4^q=e^{(\log4/4)n}$。故在一般图序列上，密度常数存在且 $\varphi=E_0$ 与 $\gamma:=\frac1n\log N_K>0$ 可同时成立。该例不满足 ER 接触假设，故只否定“由密度／$\varphi=E_0$ 普遍推出 $(L)$”，不否定 ER 上可能存在的额外结构定理。
  exact+=(iii) 自由能解释：若在 $\beta^*$ 附近顶层主导，$F(\beta^*)=\beta^*K/n+\gamma+o(1)$，而 $\partial_\beta F(\beta^*)=K/n+o(1)$；加性常数 $\gamma$ 改变自由能值，不改变其 $\beta$-导数。因此 $F(e^{\beta^*})=F_B(\beta^*)$ 或 $gap=0$ 是自由能值／零温熵的合拢，$K/n\to\kappa_q$ 是导数／基态能量的合拢；前者严格强于后者，除非另证 ER 上 $\gamma=0$ 或 $\gamma$ 不影响所讨论的等式。
residual=R2433-A(i)、R2434-A(i)、§2.0 根节点与 §2.1 的“P1a iff (L)”应按上述范围读作“固定 ER 物理点的自由能值合拢 iff gap=0”，不得再作为 P1a 密度定义的无条件等价。P1a 的直接缺口是 $K/n$ 向 $\kappa_q$ 的接触与集中：需要排除 $K\ge\kappa_qn+\varepsilon n$ 与 $K\le\kappa_qn-\varepsilon n$ 两侧，而不是先证 $N_K=e^{o(n)}$。$(L)$、$\mathcal K$、$\delta_{\rm H}$ 与顶层计数仍是独立的零温熵／自由能值问题；它们可提供 $K/n$ 的控制，但不再是 P1a 的同义语。
gate=R2467-A 的全子集精确门与 $q=1..4$ 乘积；decycling_results/finiten/r2467_target_separation.json；本块为定义与导数逻辑，无数值外推。
relation=修正 R2433-A/R2434-A 的目标量词；不推翻其 $gap$ 恒等式本身，只推翻“$gap=0$ 是密度 P1a 必要条件”的读法。ER 上 $\gamma$ 是否为 $0$、以及 $\gamma>0$ 是否会迫使 $K/n\ne\kappa_q$，仍 OPEN。
"""
anchor = "[S2.5] 三枚障碍与同源核"
assert s.count(anchor) == 1
s = s.replace(anchor, R + anchor, 1)

# Replace the two current root/contact equivalences with corrected scope.
old_root = "object=根：P1a 为 $\\varphi(G)/n$ 于 M1 的极限（GAP，未达成）；$(U)$、$(L)$ 均未证，$\\mathcal K$ CONDITIONAL。收紧（R2433-A）：$\\ge$ 半边无条件（KK 包络与 $Z\\ge\\lambda^{k_{\\max}}$），故 $\\mathrm{P1a}\\iff F(e^{β^*})\\le F_{\\rm Bethe}(β^*)\\iff gap=0\\iff(L)$，$(U)$ 是该数的上侧读数、无第三障碍。"
new_root = "object=根：P1a 密度陈述为 $\\varphi(G)/n\\to1-\\theta_{RS}$，等价于 $K/n\\to\\kappa_q$（R2468-A）；$K/n$ 的接触与集中仍 GAP。$(L)$ 是 $N_K=e^{o(n)}$ 的独立顶层熵条件，$gap=0$ 是自由能值合拢而非密度极限的必要条件；$(U)$ 为同一自由能值的上侧读数，$\\mathcal K$ CONDITIONAL。"
assert s.count(old_root) == 1
s = s.replace(old_root, new_root, 1)
old_contact = "exact=收紧（R2433-A）：$\\ge$ 半边无条件，故上式压成 $P1a\\iff F(e^{β^*})\\le F_{\\rm Bethe}(β^*)\\iff gap=0\\iff(L)$；$(U)$ 为上侧读数、$(L)$ 为下侧，二者非独立；全部障碍只剩 $gap$。"
new_contact = "exact=收窄（R2468-A，修正 R2433-A）：$F(e^{β^*})\\le F_B(β^*)$、$gap=0$ 与 $(L)$ 是自由能值／顶层熵的等价链，不是密度 P1a 的必要条件；密度 P1a 只需 $K/n\\to\\kappa_q$。$(U)$ 与 $(L)$ 分别是该自由能值的上、下侧读数；$K/n$ 的接触与集中是独立缺口。"
assert s.count(old_contact) == 1
s = s.replace(old_contact, new_contact, 1)
# Current one-line final judgment.
old_final = "exact=P1a 未达成；$(U)$／$(L)$ 均未证；$\\mathcal K$ CONDITIONAL。全项目只剩一条思想级义务（$\\mathcal K$，代表元 $T_{\\rm c}\\succeq0$／交叉引理 $Cross(U,e)\\succeq0$）与一条独立入口（$\\delta_{\\rm H}=o(n/\\log n)$），外加一个有限检查（GAP-4）。任何“已闭合”“已解决”的读法须以 §8 状态语义与 §10.4 闸门为准。"
new_final = "exact=P1a 未达成；直接缺口是 $K/n\\to\\kappa_q$ 的接触与集中（R2468-A）。$(U)$／$(L)$ 均未证；$(L)$ 是独立的顶层熵目标，$\\mathcal K$ CONDITIONAL。任何“已闭合”“已解决”的读法须以 §8 状态语义与 §10.4 闸门为准。"
assert s.count(old_final) == 1
s = s.replace(old_final, new_final, 1)

# Replace status block lines by prefix, preserving <=12 lines.
s = re.sub(r"object=最新 R = R2467-A。[^\n]*",
           lambda m: r"object=最新 R = R2468-A。P1a 未达成；直接缺口 $K/n\to\kappa_q$；$(U)$、$(L)$ 未证，$\mathcal K$ CONDITIONAL。", s, count=1)
s = re.sub(r"object=主靶：[^\n]*",
           lambda m: r"object=主靶：$K/n$ 向 $\kappa_q$ 的接触与集中（密度 P1a；R2468-A）；桶级 $\tau_\alpha\ge0$、$(L)$ 顶层熵与 $(U)$ 自由能值为并行弧。", s, count=1)
s = re.sub(r"object=R2467-A：[^\n]*",
           lambda m: r"object=R2468-A：$K/n$ 约束基态密度，$\frac1n\log N_K$ 是独立顶层熵；$K_4-e$ 的不交并证明二者可分离，R2433-A 的 P1a iff gap=0 收窄为自由能值命题。", s, count=1)
s = re.sub(r"object=下一动作：[^\n]*",
           lambda m: r"object=下一动作：① 证 $K/n\to\kappa_q$：排除 $K\ge(\kappa_q+\varepsilon)n$ 与 $K\le(\kappa_q-\varepsilon)n$；② 用层剖面／构造／min-sum 控制接触，而非把 $N_K=e^{o(n)}$ 当密度必要条件；③ 桶级 $\tau_\alpha\ge0$ 与 GAP-4／GAP-2 并行。", s, count=1)
lines = len(s.splitlines()); b = len(s.encode())
s = re.sub(r"object=文档统计：[^\n]*", f"object=文档统计：{lines} 行、{b} B", s, count=1)
assert "[S2.5] 三枚障碍与同源核" in s
assert "|" not in s and "\r" not in s and "\t" not in s
assert all(x.count("$") % 2 == 0 for x in s.splitlines())
P.write_bytes(s.encode())

r = README.read_text(encoding="utf-8")
old_readme = "P1a/P1b/P2 未达成；**课题表述已收紧**（R2433-A／R2434-A）：P1a $\\iff gap=0\\iff N_{k_{\\max}}=e^{o(n)}$，$(U)$ 为同一数的上侧；可能性空间压成 $\\delta_{\\rm H}=o(n/\\log n)$ 一条开放入口加 GAP-4 有限检查，有根／行列式载体已按顶层税整族排除；Kahn／MTP／交叉引理恢复为并行主攻（公开猜想不作停工理由，R2435-A）。"
new_readme = "P1a/P1b/P2 未达成；**目标量词已校正**（R2468-A）：密度 P1a 等价于 $K/n\\to\\kappa_q$，不是 $N_K=e^{o(n)}$；$gap=0$／$(L)$ 是自由能值与顶层熵的更强独立条件。直接缺口为 $K/n$ 的接触与集中；桶级 $\\tau$、Kahn／MTP、$(U)$ 与 $\\delta_{\\rm H}$ 作为提供层控制或自由能值工具的并行弧，公开猜想不作停工理由。"
assert r.count(old_readme) == 1, r.count(old_readme)
r = r.replace(old_readme, new_readme, 1)
README.write_text(r, encoding="utf-8", newline="\n")
print("R2468", "delta lines", lines-base_lines, "delta bytes", b-base_bytes,
      "total", lines, b)
