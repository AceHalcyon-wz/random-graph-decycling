# -*- coding: utf-8 -*-
import hashlib
import os
import re
import shutil
from pathlib import Path

ROOT = Path(r"D:\Users\15272\Desktop\AI4MATH")
P = ROOT / "随机图去环数.md"
raw = P.read_bytes()
s = raw.decode("utf-8")
base_lines = len(s.splitlines())
base_bytes = len(raw)
BACK = ROOT / "logs/backups/随机图去环数.md_pre-r2471_20261211"
shutil.copy2(P, BACK)
assert hashlib.sha256(BACK.read_bytes()).digest() == hashlib.sha256(raw).digest()

R = r"""[R2471-A]
object=伪森林去环的总圈秩半界、奇秩块匹配税与朴素块分解 no-go；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=一切有限简单图；$C$ 为连通分量，$B(C)$ 为块，$r(B)=\vert E(B)\vert-\vert V(B)\vert+1$，$b_{\rm odd}(C)=\#\{B\in B(C):r(B)\text{ 为奇数}\}$，$E_0$ 为最小伪森林去环数。
exact=(i) 总圈秩半界（PROOF_CANDIDATE）：$E_0(G)\le\sum_C\lfloor r(C)/2\rfloor\le\lfloor r(G)/2\rfloor$，$r(C)=\vert E(C)\vert-\vert V(C)\vert+1$；等价最大诱导伪森林大小 $K\ge n-\sum_C\lfloor r(C)/2\rfloor$。
exact=(ii) 块匹配税（PROOF_CANDIDATE）：$E_0(C)\le\sum_{B\in B(C)}\lfloor r(B)/2\rfloor+\lfloor b_{\rm odd}(C)/2\rfloor=\lfloor r(C)/2\rfloor$；偶秩块删 $\lfloor r/2\rfloor$ 点成树，奇秩块留单圈，再在块树上配对奇秩块。
exact=(iii) 构造证明：每块用度 $\ge3$ 点删除使 $r$ 每次降至少 $2$，故 $\lfloor r(B)/2\rfloor$ 次内删除；块树根化后把子树立未解奇秩块两两配对，在分支点删除一次，至多留一个未配奇秩块，故税 $\le\lfloor b_{\rm odd}/2\rfloor$。
exact=(iv) 朴素块级 no-go（PROVED）：$\sum_B\lfloor r(B)/2\rfloor$ 不是上界；figure-eight 两三角共点有 $r(B_1)=r(B_2)=1$、和 $0$ 而 $E_0=1$，漏掉割点把两个单圈块合成同一双圈分量。
exact=(v) 判别性 control：$K_4$ 给 $1=1$，$K_{3,3}$ 给 $2=2$，三圈路径给 $1=1$，四圈星给 $E_0=1\le2$；接受正例并拒绝漏税式 $0$。
gate=research/r2471/verify_block_match_bound.py；decycling_results/finiten/r2471_block_match_bound_gate.json；28744 个连通图（$n\le6$ 全穷举加 $n\le12$ 随机）零违例；742 个朴素块级反例；独立 DSU／逐分量边数引擎。
gate+=research/r2471/verify_rank_half_bound.py；decycling_results/finiten/r2471_rank_half_bound_gate.json；28338 例零违例；research/r2471/test_avgdeg_bound.py 的 $K_7-e$ 反例否定平均度候选。
relation=与 Borradaile–Eppstein–Zhu arXiv:1408.5939v2 的 $E_0\le m/4.5$ 互补；本次定向检索未发现该块匹配半界先例。该界给一般图上界与割点税定位，不改进当前 ER 窗口，也不证明 P1a。
source=库外关键词 pseudoforest deletion cycle rank half; block matching tax; decycling cyclomatic average degree。E-38/E-39。
"""

anchor = "[S8] 空腔侧（非严格，仅供引导与证伪）"
assert s.count(anchor) == 1
s = s.replace(anchor, R + anchor, 1)

old0 = r"""object=最新 R = R2469-A（R2470 档次修正）。P1a 未达成；$K/n$ 已证指数集中，剩余为构造 matching 下界并证明 $K/n\to\kappa_q$；$\theta_{RS}$ 真值性仍 CONDITIONAL。$(U)$、$(L)$ 未证。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；这是 P1a 的密度下界。$N_K=e^{o(n)}$ 与桶级 $\tau$ 为独立顶层熵／Kahn 弧。
object=R2469-A：$K$ 在顶点／单边改变下跳变 $\le1$，Azuma 给 $K/n$ 集中；P1a 的密度部分需要 $\liminf K/n\ge\kappa_q$ 的构造，不需 $N_K$ 次指数。
object=已证／已否：球覆盖熵阈值 $d=o(n)$；Menger 分隔恒等式；R2465-A 串约化展开与 theta 闭式；R2464-A 纯移动 no-go；R2455-A Petersen 否证。
object=下一动作：① 用 LP 引导舍入、2-核环装配或 min-sum 解码构造 $K\ge(\kappa_q-\varepsilon)n$ 并证 whp；② 严格化 E′ 局部稳定以封上侧，同时检验 $\theta_{RS}$ 真值性；③ 桶级 $\tau_\alpha\ge0$ 与 $(U)$ 并行。
object=禁止再用桶级纯移动单射、后缀映射加第二纯移动规则、FG／BG／EX／LERW／firstW／字典序简单路；禁止把 $\beta$ 与 $\nu_{\rm cyc}$ 混用，禁止把标准 EP 的 $O(\nu\log\nu)$ 当作 $o(n)$。
object=文档统计：1396 行、633304 B"""
new0 = r"""object=最新 R = R2471-A。P1a 未达成；$K/n$ 已证指数集中，剩余为构造 matching 下界并证明 $K/n\to\kappa_q$；$\theta_{RS}$ 真值性仍 CONDITIONAL。$(U)$、$(L)$ 未证。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；这是 P1a 的密度下界。$N_K=e^{o(n)}$ 与桶级 $\tau$ 为独立顶层熵／Kahn 弧。
object=R2471-A：一般图 $E_0\le\sum_C\lfloor r(C)/2\rfloor$，块分解须付奇秩块匹配税；朴素块级和由 figure-eight 判否。该界尚弱于现行 ER 上界。
object=已证／已否：球覆盖熵阈值 $d=o(n)$；Menger 分隔恒等式；R2465-A 串约化展开与 theta 闭式；R2464-A 纯移动 no-go；R2455-A Petersen 否证。
object=下一动作：① 用 LP 引导舍入、2-核环装配或 min-sum 解码构造 $K\ge(\kappa_q-\varepsilon)n$ 并证 whp；② 严格化 E′ 局部稳定以封上侧，同时检验 $\theta_{RS}$ 真值性；③ 桶级 $\tau_\alpha\ge0$ 与 $(U)$ 并行。
object=禁止再用桶级纯移动单射、后缀映射加第二纯移动规则、FG／BG／EX／LERW／firstW／字典序简单路；禁止把 $\beta$ 与 $\nu_{\rm cyc}$ 混用，禁止把标准 EP 的 $O(\nu\log\nu)$ 当作 $o(n)$。
object=文档统计：1396 行、633304 B"""
assert s.count(old0) == 1
s = s.replace(old0, new0, 1)

old_e = "E-25/E-26/E-27/E-28 为早期序列化错误案例，内容已并入 §11.3 D 表对应编号，不再单列。"
new_e = old_e + r"""
exact+=E-38 库外先例（R2471-A，查询词 = pseudoforest deletion cycle rank half; block matching tax; decycling cyclomatic average degree）：Borradaile–Eppstein–Zhu arXiv:1408.5939v2／JGAA 19 (2015) 281–297 确证每个 $n$ 点 $m$ 边图有大小至少 $n-m/4.5$ 的诱导伪森林；只作互补上界。本次检索未发现块匹配半界先例。
exact+=E-39 平均度候选否证（R2471-A）：$E_0(B)\le\lceil r(B)/(\mu(B)-1)\rceil$ 在 $K_7-e$ 上失败，$r=14,\mu=40/7$ 给上界 $3$ 而精确 $E_0=4$；门 research/r2471/test_avgdeg_bound.py 与 decycling_results/finiten/r2471_avgdeg_bound_gate.json。该式不得作块内删除界。"""
assert s.count(old_e) == 1
s = s.replace(old_e, new_e, 1)

old_review = "H-v/H-x/H-z 为早期负结果归档，不得复活。近年弧审稿档次："
new_review = r"""H-v/H-x/H-z 为早期负结果归档，不得复活。R2471-A 审稿（PROOF_CANDIDATE）：档次为一般图论的结构性上界与一个明确 no-go；硬伤一为 $E_0\le r/2$ 对 ER 弱于现行 $u_\infty$，硬伤二为块树配对构造仍需独立审计，硬伤三为未分析奇秩块税在 ER 的渐近。升档路径：把巨块内部删除改为度—块双势函数，证明每个删除降低至少 $1+\eta$，并控制奇秩块匹配税为 $o(n)$；未通过独立复核前不升 PROVED，不计 P1a 完成。近年弧审稿档次："""
assert s.count(old_review) == 1
s = s.replace(old_review, new_review, 1)

old_s12 = r"""exact=P1a 未达成；P3 已达成（无条件 $c\ge3$ 窗口 $1.087$–$1.110$，LP 改进 $1.046$–$1.102$）；正则 $d=3,4$ 无条件收敛（$1/4,1/3$）是全文最硬定理。课题按 R2433-A／R2434-A 收紧：$\ge$ 半边无条件，故 P1a 全部内容是单条 $F(e^{\beta^*})\le F_{\rm Bethe}(\beta^*)$，等价 $gap=0$，等价 $(L)$；$(U)$ 是同一数的上侧读数，无第三障碍。可能性空间已从五条压到“一条开放入口加一个有限检查”：$(L)$ 侧只剩 $\delta_{\rm H}=o(n/\log n)$（R2240-A；$n_c\le66$ 实测 $\delta_{\rm H}\le9$），$(U)$ 侧只剩 GAP-4 的 $n\le12$ 有限检查与 GAP-2 的算子选择；有根／行列式载体已按顶层税 $Π_C\vert C\vert=e^{0.13n\sim0.195n}$ 整族排除（R2434-A）；$\mathcal K$（Kahn $k=2$／MTP／交叉引理）作为与 $\delta_{\rm H}$ 并列的并行主攻保留，公开猜想只标注“该子路线需解一个已陈述的问题”、不构成停工理由（R2435-A）。无条件资产：$[\ell,u]$ 窗口、$s_{\min}=(1+o(1))\log_c n$、见证四族分类、三笔 $\Theta(1)$ 税、$(U)$ 侧平方积分与三阶接触、若干族级闭式。仍未证：$(U)$、$(L)$、P1a。"""
new_s12 = r"""exact=P1a 未达成；P3 已达成（无条件 $c\ge3$ 窗口 $1.087$–$1.110$，LP 改进 $1.046$–$1.102$）；正则 $d=3,4$ 无条件收敛（$1/4,1/3$）是全文最硬定理。密度 P1a 要求 $K/n\to\kappa_q$（R2468-A／R2469-A），$K/n$ 已证指数集中，剩余为构造 matching 下界并确定 $\mathbb EK/n$；$\theta_{RS}$ 真值性仍 CONDITIONAL。$(L)$ 是独立顶层熵目标，$(U)$、$(L)$ 均未证。无条件资产：$[\ell,u]$ 窗口、$s_{\min}=(1+o(1))\log_c n$、见证四族分类、$(U)$ 侧平方积分与三阶接触、若干族级闭式；R2471-A 增加一般图总圈秩半界与奇秩块匹配税，但不改进当前 ER 窗口。"""
assert s.count(old_s12) == 1
s = s.replace(old_s12, new_s12, 1)

lines = len(s.splitlines())
b = len(s.encode("utf-8"))
s = re.sub(r"object=文档统计：[^\n]*", f"object=文档统计：{lines} 行、{b} B", s, count=1)
assert "|" not in s and "\r" not in s and "\t" not in s
assert all(x.count("$") % 2 == 0 for x in s.splitlines())
tmp = P.with_suffix(".md.tmp-r2471")
tmp.write_bytes(s.encode("utf-8"))
os.replace(tmp, P)
print("R2471", "delta_lines", lines - base_lines, "delta_bytes", b - base_bytes,
      "total", lines, b)
