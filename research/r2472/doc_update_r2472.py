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
BACK = ROOT / "logs/backups/随机图去环数.md_pre-r2472_20261211"
shutil.copy2(P, BACK)
assert hashlib.sha256(BACK.read_bytes()).digest() == hashlib.sha256(raw).digest()

R = r"""[R2472-A]
object=ER 固定循环模式稀疏定理、全子集秩多面体非整性与拓扑子式切割；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=M1 $\mathbb G(n,c/n)$（$c>1$ 固定）；$H$ 为固定有限简单图，$v=\vert V(H)\vert$、$e=\vert E(H)\vert$；$\alpha_{\rm pf}(H)$ 为最大诱导伪森林大小。
exact=(i) 固定模式计数（PROOF_CANDIDATE）：诱导 $H$-拷贝数 $X_H$ 满足 $\mathbb E X_H=\frac{(n)_v}{\vert\operatorname{Aut}H\vert}(c/n)^e(1-c/n)^{\binom v2-e}=O(n^{v-e})$。
exact=(ii) 循环模式稀疏（PROOF_CANDIDATE）：若 $e>v$，则 $X_H=0$ whp；若 $e=v$，则 $X_H=O(\log n)$ whp；连通树 $e=v-1$ 才有 $\Theta(n)$ 个拷贝。
exact=(iii) 有界模式 cut no-go（PROOF_CANDIDATE）：固定 $R$ 时，所有 $v\le R$ 的非平凡循环模式拷贝总数 $M_R=O(\log n)$ whp；每条模式 cut 至多降 LP 值 $R$，故 $LP^*-LP_R^*\le RM_R=o(n)$。固定有限模式库不能改变 ER 的率级 LP 下界。
exact=(iv) 全子集秩多面体非整（PROVED-有限精确）：六点图 $H_6$ 边集 $01,02,03,12,13,14,15,23,24$ 上 $x=(1/2,1,1,1/2,1/2,0)$ 满足全部 $64$ 个 $\sum_{v\in S}x_v\le\alpha_{\rm pf}(H_6[S])$，却违反 $x_0+2x_1+2x_2+x_3+x_4\le5$，左端 $11/2$。
exact=(v) 该 cut 的 rank-1 CG 来源（PROVED-有限精确）：电路 $C_1=0123$、$C_2=0124$、$C_3=1234$ 各取半权求和，再加半权 $x_1\le1,x_2\le1$，右端 $11/2$ 按整数性下取整为 $5$；控制接受正确 cut、拒绝右端 $4$。
exact=(vi) 拓扑子式 cut（PROOF_CANDIDATE）：若 $H\subseteq G$、$S=V(H)$，则 $\sum_{v\in S}x_v\le\alpha_{\rm pf}(H)$ 对任意伪森林指示向量有效；细分保持 $E_0$，故可用基图的已证去环数生成大支撑 global cut。
gate=research/r2472/verify_pattern_sparsity.py；decycling_results/finiten/r2472_pattern_sparsity_gate.json；sympy 32 个 $(v,e)$ 与树／单圈／双圈三 control 的极限比全为 1。
gate+=research/r2472/verify_nonrank_cut.py；decycling_results/finiten/r2472_nonrank_cut_gate.json；64 个秩约束零违例、56 个伪森林、cut 违例 $1/2$、错误右端 4 被拒。
gate+=research/r2472/verify_topological_cuts.py；decycling_results/finiten/r2472_topological_cut_gate.json；218493 次细分不变性零违例，$K_{3,3}$ 与其细分均 $E_0=2$。
relation=固定循环模式在 ER 中为 $o(n)$，故六点非秩 cut 与有界模式库均不能解释或闭合线性 LP gap；P1a 需要 $\Theta(n)$ 支撑或率级 global cut。该结论不排除 $R=R(n)$ 增长的模式库。
source=库外检索相关词 induced pseudoforest degree sequence bound; decycling number degree sum bound; 本次未把外部数学结论入链。E-40。
"""

anchor = "[S8] 空腔侧（非严格，仅供引导与证伪）"
assert s.count(anchor) == 1
provisional = "gate+=差分=(Δ行 +000, ΔB +000000)"
s = s.replace(anchor, R + provisional + "\n" + anchor, 1)
lines = len(s.splitlines())
b = len(s.encode("utf-8"))
dl = lines - base_lines
db = b - base_bytes
diff_line = f"gate+=差分=(Δ行 +{dl:03d}, ΔB +{db:06d})"
assert len(diff_line.encode("utf-8")) == len(provisional.encode("utf-8"))
s = s.replace(provisional, diff_line, 1)

old0 = r"""object=最新 R = R2471-A。P1a 未达成；$K/n$ 已证指数集中，剩余为构造 matching 下界并证明 $K/n\to\kappa_q$；$\theta_{RS}$ 真值性仍 CONDITIONAL。$(U)$、$(L)$ 未证。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；这是 P1a 的密度下界。$N_K=e^{o(n)}$ 与桶级 $\tau$ 为独立顶层熵／Kahn 弧。
object=R2471-A：一般图 $E_0\le\sum_C\lfloor r(C)/2\rfloor$，块分解须付奇秩块匹配税；朴素块级和由 figure-eight 判否。该界尚弱于现行 ER 上界。
object=已证／已否：球覆盖熵阈值 $d=o(n)$；Menger 分隔恒等式；R2465-A 串约化展开与 theta 闭式；R2464-A 纯移动 no-go；R2455-A Petersen 否证。
object=下一动作：① 用 LP 引导舍入、2-核环装配或 min-sum 解码构造 $K\ge(\kappa_q-\varepsilon)n$ 并证 whp；② 严格化 E′ 局部稳定以封上侧，同时检验 $\theta_{RS}$ 真值性；③ 桶级 $\tau_\alpha\ge0$ 与 $(U)$ 并行。
object=禁止再用桶级纯移动单射、后缀映射加第二纯移动规则、FG／BG／EX／LERW／firstW／字典序简单路；禁止把 $\beta$ 与 $\nu_{\rm cyc}$ 混用，禁止把标准 EP 的 $O(\nu\log\nu)$ 当作 $o(n)$。
object=文档统计：1411 行、636405 B"""
new0 = r"""object=最新 R = R2472-A。P1a 未达成；$K/n$ 已证指数集中，剩余为构造 matching 下界并证明 $K/n\to\kappa_q$；$\theta_{RS}$ 真值性仍 CONDITIONAL。$(U)$、$(L)$ 未证。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；这是 P1a 的密度下界。$N_K=e^{o(n)}$ 与桶级 $\tau$ 为独立顶层熵／Kahn 弧。
object=R2472-A：固定循环模式在 ER 中为 $o(n)$，有界模式 cut 不能改变率级 LP；六点图证明全子集秩多面体非整，并给 rank-1 CG cut 与拓扑子式 global cut。
object=已证／已否：球覆盖熵阈值 $d=o(n)$；Menger 分隔恒等式；R2471-A 总圈秩半界；R2465-A 串约化展开；R2464-A 纯移动 no-go；R2455-A Petersen 否证。
object=下一动作：① 用 LP 引导舍入、2-核环装配或 min-sum 解码构造 $K\ge(\kappa_q-\varepsilon)n$ 并证 whp；② 严格化 E′ 局部稳定以封上侧；③ 寻找 $\Theta(n)$ 支撑或率级 topological-minor／CG cut，不再扩固定有限模式库。
object=禁止再用桶级纯移动单射及 R2464-A 七族规则；禁止把固定有限循环模式 cut 当 ER 率级机制；禁止把 $\beta$ 与 $\nu_{\rm cyc}$ 混用。
object=文档统计：1411 行、636405 B"""
assert s.count(old0) == 1
s = s.replace(old0, new0, 1)

oldq = r"""exact=队首（R2470 口径校正后）：① 密度 P1a：给出 $K\ge(\kappa_q-\varepsilon)n$ 的诱导伪森林构造并确定 $\mathbb EK/n$，禁止把 $N_K=e^{o(n)}$ 当密度必要条件；② 判定 $\theta_{RS}$ 是否为真值，或将 E′ 的局部稳定条件严格化；③ $(L)$ 作为独立顶层熵弧，按簇数与簇内体积计数，标准 EP 的 $O(\nu\log\nu)$ 不足以走 R2466-A(i)；④ 桶级 $\tau_\alpha\ge0$、串约化核与 GAP-4／GAP-2 并行。禁止桶级纯移动单射及 R2464-A 已列七族规则。"""
newq = r"""exact=队首（R2472 更新）：① 密度 P1a：给出 $K\ge(\kappa_q-\varepsilon)n$ 的诱导伪森林构造并确定 $\mathbb EK/n$；② 判定 $\theta_{RS}$ 真值性或严格化 E′ 局部稳定；③ $(L)$ 独立顶层熵弧；④ 桶级 $\tau_\alpha\ge0$、串约化核与 GAP-4／GAP-2；⑤ 构造 $\Theta(n)$ 支撑或率级 topological-minor／CG cut，固定有限循环模式库已由 R2472-A 判为率级无效。禁止桶级纯移动单射及 R2464-A 七族规则。"""
assert s.count(oldq) == 1
s = s.replace(oldq, newq, 1)

olde = r"""exact+=E-39 平均度候选否证（R2471-A）：$E_0(B)\le\lceil r(B)/(\mu(B)-1)\rceil$ 在 $K_7-e$ 上失败，$r=14,\mu=40/7$ 给上界 $3$ 而精确 $E_0=4$；门 research/r2471/test_avgdeg_bound.py 与 decycling_results/finiten/r2471_avgdeg_bound_gate.json。该式不得作块内删除界。"""
newe = olde + r"""
exact+=E-40 固定模式 cut 幻觉（R2472-A）：$\mathbb G(n,c/n)$ 中固定 $v,e$ 模式的期望拷贝数为 $O(n^{v-e})$；循环模式 $e\ge v$ 总拷贝 $o(n)$ whp，故任何固定 $R$ 的模式 cut 库至多降 LP 值 $O(R\log n)=o(n)$。全子集秩约束亦不足：六点分数点满足全部秩约束但违反权值 cut；所需 cut 必须有 $\Theta(n)$ 支撑或率级来源。"""
assert s.count(olde) == 1
s = s.replace(olde, newe, 1)

oldreview = "R2471-A 审稿（PROOF_CANDIDATE）："
newreview = r"""R2472-A 审稿（PROOF_CANDIDATE）：档次为稀疏随机图有限模式 no-go 加一个明确 CG cut；强项是一阶矩公式与 LP 灵敏度给可独立复核的 $o(n)$ 上界，硬伤一是只覆盖固定 $R$，硬伤二是拓扑子式 cut 的分离算法未证，硬伤三是未给 $\Theta(n)$ 支撑 cut 的正面实例。升档路径：把最小权 K33／高去环数拓扑子式化为多商品流并证明分数—整数 gap，或构造率级 CG 簇不等式；未通过独立复核前不升 PROVED，不计 P1a 完成。R2471-A 审稿（PROOF_CANDIDATE）："""
assert s.count(oldreview) == 1
s = s.replace(oldreview, newreview, 1)

olds12 = r"""exact=P1a 未达成；P3 已达成（无条件 $c\ge3$ 窗口 $1.087$–$1.110$，LP 改进 $1.046$–$1.102$）；正则 $d=3,4$ 无条件收敛（$1/4,1/3$）是全文最硬定理。密度 P1a 要求 $K/n\to\kappa_q$（R2468-A／R2469-A），$K/n$ 已证指数集中，剩余为构造 matching 下界并确定 $\mathbb EK/n$；$\theta_{RS}$ 真值性仍 CONDITIONAL。$(L)$ 是独立顶层熵目标，$(U)$、$(L)$ 均未证。无条件资产：$[\ell,u]$ 窗口、$s_{\min}=(1+o(1))\log_c n$、见证四族分类、$(U)$ 侧平方积分与三阶接触、若干族级闭式；R2471-A 增加一般图总圈秩半界与奇秩块匹配税，但不改进当前 ER 窗口。"""
news12 = r"""exact=P1a 未达成；P3 已达成（无条件 $c\ge3$ 窗口 $1.087$–$1.110$，LP 改进 $1.046$–$1.102$）；正则 $d=3,4$ 无条件收敛（$1/4,1/3$）是全文最硬定理。密度 P1a 要求 $K/n\to\kappa_q$，$K/n$ 已证指数集中，剩余为构造 matching 下界并确定 $\mathbb EK/n$；$\theta_{RS}$ 真值性仍 CONDITIONAL。$(U)$、$(L)$ 均未证。R2471-A 给总圈秩半界；R2472-A 证明固定循环模式 cut 对 ER 率级无效，下一步须构造 $\Theta(n)$ 支撑或率级 global cut。"""
assert s.count(olds12) == 1
s = s.replace(olds12, news12, 1)

lines = len(s.splitlines())
b = len(s.encode("utf-8"))
s = re.sub(r"object=文档统计：[^\n]*", f"object=文档统计：{lines} 行、{b} B", s, count=1)
assert "|" not in s and "\r" not in s and "\t" not in s
assert all(x.count("$") % 2 == 0 for x in s.splitlines())
tmp = P.with_suffix(".md.tmp-r2472")
tmp.write_bytes(s.encode("utf-8"))
os.replace(tmp, P)
print("R2472", "delta_lines", lines - base_lines, "delta_bytes", b - base_bytes,
      "total", lines, b)
