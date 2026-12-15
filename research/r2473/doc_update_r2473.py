# -*- coding: utf-8 -*-
import hashlib
import os
import re
import shutil
from pathlib import Path

ROOT=Path(r"D:\Users\15272\Desktop\AI4MATH")
P=ROOT/"随机图去环数.md"
raw=P.read_bytes(); s=raw.decode("utf-8")
base_lines=len(s.splitlines()); base_bytes=len(raw)
BACK=ROOT/"logs/backups/随机图去环数.md_pre-r2473_20261211"
shutil.copy2(P,BACK)
assert hashlib.sha256(BACK.read_bytes()).digest()==hashlib.sha256(raw).digest()

R=r"""[R2473-A]
object=rank-1 电路打包 CG 屏障、不交支撑细化与十四点控制；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=有限简单图 $G$；$\mathcal C$ 为极小非伪森林顶点集（电路），$s_{\min}=\min_{C\in\mathcal C}\vert C\vert$；电路 LP 约束为 $\sum_{v\in C}x_v\le\vert C\vert-1$。
exact=(i) rank-1 打包不等式（PROOF_CANDIDATE）：取 $\lambda_C\ge0$，负载 $m_v=\sum_{C\ni v}\lambda_C\le1$，$L=\sum_C\lambda_C$。电路约束相加并加 $(1-m_v)x_v\le1-m_v$ 得 $\sum_vx_v\le n-L$；整数性给 CG cut $\sum_vx_v\le n-\lceil L\rceil$。
exact=(ii) 单 cut 赤字界（PROOF_CANDIDATE）：$\sum_vm_v=\sum_C\lambda_C\vert C\vert\le n$ 且 $\vert C\vert\ge s_{\min}$，故 $L\le n/s_{\min}$，赤字 $\lceil L\rceil\le\lceil n/s_{\min}\rceil$。
exact=(iii) 不交支撑细化（PROOF_CANDIDATE）：若在互不相交 $S_i$ 上分别作 rank-1 打包 cut，则总赤字 $\sum_i\lceil L_i\rceil\le n/s_{\min}+k\le2n/s_{\min}$，因每个非空 $S_i$ 至少含一条电路。
exact=(iv) ER 率级 no-go（PROOF_CANDIDATE）：R2430-A 给 $s_{\min}\ge(1-o(1))\log_cn$，故不交支撑 rank-1 打包 cut 总赤字 $O(n/\log n)$，不能证明 P1a 所需的 $\Theta(n)$ 去环下界。
exact=(v) $K_{3,3}$ 控制（PROVED-有限精确）：六条 $K_{2,3}$ 电路各取 $\lambda=1/5$，每点负载 $1$，$L=6/5$，CG 赤字 $2$；验证全部伪森林大小 $\le4$。
exact=(vi) 十四点控制（COMPUTATIONALLY_VERIFIED）：$91$ 条电路的真电路 LP 有可行点值 $12$ 而精确 $K=11$；六条电路各 $\lambda=1/3$ 的最大打包值 $2$，全局 rank-1 cut 仅赤字 $2$。子集 $\{1,3,5,7,8,9,10\}$ 打包值 $4/3$、赤字 $2$；$153$ 个极小子集 cut 将 LP 闭到 $11$。
gate=research/r2473/verify_cg_packing_barrier.py；decycling_results/finiten/r2473_cg_packing_barrier_gate.json；sympy 负载恒等式、$K_{3,3}$ 六电路精确打包、十四点有理打包与电路 LP 可行点全通过。
gate+=research/r2473/true_circuit_lp.py、circuit_packing_control.py、rank2_closure_control.py、subset_packing_control.py；JSON r2473_true_circuit_lp.json、r2473_circuit_packing_control.json、r2473_rank2_closure_control.json、r2473_subset_packing_control.json。
relation=该屏障覆盖不交支撑的 rank-1 电路打包，不覆盖加权、重叠或 higher-rank CG cut；它把 P1a 的 LP 缺口精确定位到 $\Theta(n)$ 与 $O(n/\log n)$ 之间的尺度断裂。
source=沿用 R2430-A 的 $s_{\min}$ 定理；本轮未引入外部数学结论。E-41。
"""
anchor="[S8] 空腔侧（非严格，仅供引导与证伪）"
assert s.count(anchor)==1
provisional="gate+=差分=(Δ行 +000, ΔB +000000)"
s=s.replace(anchor,R+provisional+"\n"+anchor,1)
lines=len(s.splitlines()); b=len(s.encode("utf-8"))
dl=lines-base_lines; db=b-base_bytes
diff_line=f"gate+=差分=(Δ行 +{dl:03d}, ΔB +{db:06d})"
assert len(diff_line.encode())==len(provisional.encode())
s=s.replace(provisional,diff_line,1)

old0=r"""object=最新 R = R2472-A。P1a 未达成；$K/n$ 已证指数集中，剩余为构造 matching 下界并证明 $K/n\to\kappa_q$；$\theta_{RS}$ 真值性仍 CONDITIONAL。$(U)$、$(L)$ 未证。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；这是 P1a 的密度下界。$N_K=e^{o(n)}$ 与桶级 $\tau$ 为独立顶层熵／Kahn 弧。
object=R2472-A：固定循环模式在 ER 中为 $o(n)$，有界模式 cut 不能改变率级 LP；六点图证明全子集秩多面体非整，并给 rank-1 CG cut 与拓扑子式 global cut。
object=已证／已否：球覆盖熵阈值 $d=o(n)$；Menger 分隔恒等式；R2471-A 总圈秩半界；R2465-A 串约化展开；R2464-A 纯移动 no-go；R2455-A Petersen 否证。
object=下一动作：① 用 LP 引导舍入、2-核环装配或 min-sum 解码构造 $K\ge(\kappa_q-\varepsilon)n$ 并证 whp；② 严格化 E′ 局部稳定以封上侧；③ 寻找 $\Theta(n)$ 支撑或率级 topological-minor／CG cut，不再扩固定有限模式库。
object=禁止再用桶级纯移动单射及 R2464-A 七族规则；禁止把固定有限循环模式 cut 当 ER 率级机制；禁止把 $\beta$ 与 $\nu_{\rm cyc}$ 混用。
object=文档统计：1427 行、639849 B"""
new0=r"""object=最新 R = R2473-A。P1a 未达成；$K/n$ 已证指数集中，剩余为构造 matching 下界并证明 $K/n\to\kappa_q$；$\theta_{RS}$ 真值性仍 CONDITIONAL。$(U)$、$(L)$ 未证。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；这是 P1a 的密度下界。$N_K=e^{o(n)}$ 与桶级 $\tau$ 为独立顶层熵／Kahn 弧。
object=R2473-A：不交支撑 rank-1 电路打包 CG cut 总赤字 $O(n/\log n)$，不能给线性去环下界；$K_{3,3}$ 与十四点控制给精确打包、舍入增益和子集闭包。
object=已证／已否：球覆盖熵阈值 $d=o(n)$；Menger 分隔恒等式；R2471-A 总圈秩半界；R2472-A 固定模式稀疏；R2464-A 纯移动 no-go；R2455-A Petersen 否证。
object=下一动作：① 密度 P1a 构造与 $\mathbb EK/n$ 极限；② E′ 局部稳定严格化；③ 研究加权、重叠或 higher-rank CG cut，或改用非 LP 全局构造；不再把不交 rank-1 打包当线性机制。
object=禁止再用桶级纯移动单射及 R2464-A 七族规则；禁止把固定有限循环模式或不交 rank-1 打包 cut 当 ER 线性机制；禁止把 $\beta$ 与 $\nu_{\rm cyc}$ 混用。
object=文档统计：1427 行、639849 B"""
assert s.count(old0)==1
s=s.replace(old0,new0,1)

oldq=r"""exact=队首（R2472 更新）：① 密度 P1a：给出 $K\ge(\kappa_q-\varepsilon)n$ 的诱导伪森林构造并确定 $\mathbb EK/n$；② 判定 $\theta_{RS}$ 真值性或严格化 E′ 局部稳定；③ $(L)$ 独立顶层熵弧；④ 桶级 $\tau_\alpha\ge0$、串约化核与 GAP-4／GAP-2；⑤ 构造 $\Theta(n)$ 支撑或率级 topological-minor／CG cut，固定有限循环模式库已由 R2472-A 判为率级无效。禁止桶级纯移动单射及 R2464-A 七族规则。"""
newq=r"""exact=队首（R2473 更新）：① 密度 P1a 构造与 $\mathbb EK/n$ 极限；② $\theta_{RS}$ 真值性或 E′ 局部稳定；③ $(L)$ 独立熵弧；④ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑤ 加权、重叠或 higher-rank CG cut，或非 LP 全局构造。固定模式库与不交 rank-1 打包已判为率级无效。禁止桶级纯移动单射及 R2464-A 七族规则。"""
assert s.count(oldq)==1
s=s.replace(oldq,newq,1)

olde=r"""exact+=E-40 固定模式 cut 幻觉（R2472-A）：$\mathbb G(n,c/n)$ 中固定 $v,e$ 模式的期望拷贝数为 $O(n^{v-e})$；循环模式 $e\ge v$ 总拷贝 $o(n)$ whp，故任何固定 $R$ 的模式 cut 库至多降 LP 值 $O(R\log n)=o(n)$。全子集秩约束亦不足：六点分数点满足全部秩约束但违反权值 cut；所需 cut 必须有 $\Theta(n)$ 支撑或率级来源。"""
newe=olde+r"""
exact+=E-41 rank-1 打包尺度幻觉（R2473-A）：负载 $m_v\le1$ 的电路打包给 $\sum x_v\le n-\lceil\sum\lambda_C\rceil$，而 $\sum\lambda_C\le n/s_{\min}$；不交支撑细分至多 $2n/s_{\min}$。ER 的 $s_{\min}=\Theta(\log n)$ 故只能证 $O(n/\log n)$，不能把有限图上的舍入增益外推为 P1a 线性下界。"""
assert s.count(olde)==1
s=s.replace(olde,newe,1)

oldreview="R2472-A 审稿（PROOF_CANDIDATE）："
newreview=r"""R2473-A 审稿（PROOF_CANDIDATE）：档次为 CG 组合优化的尺度屏障与两个精确控制；强项是打包恒等式、整数取整和 $s_{\min}$ 定理串成可复核 no-go，硬伤一是只覆盖不交支撑，硬伤二是加权／重叠 cut 可能绕过，硬伤三是十四点控制不提供 ER 渐近。升档路径：定义重叠电路打包的 rank-2 CG 闭包并证明其赤字可线性增长，或放弃 LP 路线改作全局取向／拓扑子式构造；未通过独立复核前不升 PROVED，不计 P1a 完成。R2472-A 审稿（PROOF_CANDIDATE）："""
assert s.count(oldreview)==1
s=s.replace(oldreview,newreview,1)

olds12=r"""exact=P1a 未达成；P3 已达成（无条件 $c\ge3$ 窗口 $1.087$–$1.110$，LP 改进 $1.046$–$1.102$）；正则 $d=3,4$ 无条件收敛（$1/4,1/3$）是全文最硬定理。密度 P1a 要求 $K/n\to\kappa_q$，$K/n$ 已证指数集中，剩余为构造 matching 下界并确定 $\mathbb EK/n$；$\theta_{RS}$ 真值性仍 CONDITIONAL。$(U)$、$(L)$ 均未证。R2471-A 给总圈秩半界；R2472-A 证明固定循环模式 cut 对 ER 率级无效，下一步须构造 $\Theta(n)$ 支撑或率级 global cut。"""
news12=r"""exact=P1a 未达成；P3 已达成（无条件 $c\ge3$ 窗口 $1.087$–$1.110$，LP 改进 $1.046$–$1.102$）；正则 $d=3,4$ 无条件收敛（$1/4,1/3$）是全文最硬定理。密度 P1a 要求 $K/n\to\kappa_q$，剩余为构造 matching 下界并确定 $\mathbb EK/n$；$\theta_{RS}$ 真值性仍 CONDITIONAL，$(U)$、$(L)$ 均未证。R2472-A 排除固定循环模式；R2473-A 排除不交 rank-1 打包的线性外推，下一步须加权／重叠／higher-rank CG 或非 LP 全局构造。"""
assert s.count(olds12)==1
s=s.replace(olds12,news12,1)

lines=len(s.splitlines()); b=len(s.encode("utf-8"))
s=re.sub(r"object=文档统计：[^\n]*",f"object=文档统计：{lines} 行、{b} B",s,count=1)
assert "|" not in s and "\r" not in s and "\t" not in s
assert all(x.count("$")%2==0 for x in s.splitlines())
tmp=P.with_suffix(".md.tmp-r2473"); tmp.write_bytes(s.encode("utf-8")); os.replace(tmp,P)
print("R2473",lines-base_lines,b-base_bytes,lines,b)
