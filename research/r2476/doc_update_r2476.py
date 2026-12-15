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
BACK=ROOT/"logs/backups/随机图去环数.md_pre-r2476_20261211"
shutil.copy2(P,BACK)
assert hashlib.sha256(BACK.read_bytes()).digest()==hashlib.sha256(raw).digest()

R=r"""[R2476-A]
object=伪森林去环数的超额势精确变分恒等式、$r/2$ 松弛判别与 submodular 路线复杂度障碍；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=有限简单图 $G$；$A\subseteq V$ 为保留集，$G[A]$ 的连通分量为 $C$；$\Psi(H)=\sum_{C\in\pi(H)}\max(0,e(C)-v(C))$。
exact=(i) 精确变分恒等式（PROOF_CANDIDATE）：$E_0(G)=\min_{A\subseteq V}\{n-\vert A\vert+\Psi(G[A])\}$。
exact=(ii) 双向证明（PROOF_CANDIDATE）：R2474-A 的 $\Psi$-删除构造给任意 $A$ 的上界；取最小去环集 $S$、$A=V\setminus S$，则 $G[A]$ 为伪森林、$\Psi=0$，右端等于 $\vert S\vert=E_0(G)$。
exact=(iii) 判别性 control（PROVED-有限精确）：三圈路径 $E_0=1$、$\min\Psi$-目标 $1$，而朴素 $r/2$ 目标最小值 $3/2$；故分量截断不是可删的装饰。
exact=(iv) submodular 诊断（COMPUTATIONALLY_VERIFIED）：全部 $996$ 个连通图集图（$n\le7$）的 $14457492$ 个子集对满足 $\Psi$ 次模不等式；随机／演化／完全多部图搜索至 $n\le12$ 未找到显式违例。
exact=(v) 复杂度障碍（CONDITIONAL）：若 $\Psi$ 全局次模，则 $n-\vert A\vert+\Psi(G[A])$ 次模且其最小值可按次模最小化多项式时间计算，从而伪森林删除在 P；该问题已核为 NP-hard（Borradaile–Eppstein–Zhu，arXiv:1408.5939v2）。故除非 P=NP，$\Psi$ 必有非次模显式见证，当前见证仍 OPEN。
exact=(vi) 对照 no-go（PROVED-有限精确）：更粗的 $r(G[A])/2$ 目标在三角形上非次模，$A=\{0\},B=\{1,2\}$ 给 $2+1<1/2+3$；不得把该粗目标送入次模最小化。
gate=research/r2476/verify_variational_identity.py；decycling_results/finiten/r2476_variational_identity_gate.json；$1076$ 个连通图（图集全穷举加随机 $n\le14$）恒等式零失配，三圈路径 control 接受 $\Psi$、拒绝 $r/2$。
gate+=research/r2476/verify_psi_submodularity.py；decycling_results/finiten/r2476_psi_submodularity_gate.json；$996$ 图、$14457492$ 子集对零违例。research/r2476/psi_structured_search.json 给 $K_{m,n}$ 与完全多部图 $n\le12$ 零违例。
relation=本轮把 R2474-A 的构造势提升为 $E_0$ 的精确优化表示；后续 LP／连续松弛应直接针对该变分目标，而非继续外推有界模式 cut。P1a 未证。
source=NP-hardness 文献已核：Borradaile–Eppstein–Zhu，Planar Induced Subgraphs of Sparse Graphs，JGAA 19 (2015) 281–297，arXiv:1408.5939v2。E-42。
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

old0=r"""object=最新 R = R2475-A。P1a 未达成；$K/n$ 已证指数集中，剩余为构造 matching 下界并证明 $K/n\to\kappa_q$；$\theta_{RS}$ 真值性仍 CONDITIONAL。$(U)$、$(L)$ 未证。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；这是 P1a 的密度下界。$N_K=e^{o(n)}$ 与桶级 $\tau$ 为独立顶层熵／Kahn 弧。
object=R2475-A：仙人掌图 $E_0$ 的精确块树 DP；路径税 $\lfloor b/2\rfloor$、星形税 $1$，细化 R2471-A 的分量匹配税。
object=已证／已否：球覆盖熵阈值 $d=o(n)$；Menger 分隔恒等式；R2474-A 删除记账；R2471-A 总圈秩半界；R2472-A 固定模式稀疏；R2473-A rank-1 屏障。
object=下一动作：① 密度 P1a 构造与 $\mathbb EK/n$ 极限；② E′ 局部稳定严格化；③ 用删除记账／仙人掌 DP 严格化分量税或构造分量感知势函数；④ 加权／重叠／higher-rank CG 或非 LP 全局构造。
object=禁止再用桶级纯移动单射及 R2464-A 七族规则；禁止把固定有限循环模式或不交 rank-1 打包 cut 当 ER 线性机制；禁止把 $\beta$ 与 $\nu_{\rm cyc}$ 混用。
object=文档统计：1467 行、648585 B"""
new0=r"""object=最新 R = R2476-A。P1a 未达成；$K/n$ 已证指数集中，剩余为构造 matching 下界并证明 $K/n\to\kappa_q$；$\theta_{RS}$ 真值性仍 CONDITIONAL。$(U)$、$(L)$ 未证。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；这是 P1a 的密度下界。$N_K=e^{o(n)}$ 与桶级 $\tau$ 为独立顶层熵／Kahn 弧。
object=R2476-A：$E_0=\min_A(n-\vert A\vert+\Psi(G[A]))$ 精确变分恒等式；三圈路径证明 $r/2$ 松弛损失 $1/2$，submodular 路线有 NP-hard 复杂度障碍。
object=已证／已否：球覆盖熵阈值 $d=o(n)$；Menger 分隔恒等式；R2475-A 仙人掌 DP；R2474-A 删除记账；R2471-A 总圈秩半界；R2472-A 固定模式稀疏；R2473-A rank-1 屏障。
object=下一动作：① 密度 P1a 构造与 $\mathbb EK/n$ 极限；② E′ 局部稳定严格化；③ 针对 R2476-A 变分目标构造 LP／连续松弛或混合整数算法；④ 寻找 $\Psi$ 非次模显式见证或复杂度障碍的精确边界。
object=禁止再用桶级纯移动单射及 R2464-A 七族规则；禁止把固定有限循环模式或不交 rank-1 打包 cut 当 ER 线性机制；禁止把 $\beta$ 与 $\nu_{\rm cyc}$ 混用。
object=文档统计：1467 行、648585 B"""
assert s.count(old0)==1
s=s.replace(old0,new0,1)

oldq=r"""exact=队首（R2475 更新）：① 密度 P1a 构造与 $\mathbb EK/n$ 极限；② $\theta_{RS}$ 真值性或 E′ 局部稳定；③ $(L)$ 独立熵弧；④ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑤ 用 R2474-A 记账与 R2475-A 仙人掌 DP 严格化分量税／势函数；⑥ 加权／重叠／higher-rank CG 或非 LP 全局构造。禁止桶级纯移动单射及 R2464-A 七族规则。"""
newq=r"""exact=队首（R2476 更新）：① 密度 P1a 构造与 $\mathbb EK/n$ 极限；② $\theta_{RS}$ 真值性或 E′ 局部稳定；③ $(L)$ 独立熵弧；④ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑤ 针对 R2476-A 超额势变分目标构造 LP／连续松弛或混合整数算法；⑥ 寻找 $\Psi$ 非次模显式见证。禁止桶级纯移动单射及 R2464-A 七族规则。"""
assert s.count(oldq)==1
s=s.replace(oldq,newq,1)

olde=r"""exact+=E-41 rank-1 打包尺度幻觉（R2473-A）：负载 $m_v\le1$ 的电路打包给 $\sum x_v\le n-\lceil\sum\lambda_C\rceil$，而 $\sum\lambda_C\le n/s_{\min}$；不交支撑细分至多 $2n/s_{\min}$。ER 的 $s_{\min}=\Theta(\log n)$ 故只能证 $O(n/\log n)$，不能把有限图上的舍入增益外推为 P1a 线性下界。"""
newe=olde+r"""
exact+=E-42 粗圈秩次模幻觉（R2476-A）：$r(G[A])/2$ 目标在三角形上非次模；$\Psi$ 目标虽在图集 $n\le7$ 全部次模，但若全局次模则伪森林删除落入 P，与已核 NP-hard 冲突。除非 P=NP，必有显式非次模见证；不得把有限图集零违例外推为全局定理。"""
assert s.count(olde)==1
s=s.replace(olde,newe,1)

oldreview="R2475-A 审稿（PROOF_CANDIDATE）："
newreview=r"""R2476-A 审稿（PROOF_CANDIDATE）：档次为精确变分表示与一个复杂度障碍；强项是双向证明、$1076$ 图恒等式门和三圈路径判别 control，硬伤一是尚未给变分目标的紧凑 LP 松弛，硬伤二是 $\Psi$ 非次模显式见证未找到，硬伤三是恒等式本身不改善 ER 数值窗口。升档路径：为 $\Psi$ 构造可分离的混合整数／连续凸 relaxation，或利用 NP-hard 见证结构设计率级近似；未通过独立复核前不升 PROVED，不计 P1a 完成。R2475-A 审稿（PROOF_CANDIDATE）："""
assert s.count(oldreview)==1
s=s.replace(oldreview,newreview,1)

olds12=r"""exact=P1a 未达成；P3 已达成（无条件 $c\ge3$ 窗口 $1.087$–$1.110$，LP 改进 $1.046$–$1.102$）；正则 $d=3,4$ 无条件收敛（$1/4,1/3$）是全文最硬定理。密度 P1a 要求 $K/n\to\kappa_q$，剩余为构造 matching 下界并确定 $\mathbb EK/n$；$\theta_{RS}$ 真值性仍 CONDITIONAL，$(U)$、$(L)$ 均未证。R2475-A 给仙人掌精确 DP 与路径／星形分量税；主靶仍为 ER 密度构造。"""
news12=r"""exact=P1a 未达成；P3 已达成（无条件 $c\ge3$ 窗口 $1.087$–$1.110$，LP 改进 $1.046$–$1.102$）；正则 $d=3,4$ 无条件收敛（$1/4,1/3$）是全文最硬定理。密度 P1a 要求 $K/n\to\kappa_q$，剩余为构造 matching 下界并确定 $\mathbb EK/n$；$\theta_{RS}$ 真值性仍 CONDITIONAL，$(U)$、$(L)$ 均未证。R2476-A 给 $E_0$ 的超额势精确变分表示；下一步针对该目标构造松弛或算法，主靶不变。"""
assert s.count(olds12)==1
s=s.replace(olds12,news12,1)

lines=len(s.splitlines()); b=len(s.encode("utf-8"))
s=re.sub(r"object=文档统计：[^\n]*",f"object=文档统计：{lines} 行、{b} B",s,count=1)
assert "|" not in s and "\r" not in s and "\t" not in s
assert all(x.count("$")%2==0 for x in s.splitlines())
tmp=P.with_suffix(".md.tmp-r2476"); tmp.write_bytes(s.encode("utf-8")); os.replace(tmp,P)
print("R2476",lines-base_lines,b-base_bytes,lines,b)
