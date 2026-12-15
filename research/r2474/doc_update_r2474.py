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
BACK=ROOT/"logs/backups/随机图去环数.md_pre-r2474_20261211"
shutil.copy2(P,BACK)
assert hashlib.sha256(BACK.read_bytes()).digest()==hashlib.sha256(raw).digest()

R=r"""[R2474-A]
object=动态删除记账恒等式、伪森林分量税与超额势构造上界；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=有限简单图 $G$；依次删除 $v_1,\dots,v_s$，$\Gamma_i$ 为删 $v_i$ 前图，$C_i$ 为 $\Gamma_i$ 中含 $v_i$ 的连通分量，$d_i=\deg_{\Gamma_i}(v_i)$，$k_i$ 为 $C_i-v_i$ 的连通分量数；$r(H)=\vert E(H)\vert-\vert V(H)\vert+c(H)$。
exact=(i) 记账恒等式（PROOF_CANDIDATE）：$\sum_{i=1}^s(d_i-k_i)=r(G)-r(G-\{v_1,\dots,v_s\})$。证明为逐分量 $r(C_i)-r(C_i-v_i)=d_i-k_i$ 后望远镜求和。
exact=(ii) 伪森林分量税（PROOF_CANDIDATE）：若终图 $G-S$ 为伪森林，则 $r(G-S)$ 等于其单环分量数，故 $\sum_i(d_i-k_i)=r(G)-\#\{\text{单环终分量}\}$；漏掉此项会高估删除效率。
exact=(iii) 超额势上界（PROOF_CANDIDATE）：定义 $\Psi(G)=\sum_C\max(0,r(C)-1)$，则 $E_0(G)\le\Psi(G)$。若 $G$ 非伪森林，取 $r(C)\ge2$ 的分量内度数 $\ge3$ 点 $v$，删后总圈秩降 $d-k$、分量数增 $k-1$，故 $\Psi$ 至少降 $1$；迭代至 $\Psi=0$ 即得伪森林。
exact=(iv) 口径关系：森林终图时 $r(G-S)=0$，恢复 R760／R759 的动态度记账；伪森林终图必须保留单环分量税。该恒等式可审计任何度基／块基删除序列，但 $\Psi$ 界弱于现行 ER 流体上界。
gate=research/r2474/verify_deletion_accounting.py；decycling_results/finiten/r2474_deletion_accounting_gate.json；$137375$ 个删除序列零失配，$\Psi$ 上界穷举零违例；双三角控制给 $r_0=2$、总降 $2$、终圈秩 $0$。
gate+=双 theta 控制给 $r_0=4$、总降 $2$、终圈秩 $2$、单环终分量 $2$，精确检出分量税。
relation=本轮是正面守恒律与构造势函数，不是 no-go；它把上界算法的剩余偏差分解为动态效率 $d_i-k_i$ 与终图单环分量数，可用于严格化流体或设计分量感知势函数。
source=森林侧动态度恒等式沿用 R760 脚本口径；伪森林分量税与 $\Psi$ 引理为本轮形式化并精确验证。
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

old0=r"""object=最新 R = R2473-A。P1a 未达成；$K/n$ 已证指数集中，剩余为构造 matching 下界并证明 $K/n\to\kappa_q$；$\theta_{RS}$ 真值性仍 CONDITIONAL。$(U)$、$(L)$ 未证。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；这是 P1a 的密度下界。$N_K=e^{o(n)}$ 与桶级 $\tau$ 为独立顶层熵／Kahn 弧。
object=R2473-A：不交支撑 rank-1 电路打包 CG cut 总赤字 $O(n/\log n)$，不能给线性去环下界；$K_{3,3}$ 与十四点控制给精确打包、舍入增益和子集闭包。
object=已证／已否：球覆盖熵阈值 $d=o(n)$；Menger 分隔恒等式；R2471-A 总圈秩半界；R2472-A 固定模式稀疏；R2464-A 纯移动 no-go；R2455-A Petersen 否证。
object=下一动作：① 密度 P1a 构造与 $\mathbb EK/n$ 极限；② E′ 局部稳定严格化；③ 研究加权、重叠或 higher-rank CG cut，或改用非 LP 全局构造；不再把不交 rank-1 打包当线性机制。
object=禁止再用桶级纯移动单射及 R2464-A 七族规则；禁止把固定有限循环模式或不交 rank-1 打包 cut 当 ER 线性机制；禁止把 $\beta$ 与 $\nu_{\rm cyc}$ 混用。
object=文档统计：1442 行、643174 B"""
new0=r"""object=最新 R = R2474-A。P1a 未达成；$K/n$ 已证指数集中，剩余为构造 matching 下界并证明 $K/n\to\kappa_q$；$\theta_{RS}$ 真值性仍 CONDITIONAL。$(U)$、$(L)$ 未证。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；这是 P1a 的密度下界。$N_K=e^{o(n)}$ 与桶级 $\tau$ 为独立顶层熵／Kahn 弧。
object=R2474-A：动态删除恒等式 $\sum(d_i-k_i)=r(G)-r(G-S)$ 精确分离删除效率与终图单环分量税；超额势 $\Psi$ 给 $E_0\le\Psi$ 的构造上界。
object=已证／已否：球覆盖熵阈值 $d=o(n)$；Menger 分隔恒等式；R2471-A 总圈秩半界；R2472-A 固定模式稀疏；R2473-A rank-1 打包尺度屏障；R2464-A 纯移动 no-go。
object=下一动作：① 密度 P1a 构造与 $\mathbb EK/n$ 极限；② E′ 局部稳定严格化；③ 用删除记账恒等式严格化流体或构造分量感知势函数；④ 加权／重叠／higher-rank CG 或非 LP 全局构造。
object=禁止再用桶级纯移动单射及 R2464-A 七族规则；禁止把固定有限循环模式或不交 rank-1 打包 cut 当 ER 线性机制；禁止把 $\beta$ 与 $\nu_{\rm cyc}$ 混用。
object=文档统计：1442 行、643174 B"""
assert s.count(old0)==1
s=s.replace(old0,new0,1)

oldq=r"""exact=队首（R2473 更新）：① 密度 P1a 构造与 $\mathbb EK/n$ 极限；② $\theta_{RS}$ 真值性或 E′ 局部稳定；③ $(L)$ 独立熵弧；④ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑤ 加权、重叠或 higher-rank CG cut，或非 LP 全局构造。固定模式库与不交 rank-1 打包已判为率级无效。禁止桶级纯移动单射及 R2464-A 七族规则。"""
newq=r"""exact=队首（R2474 更新）：① 密度 P1a 构造与 $\mathbb EK/n$ 极限；② $\theta_{RS}$ 真值性或 E′ 局部稳定；③ $(L)$ 独立熵弧；④ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑤ 用 R2474-A 删除记账严格化流体或构造分量感知势函数；⑥ 加权／重叠／higher-rank CG 或非 LP 全局构造。禁止桶级纯移动单射及 R2464-A 七族规则。"""
assert s.count(oldq)==1
s=s.replace(oldq,newq,1)

oldreview="R2473-A 审稿（PROOF_CANDIDATE）："
newreview=r"""R2474-A 审稿（PROOF_CANDIDATE）：档次为一般图论的精确守恒律与一个构造性势函数；强项是逐分量望远镜证明、单环分量税的显式控制和大规模精确门，硬伤一是 $\Psi$ 界对 ER 弱，硬伤二是尚未把恒等式转成新的率级上界，硬伤三是动态 $k_i$ 的期望控制未解。升档路径：将度基流体的每次删除写成 $(d_i,k_i)$，证明总效率损失为 $o(n)$ 并控制终图单环分量数，或用 $\Psi$ 设计分量感知的有限状态势函数；未通过独立复核前不升 PROVED，不计 P1a 完成。R2473-A 审稿（PROOF_CANDIDATE）："""
assert s.count(oldreview)==1
s=s.replace(oldreview,newreview,1)

olds12=r"""exact=P1a 未达成；P3 已达成（无条件 $c\ge3$ 窗口 $1.087$–$1.110$，LP 改进 $1.046$–$1.102$）；正则 $d=3,4$ 无条件收敛（$1/4,1/3$）是全文最硬定理。密度 P1a 要求 $K/n\to\kappa_q$，剩余为构造 matching 下界并确定 $\mathbb EK/n$；$\theta_{RS}$ 真值性仍 CONDITIONAL，$(U)$、$(L)$ 均未证。R2472-A 排除固定循环模式；R2473-A 排除不交 rank-1 打包的线性外推，下一步须加权／重叠／higher-rank CG 或非 LP 全局构造。"""
news12=r"""exact=P1a 未达成；P3 已达成（无条件 $c\ge3$ 窗口 $1.087$–$1.110$，LP 改进 $1.046$–$1.102$）；正则 $d=3,4$ 无条件收敛（$1/4,1/3$）是全文最硬定理。密度 P1a 要求 $K/n\to\kappa_q$，剩余为构造 matching 下界并确定 $\mathbb EK/n$；$\theta_{RS}$ 真值性仍 CONDITIONAL，$(U)$、$(L)$ 均未证。R2474-A 给动态删除记账与分量税；下一步用其严格化流体或构造分量感知势函数，主靶不变。"""
assert s.count(olds12)==1
s=s.replace(olds12,news12,1)

lines=len(s.splitlines()); b=len(s.encode("utf-8"))
s=re.sub(r"object=文档统计：[^\n]*",f"object=文档统计：{lines} 行、{b} B",s,count=1)
assert "|" not in s and "\r" not in s and "\t" not in s
assert all(x.count("$")%2==0 for x in s.splitlines())
tmp=P.with_suffix(".md.tmp-r2474"); tmp.write_bytes(s.encode("utf-8")); os.replace(tmp,P)
print("R2474",lines-base_lines,b-base_bytes,lines,b)
