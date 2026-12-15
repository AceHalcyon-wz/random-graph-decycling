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
BACK=ROOT/"logs/backups/随机图去环数.md_pre-r2475_20261211"
shutil.copy2(P,BACK)
assert hashlib.sha256(BACK.read_bytes()).digest()==hashlib.sha256(raw).digest()

R=r"""[R2475-A]
object=仙人掌图伪森林去环的精确块树 DP、路径／星形闭式与 R2471-A 分量税细化；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=有限连通仙人掌图 $G$（每个块为桥或简单圈）；块树 $T$ 以块节点与割点节点交替；$E_0$ 为最小伪森林去环数。
exact=(i) 状态（PROOF_CANDIDATE）：割点节点返回 $(k_0,k_1,d)$，分别表示保留且根分量含 $0/1$ 个圈的最小代价，以及删除该割点的代价；块节点返回 $(s_0,s_1,p_d)$，表示父割点保留时父分量含 $0/1$ 圈，或父割点删除时全块合法的代价。
exact=(ii) 割点／桥递推（PROOF_CANDIDATE）：保留割点把子块状态按总圈数 $\le1$ 合并；删除割点代价 $1+\sum p_d$。桥块只合并子状态，不提供删除选项。
exact=(iii) 圈块递推（PROOF_CANDIDATE）：无删除时圈完整，给父分量增加一圈，要求所有子分量无圈；有删除时枚举第一个被删顶点并沿剩余路径扫描，跟踪含父割点的段与其他段，各段总圈数 $\le1$。父割点删除时所有段独立，故用单段 DP。
exact=(iv) 精确控制（PROVED-有限精确）：$b$ 个圈块用桥连成路径时 $E_0=\lfloor b/2\rfloor$；$b\ge2$ 个圈块共用一个割点时 $E_0=1$。故 R2471-A 的 $\lfloor b_{\rm odd}/2\rfloor$ 税对路径紧、对星形松。
exact=(v) 复杂度（PROOF_CANDIDATE）：当前实现逐圈枚举首删点，时间 $O(\sum_B\vert B\vert^2)$，块树扫描线性；未声明线性实现。
gate=research/r2475/cactus_dp.py；decycling_results/finiten/r2475_cactus_dp_gate.json；$3000$ 个随机仙人掌（$n\le12$）与精确 $E_0$ 零失配；路径 $b=2,3,4,5$ 得 $1,1,2,2$，五星得 $1$。
gate+=research/r2475/verify_cactus_exhaustive.py；decycling_results/finiten/r2475_cactus_exhaustive_gate.json；networkx 图集全部 $103$ 个连通仙人掌零失配。
relation=本轮给出正面精确算法，把仙人掌块树的分量税从配对上界提升为可计算最优值；ER 2-核含复杂巨块，非仙人掌，故不直接证明 P1a，但可用于一般块分解的税审计。
source=本轮未引入外部数学结论；路径／星形公式由 DP 与独立穷举双引擎核验。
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

old0=r"""object=最新 R = R2474-A。P1a 未达成；$K/n$ 已证指数集中，剩余为构造 matching 下界并证明 $K/n\to\kappa_q$；$\theta_{RS}$ 真值性仍 CONDITIONAL。$(U)$、$(L)$ 未证。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；这是 P1a 的密度下界。$N_K=e^{o(n)}$ 与桶级 $\tau$ 为独立顶层熵／Kahn 弧。
object=R2474-A：动态删除恒等式 $\sum(d_i-k_i)=r(G)-r(G-S)$ 精确分离删除效率与终图单环分量税；超额势 $\Psi$ 给 $E_0\le\Psi$ 的构造上界。
object=已证／已否：球覆盖熵阈值 $d=o(n)$；Menger 分隔恒等式；R2471-A 总圈秩半界；R2472-A 固定模式稀疏；R2473-A rank-1 打包尺度屏障；R2464-A 纯移动 no-go。
object=下一动作：① 密度 P1a 构造与 $\mathbb EK/n$ 极限；② E′ 局部稳定严格化；③ 用删除记账恒等式严格化流体或构造分量感知势函数；④ 加权／重叠／higher-rank CG 或非 LP 全局构造。
object=禁止再用桶级纯移动单射及 R2464-A 七族规则；禁止把固定有限循环模式或不交 rank-1 打包 cut 当 ER 线性机制；禁止把 $\beta$ 与 $\nu_{\rm cyc}$ 混用。
object=文档统计：1454 行、645823 B"""
new0=r"""object=最新 R = R2475-A。P1a 未达成；$K/n$ 已证指数集中，剩余为构造 matching 下界并证明 $K/n\to\kappa_q$；$\theta_{RS}$ 真值性仍 CONDITIONAL。$(U)$、$(L)$ 未证。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；这是 P1a 的密度下界。$N_K=e^{o(n)}$ 与桶级 $\tau$ 为独立顶层熵／Kahn 弧。
object=R2475-A：仙人掌图 $E_0$ 的精确块树 DP；路径税 $\lfloor b/2\rfloor$、星形税 $1$，细化 R2471-A 的分量匹配税。
object=已证／已否：球覆盖熵阈值 $d=o(n)$；Menger 分隔恒等式；R2474-A 删除记账；R2471-A 总圈秩半界；R2472-A 固定模式稀疏；R2473-A rank-1 屏障。
object=下一动作：① 密度 P1a 构造与 $\mathbb EK/n$ 极限；② E′ 局部稳定严格化；③ 用删除记账／仙人掌 DP 严格化分量税或构造分量感知势函数；④ 加权／重叠／higher-rank CG 或非 LP 全局构造。
object=禁止再用桶级纯移动单射及 R2464-A 七族规则；禁止把固定有限循环模式或不交 rank-1 打包 cut 当 ER 线性机制；禁止把 $\beta$ 与 $\nu_{\rm cyc}$ 混用。
object=文档统计：1454 行、645823 B"""
assert s.count(old0)==1
s=s.replace(old0,new0,1)

oldq=r"""exact=队首（R2474 更新）：① 密度 P1a 构造与 $\mathbb EK/n$ 极限；② $\theta_{RS}$ 真值性或 E′ 局部稳定；③ $(L)$ 独立熵弧；④ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑤ 用 R2474-A 删除记账严格化流体或构造分量感知势函数；⑥ 加权／重叠／higher-rank CG 或非 LP 全局构造。禁止桶级纯移动单射及 R2464-A 七族规则。"""
newq=r"""exact=队首（R2475 更新）：① 密度 P1a 构造与 $\mathbb EK/n$ 极限；② $\theta_{RS}$ 真值性或 E′ 局部稳定；③ $(L)$ 独立熵弧；④ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑤ 用 R2474-A 记账与 R2475-A 仙人掌 DP 严格化分量税／势函数；⑥ 加权／重叠／higher-rank CG 或非 LP 全局构造。禁止桶级纯移动单射及 R2464-A 七族规则。"""
assert s.count(oldq)==1
s=s.replace(oldq,newq,1)

oldreview="R2474-A 审稿（PROOF_CANDIDATE）："
newreview=r"""R2475-A 审稿（PROOF_CANDIDATE）：档次为图论算法的精确 DP 与一个分量税细化；强项是父割点保留／删除双状态、圈块首删点扫描和独立穷举，硬伤一是只覆盖仙人掌，硬伤二是当前 $O(\sum\vert B\vert^2)$ 实现非最优，硬伤三是未迁移到 ER 复杂巨块。升档路径：把圈块状态推广为“父接口连通性＋剩余圈数”的一般块 DP，或证明 ER 巨块在相关口径下可用仙人掌近似；未通过独立复核前不升 PROVED，不计 P1a 完成。R2474-A 审稿（PROOF_CANDIDATE）："""
assert s.count(oldreview)==1
s=s.replace(oldreview,newreview,1)

olds12=r"""exact=P1a 未达成；P3 已达成（无条件 $c\ge3$ 窗口 $1.087$–$1.110$，LP 改进 $1.046$–$1.102$）；正则 $d=3,4$ 无条件收敛（$1/4,1/3$）是全文最硬定理。密度 P1a 要求 $K/n\to\kappa_q$，剩余为构造 matching 下界并确定 $\mathbb EK/n$；$\theta_{RS}$ 真值性仍 CONDITIONAL，$(U)$、$(L)$ 均未证。R2474-A 给动态删除记账与分量税；下一步用其严格化流体或构造分量感知势函数，主靶不变。"""
news12=r"""exact=P1a 未达成；P3 已达成（无条件 $c\ge3$ 窗口 $1.087$–$1.110$，LP 改进 $1.046$–$1.102$）；正则 $d=3,4$ 无条件收敛（$1/4,1/3$）是全文最硬定理。密度 P1a 要求 $K/n\to\kappa_q$，剩余为构造 matching 下界并确定 $\mathbb EK/n$；$\theta_{RS}$ 真值性仍 CONDITIONAL，$(U)$、$(L)$ 均未证。R2475-A 给仙人掌精确 DP 与路径／星形分量税；主靶仍为 ER 密度构造。"""
assert s.count(olds12)==1
s=s.replace(olds12,news12,1)

lines=len(s.splitlines()); b=len(s.encode("utf-8"))
s=re.sub(r"object=文档统计：[^\n]*",f"object=文档统计：{lines} 行、{b} B",s,count=1)
assert "|" not in s and "\r" not in s and "\t" not in s
assert all(x.count("$")%2==0 for x in s.splitlines())
tmp=P.with_suffix(".md.tmp-r2475"); tmp.write_bytes(s.encode("utf-8")); os.replace(tmp,P)
print("R2475",lines-base_lines,b-base_bytes,lines,b)
