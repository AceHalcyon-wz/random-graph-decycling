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
BACK=ROOT/"logs/backups/随机图去环数.md_pre-r2477_20261211"
shutil.copy2(P,BACK)
assert hashlib.sha256(BACK.read_bytes()).digest()==hashlib.sha256(raw).digest()

R=r"""[R2477-A]
object=伪森林顶点集的全局密度 LP、整数等价性、图集 integrality gap 与启发式分离认证边界；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=有限简单图 $G=(V,E)$；$x_v\in[0,1]$ 为保留比例，$z_e\in[0,1]$ 为诱导边比例；$S\subseteq V$ 为任意子集。
exact=(i) 密度 LP（PROOF_CANDIDATE）：最大化 $\sum_vx_v$，约束为 $0\le x_v,z_e\le1$、$z_e\le x_u,x_v$、$z_e\ge x_u+x_v-1$、$\sum_{e\in E(S)}z_e\le\sum_{v\in S}x_v$ 对一切 $S$ 成立。
exact=(ii) 整数等价（PROOF_CANDIDATE）：$x\in\{0,1\}^V$ 时 $z_e$ 被强制为 $1[e\subseteq A]$；子集约束等价于每个诱导子图边数不超过顶点数，即 $G[A]$ 为伪森林。
exact=(iii) 图集 integrality gap（COMPUTATIONALLY_VERIFIED）：全部 $996$ 个连通图集图（$n\le7$）的完全密度 LP 相对精确 $K$ 最大 gap $1.375$；$K_4-e$ 给 $K=3$、LP $3.5$，故该松弛本身非整。
exact=(iv) 启发式分离认证边界（COMPUTATIONALLY_VERIFIED）：用剥叶加单源生长生成子集 cut 时，$n=100,c=3$ 的受限 LP 值 $85.059662$，而同层 floor 集 $79$ 点经贪心扩展得可行伪森林 $84$ 点；$n=200$ 的 LP $171.658493$ 也超过可行构造 $169$。故未经精确分离或 primal 配平不得把该值当严格 $K$ 上界。
exact=(v) 构造控制（COMPUTATIONALLY_VERIFIED）：上述 floor 集独立 DSU 验证为伪森林；扩展按 $x_v$ 降序并用分量超额状态接受，最终 $84$ 点。有限样本只作算法诊断，不进入 ER 渐近证明链。
gate=research/r2477/verify_density_lp_small.py；decycling_results/finiten/r2477_density_lp_atlas.json；$996$ 图完全 LP，最大 gap $1.375$，$K_4-e$ control 接受正确 $K=3$、拒绝 LP $3.5$ 为整数解。
gate+=research/r2477/vertex_density_construct.py；decycling_results/finiten/r2477_density_construct.json；$n=100$ floor $79$、扩展 $84$；$n=200$ floor $142$、扩展 $169$；两者独立伪森林验证通过。research/r2477/vertex_density_lp.py 的启发式 cut 值仅作诊断。
relation=本轮给 R2476-A 变分目标一个全局边变量松弛与完全整数刻画；当前未改善 ER 窗口，下一步须完全分离或 primal–dual 配平，不能把启发式 LP 读数直接入链。P1a 未证。
source=本轮未引入外部数学结论。E-43。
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

old0=r"""object=最新 R = R2476-A。P1a 未达成；$K/n$ 已证指数集中，剩余为构造 matching 下界并证明 $K/n\to\kappa_q$；$\theta_{RS}$ 真值性仍 CONDITIONAL。$(U)$、$(L)$ 未证。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；这是 P1a 的密度下界。$N_K=e^{o(n)}$ 与桶级 $\tau$ 为独立顶层熵／Kahn 弧。
object=R2476-A：$E_0=\min_A(n-\vert A\vert+\Psi(G[A]))$ 精确变分恒等式；三圈路径证明 $r/2$ 松弛损失 $1/2$，submodular 路线有 NP-hard 复杂度障碍。
object=已证／已否：球覆盖熵阈值 $d=o(n)$；Menger 分隔恒等式；R2475-A 仙人掌 DP；R2474-A 删除记账；R2471-A 总圈秩半界；R2472-A 固定模式稀疏；R2473-A rank-1 屏障。
object=下一动作：① 密度 P1a 构造与 $\mathbb EK/n$ 极限；② E′ 局部稳定严格化；③ 针对 R2476-A 变分目标构造 LP／连续松弛或混合整数算法；④ 寻找 $\Psi$ 非次模显式见证或复杂度障碍的精确边界。
object=禁止再用桶级纯移动单射及 R2464-A 七族规则；禁止把固定有限循环模式或不交 rank-1 打包 cut 当 ER 线性机制；禁止把 $\beta$ 与 $\nu_{\rm cyc}$ 混用。
object=文档统计：1482 行、652022 B"""
new0=r"""object=最新 R = R2477-A。P1a 未达成；$K/n$ 已证指数集中，剩余为构造 matching 下界并证明 $K/n\to\kappa_q$；$\theta_{RS}$ 真值性仍 CONDITIONAL。$(U)$、$(L)$ 未证。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；这是 P1a 的密度下界。$N_K=e^{o(n)}$ 与桶级 $\tau$ 为独立顶层熵／Kahn 弧。
object=R2477-A：全局密度 LP 整数等价刻画伪森林；图集最大 integrality gap $1.375$，启发式分离 LP 值须经 primal 配平才能入链。
object=已证／已否：球覆盖熵阈值 $d=o(n)$；Menger 分隔恒等式；R2476-A 超额势变分恒等式；R2475-A 仙人掌 DP；R2474-A 删除记账；R2472-A 固定模式稀疏；R2473-A rank-1 屏障。
object=下一动作：① 密度 P1a 构造与 $\mathbb EK/n$ 极限；② E′ 局部稳定严格化；③ 完全分离或 primal–dual 配平 R2477-A 密度 LP；④ 寻找 $\Psi$ 非次模显式见证。
object=禁止再用桶级纯移动单射及 R2464-A 七族规则；禁止把固定有限循环模式、不交 rank-1 打包或未配平启发式 LP 值当 ER 率级证明；禁止把 $\beta$ 与 $\nu_{\rm cyc}$ 混用。
object=文档统计：1482 行、652022 B"""
assert s.count(old0)==1
s=s.replace(old0,new0,1)

oldq=r"""exact=队首（R2476 更新）：① 密度 P1a 构造与 $\mathbb EK/n$ 极限；② $\theta_{RS}$ 真值性或 E′ 局部稳定；③ $(L)$ 独立熵弧；④ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑤ 针对 R2476-A 超额势变分目标构造 LP／连续松弛或混合整数算法；⑥ 寻找 $\Psi$ 非次模显式见证。禁止桶级纯移动单射及 R2464-A 七族规则。"""
newq=r"""exact=队首（R2477 更新）：① 密度 P1a 构造与 $\mathbb EK/n$ 极限；② $\theta_{RS}$ 真值性或 E′ 局部稳定；③ $(L)$ 独立熵弧；④ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑤ 完全分离或 primal–dual 配平 R2477-A 密度 LP；⑥ 寻找 $\Psi$ 非次模显式见证。禁止桶级纯移动单射及 R2464-A 七族规则。"""
assert s.count(oldq)==1
s=s.replace(oldq,newq,1)

olde=r"""exact+=E-42 粗圈秩次模幻觉（R2476-A）：$r(G[A])/2$ 目标在三角形上非次模；$\Psi$ 目标虽在图集 $n\le7$ 全部次模，但若全局次模则伪森林删除落入 P，与已核 NP-hard 冲突。除非 P=NP，必有显式非次模见证；不得把有限图集零违例外推为全局定理。"""
newe=olde+r"""
exact+=E-43 启发式分离认证幻觉（R2477-A）：受限密度 LP 只含已生成子集 cut，启发式分离未证明完全；$n=100$ 的 LP $85.059662$ 超过可行伪森林 $84$，故该读数不能直接作严格 $K$ 上界。必须完全分离或给出同值 primal 构造。"""
assert s.count(olde)==1
s=s.replace(olde,newe,1)

oldreview="R2476-A 审稿（PROOF_CANDIDATE）："
newreview=r"""R2477-A 审稿（PROOF_CANDIDATE）：档次为全局 LP 扩展形与一个认证边界；强项是整数等价证明、$996$ 图完全 LP 门和 $K_4-e$ 判别 control，硬伤一是完全分离困难，硬伤二是图集 gap 已达 $1.375$，硬伤三是启发式 ER 读数未配平。升档路径：实现精确／可认证分离并配同值 primal，或加入针对密度 LP 的割平面；未通过独立复核前不升 PROVED，不计 P1a 完成。R2476-A 审稿（PROOF_CANDIDATE）："""
assert s.count(oldreview)==1
s=s.replace(oldreview,newreview,1)

olds12=r"""exact=P1a 未达成；P3 已达成（无条件 $c\ge3$ 窗口 $1.087$–$1.110$，LP 改进 $1.046$–$1.102$）；正则 $d=3,4$ 无条件收敛（$1/4,1/3$）是全文最硬定理。密度 P1a 要求 $K/n\to\kappa_q$，剩余为构造 matching 下界并确定 $\mathbb EK/n$；$\theta_{RS}$ 真值性仍 CONDITIONAL，$(U)$、$(L)$ 均未证。R2476-A 给 $E_0$ 的超额势精确变分表示；下一步针对该目标构造松弛或算法，主靶不变。"""
news12=r"""exact=P1a 未达成；P3 已达成（无条件 $c\ge3$ 窗口 $1.087$–$1.110$，LP 改进 $1.046$–$1.102$）；正则 $d=3,4$ 无条件收敛（$1/4,1/3$）是全文最硬定理。密度 P1a 要求 $K/n\to\kappa_q$，剩余为构造 matching 下界并确定 $\mathbb EK/n$；$\theta_{RS}$ 真值性仍 CONDITIONAL，$(U)$、$(L)$ 均未证。R2477-A 给全局密度 LP 与认证边界；下一步须完全分离或 primal–dual 配平，主靶不变。"""
assert s.count(olds12)==1
s=s.replace(olds12,news12,1)

lines=len(s.splitlines()); b=len(s.encode("utf-8"))
s=re.sub(r"object=文档统计：[^\n]*",f"object=文档统计：{lines} 行、{b} B",s,count=1)
assert "|" not in s and "\r" not in s and "\t" not in s
assert all(x.count("$")%2==0 for x in s.splitlines())
tmp=P.with_suffix(".md.tmp-r2477"); tmp.write_bytes(s.encode("utf-8")); os.replace(tmp,P)
print("R2477",lines-base_lines,b-base_bytes,lines,b)
