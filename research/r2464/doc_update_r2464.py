# -*- coding: utf-8 -*-
"""R2464 document update: backup + single atomic script with unique-anchor assertions (AGENT.md 0.5)."""
import io, os, shutil, sys, datetime

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DOC = os.path.join(ROOT, "随机图去环数.md")
AGENT = os.path.join(ROOT, "AGENT.md")
RREADME = os.path.join(ROOT, "research", "README.md")

RBLOCK = r'''[R2464-A]
object=桶级单射的三项判决：后缀映射单射性（定理 A，PROVED）、七族局部规则碰撞 no-go、纯移动注入整族不可能（定理 B，PROVED）
exact=(i) 口径：$\alpha$ 为无环连通多图（重数 $\le2$、$\vert E\vert\le2n-2$），$\mathrm{cl}(\alpha)=e$；$\mathcal S_\alpha$ 为有序分裂 $(F,G)$（$F\uplus G=\alpha$，两者皆森林）；$B$ 为 $F$ 分离 $u,v,w$ 的分裂，$B^*$ 为其中 $G$ 含 $v$–$w$ 真路者，$A=\{(F,G):u\nsim_Fv,\ v\nsim_Gw\}$；$B\setminus B^*=A\cap B$，故 $\vert A\vert-\vert B\vert=\vert A\setminus B\vert-\vert B^*\vert$，$\tau_\alpha=2(\vert A\vert-\vert B\vert)$。
exact=(ii) 定理 A（PROVED）：$(F,G)\in B^*$，$P=(z_0=v,\dots,z_m=w)$ 为 $G$ 中唯一 $v$–$w$ 路，$\lambda_j$ 为 $z_j$ 的 $F$-分量，$j^*=\max\{j<m:\lambda_j\in\{C_u,C_v\}\}$；若后缀标签 $\lambda_{j^*},\dots,\lambda_m$ 两两不同，令 $R$ 为自 $j^*$ 起的后缀边，则 $\sigma(F,G):=(F\cup R,\,G-R)\in A\setminus B$，且 $\sigma$ 在其定义域 $D$ 上单射。此即 R2462-A 残余 (b) 的重构引理。
exact=(iii) 定理 A 证明：设 $\sigma(F,G)=\sigma(\hat F,\hat G)=(F',G')$。$R\cap G'=\varnothing$（否则 $G=G'\uplus R$ 含二重边）。$\lambda_{j^*}=C_v$ 时 $F'$ 连 $v,w$ 而不连 $u,w$，$\lambda_{j^*}=C_u$ 时反之，故两原像同型，且 $R,\hat R$ 同为 $F'$ 的唯一 $v$–$w$（或 $u$–$w$）路的末段，从而嵌套。设 $\hat R\subseteq R$，则 $\hat G\subseteq G$，$\hat G$ 的 $v$–$w$ 路即 $G$ 的唯一 $v$–$w$ 路 $P$，于是 $R\subseteq P\subseteq\hat G=G'\uplus\hat R$，配 $R\cap G'=\varnothing$ 得 $R\subseteq\hat R$；故 $R=\hat R$、$F=\hat F$、$G=\hat G$。
exact=(iv) 阻塞结构：$B^*\setminus D$ 的后缀首次重复标签只可能是 $C_w$（repW 型）或非终端分量（repN 型），$\lambda_1=\lambda_0$ 不可能（$j^*$ 之后无 $C_u,C_v$ 标签）；$n\le5$ 全域 repW $11028$、repN $300$、第三型 $0$。
exact=(v) 七族规则 no-go（FALSE 作单射，各有显式碰撞见证；计数 COMPUTATIONALLY_VERIFIED）：规则取「$A\cap B$ 上恒等、$B^*$ 上单规则」，下列规则在 $n\le5$ 全域落点合法（firstW 另有 $300$ 个无定义），但均非单射——FG（前向贪心，含枝）$780$ 次碰撞、BG（后向贪心）$780$、EX（整后缀入 $F$，成圈弹出原 $F$-边）$780$、LERW（时间序环擦除简单路）$480$、firstW（至首个 $C_w$ 访问的前缀）$480$、SP-bfslex 与 SP-dfslex（$F$-分量游走图上自 $\lambda_0$ 到 $C_w$ 的最短字典序或字典序最小简单路）各 $480$。
exact=(vi) 定理 B（PROVED，纯移动 no-go）：取 $\alpha^\ast$ 为 $5$ 点简单图，边 $(0,1),(0,2),(0,3),(0,4),(1,2),(2,4)$，终端 $(u,v,w)=(3,1,4)$，记 $b=(0,2)$、$d=(0,4)$、$e=(1,2)$、$f=(2,4)$。源 $F=\{b,e\}$ 与源 $F=\{b,d\}$ 的纯移动像集同为单点 $\{\{b,d,e\}\}$；源 $F=\{b,f\}$ 与源 $F=\{(0,1),b\}$ 的纯移动像集同为单点 $\{\{(0,1),b,f\}\}$。
exact=(vii) 定理 B 证明（第一对）：对 $F=\{b,e\}$，$G=\{(0,1),(0,3),d,f\}$，$v$–$w$ 路 $1-0-4$；$(0,1)$ 入 $F$ 成圈 $0-1-2-0$，故 $R$ 必含 $d$；再加 $(0,3)$ 使 $u\sim_Fv$、再加 $f$ 成圈；唯一像 $\{b,d,e\}$。对 $F=\{b,d\}$，$G=\{(0,1),(0,3),e,f\}$，$v$–$w$ 路 $1-2-4$；$f$ 入 $F$ 成圈 $0-2-4-0$，故必含 $e$；再加 $(0,1)$ 成圈、再加 $(0,3)$ 使 $u\sim_Fv$；唯一像同为 $\{b,d,e\}$。
exact=(viii) 定理 B 证明（第二对）：对 $F=\{b,f\}$，$G=\{(0,1),(0,3),(0,4),e\}$，$v$–$w$ 路 $1-0-4$；$(0,4)$ 入 $F$ 成圈 $0-2-4-0$，故必含 $(0,1)$；再加 $e$ 成圈、再加 $(0,3)$ 使 $u\sim_Fv$；唯一像 $\{(0,1),b,f\}$。对 $F=\{(0,1),b\}$，$G=\{(0,3),(0,4),e,f\}$，$v$–$w$ 路 $1-2-4$；$e$ 入 $F$ 成圈 $0-1-2-0$，故必含 $f$；再加 $(0,4)$ 成圈、再加 $(0,3)$ 使 $u\sim_Fv$；唯一像同。
exact=(ix) 推论：不存在对一切桶单射的 $(F,G)\mapsto(F\cup R,\,G-R)$（$R\subseteq G$）型映射 $B^*\to A\setminus B$；「后缀映射加第二纯移动规则」对全桶单射不可能。该桶 $\vert\mathcal S\vert=32$、$\vert B^*\vert=6=\vert A\setminus B\vert$（$\tau_{\alpha^\ast}=0$，须双射）、纯移动二分图最大匹配 $4$（Hall 亏量 $2$）。
exact=(x) 规模（COMPUTATIONALLY_VERIFIED，$n\le5$ 全域 $402618$ 桶）：$\vert A\vert$ 合计 $165015$、$\vert B\vert$ $141555$、$\vert B^*\vert$ $119115$、$\vert A\setminus B\vert$ $142575$；$\vert A\vert\ge\vert B\vert$ 零违例、$\tau_\alpha=2(\vert A\vert-\vert B\vert)$ 零失配；$\sigma$ 有效 $107787$、碰撞 $0$、落点违例 $0$。
exact=(xi) 纯移动匹配（游走简单路邻接）：可达目标合计 $121947$，饱和匹配覆盖 $118695/119115$；$210$ 个桶无饱和匹配；$420$ 个阻塞源的候选集全部落在 $\mathrm{Im}(\sigma)$ 内。$n\le4$ 的一般纯移动邻接（一切 $R\subseteq G$）$945/945$ 饱和，故最小见证规模 $n=5$；一般候选集严格大于简单路候选集的源 $168$ 个。
exact=(xii) 诊断（COMPUTATIONALLY_VERIFIED）：目标 $(F',G')$ 的纯移动原像由 $G'$-分量沿 $Q'$（$F'$ 的 $v$–$w$ 或 $u$–$w$ 路）的连接边决定，一般位置下唯一且等于原移动集；退化构型（旁路、分支）使「最大移动回退」不总定义——$n=5$ 抽样 $532$ 图 $19968$ 桶 $6006$ 源中 $5$ 个源无原像、$161$ 个仅并列，与 (vi) 一致。
exact=(xiii) 胞腔恒等式（PROVED，代数重排）：$N_{PQ}=\#\{(F,G)\in\mathcal S_\alpha:\mathrm{cl}(F)=P,\mathrm{cl}(G)=Q\}$，交换对合给 $N_{PQ}=N_{QP}$，于是 $\vert A\vert-\vert B\vert=N_{ab}+N_{ac}+N_{bc}+N_{cn}+N_{cc}-N_{ne}$；唯一负胞腔是 $(n,e)$，正胞腔 $9$ 个，与 R2311-A(ii) 的 $25$ 格表一致。
exact=(xiv) 判别性 control：阻塞对上的朴素整后缀移动 $11328/11328$ 被落点判据拒绝；去掉 $u\nsim_Fv$ 的错误 $A$ 定义在 $136236$ 个桶被检出；独立位掩码加 BFS 引擎与主引擎在 $n\le4$ 的 $4008$ 桶及见证桶上逐分裂相等。
exact=(xv) 后果与残余：§10.5 队首① 的纯移动口径关闭并入 KILL LIST；交换移动（同时 $F\to G$ 与 $G\to F$）的邻接是完全二分图，其匹配存在性平凡等于不等式本身，不构成证书；桶级 $\tau_\alpha\ge0$ 须由非单射论证给出，或放弃桶级改值级。度级单射（R2313-A 的 $\mu$-混合口径）不受定理 B 影响。未证 $\mathcal K$、$(U)$、$(L)$、P1a。
status=PROVED;FALSE;COMPUTATIONALLY_VERIFIED;GAP
gate=research/r2464/r2464_bucket_gate.py;research/r2464/r2464_section_test.py;decycling_results/finiten/r2464_bucket_pure_move_nogo.json;decycling_results/finiten/r2464_section_test.json
source=R2462-A;R2463-A;R2447-A;R2448-A;R2456-A;R2311-A;R2313-A
'''

STATE = r'''exact=最新 R = R2464-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 CONDITIONAL。
exact=主靶：桶级纯移动注入已判死（R2464-A 定理 B），$\mathcal K$ 侧回到非单射论证：值级 $Cross(U,e)\succeq0$ 形态与 (DC) 中壳诊断，或可实现剖面的整性约束（R2437-A）；与 $\delta_{\rm H}=o(n/\log n)$ 并列；$(U)$ 侧为 GAP-4／GAP-2。
exact=桶级前沿（R2464-A）：后缀映射 $\sigma$ 在其定义域上单射（定理 A，PROVED，原队首①(a) 闭合）；阻塞只有 repW 与 repN 两型；七族局部规则各有碰撞见证；最小见证 $\alpha^\ast$（$5$ 点 $6$ 边，$(u,v,w)=(3,1,4)$，$\tau_{\alpha^\ast}=0$）的两对源各有相同单点纯移动像集，纯移动单射整族不存在。
exact=新否证（R2464-A）：后缀映射加第二纯移动规则、贪心 FG／BG、整后缀弹出 EX、时间序环擦除 LERW、首 $C_w$ 前缀 firstW、游走图字典序简单路（两种并列规则）均非单射；交换移动邻接为完全二分图，不构成证书。
exact=已证／已否（前沿）：R2464-A 后缀映射单射与纯移动 no-go、R2463-A 终端投影格 no-go、R2462-A 规范后缀映射、R2461-A 割点传递、R2460-A 好边归纳否证、R2459-A 三标记点树化、R2458-A 修复半径 3、R2457-A 四型字典、R2455-A Petersen 否证、R2454-A 52 态传递、R2451-A 块分解、R2450-A 单圈闭式、R2449-A 森林桶分类、R2448-A 无权化与 last-crossing、R2447-A 桶分解。
exact=下一动作：① $\mathcal K$ 侧非单射论证：把 R2464-A(xiii) 的 $9$ 个正胞腔对 $(n,e)$ 胞腔写成带结构的双射或计数归纳，或回值级 $Cross$／(DC) 诊断；② $\delta_{\rm H}\le C$ 的结构证明；③ 算 $\Delta_{\rm top}(7)$；④ GAP-4／GAP-2。禁止再用桶级纯移动单射、后缀映射加纯移动第二规则、FG／BG／EX／LERW／firstW／字典序简单路规则。
exact=文档统计：见 R2464-A 块末 $(\Delta\text{行},\Delta B)$。
'''

QUEUE = r'''exact=队首（R2464-A 后）：桶级纯移动注入判死（R2464-A 定理 B：最小见证上两对源各有相同单点纯移动像集），原队首① 的 (a) 已证、(b) 不可能。现队首：① $\mathcal K$ 侧非单射论证——把 R2464-A(xiii) 的 $9$ 个正胞腔对 $(n,e)$ 胞腔写成带结构双射或计数归纳，或回值级 $Cross(U,e)\succeq0$ 形态与 (DC) 中壳诊断；② R2459-A(iv) 三标记点树引理降为诊断；③ 算 $\Delta_{\rm top}(7)$、证 $\delta_{\rm H}=o(n/\log n)$；④ GAP-4／GAP-2。禁止再用桶级纯移动 $(F,G)\mapsto(F\cup R,G-R)$ 单射、后缀映射加纯移动第二规则、FG／BG／EX／LERW／firstW／字典序简单路规则；R2463-A D2 的 twin-exchange 轨道加权检验不再作单射修复手段（交换邻接平凡）。
'''

RETRACT = r'''exact=旧值→替代（R2464-A）：§0.0 与 §10.5 队首① 原写「须补 (a) 单射重构引理、(b) blocked 3.94% 的第二规则且像集与 $w$-侧像集互斥」；(a) 由 R2464-A 定理 A 证得（后缀映射在其定义域上单射，嵌套论证）；(b) 的「第二规则」若为纯移动 $(F,G)\mapsto(F\cup R,\,G-R)$ 则一般不存在（定理 B：最小见证上两对源各有相同单点纯移动像集），替代为「桶级单射程序关闭，$\tau_\alpha\ge0$ 须非单射论证」。R2462-A(xii)–(xiv) 与 R2463-A D1–D2 不受影响。
'''

D378 = r'''exact=D-378（R2464-A）：$B$ 元素的 $v\sim_Gw$ 只在按 $F$-分量收缩的商图意义下成立，不是 $G$ 中的真路；$B^*$ 须用真路定义，$B\setminus B^*=A\cap B$ 走恒等。实现坑两处：游走步位序不是 $G$ 边表下标（须取边下标数组的值）；候选移动集在规则侧用下标表、在逆映射侧用边对表，口径不一致会造成全量伪「未覆盖」。
'''

E37 = r'''exact=E-37 库外先例（R2464-A，查询词 = Grimmett Winkler conjecture negative association uniform spanning forests adjacent edges injective proof 2026; uniform unrooted forest measure edge negative correlation combinatorial injection Hall condition bipartite matching proof arboreal gas adjacent edges）：本次检索未发现「桶级分裂单射或匹配可满足性」先例；命中的 arXiv:2610.00549（已见 E-21）在 $K_n$ 相邻对证明中用单射格式（红蓝标记 $e,f$、绿标可自像恢复的添加边），属值级、完全图、按连通生成子图计数的注入，只可迁移格式；Hall 定理亏量形式 $\vert U\vert-\nu(G)=\max_{S\subseteq U}(\vert S\vert-\vert N(S)\vert)$ 为标准背景事实（检索命中中文教材条目）。不可迁移其数学结论（$K_n$ 与 $K_{m,n}$ 的负相关定理）；未核原文全文，标 UNVERIFIED，不入证明链、不写入判死清单。
'''

REVIEW = r'''exact=档次：中科院二区固定图精确证书加一条手证全称 no-go；价值在证明后缀映射单射（闭合一个重构引理）并以 $5$ 点显式见证否证桶级纯移动注入整族，把 $\mathcal K$ 的桶级队首从「找第二规则」改判为「程序关闭」；不推进 $(U)$／$(L)$／P1a。硬伤：H1 定理 A 的嵌套论证是初等图论，技术轻量，增量只在闭合重构引理；H2 定理 B 只排除纯移动 $(F,G)\mapsto(F\cup R,G-R)$ 型单射，不排除带交换的规范规则加非平凡结构、度级单射（R2313-A 的 $\mu$-混合口径）或非单射计数论证；H3 「交换邻接是完全二分图」只指出该口径下匹配存在性平凡等于不等式，不是对该口径的否定；H4 七族规则的碰撞数是 $n\le5$ 全域门读数，全称否定只由各规则的显式碰撞见证给出；H5 $210$ 个无饱和匹配桶与 $420$ 个候选全落 $\mathrm{Im}(\sigma)$ 的阻塞源是游走简单路邻接下的读数，$n\le4$ 一般纯移动邻接零失败只说明最小见证在 $n=5$；H6 (xii) 的截面读数是 $1/25$ 抽样，只作诊断；H7 (xiii) 胞腔恒等式是定义级代数重排（平凡），增量只在负胞腔的唯一定位；H8 判别性 control 的朴素整后缀移动与错误 $A$ 定义均与命题部分同源，独立位掩码引擎对撞提供非同源判别；H9 未触及 $(U)$ 侧、Bethe 层 $o(n)$ 相消与真实 BP 不动点。升档：给 $\tau_\alpha\ge0$ 的非单射证明（按 $2$-和或耳分解归纳，或把 (xiii) 写成 $9$ 个正胞腔对 $(n,e)$ 的带结构双射），或在 $n_c\le66$ 精确谱上推进 $\delta_{\rm H}\le C$。
'''

NORECOMP_APPEND = r'''R2464 的 $n\le5$ 全域 $402618$ 桶后缀映射门、七族规则碰撞门与纯移动匹配门。'''
NOREWALK_APPEND = r'''；用桶级纯移动 $(F,G)\mapsto(F\cup R,G-R)$ 单射证 $\tau_\alpha\ge0$（R2464-A 定理 B）；用贪心 FG／BG、整后缀弹出 EX、时间序环擦除 LERW、首 $C_w$ 前缀或游走图字典序简单路作桶级单射规则（R2464-A，各有碰撞见证）。'''

KILL_APPEND = r'''；桶级纯移动注入证书整族（仅 $G\to F$ 的 $(F,G)\mapsto(F\cup R,G-R)$ 单射，含后缀映射加纯移动第二规则与 FG／BG／EX／LERW／firstW／字典序简单路七族规则；$5$ 点见证上两对源各有相同单点纯移动像集，R2464-A）'''

RREADME_ADD = r'''- `r2464/r2464_bucket_gate.py` — 主门：桶级后缀映射单射性（定理 A）、阻塞两型、七族规则碰撞 no-go、纯移动 no-go（定理 B）。n<=5 全域 402618 桶：后缀映射有效 107787、碰撞 0、落点违例 0；阻塞 11328（repW 11028、repN 300）；FG／BG／EX 各 780 碰撞、LERW／firstW／SP-bfslex／SP-dfslex 各 480；游走简单路邻接 210 桶无饱和匹配、420 阻塞源候选全落 Im(sigma)；见证 5 点 6 边、最大匹配 4<6。判别性 control：朴素整后缀 11328/11328 拒绝、错误 A 定义 136236 桶检出、独立位掩码引擎 4008 桶逐分裂相等。JSON `decycling_results/finiten/r2464_bucket_pure_move_nogo.json`。
- `r2464/r2464_core.py` — 桶级分裂引擎（多图、终端类、B* 真路、后缀数据、移动）。
- `r2464/r2464_bip.py`、`r2464/r2464_rules_test.py`、`r2464/r2464_rules_test2.py`、`r2464/r2464_rules_test3.py`、`r2464/r2464_rules_test4.py`、`r2464/r2464_matching_test.py` — 主门依赖的规则实现与匹配引擎（简单路候选、FG／BG／firstW、SP 两种并列规则、EX、LERW、Kuhn 最大匹配）。
- `r2464/r2464_section_test.py` — 诊断：最大移动回退截面在 n=5 抽样 532 图 19968 桶上 5 源无原像、161 源仅并列。JSON `decycling_results/finiten/r2464_section_test.json`。
- `r2464/doc_update_r2464.py` — 文档写入脚本（备份加单次原子脚本加锚点断言）。
'''


def rep1(s, old, new):
    assert s.count(old) == 1, "anchor not unique: %r (%d)" % (old[:40], s.count(old))
    return s.replace(old, new)


def build(delta_line):
    s = io.open(DOC, encoding="utf-8", newline="").read()
    n0, b0 = s.count("\n"), len(s.encode("utf-8"))
    block = RBLOCK + "exact=" + delta_line + "\n"
    s = rep1(s, "\n[R2455-A]\nobject=3-连通消没猜想的否证", "\n\n" + block + "\n[R2455-A]\nobject=3-连通消没猜想的否证")
    a = "exact=最新 R = R2463-A。P1a 未达成"
    e = "exact=文档统计：见 R2463-A 块末 $(\\Delta\\text{行},\\Delta B)$。\n"
    assert s.count(a) == 1 and s.count(e) == 1
    i, j = s.index(a), s.index(e) + len(e)
    assert i < j
    s = s[:i] + STATE + s[j:]
    s = rep1(s, "exact=队首（R2462-A 后）：", QUEUE + "exact=历史队首（R2462-A 后）：")
    s = rep1(s, "\nexact=旧值→替代（R2424-A）：", "\n" + RETRACT + "exact=旧值→替代（R2424-A）：")
    s = rep1(s, "\n\n[S11.4] 11.4 错误案例（E 表）", "\n" + D378 + "\n[S11.4] 11.4 错误案例（E 表）")
    s = rep1(s, "\n[S11.5] 11.5 工程、验证与算力", "\n" + E37 + "[S11.5] 11.5 工程、验证与算力")
    s = rep1(s, "\n[S12] 12 当前状态、依赖地图与下一步", "\n" + REVIEW + "[S12] 12 当前状态、依赖地图与下一步")
    s = rep1(s, "R2341-A 的 120 图随机交叉门。", "R2341-A 的 120 图随机交叉门。" + NORECOMP_APPEND)
    s = rep1(s, "用全子集 $U$-展开（D-371）。", "用全子集 $U$-展开（D-371）。" + NOREWALK_APPEND)
    return s, n0, b0


def main():
    tag = datetime.date.today().strftime("%Y%m%d")
    for path in (DOC, AGENT, RREADME):
        bk = os.path.join(ROOT, "logs", "backups", os.path.basename(path) + "_r2464_pre_" + tag)
        shutil.copy2(path, bk)
        assert os.path.getsize(bk) == os.path.getsize(path)
    # fixed point for the delta line
    dl = r"$(\Delta\text{行},\Delta B)=(+0,+0)$"
    for _ in range(6):
        s, n0, b0 = build(dl)
        n1, b1 = s.count("\n"), len(s.encode("utf-8"))
        new = r"$(\Delta\text{行},\Delta B)=(%+d,%+d)$" % (n1 - n0, b1 - b0)
        if new == dl:
            break
        dl = new
    # format checks
    assert s.count("|") == 0, "pipe"
    assert "\r" not in s and "\t" not in s, "CR/tab"
    blk = (RBLOCK + "exact=" + dl + "\n").split("\n")
    assert len([x for x in blk if x.strip()]) <= 40, "R block too long"
    for ln in (blk + STATE.split("\n") + QUEUE.split("\n") + RETRACT.split("\n") + D378.split("\n")
               + E37.split("\n") + REVIEW.split("\n")):
        assert ln.count("$") % 2 == 0, "dollar parity: " + ln[:60]
    tmp = DOC + ".tmp"
    io.open(tmp, "w", encoding="utf-8", newline="\n").write(s)
    os.replace(tmp, DOC)
    print("DOC lines %+d bytes %+d -> (%d, %d)" % (n1 - n0, b1 - b0, n1, len(s.encode("utf-8"))))
    # AGENT.md KILL LIST
    a = io.open(AGENT, encoding="utf-8", newline="").read()
    a = rep1(a, "可负，D-311）。", "可负，D-311）" + KILL_APPEND + "。")
    tmp = AGENT + ".tmp"
    io.open(tmp, "w", encoding="utf-8", newline="\n").write(a)
    os.replace(tmp, AGENT)
    # research/README.md
    r = io.open(RREADME, encoding="utf-8", newline="").read()
    key = "原因：终端投影遗忘共享非终端顶点。\n"
    assert r.count(key) == 1, "readme anchor %d" % r.count(key)
    r = r.replace(key, key + RREADME_ADD)
    tmp = RREADME + ".tmp"
    io.open(tmp, "w", encoding="utf-8", newline="\n").write(r)
    os.replace(tmp, RREADME)
    print("done", dl)


if __name__ == "__main__":
    main()
