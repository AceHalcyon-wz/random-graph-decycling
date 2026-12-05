# -*- coding: utf-8 -*-
import io, shutil, os, time, sys
sys.stdout.reconfigure(encoding='utf-8')
P=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','随机图去环数.md'))
BK=os.path.join(os.path.dirname(P),'logs','backups')
shutil.copy2(P, os.path.join(BK,'随机图去环数.md_pre_r1543_%s.md'%time.strftime('%Y%m%d_%H%M%S')))
lines=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
def find(prefix):
    hits=[i for i,l in enumerate(lines) if l.startswith(prefix)]
    assert len(hits)==1, (prefix, hits)
    return hits[0]
BT=chr(96)
def fix(s): return s.replace('@BT@',BT)


BLOCK=[r"""**R1543-A（$R$ 的重组恒等式与系数级负相关的否证；@BT@PROVED@BT@ 恒等式 + no-go）**：记 $X=\{0\sim1\}$、$Y=\{2\sim3\}$、$P=Z_{\neg X\wedge Y}$、$Q=Z_{X\wedge\neg Y}$、$b=Z_{BAD}$、$a_1=Z_{D_1}$、$a_2=Z_{D_2}$、$Z_4=Z_{X\wedge Y}$、$A=Z_{\neg X\wedge\neg Y}=b+a_1+a_2$（故 $Z=A+P+Q+Z_4$）。则恒有
$R=PQ-bZ_4+(a_1+a_2)(b+P+Q)+4a_1a_2,$
等价地 $R=(PQ-AZ_4)+(a_1+a_2)(Z-a_1-a_2)+4a_1a_2$。sympy 展开验证为恒等式；$1240$ 图（$n=5$ 全枚举 $1023$ $+$ 随机 $n=6$ $120$ / $n=7$ $70$ / $n=8$ $40$）逐系数零失配。**推论路线判死**：$PQ\ge_{\rm coeff}AZ_4$ 与 $PQ\ge_{\rm coeff}bZ_4$ 各失败 $716/1240$；最小反例 $n=5$、$E=\{(0,1),(0,3),(1,2)\}$ 给 $P\equiv0$（$2\sim3$ 必经 $0\sim1$）、$bZ_4=[0,0,0,1,2]$，故**值级亦假** $\Longrightarrow$ 「随机森林测度下事件 $X,Y$ 的系数级负相关（$2\times2$ TP2）」为假，负相关路线在值级也死，$R\ge0$ 必须靠 $D_1/D_2$ 项补偿。｜@BT@research/r1543a_tp2.py@BT@、@BT@r1543b_tp2b.py@BT@""",
r"""**R1544-A（桥边引理；@BT@PROVED@BT@ + $158/158$ 零失配）**：设 $H$ 连通、$4$ 终端全在一侧，$e$ 为桥，$A$ 为含终端侧、$B$ 为另一侧、$Z(B)$ 为 $B$ 的总森林生成函数。则每个划分 $\pi$ 有 $Z_\pi(H)=(1+t)Z_\pi(A)Z(B)$（森林分 $e\notin F$ / $e\in F$，且终端间连通性只由 $A$ 侧决定），故 $R(H)=(1+t)^2R(A)Z(B)^2$、$R(H-e)=R(H/e)=R(A)Z(B)^2$，从而 $M_R(e)=2R(A)Z(B)^2\ge_{\rm coeff}0$：**桥边必是好边**（叶引理 R1541-B 的推广）。$\Longrightarrow$ 好边存在性化归到**无可用桥**的图，特别是 $2$-边连通族。｜@BT@research/r1544b_bridge.py@BT@""",
r"""**R1544-B（好边普查与坏边特征；@BT@COMPUTATIONALLY_VERIFIED@BT@）**：$1382$ 图（$n=5$ 全枚举 $m\le13$ $+$ $n=6..12$ 随机、$m\le13$；终端同分量）**NOGOOD $0$、$R_{\rm coeff}<0$ $0$、bridge_bad $0$**；可用边 $7016$ 条中好边 $6831$、坏边 $185$（$2.6\%$）。坏边 $M_R$ 的负系数几乎总在**最高阶**（阶模式 top：$(4,)$ $64$、$(9,10)$ $19$、$(6,)$ $17$、$(8,9,10)$ $11$）。另一批 $4423$ 条可用边按（含非终端端点，可用，桥）分类：桥 $693/693$ **全好**；坏边总 $122$；同一图的多条坏边 $M_R$ 可**完全相同**（例 $E=\{(4,5),(0,5),(1,4),(3,5),(0,2),(2,4)\}$ 的 $(4,5),(0,5),(2,4)$ 三条同值 $[0,0,0,1,3,1,-3]$）$\Longrightarrow$ $M_R$ 只依赖 $(H-e,H/e)$ 的同构型。｜@BT@research/r1544c_census2.py@BT@、@BT@r1544d_badfeat.py@BT@""",
r"""**R1544-C（探测器失败与配对的依赖性）**：(i) 行列式探测器失败：$C_4$ 上 $R=t^2+2t^3$，而 $\mathrm{det}_1:=Z_{u\sim v}Z_{a\sim b}-ZZ_4=[0,0,0,-2,-5,-4]$、$\mathrm{det}_2:=Z_{u\sim a}Z_{v\sim b}-Z_{u\sim b}Z_{v\sim a}=[0,0,-1,-6,-13,-8]$，$R\ne\mathrm{det}_1+\mathrm{det}_2$；「$R$ 是某全非负矩阵的 $2\times2$ 子式」无证据。(ii) $R$ 的次数 $=2n-5$（$K_4$:$3$、$n=5$ 稠密:$5$、$n=6$ 稠密:$7$），而 $N,X^2$ 各项次数 $\le2n-4$ $\Longrightarrow$ **只有最高次一个系数相消**。(iii) **配对依赖**：对 $40$ 个随机图重命名顶点使三种配对 $uv|ab$、$ua|vb$、$ub|va$ 分别成为引擎的 $(0,1)/(2,3)$，**$34/40$ 图三种配对给出不同的 $R$**（例 $n=5$、$E=\{(3,4),(0,1),(1,4),(2,4),(0,2),(2,3)\}$：$uv|ab=[0,0,0,1,3,3]$、$ua|vb=[0,0,1,9,26,27]$、$ub|va=[0,0,1,10,29,28]$；$n=6$ 例 $E=\{(1,3),(2,4),(0,1),(0,2),(1,5),(2,5),(1,2)\}$ 的 $ua|vb$ 配对给 $R\equiv0$）$\Longrightarrow$ 配对由文档给定（$u,v$、$a,b$ 各为一条边端点），不能靠换配对绕过好边存在性。｜@BT@research/r1544e_probe.py@BT@、@BT@r1544f_pairdep.py@BT@""",
r"""**R1545-A（$M_R$ 的双线性形式恒等式；@BT@PROVED@BT@ + $8/8$）**：$Q(\vec v)$ 的闭式（与引擎逐系数一致）为
$Q=(\sum_{\pi:0\nsim1}v_\pi)(\sum_{\pi:2\nsim3}v_\pi)-(\sum_\pi v_\pi)(\sum_{\pi\in S_5}v_\pi)-(v_{D_1}-v_{D_2})^2.$
令 $\beta(x,y):=Q(x+y)-Q(x)-Q(y)$ 为**整数**极性化（$Q$ 的交叉系数不必偶，$\beta$ 不可再除以 $2$），$B_t(x,y):=\beta(x,t\cdot y)/t$（对 $y$ 的每个多项式乘 $t$ 后逐系数除以 $t$，恒可整除）。由 R1542-A 可加性 $\vec v(H)=\vec v(H-e)+t\vec v(H/e)$ 与 $Q$ 的二次齐性立得
$R(H)=R(H-e)+t\,B_t(\vec v(H-e),\vec v(H/e))+t^2R(H/e),$
即 **$M_R(e)=B_t(\vec v(H-e),\vec v(H/e))$**（与 R1193-A/R1531-A 的 $M_R$ 一致），验证 $8/8$ 零失配。$\Longrightarrow$ 「好边」$=$ 一对特定向量的配对非负性；更强格式「好边对」（四子图 $Q\ge0$ 且六交叉 $B_t\ge0$）普查：$158$ 图好边 $158/158$、好边对仅 $110/158$ $\Longrightarrow$ 好边对不是更弱的归纳格式。｜@BT@research/r1545a_goodpair.py@BT@""",
r"""**R1545-B（一般边权与单调性判死；no-go）**：一般边权下 $R(w):=Q(\vec v(w))$，$\vec v(w)_\pi=\sum_{F:\pi(F)=\pi}\prod_{e\in F}w_e$（Fraction 精确）。**$R(w)\ge0$ 假**：$91$ 图 $\times$ 权重样本中 $28$ 个出现 $R<0$，最差 $R=-603600$（$n=7$、$E=\{(0,2),(0,4),(1,2),(1,6),(2,3),(2,4),(3,5),(4,6)\}$、$w=(6,3,5,\tfrac12,4,\tfrac53,1,1)$）。逐边单调性亦假：$1776$ 次单边增权中 $419$ 次使 $R$ 下降。$\Longrightarrow$ 「$R$ 在权重正锥上非负/单调」判死；**uniform 点 $w\equiv t$ 的非负性是本质的**，任何证明必须使用对称特殊化，不能走一般权重归纳。｜@BT@research/r1545b_weights.py@BT@""",
r"""**R1546-A（加非终端边的精确恒等式与 $\sigma$-判死；恒等式 @BT@PROVED@BT@ + no-go）**：设 $x,y$ 为**非终端**顶点且 $xy\notin E$，$H^{x\sim y}$ 为识别 $x,y$ 所得图（去自环、保平行边）。则 $\vec v(H+xy)=\vec v(H)+t\,\vec v(H^{x\sim y})$（$36/36$ 零失配；证明同 R1542-A 的森林双射，$x,y$ 非终端故终端划分不变），故
$R(H+xy)=R(H)+t\,\sigma_H(x,y)+t^2R(H^{x\sim y}),\qquad \sigma_H(x,y)=B_t(\vec v(H),\vec v(H^{x\sim y})).$
但 **$\sigma\ge_{\rm coeff}0$ 假**：$n=7$、$E=\{(0,6),(1,2),(1,5),(1,6),(2,4),(2,6),(3,4),(3,5),(4,5)\}$、$(x,y)=(5,6)$ 给 $\sigma=[0,0,1,10,34,44,-1,-38]$（$t=10$ 时 $\sigma\approx-3.76\times10^8$）$\Longrightarrow$ **「加非终端边使 $R$ 不减」假**（值级亦假），「删边归纳到只含终端边的图」的路线判死。｜@BT@research/r1546_sigma.py@BT@""",
r"""**R1546-B（$1$-和引理：非终端割点粘合；@BT@PROVED@BT@ + $67/67$）**：设 $H=H_1\cup H_2$、$H_1\cap H_2=\{c\}$、$c$ 非终端、$4$ 终端全在 $H_1$。则每个划分 $Z_\pi(H)=Z_\pi(H_1)Z(H_2)$，故 $R(H)=Z(H_2)^2R(H_1)$（$Q$ 的二次齐性）$\Longrightarrow$ **$R$-非负性在非终端 $1$-和下封闭**。与 R1544-A（桥）、R1541-B（非终端叶/孤立点）、R1541-C（度 $2$ 串联延拓）合起来：**硬核 $=$ 无桥、无非终端割点、无非终端叶/孤立点、无非终端度 $2$ 点的图**（即 $2$-连通、$2$-边连通、非终端度 $\ge2$ 的块）。｜@BT@research/r1546b_onesum.py@BT@""",
r"""**审稿结论（R1543–R1546 里程碑）**：增量 $=$ ① 两条**精确乘积结构定理**：桥边引理（R1544-A，桥是好边）与 $1$-和引理（R1546-B，非终端割点粘合为乘积），把 $R_{\rm coeff}\ge0$ 的硬核压缩到「$2$-连通、$2$-边连通、非终端度 $\ge2$」的图族；② $M_R$ 的双线性实现 $M_R(e)=B_t(\vec v(H-e),\vec v(H/e))$（R1545-A，由可加性 $+$ 二次齐性一行得到），把「好边」化为纯配对非负性；③ 三条**判死**：系数级/值级负相关（R1543-A）、一般权重与单调性（R1545-B）、加非终端边不减（R1546-A）。**硬伤**：① 硬核族内「好边存在性」仍无纸面证明（GAP-67/GAP-68）；② 基例族未纸面化；③ 仅 uniform 权；④ 全部 composition 引理都不作用于 $2$-连通核。**升档路径**：① 硬核族用「配对非负性 $+$ 终端标签对称性」找规范选边（R1542-E 说明度数不足，须用 $D_1/D_2$ 角色）；② 找「权重和恒等式」$\sum_e c_eM_R(e)=R(H)+\sum c'_eR(\text{子图})$，把「零反例」升为结构定理；③ 极小反例（minimal bad graph）刻画：用桥/割点/叶/度 $2$ 平滑逐一排除后，残余类须与 Cheeger/度数条件矛盾，这是唯一不依赖「逐边配对非负」的出口。"""]
i=find('**审稿结论（R1542 里程碑）**')
lines[i+1:i+1]=['']+[y for x in BLOCK for y in (fix(x),'')]


i=find('| R1542-E |')
new_led=[r"""| R1543-A | $R=PQ-bZ_4+(a_1+a_2)(b+P+Q)+4a_1a_2$ 重组恒等式（@BT@PROVED@BT@，$1240$ 图零失配）；$PQ\ge AZ_4$ 与 $PQ\ge bZ_4$ 各失败 $716/1240$ $\Longrightarrow$ 负相关路线（系数级/值级）判死 | @BT@PROVED@BT@ $+$ no-go；@BT@r1543a_tp2.py@BT@ |""",
r"""| R1544-A | 桥边引理：$R(H)=(1+t)^2R(A)Z(B)^2$，$M_R(e)=2R(A)Z(B)^2\ge_{\rm coeff}0$（@BT@PROVED@BT@，$158/158$）| @BT@PROVED@BT@；@BT@r1544b_bridge.py@BT@ |""",
r"""| R1544-B | 好边普查 $1382$ 图 NOGOOD $0$、$R_{\rm coeff}<0$ $0$、bridge_bad $0$；桥 $693/693$ 全好；坏边 $2.6\%$ 负系数在最高阶；$M_R$ 只依赖 $(H-e,H/e)$ | 计算；@BT@r1544c_census2.py@BT@ |""",
r"""| R1544-C | 行列式探测器失败（$R\ne\mathrm{det}_1+\mathrm{det}_2$）；$\deg R=2n-5$（只最高次相消）；$R$ 依赖配对（$34/40$ 图三配对不同）| 计算；@BT@r1544e_probe.py@BT@、@BT@r1544f_pairdep.py@BT@ |""",
r"""| R1545-A | $M_R(e)=B_t(\vec v(H-e),\vec v(H/e))$（$B_t=\beta(\cdot,t\cdot)/t$，$\beta$ 整数极性化），由可加性 $+$ 二次齐性一行得到；好边对普查 $110/158$ | @BT@PROVED@BT@ $+$ 计算；@BT@r1545a_goodpair.py@BT@ |""",
r"""| R1545-B | 一般边权 no-go：$R(w)\ge0$ 假（$28/91$ 图、最差 $-603600$）；逐边单调假（$419/1776$）$\Longrightarrow$ uniform 是本质 | no-go；@BT@r1545b_weights.py@BT@ |""",
r"""| R1546-A | $\vec v(H+xy)=\vec v(H)+t\vec v(H^{x\sim y})$（@BT@PROVED@BT@，$36/36$）；$\sigma_H(x,y)=B_t(\vec v(H),\vec v(H^{x\sim y}))$ 系数非负假（$\sigma=[0,0,1,10,34,44,-1,-38]$）$\Longrightarrow$ 删边归纳判死 | 恒等式 @BT@PROVED@BT@ $+$ no-go；@BT@r1546_sigma.py@BT@ |""",
r"""| R1546-B | $1$-和引理：$c$ 非终端割点 $\Rightarrow$ $R(H)=Z(H_2)^2R(H_1)$（@BT@PROVED@BT@，$67/67$）$\Longrightarrow$ 硬核 $=$ $2$-连通、$2$-边连通、非终端度 $\ge2$ | @BT@PROVED@BT@；@BT@r1546b_onesum.py@BT@ |"""]
lines[i+1:i+1]=[fix(x) for x in new_led]
i=find('| GAP-67 |')
lines[i]=lines[i].rstrip()+'（R1543–R1546 更新：$M_R=B_t$ 实现、桥/$1$-和乘积引理、三条判死见 §4.5 R1545–R1546）'
new_gap=[r"""| GAP-68 | 硬核族（$2$-连通、$2$-边连通、非终端度 $\ge2$、无桥、无非终端割点）内的好边存在性/配对非负性证明：已知一切 composition 引理（桥 R1544-A、$1$-和 R1546-B、叶 R1541-B、度 $2$ 串联 R1541-C）都不作用于该族 | OPEN；计算零反例 | 下一动作：① 硬核族极小反例（minimal bad graph）排除法；② 找 $\sum_e c_eM_R(e)=R(H)+\sum c'_eR(\text{子图})$ 型权重和恒等式；③ 用 $D_1/D_2$ 角色做规范选边 |"""]
lines[i+1:i+1]=new_gap


i=find('| **H-ap** |')
new_hurt=[r"""| **H-aq** | 补偿侧 R1543-A：$R=PQ-bZ_4+(a_1+a_2)(b+P+Q)+4a_1a_2$（@BT@PROVED@BT@ 恒等式，$1240$ 图零失配）；但 $PQ\ge AZ_4$/$PQ\ge bZ_4$ 各失败 $716/1240$，最小反例 $P\equiv0$ | 手稿可把恒等式作为结构定理；不得再把「系数级负相关/TP2」当证明路线（系数级与值级均假） |
| **H-ar** | 补偿侧 R1544-A/B：桥边引理 @BT@PROVED@BT@（$M_R=2R(A)Z(B)^2\ge0$，$158/158$）；普查 $1382$ 图 NOGOOD $0$；桥 $693/693$ 全好；坏边 $2.6\%$ 负系数在最高阶；$M_R$ 只依赖 $(H-e,H/e)$ | 可写「好边存在性 $=$ 桥/叶/割点可去 $+$ 硬核计算零反例」；不得写「已证硬核」 |
| **H-as** | 补偿侧 R1544-C：$R\ne$ 行列式组合；$\deg R=2n-5$（只最高次相消）；$R$ 依赖配对（$34/40$ 图三配对不同） | 不得用「换配对」或「TN 子式」论证；配对须按文档 $(u,v)/(a,b)$ 固定 |
| **H-at** | 补偿侧 R1545-A/B：$M_R=B_t(\vec v(H-e),\vec v(H/e))$（@BT@PROVED@BT@）；一般权重 $R(w)\ge0$ 假（最差 $-603600$）、逐边单调假（$419/1776$） | 不得在一般权重下做归纳；uniform 特殊化必须显式使用 |
| **H-au** | 补偿侧 R1546-A/B：$1$-和引理 @BT@PROVED@BT@（$R(H)=Z(H_2)^2R(H_1)$，$67/67$）把硬核压到 $2$-连通核；但「加非终端边不减」假（$\sigma$ 系数负） | 不得用「删边单调」归纳；硬核 $+$ 极小反例是当前唯一出口 |"""]
lines[i+1:i+1]=[fix(x) for x in new_hurt]
i=find('| D-201 |')
new_d=[r"""| D-202 | **极性化不可除以 $2$**：$Q$ 的交叉系数不必对称偶，$Q(x+y)-Q(x)-Q(y)$ 才是整数对象（记 $\beta$）；$M_R=B_t=\beta(\cdot,t\cdot)/t$，写「$M_R=2B$」会得半整数（R1545-A） | 双线性实现一律用 $\beta$ 与 $B_t$；自检 $\beta(x,x)=2Q(x)$ |
| D-203 | **$\vec v(H+xy)=\vec v(H)+t\vec v(H^{x\sim y})$ 只对非终端 $x,y$（且 $xy\notin E$）成立**：识别终端会改变终端划分空间（R1546-A，$36/36$） | 识别/加边实验前先查 $x,y\notin\{0,1,2,3\}$ |
| D-204 | **一般权重下 $R$ 可负**：uniform 点是本质特殊化（R1545-B：$28/91$ 图为负；单调性也假） | 不得把「$R$ 在权重正锥非负/单调」当引理；只写 uniform 值级/系数级 |
| D-205 | **$\sigma_H(x,y):=B_t(\vec v(H),\vec v(H^{x\sim y}))$ 不必非负**（R1546-A 反例 $[0,0,1,10,34,44,-1,-38]$） | 不得用「加边使 $R$ 不减」或「删边归纳」；跨图配对符号必须实测 |
| D-206 | **$1$-和（非终端割点）是乘积**：$Z_\pi(H)=Z_\pi(H_1)Z(H_2)$、$R(H)=Z(H_2)^2R(H_1)$（R1546-B，$67/67$） | 分解图前先找非终端割点（最强免费归约） |
| D-207 | **桥边引理**：$Z_\pi(H)=(1+t)Z_\pi(A)Z(B)$、$R(H)=(1+t)^2R(A)Z(B)^2$、$M_R(e)=2R(A)Z(B)^2$（R1544-A，$158/158$） | 好边普查前先剥桥；「异常对必为桥-less」由此得到 |
| D-208 | **$R$ 的配对依赖**：同一图三种终端配对给不同 $R$（$34/40$ 图，R1544-C） | 任何「换配对简化」主张须先实测；$R\equiv0$ 的配对存在（$n=6$ 例） |"""]
lines[i+1:i+1]=[fix(x) for x in new_d]
io.open(P,'w',encoding='utf-8',newline='').write('\n'.join(lines))
print("lines:",len(lines),"bytes:",os.path.getsize(P))
txt=io.open(P,'r',encoding='utf-8',newline='').read()
bad=[(k,l[:50]) for k,l in enumerate(txt.split('\n'),1) if l.count('$')%2]
print("odd-dollar:",len(bad),bad[:4])
print("new entries:",sum(1 for l in lines if l.startswith('**R154') and int(l[3:7])>=1543))
