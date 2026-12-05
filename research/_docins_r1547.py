# -*- coding: utf-8 -*-
import io, shutil, os, time, sys
sys.stdout.reconfigure(encoding='utf-8')
P=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','随机图去环数.md'))
BK=os.path.join(os.path.dirname(P),'logs','backups')
shutil.copy2(P, os.path.join(BK,'随机图去环数.md_pre_r1547_%s.md'%time.strftime('%Y%m%d_%H%M%S')))
lines=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
def find(prefix):
    hits=[i for i,l in enumerate(lines) if l.startswith(prefix)]
    assert len(hits)==1,(prefix,hits)
    return hits[0]
BT=chr(96)
def fix(s): return s.replace('@BT@',BT)


BLOCK=[r"""**R1547-A（$R$ 的精确分解与协方差解释；@BT@PROVED@BT@ 恒等式，$861/861$ 零失配）**：记 $P=Z_{\neg X\wedge Y}$、$Q=Z_{X\wedge\neg Y}$、$A=Z_{\neg X\wedge\neg Y}$、$Z_4=Z_{X\wedge Y}$（$Z=A+P+Q+Z_4$）、$d_1=Z_{D_1}$、$d_2=Z_{D_2}$、$b=A-d_1-d_2$、$Z_{D}=d_1+d_2$。则
$R=PQ-AZ_4+Z_D\,Z-(d_1-d_2)^2,$
等价形式 $R=PQ-bZ_4+Z_D(b+P+Q)+4d_1d_2$（与 R1543-A 的 $b$ 形式一致；**首项差必须配 $A$ 或全 $Z$ 的项，写成 $Z_D(Z-Z_D)$ 会漏 $Z_4Z_D$**，这是本轮修掉的一个记账错误）。令 $\mu$ 为随机森林测度 $\mu(F)\propto t^{|F|}$、$p_1=\mu(D_1)$、$p_2=\mu(D_2)$，则因 $-Z^2\mathrm{Cov}_\mu(\mathbf 1_{\neg X},\mathbf 1_{\neg Y})=PQ-AZ_4$，
$R/Z^2=-\mathrm{Cov}_\mu(\mathbf 1_{u\nsim v},\mathbf 1_{a\nsim b})+p_1(1-p_1)+p_2(1-p_2)+2p_1p_2.$
补偿项对一切 $p_1,p_2\in[0,1]$ **恒 $\ge0$** $\Longrightarrow$ $R\ge0$ 恰等价于「两分离事件的负相关亏空不超过配对概率项」；这把 $(L)$ 核心改写为一条**协方差--配对概率的比较不等式**。｜@BT@research/r1547c_ident.py@BT@""",
r"""**R1547-B（负相关在硬核族内亦假；no-go）**：对 $216$ 个**硬核图**（$2$-连通、无桥、无非终端割点、非终端度 $\ge2$、$4$ 终端同分量）检验 R1543-A 的负相关量 $PQ-AZ_4$：**$216/216$ 全部在系数级为负**（值级 $t=1,2,5,10$ 亦全部为负）。**最小反例 $=C_6$**（终端 $0,1,2,3$ 依次在 $6$-圈上）：$PQ-AZ_4=[0,0,0,0,0,-2,-9,-16,-14,-6]$；补偿项 $Z_DZ-(d_1-d_2)^2$ 在 $t=2$ 为 $10384$ 而亏空 $9344$，合计 $R=1040$；比值 补偿$/|$亏空$|=1.1113\,(t{=}2)$、$1.0562\,(t{=}3)$、$1.0226\,(t{=}5)$、$1.0061\,(t{=}10)$ $\Longrightarrow$ **补偿渐近紧**（大 $t$ 时几乎恰好抵消），任何证明必须是锐利的，不能靠粗估计。$\Longrightarrow$ 「随机森林测度的负相关」在硬核族内亦假（非退化伪影），$D_1/D_2$ 补偿项不可省。｜@BT@research/r1547b_hardcore.py@BT@""",
r"""**审稿结论（R1547 里程碑，短）**：增量 $=$ ① $R$ 的精确分解 $R=PQ-AZ_4+Z_DZ-(d_1-d_2)^2$ 与协方差解释（R1547-A，@BT@PROVED@BT@，$861/861$），给出 $(L)$ 核心的等价「协方差--配对概率」表述；② 负相关在 $2$-连通硬核内**全假**（R1547-B，$216/216$，最小反例 $C_6$），且补偿在 $t\to\infty$ 时紧到 $0.6\%$。**硬伤**：① 比较不等式的两项都在 $2n-3$ 阶有大量系数，无论证通道；② 补偿紧性表明不能用「正项冗余」论证，必须做**逐系数或逐类型的双射/switch**；③ 仍无硬核内好边存在性证明。**升档路径**：把 R1547-A 的补偿项按 $D_1$、$D_2$ 拆开，寻找「$bZ_4$ 的每个负单项 $\mapsto$ $D_1/D_2$ 侧的正单项」的**显式 injection**（$4d_1d_2$ 与 $Z_DZ$ 提供几乎等量的正质量，暗示一个近乎双射的 switch 构造，类似 Feder--Mihail 的 switching 但作用在终端连通事件上）。"""]
i=find('**审稿结论（R1543–R1546 里程碑）**')
lines[i+2:i+2]=[y for x in BLOCK for y in (fix(x),'')]


i=find('| R1546-B |')
new_led=[r"""| R1547-A | $R=PQ-AZ_4+Z_DZ-(d_1-d_2)^2$；协方差形式 $R/Z^2=-\mathrm{Cov}(\mathbf 1_{u\nsim v},\mathbf 1_{a\nsim b})+p_1(1-p_1)+p_2(1-p_2)+2p_1p_2$（@BT@PROVED@BT@，$861/861$）| @BT@PROVED@BT@；@BT@r1547c_ident.py@BT@ |""",
r"""| R1547-B | 负相关在硬核族假：$216$ 硬核图 $PQ-AZ_4<0$ 全数（最小反例 $C_6$）；补偿/亏空比 $1.0061\,(t{=}10)$ 渐近紧 | no-go；@BT@r1547b_hardcore.py@BT@ |"""]
lines[i+1:i+1]=[fix(x) for x in new_led]
i=find('| GAP-68 |')
lines[i]=lines[i].rstrip()+'（R1547 更新：$R$ 的精确分解与协方差表述已得，见 §4.5 R1547-A；需显式 injection）'
new_gap=[r"""| GAP-69 | $R\ge0$ 的锐利双射证明：R1547-B 显示补偿项在 $t\to\infty$ 只比亏空大 $0.6\%$，故证明必须给出「$bZ_4$ 负单项 $\mapsto$ $D_1/D_2$ 正单项」的**近乎双射**（switch/injection），粗估计必败 | OPEN | 下一动作：① 把 $4d_1d_2$ 与 $Z_DZ$ 的系数按 $t$-阶展开，找逐阶配对；② 对 $C_6$ 与 $K_4$ 手工写出 switch；③ 检验 switch 是否可局部化到 $u,v,a,b$ 的最短路径结构 |"""]
lines[i+1:i+1]=new_gap


i=find('| **H-au** |')
new_hurt=[r"""| **H-av** | 补偿侧 R1547-A：$R=PQ-AZ_4+Z_DZ-(d_1-d_2)^2$（@BT@PROVED@BT@，$861/861$）；协方差表述 $R/Z^2=-\mathrm{Cov}+p_1(1-p_1)+p_2(1-p_2)+2p_1p_2$ | 可写「$(L)$ 核心 $=$ 协方差--配对概率比较不等式」；记账须用 $A$ 或全 $Z$（用 $Z_D(Z-Z_D)$ 会漏项） |
| **H-aw** | 补偿侧 R1547-B：负相关在 $216$ 个硬核图全假（最小 $C_6$），补偿/亏空比 $1.0061$（$t{=}10$）渐近紧 | 不得引用「随机森林负相关」或正项冗余估计；必须走锐利双射 |"""]
lines[i+1:i+1]=[fix(x) for x in new_hurt]
i=find('| D-208 |')
new_d=[r"""| D-209 | **负相关在硬核族亦假**：$PQ-AZ_4<0$ 于 $216/216$ 硬核图（含 $C_6$），值级亦然（R1547-B） | 禁止把「$\{u\nsim v\}$ 与 $\{a\nsim b\}$ 负相关」当引理；它只在极端退化图偶然成立 |
| D-210 | **$R$ 分解的记账**：$R=PQ-AZ_4+Z_DZ-(d_1-d_2)^2$；等价 $PQ-bZ_4+Z_D(b+P+Q)+4d_1d_2$。写成 @BT@Z_D(Z-Z_D)+4d_1d_2@BT@ 时必须配 $-AZ_4$，配 $-bZ_4$ 则漏 $Z_4Z_D$（本轮 bug） | 用分解式前先跑 $861$ 图恒等校验；零感知比较（@BT@trim([0])==[0]@BT@ 不等于 @BT@[]@BT@，须逐项 @BT@all(c==0)@BT@） |
| D-211 | **补偿紧性**：$C_6$ 上 补偿$/|$亏空$|=1.1113,1.0562,1.0226,1.0061$ 于 $t=2,3,5,10$（R1547-B） | 证明若允许 $O(1)$ 相对松弛即失败；须逐系数或逐类型精确匹配 |"""]
lines[i+1:i+1]=[fix(x) for x in new_d]
io.open(P,'w',encoding='utf-8',newline='').write('\n'.join(lines))
print("lines:",len(lines),"bytes:",os.path.getsize(P))
t=io.open(P,'r',encoding='utf-8',newline='').read()
print("odd-dollar:",[k+1 for k,l in enumerate(t.split('\n')) if l.count('$')%2][:5])
print("R1547 entries:",sum(1 for l in lines if l.startswith('**R1547')))
