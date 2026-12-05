# -*- coding: utf-8 -*-
import io, shutil, time
P='随机图去环数.md'
bak='logs/backups/随机图去环数.md_pre_r1562_%s.md'%time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(P,bak)
s=io.open(P,'r',encoding='utf-8',newline='').read()
lines=s.split('\n')
def BT(x): return x.replace('@BT@',chr(96))

E1=r'''**R1562-A（$m=2n-4$ 单边翻转像表的独立扩域复核；@BT@COMPUTATIONALLY_VERIFIED@BT@）**：独立实现（@BT@research/r1562a_sixcls.py@BT@，不复用引擎）：对 $(S,I)$ 染色（$A$ 恰 $3$ 块、$B$ 生成树）与 $B$ 中跨 $A$ 块的边 $e$，用 $e$ 在 $B$ 上三终端 Y 形中的**臂标签**（a-arm $=P_{ag}\cap P_{ab}$、b-arm $=P_{gb}\cap P_{ab}$、g-arm $=P_{ag}\cap P_{gb}$）与跨块对联合分类，判定「翻转像 $\in$ RHS」$\iff$（$A'$ 型，臂）落在 $6$ 个允许类 $\{(T_1,a),(T_1,g),(T_2,b),(T_2,g),(P,a),(P,b)\}$。$5$ 图（$C_4$、$C_5+$弦、$K_{2,3}+$点、三角-三角 $n=5$、**$Q_3$（$n=8$，$m=12$，$336$ 个终端三元组、$58176$ 条合法跨块边）**）上 @BT@badclass@BT@$=0$、@BT@missclass@BT@$=0$ 双零 $\Longrightarrow$ R1517-A 的像表在 $n=8$ 稠密域零反例，并把它升级为**可判定判据**（$6$ 允许类；其余 $3$ 类恒落 $\eta=0$ 或非 RHS）。｜@BT@COMPUTATIONALLY_VERIFIED@BT@｜@BT@research/r1562a_sixcls.py@BT@
**R1562-B（换色归一化翻转图是 Euler 二部图且度数谱对称；@BT@COMPUTATIONALLY_VERIFIED@BT@，新律）**：把落在 $(T_2,T_1),(T_1,P),(T_2,P)$ 的翻转像换色（取 $(B-e,A+e)$ 为像）后全部进入有序目标集 $\mathrm{ORD}=\{(T_1,T_2),(P,T_1),(P,T_2)\}$，得二部图 $\Gamma^{\rm sw}$（源 $=(S,I)$ 染色、靶 $=$ ORD 染色、边 $=$ 归一化翻转）。**度数谱**：源 $\mathrm{outdeg}$ 分布 $\equiv$ 靶 $\mathrm{indeg}$ 分布（逐项相等）：$C_4$ $\{2{:}48\}/\{2{:}48\}$；$C_5+$弦 $\{2{:}216,4{:}12\}$ 两侧同；$K_{2,3}+$点 $\{2{:}252\}$ 两侧同；三角-三角 $\{2{:}192\}$ 两侧同；$Q_3$ $\{2{:}17856,4{:}5184,6{:}288\}$ 两侧同（边数 $58176$）。**所有度数皆偶数**（$\Gamma^{\rm sw}$ 为 Euler 二部图）；且每个终端三元组上 $\#\{\text{源}\}=\#\{\text{靶}\}$（$=$ 该三元组的 $\Delta\equiv0$，全部 assert 通过）。$\Longrightarrow$ R1508-A 的 Kuhn 完美匹配获得结构解释（Euler 性 $+$ 度数谱对称），但**未见规范选边**（R1562-C）。｜@BT@COMPUTATIONALLY_VERIFIED@BT@｜@BT@research/r1562a_sixcls.py@BT@、@BT@research/r1562b_rules.py@BT@
**R1562-C（规范选边规则族 no-go，稠密域；@BT@COMPUTATIONALLY_VERIFIED@BT@）**：$5$ 条规则（@BT@min_edge@BT@、@BT@min_arm_edge@BT@、@BT@max_arm_edge@BT@、@BT@min_swap_edge@BT@、@BT@min_arm_swap@BT@，臂序 $a<b<g$）逐一在 $\Gamma^{\rm sw}$ 上选边并检验是否给出双射：$C_4$ 全 $24$ 三元组全过；三角-三角仅 @BT@min_edge@BT@/@BT@min_swap_edge@BT@ 全过（$48/48$）；$C_5+$弦最好 @BT@min_swap_edge@BT@ 仅 $50/54$（$4$ 碰撞）；$K_{2,3}+$点最好 $55/60$；**$Q_3$ 最好 @BT@min_edge@BT@ $168/336$、其余 $192/336$（$144$ 碰撞）** $\Longrightarrow$ 索引/度数/臂型型规范规则在稠密域全线失效，把 R1519-A 的 no-go 扩到「Euler 归一化图 $+$ $n=8$」口径（GAP-60 仍需结构性/非局部多步双射）。｜@BT@COMPUTATIONALLY_VERIFIED@BT@｜@BT@research/r1562b_rules.py@BT@
**R1563-A（$\Delta$ 的 $GPL$ 型路径引理与 GAP-60 的核归约；PROVED-同 R1513-B 双射 $+$ 机器门）**：$\Delta$ 是颜色型泛函 $\Delta(U)=\sum_{A}F(t_A,t_{\bar A})$，$F=[S][I]-[P][T_1]-[P][T_2]-[T_1][T_2]$（有序口径）。沿插入路径 $P_h(g,a)$ 的 $2^{h}$ 种着色中，$2^{h}-2$ 种不改变两个类型（$A$ 与 $\bar A$ 的 $x$–$y$ 连通性都不变），全-$A$ 与全-$B$ 两种各只改一个类型，故与 R1513-B（$GPL$）同一双射给出
$$\Delta\big(U\cup P_h(g,a)\big)=(2^{h}-2)\,\Delta(U)+\Delta(U+ga).$$
**机器门**（@BT@research/r1563a_dpath.py@BT@，独立 mask 枚举 $+$ 全顶点 DSU，$n=4..7$、$m\le9$、终端 $g,a,b$ 两两不邻）：$h=2$ $400/400$、$h=3$ $382/382$，零失配。取 $h=2$ 的剥离形态：非终端 $z$（$\deg=2$，邻居 $x\ne y$）满足 $\Delta(U)=2\Delta(U-z)+\Delta(U-z+xy)$，在边界 $m=2n-4$ 上 $119/119$ 零失配；而 $U-z+xy$ 有 $m'=2n'-3$，由 R1516-C(i) 得 $\Delta(U-z+xy)=0$（PROVED）$\Longrightarrow$
$$\boxed{\ \Delta(U)=2\,\Delta(U-z)\quad(m=2n-4)\ }\qquad\Longrightarrow\qquad \Delta(U)=2^{\,j}\,\Delta(\text{core}),$$
其中 $\text{core}$ $=$ 反复削去非终端度 $2$ 顶点所得图（仍满足 $m=2n-4$，且**每个非终端顶点度 $\ge3$**；削去次数 $j$）。**推论**：GAP-60 的恒等式 $\Delta\equiv0$ **等价于**它在 $\Delta$-核族上的成立——与 $(\mathrm{CS-R})$（R1513-D/R1518-A）平行的第二条结构归约。附：边界上非终端叶 $w$ 由 trim 同法给 $\Delta(U)=2\Delta(U-w)$，而 $U-w$ 满足 $m'=2n'-3$ $\Longrightarrow$ $\Delta(U)=0$（待补独立门）；边界随机 $299$ 图（$n=5..8$，$m=2n-4$，无终端-终端边）$\Delta$ 全 $0$。｜PROVED-条件 $+$ 机器门｜@BT@research/r1563a_dpath.py@BT@
**审稿结论（R1562/R1563 里程碑，增量）**：增量 $=$ ① R1517-A 的像表在 $Q_3$（$n=8$、$58176$ 翻转边）零反例，升级为 $6$ 允许类的**可判定判据**；② **新律**：换色归一化翻转图 $\Gamma^{\rm sw}$ 是 Euler 二部图（度数全偶）且**源/靶度数谱逐项相等**（$Q_3$ 的 $\{2,4,6\}$ 谱），把 R1508-A 的完美匹配解释为 Euler 结构，但规范选边仍无（R1562-C：$Q_3$ 上 $5$ 条规则失败 $144/336$）；③ **$\Delta$ 的 $GPL$ 型引理**（$h=2$：$400/400$；$h=3$：$382/382$）与**核归约** $\Delta(U)=2^{j}\Delta(\text{core})$（剥离门 $119/119$），边界 $299$ 图 $\Delta\equiv0$ 复核。**学术档次**：仍二区；形态价值 $=$ GAP-60 首次得到**与 $(\mathrm{CS-R})$ 平行的结构归约**（$\Delta$-核族），并把「无简单规范双射」从随机域提升到稠密 Euler 域。**硬伤**：① $GPL$ 型引理纸面只写要点（染色三分法 $+$ 两端情形合并），未逐情况列类型表；② 度数谱对称无机制（非 $\tau$、亦非翻转图自同构）；③ 核族 $\Delta\equiv0$ 未证（仍是 GAP-60 主体）；④ 非终端叶的 $\Delta$ 消没未独立门。**升档路径**：① 把 $GPL$ 分解写成「$3$ 类着色 $+$ 类型表」的完整证明（复用 R1513-B 的 $300/300$ 门）；② 在 $\Delta$-核族上用 R1515-A（死枝乘法）/ 终端二点割胶合（R1206-A 型）做二次归约；③ 研究 $\Gamma^{\rm sw}$ 的 $2$-因子分解（若可分解为两个完美匹配且其一有局部描述，即得规范双射）。
'''
E1=BT(E1)
i=[k for k,l in enumerate(lines) if l.startswith('**R1525-A')]
assert len(i)==1, i
lines[i[0]+1:i[0]+1]=E1.rstrip('\n').split('\n')

j=[k for k,l in enumerate(lines) if l.startswith('| **GAP-60**')]
assert len(j)==1, j
row=lines[j[0]]
assert row.endswith('|')
add=BT(r' ；**R1562-B**（@BT@COMPUTATIONALLY_VERIFIED@BT@）：换色归一化翻转图 $\Gamma^{\rm sw}$ 为 Euler 二部图且源/靶度数谱逐项相等（$Q_3$：$\{2{:}17856,4{:}5184,6{:}288\}$ 两侧同）$\Longrightarrow$ 完美匹配有 Euler 结构解释但无规范选边；**R1562-C**：$5$ 条规范规则在 $Q_3$ 失败 $144/336$；**R1563-A**（PROVED-条件 $+$ 门）：$\Delta$ 满足 $GPL$ 型路径引理 $\Delta(U\cup P_h)=(2^{h}-2)\Delta(U)+\Delta(U+ga)$（$782$ 判决零失配）与**核归约** $\Delta(U)=2^{j}\Delta(\text{core})$（$119/119$）$\Longrightarrow$ GAP-60 $\iff$ 在 $\Delta$-核族（非终端度 $\ge3$）上 $\Delta\equiv0$')
lines[j[0]]=row[:-1].rstrip()+' '+add+' |'

k=[q for q,l in enumerate(lines) if l.startswith('| R1522 || R1522 |')]
assert len(k)==1, k
led=[
 BT(r'| R1562 | (a) R1517-A 像表独立扩域复核（$Q_3$：$336$ 三元组/$58176$ 跨块边，@BT@badclass@BT@$=$@BT@missclass@BT@$=0$），升级为 6 允许类可判定判据；(b) **新律**：换色归一化翻转图 $\Gamma^{\rm sw}$ 为 Euler 二部图（度数全偶 $2/4/6$）且**源/靶度数谱逐项相等**（$C_4$、$C_5+$弦、$K_{2,3}+$点、三角-三角、$Q_3$ 全过）；每三元组 $\#{\rm 源}=\#{\rm 靶}$；(c) 5 条规范选边规则 no-go（$Q_3$ 最好 $168/336$，其余 $192/336$） | (a)(b)(c) @BT@COMPUTATIONALLY_VERIFIED@BT@ |'),
 BT(r'| R1563 | $\Delta$ 的 $GPL$ 型路径引理 $\Delta(U\cup P_h(g,a))=(2^{h}-2)\Delta(U)+\Delta(U+ga)$（$h=2$：$400/400$；$h=3$：$382/382$）；剥离 $\Delta(U)=2\Delta(U-z)+\Delta(U-z+xy)$（$m=2n-4$ 上 $119/119$）$+$ R1516-C(i) $\Longrightarrow$ **核归约** $\Delta(U)=2^{j}\Delta(\text{core})$（core $=$ 非终端度 $\ge3$）$\Longrightarrow$ GAP-60 $\iff$ 核族上 $\Delta\equiv0$；边界 $299$ 图 $\Delta\equiv0$ | PROVED-条件 $+$ 机器门 |'),
]
lines[k[0]+1:k[0]+1]=led

d=[q for q,l in enumerate(lines) if l.startswith('| D-227 |')]
assert len(d)==1, d
dnote=[
 BT(r'| D-228 | $\Delta$ 的 $GPL$ 型门生成样本时必须**先验剔除终端-终端边池**：在随机图上筛「$g,a,b$ 两两不邻」会把 $n\ge6$ 的样本几乎清空（实测 $400\to3$）；正确做法是从「非终端对 $+$ 终端-非终端对」池抽取 | 生成器与判据同批修正 |'),
 BT(r'| D-229 | **删除顶点后必须重标号**：$\Delta$/DSU 引擎按 $0..n-1$ 索引，直接删 $z$ 会让其后标签悬空（报 @BT@IndexError: list index out of range@BT@，抛在 DSU 的 @BT@find@BT@ 内） | 一切「削点归约」门先建 @BT@mp@BT@ |'),
 BT(r'| D-230 | 换色归一化口径：$3$ 个反序类 $(T_2,T_1),(T_1,P),(T_2,P)$ 的像**必须换色**才进 $\mathrm{ORD}$；不换色时源 $\mathrm{outdeg}$ 含 $0$ 度（无合法邻边）$\Longrightarrow$ 注入/匹配/规则检验恒败 | 归一化是 GAP-60 讨论的唯一正确口径 |'),
 BT(r'| D-231 | $\Gamma^{\rm sw}$ 度数全偶 $+$ 度数谱对称 $\ne$ 匹配存在性（$K_{2,4}$ 是 Euler 二部图但两侧大小 $2\ne4$） | 不得据度数写定理；匹配须显式构造 |'),
]
lines[d[0]+1:d[0]+1]=dnote

h=[q for q,l in enumerate(lines) if l.startswith('| **H-be** |')]
assert len(h)==1, h
hrow=[BT(r'| **H-bf** | $\Delta$ 侧新增**第二条结构归约**：$\Delta$ 的 $GPL$ 型路径引理与核归约 $\Delta(U)=2^{j}\Delta(\text{core})$（R1563-A，$782$ 判决 $+$ $119$ 剥离门零失配）$\Longrightarrow$ GAP-60 精确等价于「$\Delta$-核族（非终端度 $\ge3$）上 $\Delta\equiv0$」；同时 $\Gamma^{\rm sw}$ 的 Euler 性 $+$ 度数谱对称给出完美匹配的结构解释，但 $5$ 条规范规则在 $Q_3$ 失败 | 手稿可写「$GPL$ 型引理 $+$ 核归约」为 $\Delta$ 侧组织骨架；不得把核族零反例或度数谱写成定理；$GPL$ 型引理须补类型表 |')]
lines[h[0]+1:h[0]+1]=hrow

for q,l in enumerate(lines):
    if 'R1190–R1500（分区见 §4 与 §9）' in l:
        lines[q]=l.replace('R1190–R1500','R1190–R1563'); break

out='\n'.join(lines)
io.open(P,'w',encoding='utf-8',newline='').write(out)
print('lines',out.count('\n')+1,'bytes',len(out.encode('utf-8')))
print('tabs',sum(1 for l in lines if chr(9) in l),'cr',sum(1 for l in lines if chr(13) in l))
bad=[(i+1,l.count('$')%2) for i,l in enumerate(lines) if l.count('$')%2]
print('odd-dollar count',len(bad),bad[:6])

