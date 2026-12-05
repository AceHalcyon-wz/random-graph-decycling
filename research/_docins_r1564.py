# -*- coding: utf-8 -*-
import io, shutil, time
BT=chr(96)
P='随机图去环数.md'
shutil.copy2(P,'logs/backups/随机图去环数.md_pre_r1564_%s.md'%time.strftime('%Y%m%d_%H%M%S'))
lines=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')

S1=r'''**R1564-A（下转移引理；PROVED-初等 $+$ 机器门）**：边界 $m=2n-4$ 上每个**负类**染色（型 $(P,T_1),(P,T_2),(T_1,T_2)$；$A$ 恰 $2$ 块、$B$ 恰 $2$ 块）都至少存在一条**下转移边** $e\in A$，使 $B+e$ 为树且 $A-e$ 的三终端两两分离（即落在 $(S,I)$ 类，$|A|$ 降 $1$）。**证明（三行）**：对 $(P,T_1)$：$A$ 的两块是含 $\{a,b\}$ 的树与孤立分量 $\{g\}$，$B$ 的两块是 $\{g,a\}$ 与 $\{b\}$；沿 $A$ 中唯一 $a$–$b$ 路径读顶点所属的 $B$-分量，序列从 $\{g,a\}$ 出发、以 $\{b\}$ 终止，故路径上必有一条边 $e$ **跨接 $B$ 的两个分量**——于是 (i) $B+e$ 连通且仍无环（$B$ 是两棵树的并）$\Rightarrow$ 树；(ii) $e$ 在 $a$–$b$ 路径上 $\Rightarrow$ $A-e$ 把 $a,b$ 分开，而 $g$ 的分量不被涉及 $\Rightarrow$ 三终端两两分离。$(P,T_2)$ 关于 $a\leftrightarrow b$ 对称；$(T_1,T_2)$ 时 $A$ 的两块是 $\{g,a\}$ 与 $\{b\}$，$B$ 的两块是 $\{g,b\}$ 与 $\{a\}$，改读 $A$ 中 $g$–$a$ 路径、跨接 $B$ 的两分量即得。**机器门**（research/r1564a_transfer.py，自带独立森林/DSU 实现）：$25$ 个边界图（$n=5,6,7$；$m=2n-4$；无终端-终端边；每图 $6$–$40$ 个负类染色）上每个负类染色的下转移候选数 $\min\ge1$（实测 $\min=1$、$\max=5$），且 $c_{SI}=c_{P,T_1}+c_{P,T_2}+c_{T_1,T_2}$（即 $\Delta\equiv0$）逐图成立。｜PROVED-初等 $+$ 机器门｜research/r1564a_transfer.py
**R1564-B（单边下转移二部图的完美匹配 no-go；COMPUTATIONALLY_VERIFIED）**：以负类染色为左、其单边下转移像（R1564-A 意义下的 $(S,I)$ 染色）为右构造 $\Gamma_{\rm down}$，在 $25$ 个边界图上 **$19$ 个无完美匹配**（最大匹配/两侧数低至 $0.40$；如 $n=6$ 的 $F_2=SI=14$ 仅匹配 $11$、$n=7$ 的 $40$ 仅匹配 $26$）。与 R1517-B 的单边翻转匹配失败（$102/240$）互为镜像 $\Longrightarrow$ $\Delta\equiv0$ **不能**由任何「单边转移 $+$ 匹配/规范规则」实现，与 R1502-B 的非局部性结论一致；双射搜索应转向**多层/换色 $2$-因子结构**（R1562-B 的 Euler 谱）。**注意**：下转移引理只给每条负类染色「至少一条退路」，**不给**计数相等——计数等式仍是 GAP-60 的核心。｜COMPUTATIONALLY_VERIFIED｜research/r1564b_match.py'''.replace('｜',BT+'｜'+BT).replace('|A|', r'$|A|$')
idx=None
for i,l in enumerate(lines):
    if l.startswith('**审稿结论（R1562/R1563 里程碑'):
        idx=i; break
assert idx is not None, 'no anchor 9'
lines[idx:idx]=S1.split('\n')

row=[r'| R1562-A | $m=2n-4$ 单边翻转像表独立扩域复核（$Q_3$：$336$ 三元组、$58176$ 跨块边，6 允许类判据，badclass=missclass=0） | COMPUTATIONALLY_VERIFIED ｜ research/r1562a_sixcls.py |',
 r'| R1562-B | 换色归一化翻转图 $\Gamma^{\rm sw}$ 是 Euler 二部图且源出度谱 $=$ 靶入度谱（$Q_3$：$\{2{:}17856,4{:}5184,6{:}288\}$ 两侧同） | COMPUTATIONALLY_VERIFIED ｜ research/r1562a_sixcls.py |',
 r'| R1562-C | 规范选边规则族 no-go（5 条规则在 $Q_3$ 上失败 $144/336$） | COMPUTATIONALLY_VERIFIED ｜ research/r1562b_rules.py |',
 r'| R1563-A | $\Delta$ 的 GPL 型路径引理（$400/400$、$382/382$）$+$ 边界剥离 $\Delta=2\Delta(U-z)$（$149/149$）$\Longrightarrow$ $\Delta(U)=2^j\Delta(\mathrm{core})$，GAP-60 等价于 $\Delta$-核族上 $\Delta\equiv0$ | PROVED-条件 $+$ 机器门 ｜ research/r1563a_dpath.py、r1563b_core.py |',
 r'| R1564-A | 下转移引理：边界每个负类染色都有 $e\in A$ 使 $B+e$ 树、$A-e$ 三终端分离（路径跨接三行证明；$25$ 图 $\min\ge1$） | PROVED-初等 $+$ 机器门 ｜ research/r1564a_transfer.py |',
 r'| R1564-B | 单边下转移二部图无完美匹配（$19/25$ 图；与 R1517-B 镜像）$\Longrightarrow$ 匹配/规范规则路线关闭 | COMPUTATIONALLY_VERIFIED ｜ research/r1564b_match.py |']
j=None
for i,l in enumerate(lines):
    if l.startswith('| R1555-B |'):
        j=i; break
assert j is not None, 'no ledger anchor'
lines[j+1:j+1]=row

hb=r'| **H-bg** | $\Delta$ 侧的「单边转移 $+$ 匹配」路线被双向关闭：R1517-B（$102/240$ 失败）与 R1564-B（$19/25$ 无完美匹配）；R1564-A 只给下行**存在性**，不给计数 | $\Delta\equiv0$ 的证明必须用非局部/多层结构（Euler 谱 $2$-因子），或走 GAP-60 的层计数相消推理 |'
k=None
for i,l in enumerate(lines):
    if l.startswith('| **H-bf** |'):
        k=i; break
assert k is not None, 'no H-bf'
lines[k+1:k+1]=[hb]

d232=[r'| D-232 | 下转移边须同时验 (i) $B+e$ 为树 (ii) $A-e$ 三终端两两分离；只验 (i) 会把 $A-e$ 仍连 $a$--$b$ 的边误算为候选 | 检验脚本必须双条件 |',
 r'| D-233 | $\Delta\equiv0$ 只给两侧类数相等，**不给**单边转移/翻转二部图的完美匹配（R1517-B、R1564-B 均被否） | 不得把类数相等当匹配存在性 |']
m=None
for i,l in enumerate(lines):
    if l.startswith('| D-231 |'):
        m=i; break
assert m is not None, 'no D-231'
lines[m+1:m+1]=d232

s='\n'.join(lines)
io.open(P,'w',encoding='utf-8',newline='').write(s)
print('lines',len(lines),'bytes',len(s.encode()))
print('tabs',sum(1 for l in lines if chr(9) in l),'cr',sum(1 for l in lines if chr(13) in l),'odd$',sum(1 for l in lines if l.count('$')%2))
print('checks', s.count('R1564-A'), s.count('R1564-B'), s.count('| R1563-A |'), s.count('D-232'), s.count('H-bg'))

