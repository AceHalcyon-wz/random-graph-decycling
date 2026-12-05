
# -*- coding: utf-8 -*-
import io, os, shutil, time
P='随机图去环数.md'
stamp=time.strftime('%Y%m%d_%H%M%S')
os.makedirs('logs/backups',exist_ok=True)
bak='logs/backups/随机图去环数.md_pre_r1579_%s.md'%stamp
shutil.copy2(P,bak)
s=io.open(P,'r',encoding='utf-8',newline='').read()
L=s.split('\n')
BT='§BT§'
blocks=[]
blocks.append(r'''**R1579-A（水平 4 的非终端度 2 精确律；PROVED $+$ 机器门）**：设 $m=2n-4$（水平 $2n-m=4$）、$3$ 终端、$z$ 非终端且 $\deg z=2$（邻 $x_1,x_2$；允许平行边、允许 $z$ 邻接终端）。记 $S_{\rm both}(G):=\sum_{A:\ A,\bar A\ \text{皆森林}}\mathrm{sgn}(\tau(A),\tau(\bar A))x^{c_A}y^{c_B}$（水平 4 上双森林色强制的两级块），则**多项式恒等式** $S_{\rm both}(G)=2\,S_{\rm both}(G-z)$，从而 $\Delta(G)=2\Delta(G-z)$。**证明（按 $z$ 两条边的着色分四类）**：混合两类（$e_1\in A,e_2\in B$ 与反之）与 $G-z$ 的染色一一对应且 $c_A,c_B,\tau$ 全不变（$z$ 非终端、且在两色中 $z$ 都是叶）⟹ 贡献恰 $2S_{\rm both}(G-z)$；同色两类在 $G-z$ 上加虚拟边 $e^*=x_1x_2$ 得 $\hat G$，映射保持 $c_A,c_B,\tau$（$\hat G$ 中 $e^*$ 分别 $\in A$ / $\in B$）而单项式分别乘 $y$ / $x$，**但 $\hat G$ 的水平 $=2(n-1)-(m-1)=3$，而 $\mathrm{sgn}$ 的支撑要求 $t_A+t_B=4\le c_A+c_B=3$ 不可能** ⟹ 两个修正项**各自恒零**（不是"和为零"这一弱事实）。**门**：§BT§research/r1579a_deg2law.py§BT§ 随机 $40/40$（$n_0=3,4,5,6$ 基图 $+$ 加 $z$，含 $z$ 邻接终端与 $x_1=x_2$ 平行边）+ 手工 $2/2$；**水平 5 的同类律为假**（$5/6$ 失败，例 $S(G)=8x^4y-2x^3y^2-4x^2y^3$ 对 $2S(G-z)=6x^4y-2x^3y^2-2x^2y^3$）⟹ 水平 4 是临界水平，与 §9 的 $m=2n-4$ 特殊地位一致。''')
blocks.append(r'''**R1580-A（非终端顶点分裂恒等式；PROVED 骨架 $+$ 门，$d=2,3,4$）**：$z$ 非终端、邻点（作为边集）分裂为混合类 $F\subseteq E_z$（$1\le|F|\le d-1$：$F$ 进 $A$、$E_z\setminus F$ 进 $B$；要求 $F$ 与补集内部无平行对且同色邻点在 $A_0$ 中互异）。在 $G-z$ 上加两棵虚拟树 $T_F$（连 $F$ 的邻点，$|F|-1$ 条，强制进 $A$）与 $T_{\bar F}$（$d-|F|-1$ 条，强制进 $B$）得 $\hat G_F$：其虚拟边数 $=|F|-1+(d-|F|-1)=d-2$，故**水平恰为 $4$**，且 $c_A,c_B,\tau$ 与单项式全保持 ⟹ $S_{\rm both}(G)=\sum_{F\ \text{混合}}S_{\rm both}(\hat G_F;\ T_F\subseteq A,\ T_{\bar F}\subseteq B)$，其中 $S_{\rm both}(\cdot;\text{强制})$ 只对满足强制色的染色求和；**纯分裂 $F=\emptyset$ 或 $E_z$ 的 $\hat G$ 水平为 $3$ ⟹ 恒零**（同一真空机制）。**$d=3$ 特化（无强制项）**：三对 $\{x_i,x_j\}$ 的 $\hat G$ 恰成互补对 $F\leftrightarrow\bar F$（同一虚拟边、强制色互换），两者相加恰为完整的 $S_{\rm both}(\hat G_{ij})$ ⟹ $S_{\rm both}(G)=\sum_{\{i,j\}\subseteq N(z)}S_{\rm both}((G-z)+x_ix_j)$（三个"光滑图"，全无强制）。**门**：$d=3$ 分裂恒等式 $40/40$（§BT§research/r1580b_core.py§BT§）、$d=4$（$14$ 个强制项）$12/12$（§BT§research/r1580c_d4.py§BT§）、$d=2$ 即 R1579-A；另 §BT§research/r1580a_shape.py§BT§ PART C 独立复核 $30/30$。''')
blocks.append(r'''**R1580-B（化简阶梯与残差类刻画：$\Delta\equiv0$ 归约到「非终端 4-核」）**：水平 4 上按非终端顶点的度 $d$：(d$=0$) 孤立非终端 ⟹ 该色 $c_A+c_B=2$，$\mathrm{sgn}$ 支撑需 $4$ ⟹ $S_{\rm both}=0$；(d$=1$) 非终端叶 ⟹ 同侧计数落 $c_A+c_B=3$ ⟹ $S_{\rm both}=0$；(d$=2$) R1579-A：$S_{\rm both}=2S_{\rm both}(G-z)$；(d$=3$) R1580-A：$S_{\rm both}=\sum_{\{i,j\}}S_{\rm both}((G-z)+x_ix_j)$（三个水平 4 图，$n-1$ 顶点）。**故对 $n$ 强归纳**：任何水平 4 图只要含非终端顶点 $\deg\le3$，其 $S_{\rm both}$ 是若干更小水平 4 图的 $S_{\rm both}$ 的**整系数组合**（系数取自 $\{0,1,2\}$ 之和）⟹ 若形状定理（R1580-C）对所有更小图成立，则对该图成立。**残差类**$:=$所有非终端度 $\ge4$：由 $\sum_v\deg v=2m=4n-8$ 与非终端 $n-3$ 个各 $\ge4$ 得**三终端度之和 $\le4$**（$n\ge5$ 时至少一终端 $\deg\le1$），即残差图是"近 $4$-正则 $+$ 终端近孤立"。**门**：孤立非终端 $120/120$、非终端叶 $120/120$ 皆 $S_{\rm both}\equiv0$（§BT§research/r1580c_d4.py§BT§）。⟹ **GAP-60 的残余从"全部水平 4 图"缩到"非终端 4-核"**（类同 §9 早前"硬核"，但阈提高到 $4$）。''')
blocks.append(r'''**R1580-C（形状定理：$\Delta\equiv0$ 的正确不变量；基例穷尽）**：水平 4 上双森林染色的 $c$-分次只剩 $(3,1)$ 与 $(2,2)$，故 $S_{\rm both}(G)=u\,x^3y+v\,x^2y^2$ 且 $\Delta=u+v$（注意 $v$ 是**带符号**和）。**形状定理**：$u=-v$，即 $S_{\rm both}(G)=c_G\,x^2y(x-y)$（$c_G\ge0$）。三条：① 形状定理 $\Rightarrow$ $\Delta\equiv0$，且严格更强（分次层系数互为相反数，而不只是和为零）；② 形状定理被 R1579-A/R1580-A 的化简**保持**（$0$、$2\cdot$、求和 三种运算都保形）；③ **基例穷尽**：$n=3$（$m=2$，全部 $3$ 个简单图，$S_{\rm both}=x^3y-x^2y^2$）与 $n=4$（$m=4$，全部 $15$ 个简单图）**全部 $u+v=0$**（§BT§research/r1580a_shape.py§BT§ PART A），连同已知 $n=5$ 全 $210$ 图 ⟹ 归纳基例齐备。**数值覆盖**：$n=3..9$ 随机（含多重图、终端邻接、终端叶）与残差类样本 $7$ 图（$6$ 个非零形状 $+1$ 个 $S\equiv0$）**零反例**；形状定理的纸面证明**只在残差类缺失**。''')
blocks.append(r'''**R1581-A（graded 归约定理；teammate §BT§graded-proof§BT§ 独立实现，未入主引擎）**：三条。① **引理 G**（新，独立验证 $1275/1275$）：对任意 $\pi\in\Pi_V$、$\rho\in\{I,T_1,T_2,P,S\}$，$g_\rho(\pi;z):=\sum_{\tau\ge\pi,\ \tau|_T\ge\rho}\mu_V(\pi,\tau)z^{|\tau|}=(-1)^{s-1}(s-1)!\,z\prod_{m=s}^{k-1}(z-m)$，其中 $s=1+|a|-|a\vee\rho|$、$a=\pi|_T$、$k=|\pi|$；故 $g$ 只依赖 $(k,a,\rho)$，且 $h_2/h_1=-1/(z-1)$、$h_3/h_1=2/((z-1)(z-2))$。② **归约**：K 表（$5\times5$ 整数）**rank $3$、列和全 $0$、列 $P/S$ 恒 $0$** ⟹ 八项塌缩；核 $P=(z)_k(z)_{k'}\cdot G$ 且 $G$ 只依赖 $(|a|,|a'|,\delta_{aa'})$ ⟹ 只剩 $4$ 类存活，$\Delta=\sum_{4\ \text{类}}\sum_{k,k'}C_X(k,k')N_X(k,k')$（$C$ 表显式有理数，含 $C_{22}=(-1)^{k+k'+1}3(k-1)!(k'-1)!$、$C_{33}=(-1)^{k+k'}(k-1)!(k'-1)!/4$；表在 §BT§research/r1576p_c_Ctable.json§BT§），$n=5,6,7$ 共 $\ge16$ 图实测归约和 $=$ 双森林带符号计数 $=0$。③ **结构定理 $+$ 精确障碍**：所有归约核 $z$-阶 $\ge4$ ⟹ $m\ge2n-3$ 时 $\Delta\equiv0$ **自动**成立、$m=2n-4$ 是唯一临界情形（$\Delta=0\iff$ 归约多项式最低次系数为 $0$）；层内**无符号反转**（唯一自然对合 $(\pi,\pi')\mapsto(\pi',\pi)$ 保权保核、$P$ 对称），层部分和非零（$+17/2,-24,+37,\dots$）⟹ 必须跨类全局抵消。**no-go**：R1576-A 的 $(1,1)$ 赋值 $\sum\mathrm{sgn}V(1,1)$ **不是** $\Delta$（实测 $8/10/24/120$ 非零）。脚本 §BT§research/r1576p_*.py§BT§、笔记 §BT§research/notes_r1576_proof.md§BT§。''')
blocks.append(r'''**审稿结论（R1579–R1581 里程碑）**：增量 $=$ ① R1579-A：水平 4 非终端度 2 的**精确删点律**（PROVED；修正项经"水平 3 真空"整项归零，机制干净且可复用）；② R1580-A/B/C：一般非终端顶点分裂恒等式（$d=2,3,4$ 全门）、化简阶梯（$d=0,1$ 归零；$d=2$ 倍增；$d=3$ 三光滑图和）、**GAP-60 归约到"非终端 4-核"**、基例 $n=3,4$ 穷尽、形状定理 $S_{\rm both}=c\,x^2y(x-y)$ 被识别为正确不变量；③ R1581-A：graded 归约定理（引理 G 闭式、K 表 rank $3$、$4$ 类塌缩、$m\ge2n-3$ 自动、$m=2n-4$ 临界）由第三方独立实现给出。**学术档次**：二区天花板未变，但 GAP-60 的结构归约已进到"4-核"层。**硬伤**：① 残差类（非终端 $\min\deg\ge4$、三终端总度 $\le4$）缺纸面证明（仅数值 $+$ 外推）；② 形状定理的"正确不变量"表述只在水平 4 验证；③ R1581-A 的 $C$ 表依赖 teammate 实现、未交叉验证；④ "整系数组合"归纳要的是**形状保持**而非非负性（本处系数 $0,1,2$ 皆非负，但须在纸面上明确）。**下一步**：① 残差类攻法：残差类必有终端 $\deg\le1$，需推**终端删点律**（终端叶/孤立）；② 用 R1581-A 的 $4$ 类塌缩把残差类的 $N_{22}$ 块与矩阵树/电阻量对接；③ 把形状定理升格为"水平 4 主定理"。''')
gap = r'''R1579–R1581 增量：水平 4 非终端度 2 精确律（PROVED）与非终端顶点分裂恒等式（$d\le4$ 全门）⟹ $\Delta\equiv0$ 归约到「非终端 4-核」且基例 $n=3,4$ 穷尽；形状定理 $S_{\rm both}=c\,x^2y(x-y)$ 为正确不变量（$\Delta\equiv0$ 的严格强化），残差类仍缺纸面证明；R1581-A 给出 graded 归约定理（引理 G 闭式、K 表 rank $3$、四类塌缩、$m\ge2n-3$ 自动、$m=2n-4$ 临界）。'''
ledger=[
 r'''| R1579-A | 水平 4 非终端度 2 精确律 $S_{\rm both}(G)=2S_{\rm both}(G-z)$（同色类修正项经水平 3 真空整项归零）；水平 5 反例 $5/6$ | §BT§PROVED｜research/r1579a_deg2law.py§BT§ |''',
 r'''| R1580-A | 非终端顶点分裂恒等式（虚拟树 $d-2$ 条 ⟹ 水平恒 4；$d=2,3,4$ 全门），$d=3$ 给三光滑图和 | §BT§PROVED-骨架｜research/r1580a_shape.py, r1580b_core.py, r1580c_d4.py§BT§ |''',
 r'''| R1580-B | 化简阶梯（$d=0,1$ 归零；$d=2$ 倍增；$d=3$ 三图和）⟹ $\Delta\equiv0$ 归约到非终端 4-核；残差类度记账（三终端度和 $\le4$） | §BT§PROVED-归约｜research/r1580b_core.py, r1580c_d4.py§BT§ |''',
 r'''| R1580-C | 形状定理 $S_{\rm both}=c\,x^2y(x-y)$ 为 $\Delta\equiv0$ 的正确不变量；基例 $n=3,4$ 穷尽 $\Delta=0$；残差类缺证明 | §BT§COMPUTATIONALLY_VERIFIED｜research/r1580a_shape.py§BT§ |''',
 r'''| R1581-A | graded 归约定理（引理 G 闭式 $1275/1275$、K 表 rank $3$、四类塌缩、$m\ge2n-3$ 自动、$m=2n-4$ 临界；$(1,1)$ 赋值 no-go） | §BT§COMPUTATIONALLY_VERIFIED（teammate 独立实现）｜research/r1576p_*.py§BT§ |''',
]
hard = r'''| **H-bs** | 水平 4 残差类（非终端 $\min\deg\ge4$、三终端总度 $\le4$）缺纸面证明：R1579/R1580 的化简阶梯只覆盖含非终端 $\deg\le3$ 的图，残差类无可用局域化简；R1581-A 只把残差归为 $4$ 类而未给抵消 | GAP-60 只剩这一层；勿把"$n\le9$ 数值 $+$ 外推"当证明 |'''
appB=[
 r'''| D-262 | 水平 4 非终端度 2 律的真空机制：同色两类映射到 $\hat G$ 后水平恰为 $3$，而 $\mathrm{sgn}$ 支撑要求 $t_A+t_B=4\le c_A+c_B$，故**每一项**权重为 $0$（不是"求和为零"）；水平 $5$ 时 $\hat G$ 水平为 $4$、律即失效 | 验证 R1579-A 前先断言 $\deg z=2$ 且 $z\ge3$（非终端）；勿把该律外推到其他水平 |''',
 r'''| D-263 | $\Delta$ 的符号约定：$\Delta=u+v$（$u=[x^3y]S_{\rm both}$、$v=[x^2y^2]S_{\rm both}$），$v$ 是**带符号**和；写成 $u-v$ 会把 $\Delta$ 算成 $2N_{\rm neg}$，曾误报"$n=3$ 时 $\Delta=2$、$n=4$ 时 $\Delta=4$"（真值均为 $0$） | 一切 $\Delta$ 计算脚本统一用 $u+v$；形状定理即 $u=-v$ |''',
 r'''| D-264 | 分裂恒等式的虚拟树记账：混合分裂 $F$ 的虚拟边数 $=|F|-1+(d-|F|-1)=d-2$ ⟹ $\hat G_F$ 水平恒 $4$；纯分裂虚拟边数 $=d-1$ ⟹ 水平 $3$ 而整项归零。写脚本时虚拟树边必须**追加在边表末尾**并按索引强制颜色，否则强制索引错位 | 分裂恒等式测试模板：先追加虚拟树边、记 start=len(Gz)，再按 (start+i,1)/(start+nvF+i,0) 构造 require |''',
 r'''| D-265 | 残差类度记账：非终端各 $\deg\ge4$、$\sum_v\deg v=2m=4n-8$ ⟹ 三终端度之和 $\le4$；$n\ge5$ 时至少一终端 $\deg\le1$（$n=5$ 残差需 $m=6$、两非终端各 $4$ 度、终端度和 $4$） | 残差类搜索按"终端度和 $\le4$"过滤，勿按正则图随机撒点（命中率极低） |''',
 r'''| D-266 | 形状定理的等价形式：$\Delta\equiv0$ **只**等价于 $[x^3y]S_{\rm both}+[x^2y^2]S_{\rm both}=0$，**不等价于** $S_{\rm both}\equiv0$（$n=4$ 存在 $S_{\rm both}=2x^2y(x-y)\ne0$ 且 $\Delta=0$） | 陈述时写形状定理（$u=-v$），勿写"$S\equiv0$"，否则与 $n\ge4$ 数据冲突 |''',
]
idx_pairs=[('R1531–R1578','R1531–R1581'),('R1190–R1578','R1190–R1581')]
def fix(x): return x.replace(BT, chr(96))
blocks=[fix(x) for x in blocks]; gap=fix(gap); ledger=[fix(x) for x in ledger]; hard=fix(hard); appB=[fix(x) for x in appB]
def find_idx(prefix, L):
    hit=[i for i,l in enumerate(L) if l.startswith(prefix)]
    assert len(hit)==1, (prefix, hit)
    return hit[0]
i=find_idx('**审稿结论（R1578 里程碑', L)
L[i:i]=['']+blocks+['']
i=find_idx('| **GAP-60**', L); L[i]=L[i].rstrip()+gap
i=find_idx('| R1578-C |', L); L[i+1:i+1]=ledger
i=find_idx('| **H-br** |', L); L[i+1:i+1]=[hard]
i=find_idx('| D-261 |', L); L[i+1:i+1]=appB
cnt=0
for a,b in idx_pairs:
    for j,l in enumerate(L):
        if a in l: L[j]=l.replace(a,b); cnt+=1
print('idx replacements',cnt)
s2='\n'.join(L)
io.open(P,'w',encoding='utf-8',newline='').write(s2)
print('written bytes',len(s2.encode('utf-8')),'split-lines',len(L))
odd=[(k+1) for k,l in enumerate(L) if l.count('$')%2==1]
print('odd-$ lines',len(odd),odd[:8])
print('tabs',sum(1 for l in L if '\t' in l),'CR',sum(1 for l in L if '\r' in l))
print('backup',bak)
