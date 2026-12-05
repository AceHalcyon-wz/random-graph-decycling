# -*- coding: utf-8 -*-
import io, os, shutil, time
P='随机图去环数.md'
BASE=os.path.dirname(os.path.abspath(__file__)); os.chdir(os.path.dirname(BASE))
bak='logs/backups/随机图去环数.md_pre_r1551e_%s.md'%time.strftime('%Y%m%d_%H%M%S')
os.makedirs('logs/backups',exist_ok=True); shutil.copy2(P,bak)
s=io.open(P,'r',encoding='utf-8',newline='').read()
lines=s.split('\n')
def find(pred,tag):
    idx=[i for i,l in enumerate(lines) if pred(l)]
    assert len(idx)==1, (tag,len(idx))
    return idx[0]
i622=find(lambda l:l.startswith('**审稿结论（R1551 里程碑）**'),'rev1551')
lines[i622]=lines[i622]+'（R1551-E 修正：此处「矩阵树不等式 $pq-\tau b\ge x^2$」实为**恒等式** $pq-x^2=\tau b$，故 $[t^{2n-4}]R\equiv 0$，见下条。）'
newE=[
"",
"**R1551-E（顶阶恒等式，$[t^{2n-4}]R\equiv 0$）** 记 $I=V\setminus\{u,v\}$、$J=V\setminus\{a,b\}$、$p:=\det L[I,I]=[t^{n-2}]Z_{\neg X}$、$q:=\det L[J,J]=[t^{n-2}]Z_{\neg Y}$、$x:=\det L[I,J]=[t^{n-2}]X$、$\tau:=\det L[V\setminus\{r\}]$、$b:=[t^{n-3}]Z_{\rm BAD}$。则**恒等成立** $pq-x^2=\tau\,b$，等价于 $[t^{2n-4}]R=pq-\tau b-x^2=0$，即 $\deg R\le 2n-5$（注意 $[t^{2n-4}]N=pq-\tau b=x^2$，恰与 $[t^{2n-4}]X^2=x^2$ 相消）。数值：$n=5$ 全枚举 $766/766$、$n=6$ $120/120$、$n=7$ $80/80$、$n=8$ $40/40$ 零失配（r1551i_id.py），另 50 个族例（$C_5$..$C_9$、梯 $L_3$..$L_5$、$K_4$、$K_{3,3}$、$W_5$ 与随机 $n=5$..$7$）全部等号。推论：(i) **BAD 3-森林计数的闭式** $b=\big(\det L[I,I]\det L[J,J]-\det L[I,J]^2\big)/\tau$；(ii) R1533-A 观测到的「负系数几乎总在最高阶」应精确化为「第一可能负系数在 $t^{2n-5}$」——顶阶被恒等吃掉；(iii) 顶阶矩阵树无需再检验不等式（R1551-D 的 $pq-\tau b\ge x^2$ 退化为等式），真正目标是 $[t^{2n-5}]R$（GAP-73）。",
"",
"**R1551-E'（$pq-x^2$ 的平方和形式，PROVED）** 取定向关联矩阵 $A$（$n\times m$，$L=AA^{\top}$），记 $d_{K,S}:=\det A[K,S]$（$|K|=|S|=n-2$）。对 $pq$ 与 $x^2$ 各用一次 Binet-Cauchy（$p=\sum_S d_{I,S}^2$、$q=\sum_T d_{J,T}^2$、$x=\sum_S d_{I,S}d_{J,S}$）得 $$pq-x^2=\tfrac12\sum_{S,T}\big(d_{I,S}d_{J,T}-d_{I,T}d_{J,S}\big)^2\ \ge\ 0,$$ 其中和遍历全部 $(n-2)$-子边集对。故 $pq-x^2\ge0$ **无条件成立**（Laplacian PSD 的 Plucker 型平方和形态）；又 $d_{I,S}$ 在 $S$ 为森林时等于 $\pm1$，故 $pq-x^2=\tau b$ 是一个**计数恒等式**（非不等式）：证明须把平方和按森林对 $(S,T)$ 的类型分类、与 $\tau\times\{$BAD 3-森林$\}$ 做符号保持的双射（Chaiken 全-minor + LGV 型）。平方和形态已数值核对 $16/16$（r1551j_sos.py：$C_5,C_6$、$K_4$ 型、随机 $n=6,7$）。",
"",
"**R1551-E''（独立验证，teammate verify-1551；research/r1551_verify.json、research/notes_r1551_verify.md）** 独立实现（不复用 r1531a_Rrec.py）四命题：(P1) 幽灵边恒等式 $N=Z_{10}Z_{01}-Z_{00}Z_{11}$ 在 $1480$ 图零例外，且对照错式（把 $Z_{\rm BAD}$ 换成 $Z_{\neg X\wedge\neg Y}$）在 $873/1480$ 上失败——说明 $Z_{\rm BAD}$ 的 5-划分口径不可化简；(P2) $19623$ 个配置（$n=5$ 全枚举、全部 4-终端子集 $\times$ 3 种配对共 $15360$，$n=6,7$ 随机 $3000$，追加 $m=11,12,13$ 共 $1263$）**$R$ 负系数 $0$**；而未减 $X^2$ 的 $\Delta_{ef}$ 在 $11920$ 个配置上含负系数——$X^2$ 减除是本质的；(P3) 环族闭式 $27$ 类型全过；(P4) 交叉配对 $209$ 类型 $R$ 非负，且 **$X\equiv 0$ 的精确判据 = 循环间隔序列为 $(a,a,b,b)$ 的轮换**（$17$ 类，$n$ 全偶；奇 $n$ 零例；卡片猜的 $g_1=g_3$ 不成立，反例 $n=6$ 间隔 $(1,2,1,2)$ 有 $X\ne0$）。",
"",
"**审稿结论（R1551-E 补充）** （i）顶阶缺口已由「不等式」升格为**恒等式**（R1551-E），GAP-72 相应重写，新增 GAP-73（第一阶）。（ii）硬伤 H-bb 修正：顶阶有矩阵树表示且恒等相消；新增 **H-bd**（$t^{2n-5}$ 及以下无行列式表示，负系数来源未刻画）。（iii）$R$ 的负系数至今零例：$n\le 13$ 随机 $600$ 图 $+$ $19623$ 配置 $+$ 全部硬核族放置 $+$ 环族 $494$ 类型。（iv）下一动作：攻 $[t^{2n-5}]R$——先做 $n=5$..$8$ 全枚举的该阶系数结构统计（是否恒正、能否写成平方和），再找它的矩阵树型替身。",
]
assert all(l.count('$')%2==0 for l in newE), [l for l in newE if l.count('$')%2]
lines[i622+1:i622+1]=newE
i72=find(lambda l:l.startswith('| GAP-72 |'),'gap72')
lines[i72]="| GAP-72 | **顶阶恒等式** $pq-x^2=\tau b$（R1551-E，等价于 $[t^{2n-4}]R\equiv 0$）：$p,q$ 为 Laplacian 主余子式、$x$ 为全-minor 带符号 2-森林计数、$b=[t^{n-3}]Z_{\rm BAD}$、$\tau$ 为生成树数；$766+240$ 图零失配，$pq-x^2$ 的平方和形态已证（PROVED） | OPEN（恒等式待证） | 把平方和按森林对类型分类，与 $\tau\times$BAD 3-森林做符号保持双射（Chaiken 全-minor + LGV）；或对一般 $n$ 用 Plucker 关系做符号验证 |"
lines.insert(i72+1,"| GAP-73 | **第一阶 $[t^{2n-5}]R$**：顶阶恒等相消后这是 $R$ 的第一个真实系数；无已知行列式／全-minor 表示，负系数来源未刻画 | OPEN | 先对 $n=5$..$8$ 全枚举统计该阶（恒正？平方和形态？），再找矩阵树型替身；与 GAP-69 的锐利性联动 |")
ibb=find(lambda l:l.startswith('| **H-bb** |'),'hbb')
lines[ibb]="| **H-bb** | 矩阵树／全-minor 表示只覆盖最高阶，且该阶是**恒等式**而非不等式（R1551-E：$pq-x^2=\tau b$，$[t^{2n-4}]R\equiv 0$）；$t^{2n-5}$ 及以下没有行列式表示（呼应 T16：4-终端划分非行列式对象） | 中低阶只能靠计算或新代数工具；顶阶已作为闭合事实可用 |"
ibc=find(lambda l:l.startswith('| **H-bc** |'),'hbc')
lines.insert(ibc+1,"| **H-bd** | 第一阶 $[t^{2n-5}]R$（GAP-73）结构未知：无行列式表示，也未刻画其可能的负系数来源；旧观测「负系数只在最高两阶」（R1533-A）现应重述为「第一阶」 | 系数级 $R\ge0$ 的下一个真实缺口 |")
i220=find(lambda l:l.startswith('| D-220 |'),'d220')
newD=[
"| D-221 | **[t^{2n-4}]N 的口径**：$[t^{2n-4}]N=pq-\tau b$，且与 $[t^{2n-4}]X^2=x^2$ 相消（R1551-E）；若误把 $pq-x^2$ 当作 $pq-\tau b$ 的对照去检验，会得 $488/766$ 的**假失配** | 顶阶检验一律用 $[t^{2n-4}]N=pq-\tau b=x^2$ 与 $[t^{2n-4}]R=0$ |",
"| D-222 | **平方和形式须用带符号 $\pm1$ 的关联矩阵 minor** $d_{K,S}=\det A[K,S]$；把 $d$ 当无符号森林计数会破坏 Binet-Cauchy 的平方和恒等式 | 写证明／脚本时 $d_{K,S}$ 一律由定向关联矩阵行列式给出 |",
"| D-223 | **独立验证的对照口径**：未减 $X^2$ 的 $\Delta_{ef}$ 在 $19623$ 配置中 $11920$ 个含负系数（与 R1547-B 的负相关假一致），故「$N\ge0$ 就够」的表述必须写成 $R=N-X^2$；交叉配对 $X\equiv 0$ 当且仅当间隔为 $(a,a,b,b)$ 的轮换 | 引用 $R\ge0$ 时不得省略 $X^2$ 减除；$X\equiv 0$ 判据可作结构引理候选 |",
]
assert all(l.count('$')%2==0 for l in newD),[l for l in newD if l.count('$')%2]
lines[i220+1:i220+1]=newD
iD=find(lambda l:l.startswith('| R1551-D |'),'ledd')
newL=["| R1551-E | 顶阶恒等式 $pq-x^2=\tau b$ 推出 $[t^{2n-4}]R\equiv 0$、$\deg R\le 2n-5$，BAD 3-森林闭式 $b=(pq-x^2)/\tau$；平方和形态 $pq-x^2=\tfrac12\sum_{S,T}(d_{I,S}d_{J,T}-d_{I,T}d_{J,S})^2$（PROVED）；$766+240$ 图零失配；独立验证 $19623$ 配置 $R$ 负系数 $0$ | PROVED（平方和）+ 恒等式 COMPUTATIONALLY_VERIFIED｜r1551i_id.py、r1551j_sos.py、r1551_verify.py |"]
assert all(l.count('$')%2==0 for l in newL),[l for l in newL if l.count('$')%2]
lines[iD+1:iD+1]=newL
out='\n'.join(lines)
io.open(P,'w',encoding='utf-8',newline='').write(out)
print('backup',bak)
print('lines',len(lines),'bytes',len(out.encode('utf-8')))
bad=[(i+1,l[:60]) for i,l in enumerate(lines) if l.count('$')%2]
print('dollar_unbalanced',len(bad))
for b in bad[:5]: print(b)

