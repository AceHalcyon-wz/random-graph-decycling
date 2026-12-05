# -*- coding: utf-8 -*-
import io, shutil, time
P='随机图去环数.md'
shutil.copy2(P,'logs/backups/随机图去环数.md_pre_r1565_%s.md'%time.strftime('%Y%m%d_%H%M%S'))
lines=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
S=r'''**R1565-A（删-缩递归引擎：把 $R$ 的计算推到 $n\le14$；算法工具，非新定理）**：由 R1542-A 的可加性 $\vec v(G)=\vec v(G-e)+t\,\vec v(G/e)$（对任意边成立，$15$ 个 $Z_\pi$ 分量逐一同式），对**至多一个终端端点**的边递归（两端皆终端时收缩会把两终端并块、$R$ 不可比，故避开），基例为只剩终端-终端边（至多 $3$ 条）的小图，直接 $2^m$ 枚举。带记忆化的状态为（顶点数，排序边集），实现于 research/r1565a_recur.py。**校验**：$15$ 个随机图（$n=5,6,7$，$n-1\le m\le 2n-4$）与权威引擎 r1531a_Rrec.py 的 $R$ 逐系数相等（唯一差异是尾部零的裁剪约定，须先 trim 再比，见 D-234）。**性能**：$n=14$（$m=24$）的硬核图单图秒级，缓存规模 $10^6$ 级；$n=9..14$ 各 $15$ 图共 $90$ 图总耗时约 $32$ s。｜可加性 $+$ 机器校验｜research/r1565a_recur.py
**R1565-B（硬核族大 $n$ 普查：$R\ge_{\rm coeff}0$ 的窗口延伸到 $n\le14$）**：硬核口径（$m=2n-4$、连通、无终端-终端边、每终端度 $\ge1$、**每个非终端顶点度 $\ge3$**），$n=9,10,11,12,13,14$ 各 $15$ 图（共 $90$ 图，随机种子 $20261023$）：$R$ 的**负系数个数恒为 $0$**。此前的窗口止于 $n\le9$（R1544-C/R1551-D），本结果把无负例范围推到 $n=14$（$m=24$），且全部经删-缩引擎独立计算（不复用 $2^m$ 引擎）。｜计算验证｜research/r1565b_hard.py、research/r1565b_hardcore.json
**R1565-C（$\Delta$ 的最高非零系数的符号：$108$ 图全正 $+$ 战略警示）**：对 $\Delta=N=Z_{\neg X}Z_{\neg Y}-Z\,Z_{\rm BAD}$ 计算 $t$-展开的**最高非零系数**：$108$ 个样本（$C_4..C_{12}$、$K_4,K_5,K_6$、$n=5..12$ 随机稀疏图）中 $73$ 例非平凡且最高非零系数**全为正**，$35$ 例 $\Delta\equiv0$（vacuous）。故 $\Delta(t)>0$ 对充分大的 $t$ 成立（大 $t$ 正性）。**战略警示（须写入残余清单）**：大 $t$ 正性**不能**推出固定物理点 $t=e^{\beta^*}$ 处的正性——最高项与次项的比值随图变化，阈值可能图依赖地远离常数；$(L)$ 要求的是**固定常数 $t\gg1$** 处的逐图上界，故近 UST / $1/t$ 展开路线单独不足（与 §4.5 候选 (iv) 配套使用时仍缺系数全非负这一环）。｜计算验证 $+$ 范围声明｜research/r1565c_lead.py
**R1565-D（顶系数恒等式的成立条件；细化式勘误）**：$[t^{2n-4}]\Delta=x^2$（$x=[t^{n-2}]X$）**不是无条件恒等式**：它需要 $\deg Z_{\neg X}=\deg Z_{\neg Y}=n-2$、$\deg Z=n-1$、$\deg Z_{\rm BAD}=n-3$ 同时成立（图连通、两个终端对均满阶、BAD 层满阶）。实测 $39$ 个 $x\ne0$ 样本中 $34$ 例成立、$5$ 例因度数缺失（图不连通或层未满）失败；$x=0$ 且 $\Delta\not\equiv0$ 的 $7$ 例其最高非零系数仍在更低阶且为正。**故 GAP-72 的顶阶恒等式（$pq-x^2=\tau b$ 与 R1555-A 的 Gram 形态）必须附条件陈述**，否则在稀疏/不连通图上不成立。｜计算验证｜research/r1565d_top.py'''.replace('|A|',r'$|A|$')
idx=None
for i,l in enumerate(lines):
    if l.startswith('**审稿结论（R1562/R1563 里程碑'):
        idx=i; break
assert idx is not None
lines[idx:idx]=S.split('\n')
rows=[r'| R1565-A | 删-缩递归引擎（R1542-A 可加性 $+$ 记忆化；避开两端皆终端的边），$n\le14$ 单图秒级；$15$ 图与权威引擎逐系数一致 | 工具/算法 ｜ research/r1565a_recur.py |',
 r'| R1565-B | 硬核族大 $n$ 普查：$n=9..14$ 各 $15$ 图（共 $90$）$R$ 负系数 $0$ $\Longrightarrow$ $R\ge_{\rm coeff}0$ 窗口推到 $n\le14$ | 计算验证 ｜ research/r1565b_hard.py |',
 r'| R1565-C | $\Delta$ 最高非零系数全正（$108$ 图：$73$ 非平凡 $+$ $35$ vacuous）$\Longrightarrow$ 大 $t$ 正性；**但固定物理点正性不能由此推出**（阈值图依赖） | 计算验证 $+$ 范围声明 ｜ research/r1565c_lead.py |',
 r'| R1565-D | 顶系数恒等式 $[t^{2n-4}]\Delta=x^2$ 的成立条件：需 $\deg Z_{\neg X}=\deg Z_{\neg Y}=n-2$、$\deg Z=n-1$、$\deg Z_{\rm BAD}=n-3$；$39$ 个 $x\ne0$ 样本中 $34$ 成立、$5$ 因度数缺失失败 | 计算验证 ｜ research/r1565d_top.py |']
j=None
for i,l in enumerate(lines):
    if l.startswith('| R1564-B |'):
        j=i; break
assert j is not None
lines[j+1:j+1]=rows
hb=r'| **H-bh** | $R/\Delta$ 侧的正性证据窗口已到 $n\le14$（$90$ 硬核图零负系数），但**大 $t$ 正性 $\ne$ 固定物理点正性**（R1565-C）；$(L)$ 要的是固定常数 $t=e^{\beta^*}$ 的逐图上界 | 近 UST / $1/t$ 展开路线单独不足以闭合 $(L)$；必须补系数全非负或另走熵/剖面路线 |'
k=None
for i,l in enumerate(lines):
    if l.startswith('| **H-bg** |'):
        k=i; break
assert k is not None
lines[k+1:k+1]=[hb]
d=[r'| D-234 | 删-缩引擎与 $2^m$ 引擎的 $R$ 比较前必须 **trim 尾部零**（$2^m$ 引擎保留 $[0]$ 尾或末位 $0$），否则每条都失配 | 比较前统一 trim |',
 r'| D-235 | $[t^{2n-4}]\Delta=x^2$ 与 $pq-x^2=\tau b$ 是**满阶层**命题：需 $\deg Z_{\neg X}=\deg Z_{\neg Y}=n-2$、$\deg Z=n-1$、$\deg Z_{\rm BAD}=n-3$；稀疏/不连通图上失效（$5/39$） | 引用前先验度数满阶 |']
m=None
for i,l in enumerate(lines):
    if l.startswith('| D-233 |'):
        m=i; break
assert m is not None
lines[m+1:m+1]=d
s='\n'.join(lines)
io.open(P,'w',encoding='utf-8',newline='').write(s)
print('lines',len(lines),'bytes',len(s.encode()))
print('tabs',sum(1 for l in lines if chr(9) in l),'cr',sum(1 for l in lines if chr(13) in l),'oddDollar',sum(1 for l in lines if l.count('$')%2))
print('checks',s.count('R1565-A'),s.count('R1565-D'),s.count('H-bh'),s.count('D-235'))

