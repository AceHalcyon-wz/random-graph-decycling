
# -*- coding: utf-8 -*-
import io, shutil, time
P='随机图去环数.md'
shutil.copy2(P,'logs/backups/随机图去环数.md_pre_r1588_%s.md'%time.strftime('%Y%m%d_%H%M%S'))
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
hit=[i for i,l in enumerate(L) if l.startswith('**R1580-B')]
assert len(hit)==1, hit
i=hit[0]
add=('（**R1588-A 残差类度记账 $+$ 完整分类**：残差类要求每非终端 $\\deg\\ge4$，故非终端度和 $\\ge4(n-3)$，而 $\\sum_v\\deg=2m=4n-8$ 给出终端度和 $\\le4$；又非终端内部最多提供 $2\\binom{n-3}{2}=(n-3)(n-4)$ 个端，需外部端 $\\ge(n-3)(8-n)$。'
     '于是 $n=5$ 需 $6>4$、$n=6$ 需 $6>4$ $\\Longrightarrow$ **残差类在 $n=5,6$ 为空**（脚本 research/r1588a_residualcount.py 穷尽 $\\binom{{10}}{{6}}=210$、$\\binom{{15}}{{8}}=6435$ 图实测 $0$ 个）；$n=7$ 时需外部端恰 $4$ 且全部界取等 $\\Longrightarrow$ 非终端四点必为 $K_4$ 且每点恰 $1$ 条外接边、终端度型恰 $(2,1,1)$，共 $\\frac{{4!}}{{2!}}=12$ 个图（脚本 research/r1588b_res7.py：**12/12 满足形状 $u=-v$、且 12/12 的 $S_{\\rm both}\\not\\equiv0$**）。由 R1580-B 阶梯 $+$ R1587-A（$n=6$ 穷尽）$+$ 这 12 图 $\\Longrightarrow$ **形状定理在 $n\\le7$ 已闭合**，瓶颈从 $n=7$ 起、且 $n\\ge8$ 时外部端约束消失（残差类=非终端度 $\\ge4$ 的一般族）。）')
L[i]=L[i]+add
s='\n'.join(L)
io.open(P,'w',encoding='utf-8',newline='').write(s)
print('bytes',len(s.encode('utf-8')),'split',len(L))
print('odd-$',[k+1 for k,l in enumerate(L) if l.count('$')%2==1])
h=io.open('research/HANDOFF.md','r',encoding='utf-8').read()
lines=h.split('\n'); done=False
for j,l in enumerate(lines):
    if l.startswith('## 2. 当前战线'):
        lines.insert(j+1,'- **进展（R1588-A，第 18 轮）**：残差类度记账 + 完整分类 ⟹ 残差类在 $n=5,6$ 为空、$n=7$ 恰为 $K_4+$满匹配到度型 $(2,1,1)$ 终端的 **12 个图**（全满足形状）；由 R1580-B 阶梯 $+$ R1587-A（$n=6$ 穷尽）$+$ 这 12 图，**形状定理 $n\\le7$ 已闭合**，瓶颈自 $n\\ge8$ 起。脚本 research/r1588a_residualcount.py、r1588b_res7.py。')
        done=True; break
io.open('research/HANDOFF.md','w',encoding='utf-8',newline='').write('\n'.join(lines))
print('handoff',done)
