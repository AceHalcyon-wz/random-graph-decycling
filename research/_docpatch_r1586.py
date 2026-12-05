
# -*- coding: utf-8 -*-
import io, shutil, time
P='随机图去环数.md'
shutil.copy2(P,'logs/backups/随机图去环数.md_pre_r1586_%s.md'%time.strftime('%Y%m%d_%H%M%S'))
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
hit=[i for i,l in enumerate(L) if l.startswith('**R1580-C（形状定理')]
print('hit',hit)
if not hit:
    hit=[i for i,l in enumerate(L) if 'R1580-C' in l and l.startswith('**R1580')]
    print('hit2',hit)
assert len(hit)==1, hit
i=hit[0]
add=('（**R1586-A 基例扩充（多重图）**：脚本 research/r1586a_multibase.py 以同一有序 sgn 口径穷尽 $n=4$ 的**全部 $90$ 个多重图**（$m=4$、多重度 $\\le2$）与 $n=5$ 的**全部 $2850$ 个多重图**（$m=6$、多重度 $\\le2$），并抽 $n=6,m=8$ 多重图 $300$ 个：$u+v=0$ **零反例** $\\Longrightarrow$ 形状定理的基例族从简单图扩到多重图，"平行边"并非隐藏反例源。）')
L[i]=L[i]+add
s='\n'.join(L)
io.open(P,'w',encoding='utf-8',newline='').write(s)
print('bytes',len(s.encode('utf-8')),'split',len(L))
print('odd-$',[k+1 for k,l in enumerate(L) if l.count('$')%2==1])
h=io.open('research/HANDOFF.md','r',encoding='utf-8').read()
old='基例 $n=3,4$ 穷尽齐备'
if old in h:
    h=h.replace(old,'基例 $n=3,4$ 穷尽齐备（$n=4$ 含全部 90 个多重图、$n=5$ 全部 2850 个多重图均零反例，见 R1586-A）')
    io.open('research/HANDOFF.md','w',encoding='utf-8',newline='').write(h)
    print('handoff updated')
else:
    print('handoff pattern missing; contains R1580-C:', 'R1580-C' in h)
