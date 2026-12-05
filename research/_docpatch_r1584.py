
# -*- coding: utf-8 -*-
import io, shutil, time
P='随机图去环数.md'
shutil.copy2(P,'logs/backups/随机图去环数.md_pre_r1584_%s.md'%time.strftime('%Y%m%d_%H%M%S'))
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
hit=[i for i,l in enumerate(L) if l.startswith('**R1580-A（非终端顶点分裂恒等式')]
assert len(hit)==1, hit
i=hit[0]
add='（**R1584-A 补门**：分裂恒等式在 d=5,6 上亦逐项通过，n=8 随机 6/6，含 d=5 与 d=6 各 3 图，脚本 research/r1584a_split56.py；故该恒等式 d 全域只有 d-2 条虚拟边的记账要求。）'
L[i]=L[i]+add
s='\n'.join(L)
io.open(P,'w',encoding='utf-8',newline='').write(s)
print('bytes',len(s.encode('utf-8')),'split',len(L))
print('odd-$',[k+1 for k,l in enumerate(L) if l.count('$')%2==1])
print('tabs',sum(1 for l in L if '\t' in l),'CR',sum(1 for l in L if '\r' in l))
# update HANDOFF
h=io.open('research/HANDOFF.md','r',encoding='utf-8').read()
h=h.replace('- $d\\ge4$：分裂恒等式（虚拟边 $d-2$ 条 ⟹ 水平恒 4；$d=4$ 门 12/12）。',
            '- $d\\ge4$：分裂恒等式（虚拟边 $d-2$ 条 ⟹ 水平恒 4；$d=4$ 门 12/12，$d=5,6$ 门 6/6，见 R1584-A 补门）。')
io.open('research/HANDOFF.md','w',encoding='utf-8',newline='').write(h)
print('handoff updated:', 'R1584-A' in h)
