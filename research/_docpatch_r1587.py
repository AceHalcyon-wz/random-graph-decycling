
# -*- coding: utf-8 -*-
import io, shutil, time
P='随机图去环数.md'
shutil.copy2(P,'logs/backups/随机图去环数.md_pre_r1587_%s.md'%time.strftime('%Y%m%d_%H%M%S'))
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
hit=[i for i,l in enumerate(L) if l.startswith('**R1580-C（形状定理')]
assert len(hit)==1, hit
i=hit[0]
add=('（**R1587-A 穷尽基例**：脚本 research/r1587a_exh6.py 对 $n=6,m=8$ 的**全部 $\\binom{15}{8}=6435$ 个简单图**逐图算有序 sgn 口径的 $(u,v)$：$u+v=0$ **零反例**，其中 $3981$ 个图 $S_{\\rm both}\\not\\equiv0$（非平凡验证），故形状定理在 $n=6$ 层是穷尽成立的。）')
L[i]=L[i]+add
s='\n'.join(L)
io.open(P,'w',encoding='utf-8',newline='').write(s)
print('bytes',len(s.encode('utf-8')),'split',len(L))
print('odd-$',[k+1 for k,l in enumerate(L) if l.count('$')%2==1])
h=io.open('research/HANDOFF.md','r',encoding='utf-8').read()
lines=h.split('\n')
done=False
for j,l in enumerate(lines):
    if 'R1586-A' in l or ('基例' in l and 'n=3' in l):
        lines[j]=l+'；**R1587-A**：$n=6,m=8$ 全部 6435 图穷尽零反例（3981 个非平凡）。'
        done=True; break
h2='\n'.join(lines)
io.open('research/HANDOFF.md','w',encoding='utf-8',newline='').write(h2)
print('handoff patched',done)
if not done:
    for j,l in enumerate(h2.split('\n')[:40]):
        if '基例' in l: print(j+1,l[:120])
