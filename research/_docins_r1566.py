# -*- coding: utf-8 -*-
import io, shutil, time
P='随机图去环数.md'
shutil.copy2(P,'logs/backups/随机图去环数.md_pre_r1566_%s.md'%time.strftime('%Y%m%d_%H%M%S'))
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
S=r'''**R1566-A（no-go：下转移二部图的"逐分支平衡"不成立）**：边界 $m=2n-4$ 上取正确方向的下转移（负类染色 $c(A)=2$ 时把一条 $A$ 边移入 $B$，得 $B+e$ 为树、$A-e$ 三终端分离，落 $(S,I)$），构成二部图 $\Gamma_{\rm down}$（左=负类有序染色，右=$(S,I)$ 有序染色）。对 $30$ 个随机边界图（$n=5,6,7$；$m=2n-4$；无终端-终端边；连通）逐个建图：**每个图都满足 $\#L=\#R$（即 $\Delta=0$，与 R1503-A 一致）**，但**连通分支层面不逐块平衡**——$30$ 图中 $86$ 个连通分支两侧数不等（$n=7$ 单图可达 $8/20$ 或 $12/21$ 不平衡分支）。对照：$n=5$ 的多数图分支均为 $1:1$（$\Gamma_{\rm down}$ 是完美匹配的并），$n$ 增大后失衡分支迅速出现。**结论**：$\Delta\equiv0$ 不能由"同一转移机制在分支内配对"证明；任何双射必须跨转移分支（全局/多步/换色），这与 R1564-B（单边匹配失败 19/25）与 R1517-B（翻转匹配失败 102/240）共同把"局部单边双射"路线判死。｜计算验证 no-go｜research/r1566a_comp.py'''.replace('|A|',r'$|A|$')
i=None
for k,l in enumerate(L):
    if l.startswith('**审稿结论（R1562/R1563 里程碑'):
        i=k; break
assert i is not None
L[i:i]=S.split('\n')
row=r'| R1566-A | 下转移二部图（正确方向：负类移 $A$ 边入 $B$）在 $30$ 个边界图上 $\#L=\#R$ 但**分支不逐块平衡**（$86$ 个失衡分支）$\Longrightarrow$ 逐分支配对路线判死，双射须跨分支 | 计算验证 no-go ｜ research/r1566a_comp.py |'
j=None
for k,l in enumerate(L):
    if l.startswith('| R1565-D |'):
        j=k; break
assert j is not None
L[j+1:j+1]=[row]
d=r'| D-236 | 边界 $m=2n-4$ 的下转移方向易搞反：$(S,I)$ 染色中 $B$ 是生成树，$B+e$ 必成环，**不能**从 $(S,I)$ 下转移；正确方向是负类（$c(A)=2$）把 $A$ 边移入 $B$ | 写码前先查 $c(A),c(B)$ |'
m=None
for k,l in enumerate(L):
    if l.startswith('| D-235 |'):
        m=k; break
assert m is not None
L[m+1:m+1]=[d]
s='\n'.join(L)
io.open(P,'w',encoding='utf-8',newline='').write(s)
print('lines',len(L),'bytes',len(s.encode()),'tabs',sum(1 for l in L if chr(9) in l),'cr',sum(1 for l in L if chr(13) in l),'oddDollar',sum(1 for l in L if l.count('$')%2))
print('checks',s.count('R1566-A'),s.count('D-236'))

