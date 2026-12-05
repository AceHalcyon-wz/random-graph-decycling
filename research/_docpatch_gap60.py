# -*- coding: utf-8 -*-
import io, shutil, time
P='随机图去环数.md'
shutil.copy2(P,'logs/backups/随机图去环数.md_pre_gap60_%s.md'%time.strftime('%Y%m%d_%H%M%S'))
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
tgt=None
for i,l in enumerate(L):
    if l.startswith('| **GAP-60**'):
        tgt=i; break
assert tgt is not None
row=L[tgt].rstrip()
assert row.endswith('|')
add=' **R1566-A**：下转移二部图在 $30$ 个边界图上 $\#L=\#R$ 但 $86$ 个分支失衡 $\Longrightarrow$ 逐分支配对路线判死（双射须跨分支）。 **R1565-C**：$\Delta$ 的最高非零系数全正（大 $t$ 正性成立），但**固定物理点**正性不能由此推出（阈值图依赖）。 '
L[tgt]=row[:-1].rstrip()+add+'|'
s='\n'.join(L)
io.open(P,'w',encoding='utf-8',newline='').write(s)
print('lines',len(L),'bytes',len(s.encode()),'oddDollar',sum(1 for l in L if l.count('$')%2),'ok','R1566-A' in L[tgt])

