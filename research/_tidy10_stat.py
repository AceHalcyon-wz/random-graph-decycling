
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
s=io.open(P,'r',encoding='utf-8',newline='').read()
L=s.split(chr(10))
print('bytes',len(s.encode('utf-8')),'split',len(L))
def sec_bounds():
    hs=[(i,l) for i,l in enumerate(L) if l.startswith('## ')]
    return hs
hs=sec_bounds()
for k,(i,l) in enumerate(hs):
    j=hs[k+1][0] if k+1<len(hs) else len(L)
    b=len(chr(10).join(L[i:j]).encode('utf-8'))
    print('SEC %-42s line %5d bytes %7d lines %4d'%(l[:42],i+1,b,j-i))
# appendix A ledger rows
a=next(i for i,l in enumerate(L) if l.startswith('## 附录 A'))
b=next(i for i,l in enumerate(L) if l.startswith('## 附录 B'))
rows=[l for l in L[a:b] if l.startswith('| R')]
print('ledger rows',len(rows),'bytes',len(('x').join(rows).encode('utf-8')))
import collections
print('sample:',rows[0][:200]);print('sample:',rows[-1][:200])
# appendix B verbosity
c=next(i for i,l in enumerate(L) if l.startswith('## 附录 C'))
rowsB=[l for l in L[b:c] if l.startswith('| D-')]
lens=sorted(((len(r),i) for i,r in enumerate(rowsB)),reverse=True)
print('B rows',len(rowsB),'bytes',len(('x').join(rowsB).encode('utf-8')),'max',lens[:3],'over200',sum(1 for n,_ in lens if n>200),'over120',sum(1 for n,_ in lens if n>120))
