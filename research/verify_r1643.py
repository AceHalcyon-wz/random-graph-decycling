import re,sys
sys.stdout.reconfigure(encoding='utf-8')
p=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
b=open(p,'rb').read()
L=b.split(b'\n')
T=[l.decode('utf-8') for l in L]
print('bytes=%d lines=%d CR=%d'%(len(b),len(L),b.count(b'\r')))
# R titles
ids=[]
for i,t in enumerate(T):
    m=re.match(r'^\*\*(R\d+)（',t)
    if m: ids.append((i+1,m.group(1)))
print('R-body titles:',len(ids),'unique',len(set(x[1] for x in ids)),'max',max(int(x[1][1:]) for x in ids))
print('last 4:',ids[-4:])
from collections import Counter
c=Counter(x[1] for x in ids)
print('dups:',[k for k,v in c.items() if v>1])
# R1643 occurrences
occ=[i+1 for i,t in enumerate(T) if 'R1643' in t]
print('R1643 lines:',occ)
# body/ledger/appendix checks
ib=[i for i,t in enumerate(T) if t.startswith('**R1643（')]
il=[i for i,t in enumerate(T) if t.startswith('| R1643 | (A4)')]
ia=[i for i,t in enumerate(T) if t.startswith('| R1643 | 见正文')]
print('body idx(1based)',[x+1 for x in ib],'ledger',[x+1 for x in il],'appendix',[x+1 for x in ia])
for nm,ii in (('body',ib),('ledger',il),('appendix',ia)):
    for x in ii:
        t=T[x]
        print('  %s len=%d pipes=%d $=%d ctrl=%d'%(nm,len(t),t.count('|'),t.count('$'),sum(1 for ch in t if ord(ch)<32)))
# hardstep line
ih=[i for i,t in enumerate(T) if t.startswith('- **剩余硬步**')]
print('hardstep idx',[x+1 for x in ih],'len',[len(T[x]) for x in ih])
print('append tail:',T[ih[0]][-160:])
print('@@ residual:',sum(t.count('@@') for t in T),' @TOKEN@:',len(re.findall(r'@[A-Z0-9_]+@',' '.join(T))))
# neighbors
i0=ib[0]
print('prev line head:',T[i0-1][:60])
print('next line head:',T[i0+1][:60])
