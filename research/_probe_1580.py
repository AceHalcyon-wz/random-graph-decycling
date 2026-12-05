
import io
p='随机图去环数.md'
s=io.open(p,'r',encoding='utf-8',newline='').read()
L=s.split('\n')
print('lines(split)',len(L),'bytes',len(s.encode('utf-8')))
keys=['审稿结论（R1578','| **GAP-60**','| R1578-C |','| **H-br** |','| D-261 |','R1531–R1578','R1190–R1578','审稿结论（R1576','### 9.5','| R1578-A |']
for k in keys:
    hits=[i+1 for i,l in enumerate(L) if l.startswith(k)]
    print(repr(k),'->',hits[:6])
print('last ledger rows:')
for i in range(len(L)-1,max(len(L)-400,0),-1):
    if L[i].startswith('| R15') or L[i].startswith('| D-26') or L[i].startswith('| **H-'):
        print(' line',i+1,':',L[i][:100])
    if i<len(L)-120: break
