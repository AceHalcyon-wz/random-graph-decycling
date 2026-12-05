
import io
p='随机图去环数.md'
L=io.open(p,'r',encoding='utf-8',newline='').read().split('\n')
hits=[i for i,l in enumerate(L) if l.startswith('| **GAP-60**')]
print('GAP-60 at', [h+1 for h in hits])
if hits: print('TAIL:', L[hits[0]][-460:])
hits2=[i for i,l in enumerate(L) if l.startswith('**R1576-B（')]
print('R1576-B line at', [h+1 for h in hits2])
if hits2: print('TAIL:', L[hits2[0]][-330:])
print()
print('line 1338/1339/1340 starts:')
for i in [1336,1337,1338,1339,1340,1341]:
    print(i, repr(L[i-1][:110]))
