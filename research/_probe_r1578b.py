
import io
p='随机图去环数.md'
L=io.open(p,'r',encoding='utf-8',newline='').read().split('\n')
for i in [1330,1336,1337,1338,1339,1340,1341,1342,1343,1680,1681,1906,2049]:
    l=L[i-1]
    print('=== line',i,'len',len(l))
    print(l[-420:] if len(l)>420 else l)
print()
print('--- lines containing R1576 in index ---')
for i,l in enumerate(L):
    if 'R1190' in l and 'R15' in l: print(i+1, l[:300])
print('--- GAP-60 tail / endswith bar ---')
print(repr(L[1377][-160:]))
print('--- ledger tail ---')
for i in range(1890,1902): print(i+1, L[i-1][:120])
print('--- appB tail ---')
for i in range(2046,2053): print(i+1, L[i-1][:110])
