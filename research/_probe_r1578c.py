
import io
p='随机图去环数.md'
L=io.open(p,'r',encoding='utf-8',newline='').read().split('\n')
print('odd-$ line 1369:', L[1368][:200])
print()
for i in [1339,1340,1355,1378,1691,2062,2066]:
    print('---',i, L[i-1][:150], '...TAIL:', L[i-1][-120:])
print()
for i in [1907,1908,1909]:
    print(i, L[i-1][:150])
print()
print('A.5 lines:')
for i,l in enumerate(L):
    if 'R1531–R1578' in l or 'R1190–R1578' in l: print(i+1, l[:150])
