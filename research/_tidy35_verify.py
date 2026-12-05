
# -*- coding: utf-8 -*-
import io,re
A=io.open('AGENT.md','r',encoding='utf-8',newline='').read().split(chr(10))
for i in [10,34,219]:
    print('AGENT line',i+1,'|',A[i])
print()
D=io.open('随机图去环数.md','r',encoding='utf-8',newline='').read()
L=D.split(chr(10))
print('doc bytes',len(D.encode('utf-8')),'split',len(L),'tabs',D.count(chr(9)),'CR',D.count(chr(13)))
odd=[(i+1,l[:90]) for i,l in enumerate(L) if l.count('$')%2]
print('odd-$ lines',len(odd),odd[:3])
# table col mismatch
bad=0
for i,l in enumerate(L):
    if l.startswith('|'):
        pass
def cols(l): return l.count('|')
# count R ids present
rids=set(re.findall(r'R\d{3,4}-[A-Z]?', D))
print('distinct R-ish tokens',len(rids))
# key sections present
for pat in ['## 附录 A 关键 R 台账','| 里程碑 | 增量（公式 / 数字） | 缺口 |','GAP-60','R1589-A','R1584-A']:
    print(pat[:40], D.count(pat))
