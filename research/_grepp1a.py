
import sys,re
sys.stdout.reconfigure(encoding='utf-8')
raw=open('随机图去环数.md','rb').read()
L=raw.split(b'\n')
pats=['P1a','### 8.5','## 8','剩余硬步','## 9','### 9.5']
for pat in pats:
    p=pat.encode('utf-8')
    hits=[(i+1) for i,l in enumerate(L) if p in l]
    print(repr(pat),'->',hits[:12],'count',len(hits))
for i in (1,2,3,60,80,99,100):
    print(i, L[i-1].decode('utf-8')[:200])
