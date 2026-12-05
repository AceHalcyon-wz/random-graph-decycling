# -*- coding: utf-8 -*-
import io,sys
sys.stdout.reconfigure(encoding='utf-8')
p=r"D:/Users/15272/Desktop/AI4MATH/随机图去环数.md"
L=io.open(p,'r',encoding='utf-8',newline='').read().split("\n")
def dump(a,b):
    for i in range(a-1,b):
        print(i+1,"|",L[i])
for rng in [(504,516),(530,536)]:
    print("=== dump",rng); dump(*rng)
# find ledger last rows and GAP-64 row, A.5 index, H rows
for pat in ("| GAP-64 |","| GAP-67 |","A.5","R1531–R1541","R1531-R1541"):
    for i,l in enumerate(L):
        if pat in l:
            print("--- pat",pat,"@",i+1,":",l[:600]); break
print("=== ledger tail")
for i in range(len(L)-1,0,-1):
    if L[i].startswith("| R15") or L[i].startswith("| R154"):
        print(i+1,"|",L[i][:200])
        if i>len(L)-40: pass
        break
# print 10 lines before/after that
