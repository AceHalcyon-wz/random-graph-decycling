# -*- coding: utf-8 -*-
import io,sys
sys.stdout.reconfigure(encoding='utf-8')
p=r"D:/Users/15272/Desktop/AI4MATH/随机图去环数.md"
L=io.open(p,'r',encoding='utf-8',newline='').read().split("\n")
def dump(a,b):
    for i in range(a-1,min(b,len(L))):
        print(i+1,"|",L[i][:700])
print("=== ledger 1570-1592"); dump(1570,1592)
print("=== H 1424-1434"); dump(1424,1434)
print("=== D 1660-1676"); dump(1660,1676)
print("=== GAP 1316-1326"); dump(1316,1326)
print("=== A5 1586-1600"); dump(1586,1600)
