# -*- coding: utf-8 -*-
import io,sys,glob
sys.stdout.reconfigure(encoding='utf-8')
P=r"D:/Users/15272/Desktop/AI4MATH/随机图去环数.md"
L=io.open(P,'r',encoding='utf-8',newline='').read().split("\n")
print("551:",L[550])
print("1167:",L[1166][:400])
b=sorted(glob.glob(r"D:/Users/15272/Desktop/AI4MATH/logs/backups/随机图去环数.md_pre_r1542_*.md"))[-1]
LB=io.open(b,'r',encoding='utf-8',newline='').read().split("\n")
n=sum(1 for l in LB if l.count("$")%2!=0)
print("backup",b,"lines",len(LB),"odd-$ lines",n)
for i,l in enumerate(LB,1):
    if l.count("$")%2!=0: print("  backup odd:",i,l[:160])
