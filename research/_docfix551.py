# -*- coding: utf-8 -*-
import io,sys
sys.stdout.reconfigure(encoding='utf-8')
P=r"D:/Users/15272/Desktop/AI4MATH/随机图去环数.md"
s=io.open(P,'r',encoding='utf-8',newline='').read()
old="非终端端点终端邻居数 $\\max$/\\min$ $10$/$4$"
assert s.count(old)==1, s.count(old)
s=s.replace(old,"非终端端点终端邻居数（$\\max$ $10$、$\\min$ $4$）")
io.open(P,'w',encoding='utf-8',newline='').write(s)
L=s.split("\n")
bad=[(i+1,l[:60]) for i,l in enumerate(L) if l.count("$")%2!=0]
print("lines",len(L),"bytes",len(s.encode('utf-8')),"odd-$ lines",len(bad))
print(bad)
print("R1542 block present:", sum(1 for l in L if l.startswith("**R1542")))
