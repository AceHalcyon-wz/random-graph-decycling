# -*- coding: utf-8 -*-
import io,sys
sys.stdout.reconfigure(encoding='utf-8')
p=r"D:/Users/15272/Desktop/AI4MATH/随机图去环数.md"
s=io.open(p,'r',encoding='utf-8',newline='').read()
L=s.split("\n")
print("lines",len(L),"bytes",len(s.encode('utf-8')))
def show(pat,before=0,after=0):
    for i,l in enumerate(L):
        if pat in l:
            print("---",pat,"@",i+1)
            for j in range(max(0,i-before),min(len(L),i+after+1)):
                print(j+1,":",L[j][:300])
            break
show("R1541-F",0,14)
show("R1541-A",0,4)
show("H-aj",0,2)
show("GAP-65",0,2)
show("D-195",0,2)
show("R1541 ",2,2)
