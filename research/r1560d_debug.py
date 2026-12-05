# -*- coding: utf-8 -*-
import sys
sys.path.insert(0,'research')
from r1560c_bijection2 import label, forest, typeof, phi, eta
from collections import Counter

n=5; E=[(0,1),(1,2),(2,3),(3,4),(4,0),(0,2)]
m=len(E); full=(1<<m)-1
g,a,b=0,1,2
SIs=[]; tg={}
for mask in range(1<<m):
    if not forest(n,E,mask): continue
    if not forest(n,E,full^mask): continue
    tA=typeof(label(n,E,mask),g,a,b); tB=typeof(label(n,E,full^mask),g,a,b)
    if (tA,tB)==("S","I"): SIs.append(mask)
    elif (tA,tB) in (("T1","T2"),("P","T1"),("P","T2")): tg[mask]=(tA,tB)
print("SI",len(SIs),"target",len(tg))
img={}; prob=[]
for mask in SIs:
    A=mask; B=full^mask
    r=phi(n,E,A,B,g,a,b)
    if r is None: prob.append(("None",A,bin(A))); continue
    A2,B2,tA2,tB2=r
    if A2 in img: prob.append(("dup",A,bin(A),bin(A2)))
    img[A2]=(mask,(tA2,tB2))
    if (tA2,tB2) not in (("T1","T2"),("P","T1"),("P","T2")):
        prob.append(("badtype",A,bin(A),(tA2,tB2),bin(A2)))
print("problems",len(prob))
for p in prob[:8]: print("  ",p)
# show block structure of one problematic SI coloring
for p in prob[:2]:
    A=p[1] if p[0]!="None" else None
    if A is None: continue
    LA=label(n,E,A); print("A edges",[E[i] for i in range(m) if A>>i&1],"blocks",LA)
    B=full^A; print("B edges",[E[i] for i in range(m) if B>>i&1])
# check unique-target-flip alternative: for each SI, list cross-block flips and their types
from collections import Counter as Ct
cnt=Ct()
for mask in SIs:
    A=mask; B=full^mask; LA=label(n,E,A)
    outs=[]
    for i in range(m):
        if B>>i&1:
            u,v=E[i]
            if LA[u]==LA[v]: continue
            A2=A|(1<<i); B2=B&~(1<<i)
            outs.append(((typeof(label(n,E,A2),g,a,b),typeof(label(n,E,B2),g,a,b)),i))
    targets=[o for o in outs if o[0] in (("T1","T2"),("P","T1"),("P","T2"))]
    cnt[(len(outs),len(targets))]+=1
print("(#crossflips,#targetflips) distribution:",dict(cnt))
print("targets set == images?",set(img)==set(tg)," extra",len(set(img)-set(tg)),"missing",len(set(tg)-set(img)))

