# -*- coding: utf-8 -*-
# R1699: exact pf count for (d,n)=(4,12), k=8 via H-enumeration on 8 vertices + 0-1 matrix DP
import sys, itertools, json, time
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
t0=time.time()
k=8; d=4; n=12; R=n-k   # 4 rows
edges=[(i,j) for i in range(k) for j in range(i+1,k)]
E=len(edges)
assert E==28
B=6
pow6=[B**a for a in range(k)]
NCODE=sum(4*pow6[a] for a in range(k))   # 4*(6^8-1)/5
def enc_deg(deg):
    s=0
    for a in range(k): s+=deg[a]*pow6[a]
    return s
NH={}
Wsum=0.0
import math
invfact=[math.factorial(x) for x in range(6)]
tot=0; good=0
for comb in itertools.combinations(range(E),8):
    tot+=1
    deg=[0]*k; parent=list(range(k))
    def find(x):
        while parent[x]!=x:
            parent[x]=parent[parent[x]]; x=parent[x]
        return x
    ok=True
    for ei in comb:
        u,v=edges[ei]
        deg[u]+=1; deg[v]+=1
        if deg[u]>d or deg[v]>d: ok=False; break
        ru,rv=find(u),find(v)
        if ru!=rv: parent[ru]=rv
    if not ok: continue
    # component edge counts
    ec={}
    for ei in comb:
        u,v=edges[ei]
        r=find(u); ec[r]=ec.get(r,0)+1
    vc={}
    for a in range(k):
        r=find(a); vc[r]=vc.get(r,0)+1
    if any(ec[r]!=vc[r] for r in ec): continue
    good+=1
    code=enc_deg(deg)
    NH[code]=NH.get(code,0)+1
    w=1.0
    for a in range(k): w*=1.0/invfact[d-deg[a]] if False else 1.0
print('H enumeration: total 8-subsets',tot,'unicyclic H',good,'distinct deg vecs',len(NH),'secs %.1f'%(time.time()-t0))
# weighted W via factorial weights
Wm=0.0
for code,c in NH.items():
    deg=[(code//pow6[a])%B for a in range(k)]
    w=1.0
    for a in range(k): w/= math.factorial(d-deg[a])
    Wm+=c*w
print('W_direct = sum_H prod 1/(d-deg)! =',repr(Wm))
# 0-1 matrix DP: 4 rows, each a 4-subset of 8 columns
codes=[sum(pow6[c] for c in S) for S in itertools.combinations(range(k),4)]
assert len(codes)==70
size=B**k
dense=np.zeros(size,dtype=np.int64); dense[0]=1
for r in range(R):
    nz=np.nonzero(dense)[0]; c=dense[nz]
    nd=np.zeros(size,dtype=np.int64)
    for code in codes:
        nd[nz+code]+=c
    dense=nd
nz=np.nonzero(dense)[0]
print('matrix DP states',len(nz),'secs %.1f'%(time.time()-t0))
S=0
for s in nz:
    h=NCODE-int(s)
    c=NH.get(h,0)
    if c: S+=int(dense[s])*c
print('S = sum_H #M(d;r(H)) =',S)
for G,name in [(480413959044,'OEIS480e9')]:
    EX=495*S/G
    print(name,'G=',G,'EX=%.6f'%EX)
res={'n':n,'d':d,'k':k,'H_total':good,'deg_vectors':len(NH),'W_direct':Wm,'S':S,
     'mat_states':int(len(nz)),'EX_if_G_480413959044':495*S/480413959044.0}
json.dump(res,open('logs/r2087_d12.json','w'),indent=1)
print('secs %.1f'%(time.time()-t0))
