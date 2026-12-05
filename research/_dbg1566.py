# -*- coding: utf-8 -*-
import sys, random
sys.path.insert(0,'research')
import importlib.util
spec=importlib.util.spec_from_file_location("cmp","research/r1566a_comp.py")
# avoid running its main: re-implement minimal by reading source and exec without tail main
src=open('research/r1566a_comp.py',encoding='utf-8').read()
src=src.split("rng=random.Random")[0]
g={}
exec(compile(src,'lib','exec'),g)
forest=g['forest']; typeof=g['typeof']; boundary=g['boundary']; dsu_parts=g['dsu_parts']; NEG=g['NEG']
rng=random.Random(11)
n=6; E=boundary(rng,n); m=len(E); full=(1<<m)-1
typ=[typeof(n,E,mask,0,1,2) for mask in range(full+1)]
forc=[forest(n,E,mask) for mask in range(full+1)]
srcs=[a for a in range(full+1) if forc[a] and forc[full^a] and (typ[a],typ[full^a])==('S','I')]
tgts=[a for a in range(full+1) if forc[a] and forc[full^a] and (typ[a],typ[full^a]) in NEG]
print("E",E,"src",len(srcs),"tgt",len(tgts))
adj={}
for a in srcs:
    adj.setdefault(('L',a),[])
    for i in range(m):
        if a>>i & 1:
            b=a & ~(1<<i)
            if forc[b] and forc[full^b] and (typ[b],typ[full^b]) in NEG:
                t=('R',b); adj.setdefault(t,[]); adj[('L',a)].append(t); adj[t].append(('L',a))
seen=set()
for s in list(adj):
    if s in seen: continue
    comp=[s]; seen.add(s); stack=[s]
    while stack:
        x=stack.pop()
        for y in adj.get(x,[]):
            if y not in seen: seen.add(y); stack.append(y); comp.append(y)
    L=[c for c in comp if c[0]=='L']; R=[c for c in comp if c[0]=='R']
    print("comp L=%d R=%d"%(len(L),len(R)), "Lnodes",[c[1] for c in L][:6],"Rnodes",[c[1] for c in R][:6],
          "typesL",[ (typ[c[1]],typ[full^c[1]]) for c in L][:4], "typesR",[(typ[c[1]],typ[full^c[1]]) for c in R][:4])

