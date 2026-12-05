# -*- coding: utf-8 -*-
"""debug2: brute force decomposition for failing Lemma D case"""
import importlib.util, os, itertools
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('rr',os.path.join(HERE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
TERMS=(0,1,2,3)
def key(comp): return rr.canon_part(comp,TERMS)
def split(n,E,z,terms=TERMS):
    m=len(E); out={0:{},1:{},2:{}}
    for mask in range(1<<m):
        par=list(range(n))
        def find(a):
            while par[a]!=a:
                par[a]=par[par[a]]; a=par[a]
            return a
        ok=True;k=0;zd=0
        for i in range(m):
            if mask>>i&1:
                a,b=find(E[i][0]),find(E[i][1])
                if a==b: ok=False;break
                par[a]=b;k+=1
                if z in E[i]: zd+=1
        if not ok: continue
        comp=[find(i) for i in range(n)]
        kk=key(comp); d=out[zd].setdefault(kk,{})
        d[k]=d.get(k,0)+1
    return out
def poly(d):
    if not d: return [0]
    mx=max(d); p=[0]*(mx+1)
    for k,v in d.items(): p[k]=v
    return rr.trim(p)
E0=[(0,1),(2,3),(3,5),(0,2),(2,5),(1,3),(0,6)]
x,y=5,4
n0=7;z=7
E=E0+[(z,x),(z,y)]
o=split(8,E,z)
# build expected
v0=rr.partition_polys(n0,E0,TERMS)
# id graph
mp=list(range(n0)); mp[y]=x
E2=[]
for (a,b) in E0:
    a2,b2=mp[a],mp[b]
    if a2==b2: continue
    E2.append(tuple(sorted((a2,b2))))
used=sorted(set([v for e in E2 for v in e])|set(range(4)))
rl={v:i for i,v in enumerate(used)}
E3=[tuple(sorted((rl[a],rl[b]))) for (a,b) in E2]
print('used',used,'E3',E3)
vI=rr.partition_polys(len(used),E3,TERMS)
for kk in sorted(o[0]):
    a=poly(o[0][kk]); b2=poly(o[1][kk]); c=poly(o[2][kk])
    pred=rr.padd(rr.padd(a,[2*t for t in a]),[0,0]+vI.get(kk,[0]))
    print(kk,'zdeg0',a,'zdeg1',b2,'zdeg2',c,'vI',vI.get(kk,[0]))
    print('   pred(v0+2t v0 + t^2 vI)',pred,'  actual(v0+z1+z2)',rr.trim(rr.padd(rr.padd(a,b2),c)))
