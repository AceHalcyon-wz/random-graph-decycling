# -*- coding: utf-8 -*-
"""debug Lemma D on a failing example: brute force over forests."""
import importlib.util, os, itertools
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('rr',os.path.join(HERE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
TERMS=(0,1,2,3)
def vv(n,E,terms=TERMS):
    d=rr.partition_polys(n,E,terms)
    return d
def show(d,tag):
    print(tag, {k:v for k,v in sorted(d.items())})
E0=[[2,5],[1,2],[0,1],[0,2],[2,4],[0,5],[1,3],[0,3],[0,4]]
x,y=5,4
n0=6; z=6
E=[tuple(sorted(e)) for e in E0]+[(z,x),(z,y)]
dH=vv(7,E); d0=vv(n0,[tuple(sorted(e)) for e in E0])
mp=list(range(n0)); mp[y]=x
E2=[]
for (a,b) in [tuple(sorted(e)) for e in E0]:
    a2,b2=mp[a],mp[b]
    if a2==b2: continue
    E2.append(tuple(sorted((a2,b2))))
print('E2 raw',E2)
used=sorted(set([v for e in E2 for v in e])|set(range(4)))
rl={v:i for i,v in enumerate(used)}
print('used',used,'rl',rl)
E3=[tuple(sorted((rl[a],rl[b]))) for (a,b) in E2]
dI=vv(len(used),E3)
show(d0,'v0'); show(dI,'vI'); show(dH,'vH')
# 直接按定义逐森林计算，验证公式分量
def forests(n,E):
    m=len(E); out=[]
    for mask in range(1<<m):
        par=list(range(n))
        def find(a):
            while par[a]!=a:
                par[a]=par[par[a]]; a=par[a]
            return a
        ok=True; k=0
        for i in range(m):
            if mask>>i&1:
                a,b=find(E[i][0]),find(E[i][1])
                if a==b: ok=False; break
                par[a]=b; k+=1
        if not ok: continue
        comp=[find(i) for i in range(n)]
        out.append((k,comp))
    return out
# 检查 vH 的分解: F 与 z 无关 / 一条边 / 两条边
from collections import Counter
allparts=set(dH)|set(d0)|set(dI)
def key(comp,terms=TERMS):
    return rr.canon_part(comp,terms)
cnt=Counter()
for (k,comp) in forests(7,E):
    zc=comp[6]; xc=comp[x]; yc=comp[y]
    # z 是否有边使用: 判断 z 的度数在森林中
    pass
# 更直接：枚举分子集，检查是否用到 z 的边
def forests2(n,E,z):
    m=len(E); cnt0=Counter(); cnt1=Counter(); cnt2=Counter()
    for mask in range(1<<m):
        par=list(range(n))
        def find(a):
            while par[a]!=a:
                par[a]=par[par[a]]; a=par[a]
            return a
        ok=True; k=0; zdeg=0
        for i in range(m):
            if mask>>i&1:
                a,b=find(E[i][0]),find(E[i][1])
                if a==b: ok=False; break
                par[a]=b; k+=1
                if z in E[i]: zdeg+=1
        if not ok: continue
        comp=[find(i) for i in range(n)]
        kk=key(comp)
        if zdeg==0: cnt0[kk]+=1
        elif zdeg==1: cnt1[kk]+=1   # 需要 k 计数
        else: cnt2[kk]+=1
    return cnt0,cnt1,cnt2
# 用带指数的版本
def forest_poly_split(n,E,z):
    m=len(E); out={0:{},1:{},2:{}}
    for mask in range(1<<m):
        par=list(range(n))
        def find(a):
            while par[a]!=a:
                par[a]=par[par[a]]; a=par[a]
            return a
        ok=True; k=0; zdeg=0
        for i in range(m):
            if mask>>i&1:
                a,b=find(E[i][0]),find(E[i][1])
                if a==b: ok=False; break
                par[a]=b; k+=1
                if z in E[i]: zdeg+=1
        if not ok: continue
        comp=[find(i) for i in range(n)]
        kk=key(comp); out[zdeg].setdefault(kk,{})
        out[zdeg][kk][k]=out[zdeg][kk].get(k,0)+1
    return out
o=forest_poly_split(7,E,6)
for zd in (0,1,2): print('zdeg',zd,{k:dict(sorted(v.items())) for k,v in sorted(o[zd].items())})
