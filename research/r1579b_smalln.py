
# -*- coding: utf-8 -*-
# r1579b_smalln.py : Delta at level 4 for n=3,4 (base cases); and check degree-2 law still holds there
import itertools
TOP=(0,0,0); T1t=(0,0,1); T2t=(0,1,0); PA=(0,1,1); BOT=(0,1,2)
def lab(n,edges,mask):
    par=list(range(n)); beta=0
    def find(a):
        while par[a]!=a: par[a]=par[par[a]]; a=par[a]
        return a
    for i,(u,v) in enumerate(edges):
        if mask>>i&1:
            ru,rv=find(u),find(v)
            if ru==rv: beta+=1; continue
            par[ru]=rv
    mp={}; nxt=0; out=[0]*n
    for v in range(n):
        r=find(v)
        if r not in mp: mp[r]=nxt; nxt+=1
        out[v]=mp[r]
    return out,beta
def tp(l):
    a,b,c=l[0],l[1],l[2]
    if a==b==c: return TOP
    if a==b: return T1t
    if a==c: return T2t
    if b==c: return PA
    return BOT
SGN={(BOT,TOP):1,(PA,T1t):-1,(PA,T2t):-1,(T1t,T2t):-1}
def delta(n,edges):
    m=len(edges); full=(1<<m)-1; c31=c22=0; other=0
    for mask in range(1<<m):
        la,ba=lab(n,edges,mask)
        if ba: continue
        lb,bb=lab(n,edges,full-mask)
        if bb: continue
        s=SGN.get((tp(la),tp(lb)),0)
        if s==0: continue
        key=(len(set(la)),len(set(lb)))
        if key==(3,1): c31+=s
        elif key==(2,2): c22+=s
        else: other+=1
    return c31,c22,c31-c22,other

print('=== n=3, m=2 = 2n-4 : all graphs ===')
n=3; allE=[(i,j) for i in range(n) for j in range(i+1,n)]
for E in itertools.combinations(allE,2):
    print(' E=%s -> (c31,c22,Delta,other)=%s'%(list(E),delta(n,list(E))))

print()
print('=== n=4, m=4 = 2n-4 : all 15 graphs ===')
n=4; allE=[(i,j) for i in range(n) for j in range(i+1,n)]
nz=0
for E in itertools.combinations(allE,4):
    r=delta(n,list(E))
    if r[2]!=0:
        nz+=1
        print(' NONZERO E=%s -> %s'%(list(E),r))
print('n=4 nonzero Delta count:', nz, 'of', len(list(itertools.combinations(allE,4))))

print()
print('=== check: for n=4 graphs with nonterminal deg-2 z, does Delta=2*Delta(G-z)? ===')
n=4; z=3
cnt=0
for E in itertools.combinations(allE,4):
    E=list(E)
    dz=sum(1 for (u,v) in E if u==z or v==z)
    if dz!=2: continue
    d=delta(n,E)[2]
    Esub=[(u,v) for (u,v) in E if u!=z and v!=z]
    d2=delta(n-1,Esub)[2]
    cnt+=1
    print('  E=%s dz=2 D=%d D(G-z)=%d 2x=%d eq=%s'%(E,d,d2,2*d2,d==2*d2))
print('cases',cnt)
