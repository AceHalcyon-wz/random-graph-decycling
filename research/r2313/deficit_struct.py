# -*- coding: utf-8 -*-
"""Structure of D = ne-(ab+ac+bc) for small graphs; exact polynomials; factorization."""
import itertools, sympy as sp
t=sp.symbols('t')

def find(p,x):
    while p[x]!=x:
        p[x]=p[p[x]]; x=p[x]
    return x

def classes(H,nv,terms=(0,1,2)):
    m=len(H); cnt={c:[0]*(m+1) for c in 'nabce'}
    for mask in range(1<<m):
        p=list(range(nv)); ok=True; k=0
        for e,(i,j) in enumerate(H):
            if (mask>>e)&1:
                k+=1
                ri,rj=find(p,i),find(p,j)
                if ri==rj: ok=False; break
                p[ri]=rj
        if not ok: continue
        comp=[find(p,v) for v in range(nv)]
        u,v,w=terms
        uv=comp[u]==comp[v]; vw=comp[v]==comp[w]; uw=comp[u]==comp[w]
        cl='e' if (uv and vw) else 'a' if uv else 'b' if vw else 'c' if uw else 'n'
        cnt[cl][k]+=1
    return {c:sum(cnt[c][k]*t**k for k in range(m+1)) for c in cnt}

def named():
    G={}
    G['K3']=([(0,1),(1,2),(0,2)],3)
    G['K4']=([(i,j) for i in range(4) for j in range(i+1,4)],4)
    G['K5']=([(i,j) for i in range(5) for j in range(i+1,5)],5)
    G['C4']=([(0,1),(1,2),(2,3),(3,0)],4)
    G['C5']=([(0,1),(1,2),(2,3),(3,4),(4,0)],5)
    G['C6']=([(0,1),(1,2),(2,3),(3,4),(4,5),(5,0)],6)
    G['W4']=([(0,1),(0,2),(0,3),(0,4),(1,2),(2,3),(3,4),(4,1)],5)
    G['K33']=([(0,3),(0,4),(0,5),(1,3),(1,4),(1,5),(2,3),(2,4),(2,5)],6)
    G['Q3']=([(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)],8)
    G['P4path']=([(0,1),(1,2),(2,3)],4)
    G['starK13']=([(0,1),(0,2),(0,3)],4)
    G['theta222']=([(0,3),(3,1),(0,4),(4,1),(0,5),(5,1)],6)
    G['dumbbell']=([(0,1),(1,2),(2,0),(2,3),(3,4),(4,5),(5,3)],6)
    return G

if __name__=='__main__':
    for name,(H,nv) in named().items():
        c=classes(H,nv)
        n,a,b,cc,e=c['n'],c['a'],c['b'],c['c'],c['e']
        T=sp.expand(n*e-a*b-a*cc-b*cc)
        D=sp.expand(-T)
        Z=sp.expand(n+a+b+cc+e)
        T2=sp.expand((n+b+cc)*(n+a+cc)-n*Z)
        print('=====',name,'nv',nv)
        print('  n,a,b,c,e:',[sp.factor(c[k]) for k in 'nabce'])
        print('  T==ne-ab-ac-bc?',sp.expand(T-T2)==0)
        print('  T:',sp.factor(T))
        print('  D:',sp.factor(D))
