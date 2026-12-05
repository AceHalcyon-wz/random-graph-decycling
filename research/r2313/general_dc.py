# -*- coding: utf-8 -*-
"""Generalized D-C: marks may coincide; contract/delele ANY edge h.
Class counts with mark map. Test cross term C>=0 universally."""
import random, sympy as sp
t=sp.symbols('t')

def classes_marks(H,nv,marks):
    m=len(H); size=1<<m
    forest=bytearray(size); roots=[None]*size; forest[0]=1; roots[0]=tuple(range(nv))
    cnt={c:[0]*(m+1) for c in 'nabce'}
    u,v,w=marks
    def cls(rt):
        uv=rt[u]==rt[v]; vw=rt[v]==rt[w]; uw=rt[u]==rt[w]
        if uv and vw: return 'e'
        if uv: return 'a'
        if vw: return 'b'
        if uw: return 'c'
        return 'n'
    cnt[cls(roots[0])][0]+=1
    for mask in range(1,size):
        low=mask&(-mask); e=low.bit_length()-1; mask2=mask^low
        if not forest[mask2]: continue
        rt=roots[mask2]; i,j=H[e]; ri,rj=rt[i],rt[j]
        if ri==rj: continue
        a,b=min(ri,rj),max(ri,rj)
        new=tuple(a if x==b else x for x in rt)
        forest[mask]=1; roots[mask]=new
        cnt[cls(new)][mask.bit_count()]+=1
    return {c:sum(cnt[c][k]*t**k for k in range(m+1)) for c in cnt}

def delete(H,h): return [e for k,e in enumerate(H) if k!=h]
def contract(H,nv,h):
    i,j=H[h]; keep=[v for v in range(nv) if v!=j]; idx={v:k for k,v in enumerate(keep)}
    E=[]
    for k,(x,y) in enumerate(H):
        if k==h: continue
        x=i if x==j else x; y=i if y==j else y
        if x==y: continue
        E.append((idx[x],idx[y]))
    return E,nv-1,idx

def vec(c):
    n,a,b,cc,e=c['n'],c['a'],c['b'],c['c'],c['e']
    return sp.expand(n+b+cc), sp.expand(n+a+cc), n, sp.expand(n+a+b+cc+e)

def signP(P):
    P=sp.expand(P)
    if P==0: return 0
    return 1 if all(c>=0 for c in sp.Poly(P,t).all_coeffs()) else -1

def check(H,nv,marks):
    bad=[]; tested=0
    for h in range(len(H)):
        H0=delete(H,h); H1,n1,idx=contract(H,nv,h)
        marks1=tuple(idx[m] if m!=H[h][1] else idx[H[h][0]] for m in marks)
        X0,Y0,N0,Z0=vec(classes_marks(H0,nv,marks)); X1,Y1,N1,Z1=vec(classes_marks(H1,n1,marks1))
        C=sp.expand(X0*Y1+X1*Y0-N0*Z1-N1*Z0)
        tested+=1
        if signP(C)<0: bad.append((h,sp.factor(C)))
    return tested,bad

if __name__=='__main__':
    random.seed(99)
    tot=0; fails=0; ex=[]
    for trial in range(300):
        n=random.randint(3,6)
        allp=[(i,j) for i in range(n) for j in range(i+1,n)]
        if not allp: continue
        m=random.randint(1,min(len(allp),8))
        H=random.sample(allp,m)
        marks=tuple(random.randrange(n) for _ in range(3))
        tt,bad=check(H,n,marks); tot+=tt
        if bad:
            fails+=1
            if len(ex)<8: ex.append((n,H,marks,bad[:2]))
    print('general edges tested',tot,'graphs with neg',fails)
    for n,H,marks,bad in ex:
        print('FAIL n',n,'marks',marks,'H',H)
        for h,f in bad: print('   h',h,str(f)[:150])
