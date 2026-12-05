
import sys, math, random, itertools
sys.stdout.reconfigure(encoding='utf-8')
def comps_zero(E, verts, n):
    par=list(range(n))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for u,v in E:
        if verts[u] and verts[v]:
            a,b=find(u),find(v)
            if a!=b: par[a]=b
    vc={}; ec={}
    for w in range(n):
        if verts[w]: vc[find(w)]=vc.get(find(w),0)+1
    for u,v in E:
        if verts[u] and verts[v]: ec[find(u)]=ec.get(find(u),0)+1
    return all(ec.get(r,0)==c for r,c in vc.items())
def is_simple(E):
    seen=set()
    for u,v in E:
        if u==v: return False
        k=(u,v) if u<v else (v,u)
        if k in seen: return False
        seen.add(k)
    return True
# ---- exact n=4,d=3: simple-measure second moment and identity (iii) ----
def pairings(stubs):
    if not stubs:
        yield []
        return
    a=stubs[0]
    for i in range(1,len(stubs)):
        for p in pairings(stubs[1:i]+stubs[i+1:]):
            yield [(a,stubs[i])]+p
n,d=4,3; k=3; m=1
stubs=list(range(n))*d
tot=0; nsimp=0; sX=0; sX2=0; J=0; ind1=0; S=0; ndp=0
for P in pairings(stubs):
    tot+=1
    smp=is_simple(P)
    idx=lambda v: [u!=v for u in range(n)]
    pfs=[comps_zero(P,idx(v),n) for v in range(n)]
    Xpf=sum(1 for v in range(n) if pfs[v])
    if smp:
        nsimp+=1; sX+=Xpf; sX2+=Xpf*Xpf
    # single-copy: condition on B={v} indep <=> v no self loop
    for v in range(n):
        if any(u==v and w==v for u,w in P): continue
        ind1+=1; J+= (smp and pfs[v])
    for v in range(n):
        for w in range(n):
            if any((u==v and x==v) or (u==w and x==w) for u,x in P): continue
            ndp+=1
            S+= (smp and pfs[v] and pfs[w])
pi=nsimp/tot
EsX=sX/nsimp; EsX2=sX2/nsimp
# exact pi, ratio_raw, ratio_pf for CM
sraw=0; sraw2=0; spf=0; spf2=0
for P in pairings(stubs):
    okB=[not any(u==v and w==v for u,w in P) for v in range(n)]
    sraw+=sum(okB); sraw2+=sum(okB)**2
    xpf=sum(1 for v in range(n) if okB[v] and comps_zero(P,[u!=v for u in range(n)],n))
    spf+=xpf; spf2+=xpf*xpf
EX=sraw/tot; EX2=sraw2/tot; EY=spf/tot; EY2=spf2/tot
r_raw=EX2/EX/EX; r_pf=EY2/EY/EY
Jm=J/ind1; Sm=S/ndp
pred=pi*r_raw*Sm/(Jm*Jm)
print('EXACT n=4 d=3: pi=%.8f ratio_raw=%.8f ratio_pf^CM=%.8f'%(pi,r_raw,r_pf))
print('E_simple X_pf=%.8f  E_simple X_pf^2=%.8f  ratio_pf^simple=%.8f'%(EsX,EsX2,EsX2/EsX/EsX))
print('J=%.8f S_pf=%.8f  identity(iii)=%.8f  vs exact %.8f'%(Jm,Sm,pred,EsX2/EsX/EsX))
print('check R^pf = J/(U*pi): U=%.8f pi=%.8f J=%.8f -> %.8f ; direct E_simple/ E_CM = %.8f'%(EY/EX,pi,Jm,Jm/((EY/EX)*pi), EsX/EY))
