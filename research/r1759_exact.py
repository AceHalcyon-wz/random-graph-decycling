
import sys, math
sys.stdout.reconfigure(encoding='utf-8')
def pairings(stubs):
    if not stubs:
        yield []
        return
    a=stubs[0]
    for i in range(1,len(stubs)):
        b=stubs[i]
        for p in pairings(stubs[1:i]+stubs[i+1:]):
            yield [(a,b)]+p
def is_simple(E):
    s=set()
    for u,v in E:
        if u==v: return False
        k=(u,v) if u<v else (v,u)
        if k in s: return False
        s.add(k)
    return True
def comp_excess_zero(E, verts, n):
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
    return all(ec.get(r,0)==c for r,c in vc.items()), vc, ec
# ---------- exact brute force: n=4,d=3,k=3,m=1 ----------
n,d=4,3; k=3; m=1
stubs=list(range(n))*d
tot=0; sraw=0; sraw2=0; spf=0; spf2=0; ssimp=0; spfsimp=0
# for conditional: noBB for B={v} <=> no self-loop at v
cnum=0; cnpf=0; cnsimp_pf=0; cnsimp=0
# also count pf for the A-graph: A = V\{v}
for P in pairings(stubs):
    tot+=1
    smp=is_simple(P)
    if smp: ssimp+=1
    xraw=0; xpf=0
    for v in range(n):
        if not any((u==v and w==v) for u,w in P):
            xraw+=1
            mask=[u!=v for u in range(n)]
            ok,vc,ec=comp_excess_zero(P,mask,n)
            if ok: xpf+=1
    sraw+=xraw; sraw2+=xraw*xraw; spf+=xpf; spf2+=xpf*xpf
    if smp: spfsimp+=xpf
    for v in range(n):
        if not any((u==v and w==v) for u,w in P):
            cnum+=1
            mask=[u!=v for u in range(n)]
            ok,vc,ec=comp_excess_zero(P,mask,n)
            if ok: cnpf+=1
            if smp:
                cnsimp+=1
                if ok: cnsimp_pf+=1
EX=sraw/tot; EX2=sraw2/tot; EY=spf/tot; EY2=spf2/tot; pi=ssimp/tot
print('n=4 d=3 pairings=%d  pi=%.8f'%(tot,pi))
print('E X_raw=%.6f   E X_raw^2=%.6f   ratio_raw=%.6f'%(EX,EX2,EX2/EX/EX))
print('E X_pf=%.6f    E X_pf^2=%.6f    ratio_pf=%.6f'%(EY,EY2,EY2/EY/EY))
print('U = P(pf|noBB) = %.6f ; identity (i): EX_raw*U = %.6f'%(cnpf/cnum, EX*cnpf/cnum))
print('E_simple X_pf = %.6f'%(spfsimp/tot/pi))
print('P1=P(simple|noBB)=%.6f  J=P(simple&pf|noBB)=%.6f  beta=J/P1=%.6f'%(cnsimp/cnum,cnsimp_pf/cnum,cnsimp_pf/cnsimp))
print('R_n=P1/pi=%.6f'%((cnsimp/cnum)/pi))
# exact two-copy quantities by brute force: m=1 so B,B' singletons, overlap t in {0,1}
# enumerate pairs by double loop over pairings (10395^2 = 1.08e8) -> too slow; do analytic instead
import itertools
# ---- analytic Q(t) check via exact counts of constrained pairings ----
N=d*n; k2=k; m2=m
def dfact(r):
    return 1 if r<=0 else math.prod(range(r-1,0,-2)) if r>1 else 1
def Q_of_t(t):
    s0=d*(n-2*m+t); s1=d*(m-t); s3=d*(m-t); s2=d*t
    tot=0.0
    for j in range(0, min(s1,s3)+1):
        R=s1+s2+s3-2*j
        if R>s0: continue
        c=math.comb(s1,j)*math.comb(s3,j)*math.factorial(j)*math.comb(2*j,j)*math.factorial(j)  # placeholder
        tot+= (math.factorial(s1)*math.factorial(s3)//(math.factorial(j)*math.factorial(s1-j)*math.factorial(s3-j)))*math.factorial(R)//(math.factorial(s0-R))*1
    return tot
print('skip Q check here (done in r1752b)')
