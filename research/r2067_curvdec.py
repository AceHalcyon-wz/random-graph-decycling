# -*- coding: utf-8 -*-
"""R1697d: exact curvature decomposition: explicit part B(l) + universal Phi_d(u)."""
import sys, math
from math import log, lgamma, sqrt
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r2052_cm_share import ln_E
def lnC(a,b): return lgamma(a+1)-lgamma(b+1)-lgamma(a-b+1)
def lnfact(x): return lgamma(x+1)
def ln_dbld_odd(x): return lgamma(x+1)-(x/2.0)*log(2.0)-lgamma(x/2.0+1)
def parts(d,n,l):
    k=int(round(n*d/(2*d-2))); s=k-l; m=l*(d-2); w=d*(d-1)
    a0=(d-1.0)/(d-2); zinf=(d-2.0)**(d-2)/(d*(d-1.0)**(d-1))
    L=lnfact((d-2)*k)-ln_dbld_odd(d*n)
    t1=lnC(n,l); t2=lnfact(l-1)-log(2.0); t3=lnC(n-l,s); t4=lnfact(s); t5=l*log(w)
    lnSig=ln_E(k,d,n,l)-(t1+t2+L+t3+t4+t5)
    B=t1+t2+L+t3+t4+t5 + (m*log(a0)-s*log(zinf)+log(m)-1.5*log(s))
    Phi=lnSig-(m*log(a0)-s*log(zinf))-(log(m)-1.5*log(s))
    u=m/sqrt(s)
    return dict(s=s,m=m,u=u,B=B,Phi=Phi,lnE=ln_E(k,d,n,l))
def qfit(ls,ys,deg=2):
    m=len(ls); A=[[ (l**j) for j in range(1,deg+1)] for l in ls]
    M=[[sum(A[k][i]*A[k][j] for k in range(m)) for j in range(deg)] for i in range(deg)]
    v=[sum(A[k][i]*ys[k] for k in range(m)) for i in range(deg)]
    import itertools
    # gaussian elim
    Mm=[row[:]+[v[i]] for i,row in enumerate(M)]
    for c in range(deg):
        p=max(range(c,deg),key=lambda r:abs(Mm[r][c])); Mm[c],Mm[p]=Mm[p],Mm[c]
        for r in range(deg):
            if r!=c:
                f=Mm[r][c]/Mm[c][c]
                for k2 in range(c,deg+1): Mm[r][k2]-=f*Mm[c][k2]
    sol=[Mm[i][deg]/Mm[i][i] for i in range(deg)]
    res=[ys[k]-sum(sol[j]*A[k][j] for j in range(deg)) for k in range(m)]
    rms=sqrt(sum(r*r for r in res)/m)
    return sol,rms
print('=== curvature decomposition (fit on window l<=2sqrt(n), all curves centred at l=3) ===')
for d,n in ((4,480),(4,960),(4,1440),(4,2880),(3,800),(5,800),(6,800)):
    k=int(round(n*d/(2*d-2))); L2=int(2.2*sqrt(n))
    ls=list(range(3,L2+1,2))
    P=[parts(d,n,l) for l in ls]
    b=[p['lnE'] for p in P]
    # total quadratic
    solT,rmsT=qfit([l-3.0 for l in ls],[b[i]-b[0] for i in range(len(ls))])
    solB,rmsB=qfit([l-3.0 for l in ls],[P[i]['B']-P[0]['B'] for i in range(len(ls))])
    solP,rmsP=qfit([l-3.0 for l in ls],[P[i]['Phi']-P[0]['Phi'] for i in range(len(ls))])
    print('  d=%d n=%4d: total q2*n=%+.4f | explicit B q2*n=%+.4f | Phi q2*n=%+.4f | sum=%+.4f  rms %.1e/%.1e/%.1e'%(
        d,n,solT[1]*n,solB[1]*n,solP[1]*n,(solB[1]+solP[1])*n,rmsT,rmsB,rmsP))
print()
print('=== Phi_d(u) small-u quadratic coefficient (fit red = A - c u^2 - e u^4 on u<=1.5) ===')
def red_at_u(d,n,u):
    k=int(round(n*d/(2*d-2)))
    lo,hi=0.5,k-1.5
    for _ in range(200):
        mid=(lo+hi)/2
        if mid*(d-2)/sqrt(k-mid)<u: lo=mid
        else: hi=mid
    l=max(3,int(round((lo+hi)/2)))
    return parts(d,n,l)['Phi']
for d in (3,4,5,6):
    n=1440 if d==4 else 800
    us=[0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0,1.2,1.4]
    ys=[red_at_u(d,n,u) for u in us]; A=[[u*u,u**4] for u in us]
    bb=[ys[i]-ys[0] for i in range(len(us))]
    m=len(A); M=[[sum(A[k][i]*A[k][j] for k in range(m)) for j in range(2)] for i in range(2)]
    v=[sum(A[k][i]*bb[k] for k in range(m)) for i in range(2)]
    det=M[0][0]*M[1][1]-M[0][1]*M[1][0]
    c=(v[0]*M[1][1]-M[0][1]*v[1])/det; e=(M[0][0]*v[1]-v[0]*M[1][0])/det
    print('  d=%d n=%d: c_Phi=%.4f  quartic e=%.4f   Phi(0.2)=%.4f Phi(1)=%.4f Phi(2)=%.4f'%(d,n,c,e,red_at_u(d,n,0.2),red_at_u(d,n,1.0),red_at_u(d,n,2.0)))
print()
print('=== half-mass point vs sqrt(ln2/a) ===')
for d,n in ((4,480),(4,1440),(4,2880),(3,800)):
    k=int(round(n*d/(2*d-2))); base=ln_E(k,d,n,3)
    tot=0.0
    ys=[]
    for l in range(3,k//3):
        ys.append((l,ln_E(k,d,n,l)))
    mx=max(v for _,v in ys); mass=sum(math.exp(v-mx) for _,v in ys)
    cum=0.0; half=None
    for l,v in ys:
        cum+=math.exp(v-mx)
        if cum>=0.5*mass: half=l; break
    print('  d=%d n=%4d: l_half=%3d  l_half/sqrt(n)=%.3f  modal l=%3d'%(d,n,half,half/sqrt(n),max(ys,key=lambda t:t[1])[0]))
