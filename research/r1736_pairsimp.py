
import sys,math,itertools
from math import comb,factorial,log,exp
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
D_=4
def a_(d): return d/(2*d-2)
def sinkhorn_pair(d,u):
    al=a_(d); b=1-al
    f=np.array([1-2*b+u, b-u, u, b-u])
    allowed=[(0,0),(0,1),(0,2),(0,3),(1,3)]
    p={}
    for (i,j) in allowed: p[(i,j)]=(2*f[i]*f[j]) if i!=j else f[i]**2
    a=np.ones(4)
    for it in range(100000):
        S=np.zeros(4)
        for (i,j) in allowed:
            q=p[(i,j)]*a[i]*a[j]
            if i==j: S[i]+=2*q
            else: S[i]+=q; S[j]+=q
        a=a*np.sqrt(2*f/np.maximum(S,1e-300)); a=np.clip(a,1e-14,1e14)
        if np.max(np.abs(S-2*f))<1e-16: break
    q={}; 
    for (i,j) in allowed: q[(i,j)]=p[(i,j)]*a[i]*a[j]
    return f,q
def lam_CM(d):
    return (d*d-1)/4
def lam_cond(d,u):
    f,q=sinkhorn_pair(d,u)
    n=1.0  # per-n rates; use symbolic n then take n->inf keeping leading terms
    d4=d
    # kappa_ij for allowed pair types: probability a specific stub-pair of that type is matched
    kap={}
    N=d
    for (i,j) in [(0,0),(0,1),(0,2),(0,3),(1,3)]:
        if i==j: kap[(i,j)]=q[(i,j)]/(d*f[i]**2)      # C(s0,2)~d^2 f0^2 n^2/2 ; q*(dn/2)/(...) = q/(d f0^2)
        else:    kap[(i,j)]=q[(i,j)]/(2*d*f[i]*f[j])
    C2=comb(d,2)
    # self loops only in block 0
    self0=C2*kap[(0,0)]*0 + C2*q[(0,0)]/(d*f[0])   # rate per n: n f0 C2 kappa00 = C2 q00/(d f0)
    # actually n*f0*C2*kappa00 with kappa00=q00/(d f0^2 n) -> C2 q00/(d f0)
    def dd(qq): return 2*C2*C2*qq*qq
    d00=0.5*f[0]**2*dd(q[(0,0)])      # C(n f0,2)~n^2 f0^2/2 times 2C2^2 kappa^2, kappa = q/(d f0^2 n) -> n^2 f0^2/2 * 2C2^2 q^2/(d^2 f0^4 n^2) = f0^2/2*2C2^2 q^2/(d^2 f0^4)... 
    # do carefully: kappa00 = q00/(d f0^2 n). C(nf0,2)*2C2^2*kappa00^2 = (n^2 f0^2/2)(2C2^2)(q00^2/(d^2 f0^4 n^2)) = C2^2 q00^2/(d^2 f0^2)
    d00=C2*C2*q[(0,0)]**2/(d*d*f[0]**2)
    def d0i(i):
        return 2*C2*C2*f[0]*f[i]*(q[(0,i)]/(2*d*f[0]*f[i]))**2*n**0  # n^2 f0 fi * 2C2^2 * q^2/(4d^2f0^2fi^2 n^2)
    d01=2*C2*C2*f[0]*f[1]*(q[(0,1)]/(2*d*f[0]*f[1]))**2
    d02=2*C2*C2*f[0]*f[2]*(q[(0,2)]/(2*d*f[0]*f[2]))**2
    d03=2*C2*C2*f[0]*f[3]*(q[(0,3)]/(2*d*f[0]*f[3]))**2
    d13=2*C2*C2*f[1]*f[3]*(q[(1,3)]/(2*d*f[1]*f[3]))**2
    return self0+d00+d01+d02+d03+d13, dict(self0=self0,d00=d00,d01=d01,d02=d02,d03=d03,d13=d13,kap=kap,q=q)
d=4
print('lam_CM(4)=%.6f'%lam_CM(d))
for u in [0.0,1/18,1/9,0.15,0.25,1/3]:
    lc,parts=lam_cond(d,u)
    print('u=%.4f lam_cond=%.6f  S=e^(lCM-lc)=%.6f  parts=%s'%(u,lc,exp(lam_CM(d)-lc),{k:(round(v,5) if isinstance(v,float) else '...') for k,v in parts.items() if k in ('self0','d00','d01','d02','d03','d13')}))
