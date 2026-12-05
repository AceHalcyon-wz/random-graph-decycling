# -*- coding: utf-8 -*-
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8')
def series_marked(d, K):
    N=K+4
    Gp=[0.0]*(N+1); Gpp=[0.0]*(N+1)
    for j in range(d): Gp[j]=(j+1)*math.comb(d,j+1)/2**d
    for j in range(d-1): Gpp[j]=(j+2)*(j+1)*math.comb(d,j+2)/2**d
    def smul(a,b):
        c=[0.0]*(N+1)
        for i,x in enumerate(a):
            if x==0.0: continue
            for j in range(N+1-i):
                y=b[j]
                if y: c[i+j]+=x*y
        return c
    def comp(coef,B):
        out=[0.0]*(N+1); p=[0.0]*(N+1); p[0]=1.0
        for j,cf in enumerate(coef):
            if cf:
                for i in range(N+1): out[i]+=cf*p[i]
            p=smul(p,B)
        return out
    B=[0.0]*(N+1)
    for _ in range(6000):
        ph=comp(Gp,B); new=[0.0]*(N+1)
        for i in range(N): new[i+1]=ph[i]
        diff=max(abs(new[i]-B[i]) for i in range(N+1)); B=new
        if diff<1e-21: break
    phb=comp(Gpp,B); phi=[0.0]*(N+1)
    for i in range(N): phi[i+1]=phb[i]
    Ut=[0.0]*(N+1); cur=[0.0]*(N+1); cur[0]=1.0
    for n in range(1,N+1):
        cur=smul(cur,phi)
        for i in range(N+1): Ut[i]+=cur[i]/(2*n)
    F=[0.0]*(N+1); F[0]=1.0
    for n in range(1,N+1): F[n]=sum(i*Ut[i]*F[n-i] for i in range(1,n+1))/n
    Fp=smul(F,phi); Fp2=smul(F,smul(phi,phi))
    la={}; ld={}
    for k in range(1,K+1):
        if F[k]!=0:
            la[k]=0.5*Fp[k]/F[k]; ld[k]=0.25*Fp2[k]/F[k]
    return la,ld
def fin(d,n):
    al=d/(2*d-2); b=1-al; C2=math.comb(d,2); k=al*n; m=b*n; N=d*n; s=d*m
    def rs(): return (N-2*s)/((N-s)*(N-s-1))
    def raa(): return (N-2*s)*(N-2*s-2)/((N-s)*(N-s-1)*(N-s-2)*(N-s-3))
    def rab(): return 1.0/((N-s)*(N-s-1))
    CM=n*C2/(N-1)+math.comb(n,2)*2*C2*C2/((N-1)*(N-3))
    self_=k*C2*rs(); AA=math.comb(int(round(k)),2)*2*C2*C2*raa(); AB=k*m*2*C2*C2*rab()
    return dict(lamCM=CM,self_=self_,AA=AA,AB=AB,lamA=self_+AA,lamcond=self_+AA+AB)
res={}
for d in (3,4,5,6):
    la,ld=series_marked(d,120)
    res[d]={}
    nlist=[n for n in (12,15,18,20,21,24,27,28,30,36,42,45,48,52,54,60) if (d*n)%(2*d-2)==0]
    print('=== d=%d marked-EGF lambdaA_pf(k) ==='%d)
    for n in nlist:
        k=(d*n)//(2*d-2)
        if k in la:
            res[d][n]=dict(k=k,lamA_pf=la[k]+ld[k],loops=la[k],doubles=ld[k])
            f=fin(d,n)
            res[d][n].update(f)
            res[d][n]['lamA_pf_minus_fin'] = (la[k]+ld[k])-f['lamA']
    for n in sorted(res[d]):
        r=res[d][n]
        print(' n=%2d k=%2d  lamA_pf(marked)=%.4f  finite-n lamA(noBB)=%.4f  diff=%+.4f  lamCM=%.4f AB=%.4f'%(n,r['k'],r['lamA_pf'],r['lamA'],r['lamA_pf_minus_fin'],r['lamCM'],r['AB']))
json.dump({str(k):v for k,v in res.items()},open('logs/r1832_pred.json','w'),indent=1)
print('WROTE logs/r1832_pred.json')
