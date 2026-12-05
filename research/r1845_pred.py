# -*- coding: utf-8 -*-
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8')
def series2(d,K):
    N=K+4
    Gp=[0.0]*(N+1); Gpp=[0.0]*(N+1)
    for j in range(d): Gp[j]=(j+1)*math.comb(d,j+1)/2**d
    for j in range(d-1): Gpp[j]=(j+2)*(j+1)*math.comb(d,j+2)/2**d
    def mul(a,b):
        c=[0.0]*(N+1)
        for i,x in enumerate(a):
            if x:
                for j in range(N+1-i):
                    if b[j]: c[i+j]+=x*b[j]
        return c
    def comp(coef,B):
        out=[0.0]*(N+1); p=[0.0]*(N+1); p[0]=1.0
        for cf in coef:
            if cf:
                for i in range(N+1): out[i]+=cf*p[i]
            p=mul(p,B)
        return out
    B=[0.0]*(N+1)
    for _ in range(4000):
        ph=comp(Gp,B); new=[0.0]*(N+1)
        for i in range(N): new[i+1]=ph[i]
        dif=max(abs(new[i]-B[i]) for i in range(N+1)); B=new
        if dif<1e-22: break
    phb=comp(Gpp,B); phi=[0.0]*(N+1)
    for i in range(N): phi[i+1]=phb[i]
    Ut=[0.0]*(N+1); cur=[0.0]*(N+1); cur[0]=1.0
    for n in range(1,N+1):
        cur=mul(cur,phi)
        for i in range(N+1): Ut[i]+=cur[i]/(2*n)
    F=[0.0]*(N+1); F[0]=1.0
    for n in range(1,N+1): F[n]=sum(i*Ut[i]*F[n-i] for i in range(1,n+1))/n
    return F,phi
def moments(d,K,kmax=None):
    F,phi=series2(d,K)
    if kmax is None: kmax=K
    ph2=mul=None
    def mulp(a,b):
        c=[0.0]*(K+5)
        for i,x in enumerate(a):
            if x:
                for j in range(K+5-i):
                    if j<len(b) and b[j]: c[i+j]+=x*b[j]
        return c
    P1=phi; P2=mulp(phi,phi); P3=mulp(P2,phi); P4=mulp(P3,phi)
    out={}
    for k in range(1,kmax+1):
        Fk=F[k]
        g=lambda P: (sum(P[i]*F[k-i] for i in range(k+1))/Fk)
        out[k]=dict(k=k,EL=0.5*g(P1),ED=0.25*g(P2),ELL=0.25*g(P2),ELD=0.125*g(P3),EDD=0.0625*g(P4))
        o=out[k]
        o['VarL']=o['ELL']+o['EL']-o['EL']**2
        o['VarD']=o['EDD']+o['ED']-o['ED']**2
        o['Cov']=o['ELD']-o['EL']*o['ED']
        o['VarSum']=o['VarL']+o['VarD']+2*o['Cov']
    return out
o4=moments(4,120)
o3=moments(3,90)
def show(o,ks,lab):
    print('== %s =='%lab)
    print(' k    EL     ED     ELL    ELD    EDD    VarL   VarD   Cov    VarSum  VarSumPoisson')
    for k in ks:
        r=o[k]
        print('%3d %.4f %.4f %.4f %.4f %.4f %.4f %.4f %+.4f %.4f'%(k,r['EL'],r['ED'],r['ELL'],r['ELD'],r['EDD'],r['VarL'],r['VarD'],r['Cov'],r['VarSum']))
    return {k:o[k] for k in ks}
s4=show(o4,(8,10,12,14,16,20,30,40,60,80,100,120),'d=4')
s3=show(o3,(9,12,15,20,30,45,60,90),'d=3')
json.dump({'d4':{str(k):v for k,v in s4.items()},'d3':{str(k):v for k,v in s3.items()}},open('logs/r1845_pred.json','w'),indent=1)
print('identity ELL-ED max abs diff:',max(abs(o4[k]['ELL']-o4[k]['ED']) for k in o4))
print('asymptotic check k=120: EL=%.5f ED=%.5f VarL=%.5f VarD=%.5f Cov=%+.5f VarSum=%.5f'%(o4[120]['EL'],o4[120]['ED'],o4[120]['VarL'],o4[120]['VarD'],o4[120]['Cov'],o4[120]['VarSum']))
