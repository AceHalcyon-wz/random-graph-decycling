# -*- coding: utf-8 -*-
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8')
def series_marked(d,K):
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
    Fp=mul(F,phi); Fp2=mul(F,mul(phi,phi))
    la={k:0.5*Fp[k]/F[k] for k in range(1,K+1)}
    ld={k:0.25*Fp2[k]/F[k] for k in range(1,K+1)}
    return F,la,ld
def lamCM_an(d,n):
    N=d*n; C2=d*(d-1)/2
    s=n*C2/(N-1); ab=n*(n-1)/2*2*C2*C2/((N-1)*(N-3))
    return s,ab,s+ab
PI=json.load(open('logs/r1834_pi.json'))
rows=[]
for f in ('logs/r1831_rpf.jsonl','logs/r1833_rpf2.jsonl'):
    for L in open(f): rows.append(json.loads(L))
FS={4:series_marked(4,60),3:series_marked(3,60)}
out={}
for d in (4,3):
    byN={}
    for r in rows:
        if r['d']==d: byN.setdefault(r['n'],[]).append(r)
    print('==== d=%d ===='%d)
    print(' n   lamA(dev/semA)      lamAB      Rpf+-sem      pred_sameconv  pred_an  ratio_same  pi')
    res=[]
    for n in sorted(byN):
        rs=byN[n]; k=(d*n)//(2*d-2); F,la,ld=FS[d]
        w=[max(r['npf'],1) for r in rs]; ntf=sum(r['npf'] for r in rs)
        def wm(key): return sum(rr[key]*ww for rr,ww in zip(rs,w))/sum(w)
        lamA=wm('lamA_pf'); semA=math.sqrt(lamA/ntf); lamAB=wm('lamAB_pf'); semAB=math.sqrt(lamAB/ntf)
        Ppf=wm('Ppf'); Psp=wm('P_simple_given_pf'); lamCM_m=wm('lamCM_meas')
        key='%d_%d'%(d,n); pi=PI.get(key, rs[0]['pi'])
        sempi=(math.sqrt(pi*(1-pi)/1200000) if key in PI else rs[0]['sem_pi'])
        U=2.0**(d*k)*(math.factorial(k)*F[k])/(math.comb(d*k,2*k)*math.prod(range(2*k-1,0,-2)))
        J=Ppf*Psp; Rpf=J/(pi*U)
        semR=Rpf*math.sqrt(1.0/max(ntf*Psp,1)+(sempi/pi)**2)
        predA=la[k]+ld[k]
        s_ab,ab,tot=lamCM_an(d,n)
        pred2=math.exp(lamCM_m-predA-lamAB); pred1=math.exp(tot-predA-lamAB)
        print('%3d  %.4f(%+.4f/%.4f)  %.4f+-%.4f  %.3f+-%.3f   %.3f        %.3f   %.3f     %.5f'%(
            n,lamA,lamA-predA,semA,lamAB,semAB,Rpf,semR,pred2,pred1,Rpf/pred2,pi))
        res.append(dict(n=n,k=k,U=U,lamA=lamA,lamA_pred=predA,semA=semA,lamAB=lamAB,semAB=semAB,lamCM_meas=lamCM_m,
                        lamCM_an=tot,lamAB_noBB=ab,Ppf=Ppf,Psp=Psp,pi=pi,sempi=sempi,Rpf=Rpf,semR=semR,pred2=pred2,pred1=pred1,npf=ntf))
    out[d]=res
    r2=[x['Rpf']/x['pred2'] for x in res]; m=sum(r2)/len(r2)
    ntf=sum(x['npf'] for x in res)
    lamABm=sum(x['lamAB']*x['npf'] for x in res)/ntf
    chi=sum(((x['lamA']-x['lamA_pred'])/x['semA'])**2 for x in res)
    print('  mean ratio(meas/pred_sameconv)=%.4f ; lamAB(global)=%.4f+-%.4f ; chi2(lamA)=%.2f/%d ; Rpf_inf=%.4f'%(
        m,lamABm,math.sqrt(1.0/ntf),chi,len(res),math.exp((d*d-1)/4.0-0.75-lamABm)))
    out['asy_%d'%d]=dict(lamAB=lamABm,sem=math.sqrt(1.0/ntf),Rinf=math.exp((d*d-1)/4.0-0.75-lamABm),ratio=m,chi2=chi)
json.dump(out,open('logs/r1839_final.json','w'),indent=1)
