# -*- coding: utf-8 -*-
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
exec(open('research/r1836_Uexact.py').read().split("print('%2s")[0])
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
rows=[]
for f in ('logs/r1831_rpf.jsonl','logs/r1833_rpf2.jsonl'):
    for L in open(f):
        r=json.loads(L)
        if r['d']==4: rows.append(r)
# pi from log
pi={}
for L in open('logs/r1834.log'):
    if 'pi=' in L:
        p=L.split(); d=int(p[0].split('=')[1]); n=int(p[1].split('=')[1])
        pi[(d,n)]=float(p[2].split('=')[1]); 
pifin=json.load(open('logs/r1834_pi.json')) if False else None
F,la,ld=series_F4=None,None,None
F,la,ld=series_marked(4,60)
byN={}
for r in rows: byN.setdefault(r['n'],[]).append(r)
print('n   k   U_exact | lamA_pf meas(nb) EGF dev/sem | lamAB_pf meas noBB')
summary=[]
for n in sorted(byN):
    k=(4*n)//6
    val=2.0**(4*k)*(math.factorial(k)*F[k])/(math.comb(4*k,2*k)*math.prod(range(2*k-1,0,-2)))
    predA=la[k]+ld[k]; predl=la[k]; predd=ld[k]
    rs=byN[n]
    w=[max(r['npf'],1) for r in rs]
    lamA=sum(rr['lamA_pf']*ww for rr,ww in zip(rs,w))/sum(w)
    ntf=sum(rr['npf'] for rr in rs)
    semA=math.sqrt(lamA/ntf)
    lamAB=sum(rr['lamAB_pf']*ww for rr,ww in zip(rs,w))/sum(w); semAB=math.sqrt(lamAB/ntf)
    loops=sum(rr['lamloops_pf']*ww for rr,ww in zip(rs,w))/sum(w)
    _s,_ab,_t=lamCM_an(4,n); ab=_ab
    print('%3d %3d %8.5f | %.4f(%d) %.4f %+.4f/%.4f | %.4f+-%.4f (noBB %.4f, d=%+.3f)'%(
        n,k,val,lamA,len(rs),predA,lamA-predA,semA,lamAB,semAB,ab,lamAB-ab))
    summary.append(dict(n=n,k=k,U=val,lamA=lamA,lamA_pred=predA,semA=semA,loops=loops,loops_pred=predl,
                        lamAB=lamAB,semAB=semAB,lamAB_noBB=ab,npf=ntf,
                        Rpf=[rr['Rpf_meas'] for rr in rs],Psp=[rr['P_simple_given_pf'] for rr in rs],pi=[rr['pi'] for rr in rs]))
json.dump(summary,open('logs/r1836_summary.json','w'),indent=1)
# chi2 of lamA vs EGF
chi=sum(((s['lamA']-s['lamA_pred'])/s['semA'])**2 for s in summary if s['n']>=15)
print('chim2 lamA (n>=15, %d pts) = %.2f'%(len([s for s in summary if s['n']>=15]),chi))
# lamAB slope
xs=[s['n'] for s in summary]; ys=[s['lamAB'] for s in summary]; es=[s['semAB'] for s in summary]
Wt=sum(1/e**2 for e in es); mx=sum(x/e**2 for x,e in zip(xs,es))/Wt; my=sum(y/e**2 for y,e in zip(ys,es))/Wt
sl=sum(e**-2*(x-mx)*(y-my) for x,y,e in zip(xs,ys,es))/sum(e**-2*(x-mx)**2 for x,e in zip(xs,es))
print('lamAB weighted mean %.4f  slope %.5f per n'%(my,sl))
