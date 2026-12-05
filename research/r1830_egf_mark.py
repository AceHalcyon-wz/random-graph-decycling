# -*- coding: utf-8 -*-
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8')
# ---- marked EGF for the unicyclic (pf) sector ----
# Utilde = (1/2) sum_{l>=1} phi^l / l  ; mark loops (l=1) by u, double edges (l=2) by v
# d/du Utilde = phi/2 ; d/dv Utilde = phi^2/4  => E[#loops] = [x^k](F phi/2)/[x^k]F -> phi*/2
#                                              E[#doubles] = [x^k](F phi^2/4)/[x^k]F -> phi*^2/4
def series(d, N):
    Gp=[0.0]*(N+1); Gpp=[0.0]*(N+1)
    for j in range(d):
        Gp[j]=(j+1)*math.comb(d,j+1)/2**d
    for j in range(d-1):
        Gpp[j]=(j+2)*(j+1)*math.comb(d,j+2)/2**d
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
    for _ in range(5000):
        ph=comp(Gp,B)
        new=[0.0]*(N+1)
        for i in range(N): new[i+1]=ph[i]
        diff=max(abs(new[i]-B[i]) for i in range(N+1))
        B=new
        if diff<1e-20: break
    phb=comp(Gpp,B)
    phi=[0.0]*(N+1)
    for i in range(N): phi[i+1]=phb[i]
    # F = exp(Utilde), Utilde = (1/2) sum phi^l/l
    Ut=[0.0]*(N+1); cur=[0.0]*(N+1); cur[0]=1.0
    for n in range(1,N+1):
        cur=smul(cur,phi)
        for i in range(N+1): Ut[i]+=cur[i]/(2*n)
    F=[0.0]*(N+1); F[0]=1.0
    for n in range(1,N+1):
        F[n]=sum(i*Ut[i]*F[n-i] for i in range(1,n+1))/n
    return B, phi, F, smul
def closed(d):
    al=d/(2*d-2); b=1-al; C2=math.comb(d,2)
    self_=C2*(1-2*b)/(d*al)
    AA=C2*C2*(1-2*b)**2/(d*d*al*al)
    AB=2*C2*C2*b/(d*d*al)
    lam_CM=(d*d-1)/4
    lnRinf=-(d-2)*(d-1)*(d*d-5*d+2)/(4*d*d)
    lamA_cond=self_+AA
    lam_pf_pred=0.75+AB
    Rpf_pred=math.exp(lam_CM-lam_pf_pred)
    return dict(alpha=al,b=b,self_=self_,AA=AA,AB=AB,lam_CM=lam_CM,lam_cond=self_+AA+AB,
                lnRinf=lnRinf,Rinf=math.exp(lnRinf),lamA_cond=lamA_cond,
                lamA_pf=0.75,lam_pf_pred=lam_pf_pred,Rpf_pred=Rpf_pred,
                ratio_pred=Rpf_pred/math.exp(lnRinf))
out={}
print('=== marked-EGF limits: E[#loops]->1/2, E[#doubles]->1/4 (phi*=1) ===')
for d in (3,4,5,6):
    N=90
    B,phi,F,smul=series(d,N)
    # coefficients of F*phi and F*phi^2
    Fp=smul(F,phi); Fp2=smul(F,smul(phi,phi))
    rows=[]
    for k in (5,10,20,40,60,80):
        if k>N: continue
        if F[k]==0: continue
        rows.append((k, 0.5*Fp[k]/F[k], 0.25*Fp2[k]/F[k]))
    c=closed(d)
    print(' d=%d  phi* check: phi at B*=1/(d-2):'%d, )
    # phi* value: reconstruct x* and phi(x*) numerically
    Bs=1.0/(d-2); Gp=sum((j+1)*math.comb(d,j+1)/2**d*Bs**j for j in range(d))
    xs=Bs/Gp; Gpp=sum((j+2)*(j+1)*math.comb(d,j+2)/2**d*Bs**j for j in range(d-1))
    phis=xs*Gpp
    print('    B*=%.6f x*=%.6f phi*=%.10f'%(Bs,xs,phis))
    for k,a,b in rows: print('    k=%2d  E[loops]=%.6f  E[doubles]=%.6f  sum=%.6f'%(k,a,b,a+b))
    print('    closed: lamA_cond=%.6f AB=%.6f lam_pf_pred=%.6f lam_CM=%.6f Rinf=%.6f Rpf_pred=%.6f ratio_pred=%.6f'
          %(c['lamA_cond'],c['AB'],c['lam_pf_pred'],c['lam_CM'],c['Rinf'],c['Rpf_pred'],c['ratio_pred']))
    out[d]=dict(c=c, rows=rows, phi_star=phis)
json.dump({str(k):v for k,v in out.items()},open('logs/r1830_egf_mark.json','w'),indent=1)
print('WROTE logs/r1830_egf_mark.json')
