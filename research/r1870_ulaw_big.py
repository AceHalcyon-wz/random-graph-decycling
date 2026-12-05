# -*- coding: utf-8 -*-
import sys, json
sys.stdout.reconfigure(encoding='utf-8')
from mpmath import mp, mpf, binomial
mp.dps=140
def series_pow(a,n,scale=mpf(1)):
    out=[mpf(1)];cur=mpf(1)
    for j in range(1,n+1):
        cur=cur*(a-j+1)/j*scale; out.append(cur)
    return out
def mul(A,B,n):
    out=[mpf(0)]*(n+1)
    for i,ai in enumerate(A):
        if ai==0: continue
        for j in range(min(len(B)-1,n-i)+1):
            if B[j]: out[i+j]+=ai*B[j]
    return out
def deriv(A): return [A[i+1]*(i+1) for i in range(len(A)-1)]+[mpf(0)]
def poly_yB(m,y,n):
    return [mpf(binomial(m,j))*y**(m-j) if j<=m else mpf(0) for j in range(n+1)]
def ulaw(d,k,y):
    n=k
    Phik=[mpf(binomial(k*(d-1),j)) for j in range(n+1)]
    scl=(mpf(d)/mpf(2)**d)**k
    def conv(A,idx):
        return sum((A[i]*Phik[idx-i] for i in range(0,min(idx,len(A)-1)+1)),mpf(0))
    A=mul(poly_yB(d-2,y,n), series_pow(mpf(5-2*d)/2,n), n)
    A=mul(A, series_pow(mpf(-3)/2,n,mpf(-(d-2))), n)
    H1=[mpf(0)]*(n+1)
    for j in range(1,n+1): H1[j]=mpf(d-1)*A[j-1]
    B2=mul(poly_yB(d-1,y,n), series_pow(mpf(3-2*d)/2,n), n)
    B2=mul(B2, series_pow(mpf(-5)/2,n,mpf(-(d-2))), n)
    H2=[mpf(0)]*(n+1)
    for j in range(2,n+1): H2[j]=mpf(d-1)*mpf(d-2)*B2[j-2]
    idx=k-1
    val=(conv(deriv(H1),idx)+conv(deriv(H2),idx))*scl/(2*k)
    HF=mul(series_pow(mpf(1)/2,n), series_pow(mpf(-1)/2,n,mpf(-(d-2))), n)
    Fk=conv(deriv(HF),idx)*scl/k
    return val/Fk
def getlaw(d,k):
    ys=[mpf(j) for j in range(d)]; fs=[ulaw(d,k,y) for y in ys]
    M=[[mpf(y)**j for j in range(d)]+[f] for y,f in zip(ys,fs)]
    for i in range(d):
        pp=next(r for r in range(i,d) if M[r][i]!=0); M[i],M[pp]=M[pp],M[i]
        pv=M[i][i]; M[i]=[x/pv for x in M[i]]
        for r in range(d):
            if r!=i and M[r][i]!=0:
                f=M[r][i]; M[r]=[a-f*c for a,c in zip(M[r],M[i])]
    return [M[i][d] for i in range(d)]
out={}
for d in [3,4,5]:
    p=(d-2)/(d-1)
    bl=[mpf(binomial(d-1,u))*mpf(p)**u*mpf(1-p)**(d-1-u) for u in range(d)]
    print('===== d=%d  Bin=%s'%(d,' '.join(mp.nstr(v,10) for v in bl)))
    for k in ([20,40,80,160,320] if d<5 else [20,40,80,160]):
        L=getlaw(d,k); tot=sum(L)
        dev=[L[u]/tot-bl[u] for u in range(d)]
        print(' k=%3d sum(before norm)=%s  P=%s'%(k,mp.nstr(tot,8),' '.join(mp.nstr(x,10) for x in L)))
        print('        dev*k=%s'%(' '.join(mp.nstr(x*k,8) for x in dev)))
        out['%d_%d'%(d,k)]=[mp.nstr(x/tot,30) for x in L]
json.dump(out,open('logs/r1870_ulaw_big.json','w'))