# -*- coding: utf-8 -*-
import sys, json, math
from fractions import Fraction
from collections import Counter
sys.stdout.reconfigure(encoding='utf-8')

D=json.load(open('logs/r1852_exact.json'))

def law_of(r):
    d=r['d']; k=r['k']
    tot=Fraction(0); per=Counter()
    for it in r['detail']:
        w=1
        for qa in it['q']: w*=math.comb(d,qa)
        wt=Fraction(w*it['npf']); tot+=wt
        for qa in it['q']: per[d-qa]+=wt/Fraction(k)
    return {u:per[u]/tot for u in per}, tot

print('=== additivity test:  log W(q) = c + sum_a g(q_a) ? ===')
for tag in ['4_4','4_5','4_6','3_4','3_6']:
    r=D[tag]; d=r['d']; k=r['k']
    rows=[]
    for it in r['detail']:
        q=it['q']
        if it['npf']==0: continue
        if min(q)==0: continue
        W=it['npf']/it['ntot']
        cnt=[0]*(d+1)
        for x in q: cnt[x]+=1
        rows.append((cnt,math.log(W)))
    # least squares: features cnt[1..d] (cnt[0]=0 here), no intercept
    n=len(rows); p=d
    A=[[rows[i][0][j] for j in range(1,d+1)] for i in range(n)]
    y=[rows[i][1] for i in range(n)]
    # normal equations
    AT=[[A[i][j] for i in range(n)] for j in range(p)]
    M=[[sum(AT[a][i]*A[i][b] for i in range(n)) for b in range(p)] for a in range(p)]
    v=[sum(AT[a][i]*y[i] for i in range(n)) for a in range(p)]
    # solve
    for c in range(p):
        piv=max(range(c,p),key=lambda rr:abs(M[rr][c])); M[c],M[piv]=M[piv],M[c]; v[c],v[piv]=v[piv],v[c]
        for rr in range(p):
            if rr!=c and M[c][c]:
                f=M[rr][c]/M[c][c]
                for cc in range(c,p): M[rr][cc]-=f*M[c][cc]
                v[rr]-=f*v[c]
    g=[v[j]/M[j][j] for j in range(p)]
    pred=[sum(g[j-1]*row[0][j] for j in range(1,d+1)) for row in rows]
    res=[y[i]-pred[i] for i in range(n)]
    rms=math.sqrt(sum(x*x for x in res)/n)
    print('d=%d k=%d  nq_used=%d  rms_resid(log)=%.5f  max=%.5f  g(q=1..%d)=%s'%(
        d,k,n,rms,max(abs(x) for x in res),d,[round(x,4) for x in g]))
    # compare to d=3 exact closed form prediction of per-vertex tilt
    if d==3:
        # predicted g from closed form law: P_pf(u) prop C(3,u)*w(u),  w(0)=w(2), ...
        # log w(u) = log P_pf(u) - log C(3,u) + const
        import fractions
        kk=k
        P0=Fraction(kk-1,4*kk-3); P1=Fraction(2*kk-1,4*kk-3)
        w={0:float(P0/Fraction(math.comb(3,0))),1:float(P1/Fraction(math.comb(3,1))),2:float(P0/Fraction(math.comb(3,2)))}
        print('    implied per-vertex tilt from closed form: w(u=0,1,2)=',[round(w[u],5) for u in (0,1,2)],
              ' log ratios vs u=0:',[round(math.log(w[u]/w[0]),5) for u in (0,1,2)])
        # from fitted g: g(q) with q=3-u
        print('    fitted g(q=1,2,3)=',[round(g[j-1],5) for j in (1,2,3)],
              ' -> tilt log ratios (q=3-u, relative)',[round(g[2-u]-g[2],5) for u in (0,1,2)])

print()
print('=== exact E[AB|pf] at (d,k) vs R1664 asym (d-2)^2/2 ===')
def EAB_given_u(u,d,k):
    m=Fraction(k*(d-2),d)
    dm=d*m
    tot=Fraction(0)
    for uu in range(len(u)):
        pass
    return None
for tag in ['4_4','4_5','4_6','3_4','3_6']:
    r=D[tag]; d=r['d']; k=r['k']
    if (k*(d-2))%d: 
        print('d=%d k=%d: m not integer, skip'%(d,k)); continue
    m=Fraction(k*(d-2),d); dm=d*m
    law,tot=law_of(r)
    def term(u):
        # E[AB|u] = k*m * [1 - C(dm-u,d)/C(dm,d) - u*C(dm-u,d-1)/C(dm,d)]
        C=lambda n,rr: Fraction(math.comb(int(n),int(rr))) if (n>=rr>=0) else Fraction(0)
        return k*m*(Fraction(1)-C(dm-u,d)/C(dm,d)-u*C(dm-u,d-1)/C(dm,d))
    E=sum(law[u]*term(u) for u in law)
    print('d=%d k=%d m=%s  E[AB|pf] exact = %.6f   asym (d-2)^2/2 = %.4f'%(d,k,m,E,(d-2)**2/2))
    # also with limit law
    lim={4:{0:Fraction(1,27),1:Fraction(6,27),2:Fraction(12,27),3:Fraction(8,27)},
         3:{0:Fraction(1,4),1:Fraction(1,2),2:Fraction(1,4)}}[d]
    E2=sum(lim[u]*term(u) for u in lim)
    print('    with limit-law u: %.6f  (difference from exact %.6f)'%(E2,E2-E))
