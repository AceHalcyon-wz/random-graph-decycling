
import json, math, sys
sys.stdout.reconfigure(encoding='utf-8')
pts={}
prior=[(12,0.4894,2e4),(15,0.3668,2e4),(18,0.2749,2e4),(21,0.2030,2e4),(24,0.1492,2e4),(27,0.1103,2e4),(30,0.0799,2e4),(36,0.0424,2e4),(42,0.0223,2e4),(48,0.0118,2e4),(60,0.0033,2e4)]
for n,U,G in prior: pts.setdefault(4,[]).append((n,U,G))
for line in open('logs/r1763_upf_gen.jsonl'):
    r=json.loads(line); pts.setdefault(r['d'],[]).append((r['n'],r['U'],r['G']))
def fit(d,nmin=0):
    A=[];B=[];Ws=[]
    for n,U,G in pts[d]:
        if n<nmin: continue
        hits=U*G
        if hits<2: continue
        y=math.log(U)/n; x=1.0/n
        w=hits*n*n     # var(y) = (1-p)/(p G n^2);  w = 1/var
        A.append(x);B.append(y);Ws.append(w)
    sw=sum(Ws); mx=sum(w*x for w,x in zip(Ws,A))/sw; my=sum(w*y for w,y in zip(Ws,B))/sw
    sxx=sum(w*(x-mx)**2 for w,x in zip(Ws,A)); sxy=sum(w*(x-mx)*(y-my) for w,x,y in zip(Ws,A,B))
    beta=sxy/sxx; alpha=my-beta*mx
    chi=sum(w*(y-alpha-beta*x)**2 for w,x,y in zip(Ws,A,B)); dof=len(A)-2
    s2=chi/dof if dof>0 else float('nan')
    se=math.sqrt(s2*(1/sw+mx**2/sxx)) if dof>0 else float('nan')
    al=d/(2*d-2)
    return dict(d=d,N=len(A),a=-alpha,se=se,c=beta,chi2=chi,dof=dof,alpha=al,aA=alpha*0+(-alpha)/al)
rows=[]
for d in sorted(pts):
    o=fit(d); rows.append(o)
    print('d=%d  a=%.5f+-%.5f  c=%.4f  chi2=%.1f/%d  N=%d  a/k-rate=%.4f'%(d,o['a'],o['se'],o['c'],o['chi2'],o['dof'],o['N'],o['aA']))
print()
print('d4 windows:')
for nmin in [0,18,24,30,36,42,48,60]:
    o=fit(4,nmin)
    if o['N']>=3: print('  nmin>=%2d  a=%.5f+-%.5f c=%.4f chi2=%.1f/%d N=%d'%(nmin,o['a'],o['se'],o['c'],o['chi2'],o['dof'],o['N']))
print()
# predictions: exact-Binomial degree distribution D~Bin(d,1/2), branch factor (d-1)/2
for d in sorted(pts):
    al=d/(2*d-2); br=(d-1)/2
    cand={
      'half*ln(branch)':0.5*math.log(br) if d>2 else 0.0,
      'H(alpha)':-al*math.log(al)-(1-al)*math.log(1-al),
      'ln(d/2)':math.log(d/2),
      'r_inf?':None,
      '0.25*ln(d)':0.25*math.log(d),
      '(d-1)/2*ln2 - ...':None,
      'E ln D?':None,
    }
    # compute E[ln(D!)]-ish quantities for D~Bin(d,1/2)
    from math import comb, lgamma
    ElnDf=sum(comb(d,j)/2**d*(lgamma(j+1)) for j in range(d+1))
    ElnD=sum(comb(d,j)/2**d*(lgamma(j+1)-lgamma(j) if j>0 else 0) for j in range(d+1) if j>0)
    print('d=%d  cands: 0.5ln(branch)=%.4f  H=%.4f  ln(d/2)=%.4f  0.25ln d=%.4f  Eln D=%.4f  ElnD/2=%.4f'%(d,cand['half*ln(branch)'],cand['H(alpha)'],cand['ln(d/2)'],cand['0.25*ln(d)'],ElnD,ElnD/2))
json.dump(rows,open('logs/r1765_arate.json','w'),indent=1)
