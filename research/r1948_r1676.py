# -*- coding: utf-8 -*-
# r1948_r1676.py : tables for R1676
import json,math,glob,sys
sys.stdout.reconfigure(encoding='utf-8')
recs=[]
for f in ['logs/r1934_olap_hq.json','logs/r1936_kernel.json','logs/r1945_prof.json']:
    try: recs+=json.load(open(f,encoding='utf-8'))
    except Exception: pass
seen={}
for r in recs:
    if 'M' in r and 'w' in r: seen[(r['n'],r['d'])]=r
recs=sorted(seen.values(),key=lambda r:(r['d'],r['n']))

# ---------- (a) fit lnEX = h n + a ln n + c ----------
def lsq(A,b):
    m=len(A); nn=len(A[0])
    M=[[sum(A[k][i]*A[k][j] for k in range(m)) for j in range(nn)] for i in range(nn)]
    v=[sum(A[k][i]*b[k] for k in range(m)) for i in range(nn)]
    for i in range(nn):
        p=max(range(i,nn),key=lambda r:abs(M[r][i])); M[i],M[p]=M[p],M[i]; v[i],v[p]=v[p],v[i]
        d=M[i][i]
        for j in range(i,nn): M[i][j]/=d
        v[i]/=d
        for k in range(nn):
            if k!=i and M[k][i]!=0:
                f=M[k][i]
                for j in range(i,nn): M[k][j]-=f*M[i][j]
                v[k]-=f*v[i]
    return v
print('=== (a) ln EX_pf = h n + a ln n + c ===')
fits={}
for d,ns in ((4,[12,15,18,21,24,30,36]), (3,[12,16,20,24])):
    pts=[r for r in recs if r['d']==d and r['n'] in ns]
    A=[[r['n'],math.log(r['n']),1.0] for r in pts]; b=[math.log(r['EX']) for r in pts]
    h,a,c=lsq(A,b)
    res=[b[i]-(h*A[i][0]+a*A[i][1]+c) for i in range(len(pts))]
    rms=math.sqrt(sum(x*x for x in res)/len(res))
    # errors: crude from residual covariance
    print(' d=%d  h=%.5f  alpha=%.3f  c=%.3f  rms=%.4f  npts=%d'%(d,h,a,c,rms,len(pts)))
    A2=[[r['n'],1.0] for r in pts]; b2=[math.log(r['EX'])+0.5*math.log(r['n']) for r in pts]
    h2,c2=lsq(A2,b2); res2=[b2[i]-(h2*A2[i][0]+c2) for i in range(len(pts))]
    print('    fixed alpha=1/2: h=%.5f c=%.3f rms=%.4f'%(h2,c2,math.sqrt(sum(x*x for x in res2)/len(res2))))
    A3=[[r['n'],1.0] for r in pts]; b3=[math.log(r['EX']) for r in pts]
    h3,c3=lsq(A3,b3); res3=[b3[i]-(h3*A3[i][0]+c3) for i in range(len(pts))]
    print('    fixed alpha=0  : h=%.5f c=%.3f rms=%.4f'%(h3,c3,math.sqrt(sum(x*x for x in res3)/len(res3))))
    fits[d]=dict(h=h,a=a,c=c,rms=rms,h_fix=h2,h_nofix=h3)
json.dump(fits,open('logs/r1948_fits.json','w'),indent=1)

# ---------- (b) edge tower M_{k-j}*EX ----------
print('\n=== (b) M_{k-j} (and M*EX) for j=0..6 ===')
print('%3s %2s %5s %8s %s'%('n','d','k','EX','  '.join('j=%d'%j for j in range(7))))
for r in recs:
    n,d,k=r['n'],r['d'],r['k']; M={int(s):v for s,v in r['M'].items()}; EX=r['EX']
    row=[]
    for j in range(7):
        m=M.get(k-j,0.0)
        row.append('%d:%.3f'%(j,m*EX))
    print('%3d %2d %5d %8.1f %s'%(n,d,k,EX,'  '.join(row)))

# ---------- (c) bulk sup p, kappa ----------
print('\n=== (c) bulk sup p_s (|s-mu|<=3sd), kappa=VarM/Varw, ratio ===')
rowsout=[]
for r in recs:
    n,d,k=r['n'],r['d'],r['k']
    M={int(s):v for s,v in r['M'].items()}; w={int(s):v for s,v in r['w'].items()}
    ss=sorted(set(M)|set(w))
    Sw=sum(w.values()); mu=sum(s*w[s] for s in ss)/Sw; vw=sum((s-mu)**2*w[s] for s in ss)/Sw; sd=math.sqrt(vw)
    SM=sum(M.values()); mm=sum(s*M[s] for s in ss)/SM; vm=sum((s-mm)**2*M[s] for s in ss)/SM
    sup=0.0; supbin=None
    for s in ss:
        ww=w.get(s,0.0)
        if ww<=1e-3: continue
        if abs(s-mu)>3*sd: continue
        p=M.get(s,0.0)/ww
        if p>sup: sup=p; supbin=s
    print(' n=%2d d=%d k=%2d mu=%.2f sd=%.2f  kappa=%.3f  sup_bulk p=%.3f@s=%d  ratio=%.5f  C=(ratio-1)sqrt(n)=%.3f'%(
        n,d,k,mu,sd,vm/vw,sup,supbin,r['ratio'],(r['ratio']-1)*math.sqrt(n)))
    rowsout.append(dict(n=n,d=d,k=k,mu=mu,sd=sd,kappa=vm/vw,sup=sup,supbin=supbin,ratio=r['ratio'],C=(r['ratio']-1)*math.sqrt(n)))
json.dump(rowsout,open('logs/r1948_bulk.json','w'),indent=1)

# ---------- (d) bound M_{k-j} <= C(k,j)C(n-k,j)/EX ----------
print('\n=== (d) rigorous bound vs measured (M_{k-j}) ===')
for r in recs:
    n,d,k=r['n'],r['d'],r['k']; M={int(s):v for s,v in r['M'].items()}; EX=r['EX']
    out=[]
    for j in (1,2,3):
        bd=math.comb(k,j)*math.comb(n-k,j)/EX
        out.append('j=%d: meas=%.4f bound=%.2f'%(j,M.get(k-j,0.0),bd))
    print(' n=%2d d=%d: %s'%(n,d,'  '.join(out)))
