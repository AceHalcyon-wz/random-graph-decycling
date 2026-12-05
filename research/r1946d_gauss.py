# -*- coding: utf-8 -*-
import json,math,glob,sys
sys.stdout.reconfigure(encoding='utf-8')
def load(pat):
    out=[]
    for f in glob.glob(pat):
        try: out+=json.load(open(f,encoding='utf-8'))
        except Exception: pass
    return out
recs=load('D:/Users/15272/Desktop/AI4MATH/logs/r1934_olap_hq.json')+load('D:/Users/15272/Desktop/AI4MATH/logs/r1936_kernel.json')+load('D:/Users/15272/Desktop/AI4MATH/logs/r1945_prof.json')
seen={}
for r in recs:
    if 'M' not in r or 'w' not in r: continue
    seen[(r['n'],r['d'])]=r
recs=sorted(seen.values(),key=lambda r:(r['d'],r['n']))

def lsq(A,b):
    # normal equations, small
    import copy
    m=len(A); nn=len(A[0])
    M=[[sum(A[k][i]*A[k][j] for k in range(m)) for j in range(nn)] for i in range(nn)]
    v=[sum(A[k][i]*b[k] for k in range(m)) for i in range(nn)]
    # gauss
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

print('=== Gaussian deformation fit: ln p_s = a + c*t^2 (+ e*t^4), t=(s-mu)/sd_w ===')
print('%3s %2s %5s %8s %8s %8s %9s %9s %9s'%('n','d','k','A=exp(a)','c','e4','A^2/(1-2c)','ratio','(ratio-1)'))
out=[]
for r in recs:
    n,d,k=r['n'],r['d'],r['k']
    M={int(s):v for s,v in r['M'].items()}; w={int(s):v for s,v in r['w'].items()}
    ss=sorted(set(M)|set(w))
    Sw=sum(w.values()); mu=sum(s*w[s] for s in ss)/Sw; vw=sum((s-mu)**2*w[s] for s in ss)/Sw; sd=math.sqrt(vw)
    pts=[]
    for s in ss:
        ww=w.get(s,0.0)
        if ww<=0.004: continue
        p=M.get(s,0.0)/ww
        if p<=0: continue
        t=(s-mu)/sd
        if abs(t)>3.6: continue
        pts.append((t,math.log(p),ww))
    if len(pts)<5: 
        print('  skip n=%d d=%d'%(n,d)); continue
    A1=[[1.0,t*t] for t,y,_ in pts]; b1=[y for _,y,_ in pts]
    a1,c1=lsq(A1,b1)
    A2=[[1.0,t*t,t**4] for t,y,_ in pts]; b2=[y for _,y,_ in pts]
    a2,c2,e2=lsq(A2,b2)
    A=math.exp(a1); Aq=math.exp(a2)
    r1=math.exp(a1)/math.sqrt(max(1e-9,1-2*c1))
    r2=math.exp(a2)/math.sqrt(max(1e-9,1-2*c2))
    print('%3d %2d %5d %8.4f %8.4f %8.4f %9.4f %9.4f %9.4f   [quartic: A=%.4f c=%.4f e=%.4f R=%.4f]'%(n,d,k,A,c1,e2,math.exp(a1)**2/(1-2*c1),r['ratio'],r['ratio']-1, Aq,c2,e2, math.exp(a2)**2/(1-2*c2)))
    out.append(dict(n=n,d=d,k=k,A=A,c=c1,e4=e2,Aq=Aq,cq=c2,eq=e2,R2=A*A/(1-2*c1),R2q=Aq**2/(1-2*c2),ratio=r['ratio']))
json.dump(out,open('D:/Users/15272/Desktop/AI4MATH/logs/r1946_gaussfit.json','w'),indent=1)
