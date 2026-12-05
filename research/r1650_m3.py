import itertools, json, math, sys
sys.path.insert(0,'research')
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
from r1639a_swapint import Rng, build_regular

def stats(E,n,s):
    m1=m2=m3=0.0; cnt=0
    for A in itertools.combinations(range(n),s):
        S=set(A); e=0
        for (u,v) in E:
            if u in S and v in S: e+=1
        cnt+=1; m1+=e; m2+=e*e; m3+=e*e*e
    return m1/cnt,m2/cnt,m3/cnt

def tris(adj,n):
    c=0
    for u in range(n):
        nb=[v for v in range(n) if (adj[u]>>v)&1]
        for i in range(len(nb)):
            for j in range(i+1,len(nb)):
                if (adj[nb[i]]>>nb[j])&1: c+=1
    return c//3

out={}
for d,n,G in ((4,12,200),(4,15,80),(3,12,120),(3,16,60)):
    k=d*n//(2*d-2); rng=Rng(88400+d*100+n)
    rows=[]
    for g in range(G):
        adj,E=build_regular(n,d,rng)
        m1,m2,m3=stats(E,n,k); rows.append((tris(adj,n),m1,m2,m3))
    T=np.array([r[0] for r in rows],float); M1=np.array([r[1] for r in rows])
    M2=np.array([r[2] for r in rows]); M3=np.array([r[3] for r in rows])
    V=M2-M1*M1
    A=np.column_stack([np.ones(len(T)),T])
    rec={}
    for name,vec in (('E1',M1),('E2',M2),('E3',M3)):
        c,*_=np.linalg.lstsq(A,vec,rcond=None); res=vec-A@c
        rec[name]=dict(inter=float(c[0]),slope=float(c[1]),resid=float(res.std(ddof=2)),rng=float(vec.max()-vec.min()))
        print('d=%d n=%d %s inter %.6f slope %+.6f resid %.2e range %.3e'%(d,n,name,c[0],c[1],res.std(ddof=2),vec.max()-vec.min()))
    print('   Var exactly graph-free: mean %.10f  sd %.2e'%(V.mean(),V.std(ddof=1)))
    print('   T3 mean %.3f sd %.3f'%(T.mean(),T.std(ddof=1)))
    rec['Vmean']=float(V.mean()); rec['Vsd']=float(V.std(ddof=1)); rec['Tmean']=float(T.mean()); rec['Tsd']=float(T.std(ddof=1))
    rec['G']=G; rec['n']=n; rec['d']=d
    out['%d_%d'%(d,n)]=rec
json.dump(out,open('logs/r1650_m3.json','w'),indent=0)
print('saved logs/r1650_m3.json')
