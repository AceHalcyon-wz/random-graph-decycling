import itertools, sys
from collections import defaultdict
sys.path.insert(0,'research/r2313')
from census_phi import finfo, path

def witnesses(H,nv,limit=3):
    m=len(H); F=[]; info={}
    for mask in range(1<<m):
        f=finfo(mask,H,nv)
        if f is not None: F.append(mask); info[mask]=f
    out=[]
    for R in F:
        if info[R][0]!='n': continue
        for B in F:
            if info[B][0]!='e': continue
            compR=info[R][1]; e=None
            for k in path(B,H):
                i,j=H[k]
                if compR[i]!=compR[j]: e=k
            R2=R|(1<<e); B2=B&~(1<<e)
            if info[R][0]=='n' and finfo(R2,H,nv)[0]=='n':
                out.append((R,B,e,R2,B2))
                if len(out)>=limit: return out
    return out

def dec(H,mask): return [H[k] for k in range(len(H)) if (mask>>k)&1]

# enumerate small graphs by n,m and report first witness
pairs4=[(i,j) for i in range(4) for j in range(i+1,4)]
for m in range(1,7):
    for H in itertools.combinations(pairs4,m):
        H=list(H); w=witnesses(H,4,1)
        if w:
            R,B,e,R2,B2=w[0]
            print('FIRST at n=4 m=',m,'H=',H)
            print(' bad R=',dec(H,R),'B=',dec(H,B))
            print(' f=',H[e],' image R2=',dec(H,R2),'B2=',dec(H,B2))
            print(' classes: R n, B e; image classes',finfo(R2,H,4)[0],finfo(B2,H,4)[0])
            raise SystemExit
