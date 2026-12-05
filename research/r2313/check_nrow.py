import sys
sys.path.insert(0,'research/r2313')
from census_phi import finfo, path
from collections import defaultdict
G={'K4':([(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)],4),
   'C5':([(0,1),(1,2),(2,3),(3,4),(4,0)],5),
   'W4':([(0,1),(0,2),(0,3),(0,4),(1,2),(2,3),(3,4),(4,1)],5),
   'C6':([(0,1),(1,2),(2,3),(3,4),(4,5),(5,0)],6)}
for name,(H,nv) in G.items():
    m=len(H); F=[]; info={}
    for mask in range(1<<m):
        f=finfo(mask,H,nv)
        if f is not None: F.append(mask); info[mask]=f
    bad=[(R,B) for R in F if info[R][0]=='n' for B in F if info[B][0]=='e']
    img=defaultdict(list); nrow=0; cells=defaultdict(int)
    for (R,B) in bad:
        compR=info[R][1]; e=None
        for k in path(B,H):
            i,j=H[k]
            if compR[i]!=compR[j]: e=k
        R2=R|(1<<e); B2=B&~(1<<e)
        c1=finfo(R2,H,nv)[0]; c2=finfo(B2,H,nv)[0]
        cells[(c1,c2)]+=1
        if c1=='n': nrow+=1
        img[(R2,B2)].append((R,B))
    coll=sum(len(v)-1 for v in img.values() if len(v)>1)
    print(name,'bad',len(bad),'coll',coll,'nrow_img',nrow,'image cells',dict(cells))
