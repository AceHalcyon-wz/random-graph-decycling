
import sys, math, random, json
from collections import Counter
sys.stdout.reconfigure(encoding='utf-8')
random.seed(20261024)
def sample_cond(d,n,G):
    """A-graph degrees under the conditional measure (B independent): leftover A-stubs after
    injecting dm B-stubs into dk A-stubs, then uniform pairing. Returns stats."""
    k=(d*n)//(2*d-2); m=n-k
    N=d*k; used=d*m
    degA=[]; degsum=0; hist=Counter(); ntree=0; alluni=0; totcomp=0
    for _ in range(G):
        # choose which A-stubs are used by AB edges: uniform dm-subset of dk
        idx=random.sample(range(N),used)
        usedset=bytearray(N)
        for i in idx: usedset[i]=1
        deg=[d]*k
        for i in range(k):
            c=0
            for j in range(d*i,d*i+d):
                if usedset[j]: c+=1
            deg[i]=d-c
        hist.update(deg)
        degsum+=sum(deg)
        # uniform pairing of leftover stubs
        stubs=[]
        for i,x in enumerate(deg): stubs+=[i]*x
        random.shuffle(stubs)
        par=list(range(k)); sz=[1]*k
        def find(x):
            while par[x]!=x: par[x]=par[par[x]]; x=par[x]
            return x
        e=0; loops=0
        for t in range(0,len(stubs),2):
            a,b=stubs[t],stubs[t+1]; e+=1
            if a==b: loops+=1
            ra,rb=find(a),find(b)
            if ra!=rb: par[ra]=rb; sz[rb]+=sz[ra]
        comp={}
        for i in range(k):
            r=find(i)
            if r not in comp: comp[r]=[0,0]
            comp[r][0]+=1
        for t in range(0,len(stubs),2):
            a=stubs[t]; comp[find(a)][1]+=1
        t_count=0; allu=True
        for r,(v,ee) in comp.items():
            totcomp+=1
            if ee==v-1: t_count+=1
            elif ee!=v: allu=False
        ntree+=t_count
        if allu and t_count==0: alluni+=1
    return dict(d=d,n=n,k=k,m=m,EXdeg=degsum/(G*k),hist={j:hist[j]/(G*k) for j in sorted(hist)},Etree=ntree/G,Ecomp=totcomp/G,alluni=alluni/G)
res=[]
pts=[(3,20),(3,36),(3,60),(4,20),(4,36),(4,60),(5,16),(5,32),(5,40),(6,15),(6,35),(6,45)]
for d,n in pts:
    st=sample_cond(d,n,3000)
    # exact Binomial(d, 2/d) reference
    from math import comb
    ref={j:comb(d,j)*((2.0/d)**j)*((1-2.0/d)**(d-j)) for j in range(d+1)}
    tv=0.5*sum(abs(st['hist'].get(j,0)-ref.get(j,0)) for j in range(d+1))
    res.append(dict(**st,ref=ref,tv=tv))
    print('d=%d n=%2d k=%2d  EX=%.4f  Etree=%.4f  Etree/n=%.5f  Ecomp=%.3f  alluni(G)=%s  TVdeg=%.4f'%(d,n,st['k'],st['EXdeg'],st['Etree'],st['Etree']/n,st['Ecomp'],st['alluni'],tv))
    print('     hist=',{j:round(st['hist'].get(j,0),4) for j in st['hist']},' ref=',{j:round(ref[j],4) for j in ref if ref[j]>1e-6})
json.dump(res,open('logs/r1766_cond_struct.json','w'),indent=1)
