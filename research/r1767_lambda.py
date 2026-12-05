
import sys, math, random, json
from collections import Counter
sys.stdout.reconfigure(encoding='utf-8')
random.seed(777)
def stats(d,n,G):
    k=d*n//(2*d-2); m=n-k
    N=d*k; used=d*m
    if N-used != 2*k: return None   # invalid (n not compatible)
    ntree=0; ncomp=0; hist=Counter(); single=0; alluni=0
    for _ in range(G):
        idx=random.sample(range(N),used)
        us=bytearray(N)
        for i in idx: us[i]=1
        deg=[0]*k
        for i in range(k):
            c=0
            for j in range(d*i,d*i+d):
                if us[j]: c+=1
            deg[i]=d-c
        hist.update(deg)
        stubs=[]
        for i,x in enumerate(deg): stubs.extend([i]*x)
        random.shuffle(stubs)
        par=list(range(k)); 
        def find(x):
            while par[x]!=x: par[x]=par[par[x]]; x=par[x]
            return x
        for t in range(0,len(stubs),2):
            a,b=stubs[t],stubs[t+1]
            ra,rb=find(a),find(b)
            if ra!=rb: par[ra]=rb
        comp={}
        for i in range(k): comp.setdefault(find(i),[0,0])[0]+=1
        for t in range(0,len(stubs),2): comp[find(stubs[t])][1]+=1
        t_c=0; ok=True
        for v,e in comp.values():
            ncomp+=1
            if e==v-1: t_c+=1
            elif e!=v: ok=False
        ntree+=t_c
        if ok and t_c==0: alluni+=1; single+=1
    return dict(d=d,n=n,k=k,lam=ntree/G/n,Ecomp=ncomp/G/G*G/1,Etree=ntree/G,alluni=alluni/G,hist={j:hist[j]/(G*k) for j in sorted(hist)})
out=[]
for d,ns in [(3,[40,80,120,160,200]),(4,[60,90,120,150,180,240]),(5,[48,80,120,160]),(6,[50,80,110,140])]:
    for n in ns:
        st=stats(d,n,1500 if n<150 else 800)
        if st is None:
            print('skip d=%d n=%d (incompatible)'%(d,n)); continue
        out.append(st)
        print('d=%d n=%3d k=%3d  lam=Etree/n=%.5f  Etree=%.3f  Ecomp=%.2f  P(alluni)~(G)=%.4f'%(d,n,st['k'],st['lam'],st['Etree'],st['Ecomp'],st['alluni']))
json.dump(out,open('logs/r1767_lambda.json','w'),indent=1)
