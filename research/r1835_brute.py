# -*- coding: utf-8 -*-
# independent MC on the A-side conditional measure: k vertices with d stubs each, uniform 2k-subset used, uniform pairing
import sys, math, random, json
sys.stdout.reconfigure(encoding='utf-8')
def one(k,d,rng):
    sub=rng.sample(range(d*k),2*k)
    par=list(range(k))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    loops=0; dbl=0; seen={}
    for i in range(0,2*k,2):
        u=sub[i]//d; v=sub[i+1]//d
        if u==v: loops+=1
        else:
            key=(u,v) if u<v else (v,u)
            c=seen.get(key,0)+1; seen[key]=c
            if c==2: dbl+=1
        a=find(u); b=find(v)
        if a!=b: par[a]=b
    vc={}; ec={}
    for w in range(k):
        r=find(w); vc[r]=vc.get(r,0)+1
    for i in range(0,2*k,2):
        r=find(sub[i]//d); ec[r]=ec.get(r,0)+1
    pf=all(ec.get(r,0)==c for r,c in vc.items())
    return pf,loops,dbl
if __name__=='__main__':
    d=4; G=600000
    print('%3s %9s %9s %9s %9s'%('k','Ppf','E[loops]','E[dbl]','E[sum]'))
    out={}
    for k in (4,5,6,7,8,10,12,14):
        rng=random.Random(99+k); npf=0; sl=0; sd=0.0
        for _ in range(G):
            pf,loops,dbl=one(k,d,rng)
            if pf: npf+=1; sl+=loops; sd+=dbl
        out[k]=(npf/G, sl/npf, sd/npf)
        print('%3d %9.5f %9.5f %9.5f %9.5f'%(k,npf/G,sl/npf,sd/npf,(sl+sd)/npf)); sys.stdout.flush()
    json.dump({'%d'%k:v for k,v in out.items()},open('logs/r1835_brute.json','w'),indent=1)
