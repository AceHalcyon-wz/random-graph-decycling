import random, sys, json
sys.setrecursionlimit(100000)

def forest(n,edges,mask):
    par=list(range(n)); rk=[0]*n
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if not (mask>>i)&1: continue
        ru,rv=find(u),find(v)
        if ru==rv: return None
        if rk[ru]<rk[rv]: ru,rv=rv,ru
        par[rv]=ru
        if rk[ru]==rk[rv]: rk[ru]+=1
    return [find(v) for v in range(n)]

def typ(lab,T):
    g,a,b=T; lg,la,lb=lab[g],lab[a],lab[b]
    if lg==la==lb: return 4
    if lg==la: return 1
    if lg==lb: return 2
    if la==lb: return 3
    return 0

def delta(n,E,T):
    m=len(E); full=(1<<m)-1
    cnt={}
    for mask in range(1<<m):
        A=forest(n,E,mask)
        if A is None: continue
        B=forest(n,E,full^mask)
        if B is None: continue
        t=(typ(A,T),typ(B,T))
        cnt[t]=cnt.get(t,0)+1
    nSI=cnt.get((0,4),0)
    neg=cnt.get((3,1),0)+cnt.get((3,2),0)+cnt.get((1,2),0)
    return nSI,neg,nSI-neg,cnt

def connected(n,E):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for (u,v) in E:
        ru,rv=f(u),f(v)
        if ru!=rv: par[ru]=rv
    return len({f(v) for v in range(n)})==1

rng=random.Random(20261025)
out=[]
for (n,m,ntr) in [(11,18,3),(12,20,1)]:
    pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    T=(0,1,2)
    for trial in range(ntr):
        while True:
            E=sorted(rng.sample(pairs,m))
            if not connected(n,E): continue
            deg=[0]*n
            for (u,v) in E: deg[u]+=1; deg[v]+=1
            ok=all(deg[i]>=3 for i in range(3,n)) and all(deg[t]>=1 for t in T)
            if ok: break
        nSI,neg,d,cnt=delta(n,E,T)
        print('n=%d m=%d trial=%d  N_SI=%d N_neg=%d delta=%d'%(n,m,trial,nSI,neg,d),flush=True)
        out.append({'n':n,'m':m,'E':E,'NSI':nSI,'NEG':neg,'delta':d})
json.dump(out,open('research/r1570f_bigdelta.json','w'))