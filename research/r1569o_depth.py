import random, sys, time
sys.setrecursionlimit(100000)

def comps(n, edges, mask):
    par=list(range(n))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if not (mask>>i)&1: continue
        ru,rv=find(u),find(v)
        if ru==rv: return None
        par[ru]=rv
    return [find(v) for v in range(n)]

def typ(lab,T):
    g,a,b=T; lg,la,lb=lab[g],lab[a],lab[b]
    if lg==la==lb: return 'I'
    if lg==la: return 'T1'
    if lg==lb: return 'T2'
    if la==lb: return 'P'
    return 'S'

ORD={('T1','T2'),('P','T1'),('P','T2')}
SWAP={('T2','T1'),('T1','P'),('T2','P')}
TGT=ORD|SWAP

def build(n,E,T):
    m=len(E); full=(1<<m)-1
    ty=[None]*(1<<m)
    for mask in range(1<<m):
        A=comps(n,E,mask)
        if A is None: continue
        B=comps(n,E,full^mask)
        if B is None: continue
        ty[mask]=(typ(A,T),typ(B,T))
    nb=[[] for _ in range(1<<m)]
    for mask in range(1<<m):
        if ty[mask] is None: continue
        nb[mask]=[mask^(1<<i) for i in range(m) if ty[mask^(1<<i)] is not None]
    return ty,nb,full

def tgt_of(mask,ty,full):
    t=ty[mask]
    if t in ORD: return mask
    if t in SWAP: return full^mask
    return None

def matching(adj):
    matchR={}
    def tryk(u,seen):
        for v in adj.get(u,[]):
            if v in seen: continue
            seen.add(v)
            if v not in matchR or tryk(matchR[v],seen):
                matchR[v]=u; return True
        return False
    sz=0
    for u in sorted(adj):
        if tryk(u,set()): sz+=1
    return sz

def connected(n,E):
    par=list(range(n))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for (u,v) in E:
        ru,rv=find(u),find(v)
        if ru!=rv: par[ru]=rv
    return len({find(v) for v in range(n)})==1

def rand_hard(n,seed,tries=4000):
    m=2*n-4; rng=random.Random(seed)
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    for _ in range(tries):
        rng.shuffle(allE); E=sorted(allE[:m])
        if not connected(n,E): continue
        T=(0,1,2)
        if any((min(T[i],T[j]),max(T[i],T[j])) in E for i in range(3) for j in range(i+1,3)): continue
        deg={v:0 for v in range(n)}
        for (u,v) in E: deg[u]+=1; deg[v]+=1
        if any(deg[v]<3 for v in range(n) if v not in T): continue
        return E
    return None

def run(n,seed):
    t0=time.time()
    E=rand_hard(n,seed)
    if E is None: return None
    T=(0,1,2); m=len(E)
    ty,nb,full=build(n,E,T)
    src=[x for x in range(1<<m) if ty[x]==('S','I')]
    tgts=set()
    for x in range(1<<m):
        if ty[x] in TGT: tgts.add(tgt_of(x,ty,full))
    depths=[1,3,5]
    adj={d:{} for d in depths}
    for s in src:
        seen={s}; cur={s}
        for d in range(1,6):
            nxt=set()
            for x in cur:
                for y in nb[x]:
                    if y not in seen: nxt.add(y)
            seen|=nxt; cur=nxt
            if d in depths:
                adj[d][s]=sorted({tgt_of(y,ty,full) for y in seen if tgt_of(y,ty,full) is not None})
            if not cur: break
    r={'n':n,'seed':seed,'m':m,'nS':len(src),'nT':len(tgts)}
    for d in depths:
        r['pm%d'%d]=matching(adj[d])
        r['degmax%d'%d]=max((len(v) for v in adj[d].values()),default=0)
    r['sec']=round(time.time()-t0,1)
    return r

cases=[(7,104736),(8,8),(9,9),(10,10),(10,209468)]
for (n,sd) in cases:
    print(run(n,sd),flush=True)