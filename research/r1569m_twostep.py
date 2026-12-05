import random, sys
sys.setrecursionlimit(100000)

def comp_info(n, edges, mask):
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

def typ(lab, T):
    g,a,b=T; lg,la,lb=lab[g],lab[a],lab[b]
    if lg==la==lb: return 'I'
    if lg==la: return 'T1'
    if lg==lb: return 'T2'
    if la==lb: return 'P'
    return 'S'

ORD={('T1','T2'),('P','T1'),('P','T2')}
SWAP={('T2','T1'),('T1','P'),('T2','P')}
ZERO={('T1','T1'),('T2','T2'),('P','P')}
NEG={('P','T1'),('P','T2'),('T1','T2')}

def build(n,E,T):
    m=len(E); full=(1<<m)-1; info={}
    for mask in range(1<<m):
        A=comp_info(n,E,mask)
        if A is None: continue
        B=comp_info(n,E,full^mask)
        if B is None: continue
        info[mask]=(typ(A,T),typ(B,T))
    return info,full

def neighbors(mask,m,info,full):
    out=[]
    for i in range(m):
        nm=mask^(1<<i)
        if nm in info: out.append((i,nm,info[nm]))
    return out

def target_ord(nm,ty,full):
    if ty in ORD: return nm
    if ty in SWAP: return full^nm
    return None

def matching(adjL):
    matchR={}
    def tryk(u,seen):
        for v in adjL.get(u,[]):
            if v in seen: continue
            seen.add(v)
            if v not in matchR or tryk(matchR[v],seen):
                matchR[v]=u; return True
        return False
    sz=0
    for u in sorted(adjL):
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
    E=rand_hard(n,seed)
    if E is None: return None
    T=(0,1,2); m=len(E)
    info,full=build(n,E,T)
    src=[k for k,v in info.items() if v==('S','I')]
    ordt=set(k for k,v in info.items() if v in ORD)
    zero=[k for k,v in info.items() if v in ZERO]
    # 1-step
    adj1={}
    for s in src:
        t=set()
        for i,nm,ty in neighbors(s,m,info,full):
            tg=target_ord(nm,ty,full)
            if tg is not None: t.add(tg)
        adj1[s]=sorted(t)
    pm1=matching(adj1)
    # 2-step through zero colorings
    adj2={}
    for s in src:
        t=set()
        for i,nm,ty in neighbors(s,m,info,full):
            if ty not in ZERO: continue
            for j,nm2,ty2 in neighbors(nm,m,info,full):
                tg=target_ord(nm2,ty2,full)
                if tg is not None: t.add(tg)
        adj2[s]=sorted(t)
    pm2=matching(adj2)
    # 2-step through negative (ordered; then to ORD via swap?) - also plain negative set
    neg=set(k for k,v in info.items() if v in NEG)
    adj3={}
    for s in src:
        t=set()
        for i,nm,ty in neighbors(s,m,info,full):
            for j,nm2,ty2 in neighbors(nm,m,info,full):
                if ty2 in NEG: t.add(nm2)
        adj3[s]=sorted(t)
    pm3=matching(adj3)
    return dict(n=n,seed=seed,m=m,nS=len(src),nORD=len(ordt),nZ=len(zero),nNEG=len(neg),pm1=pm1,pm2=pm2,pm3=pm3)

for (n,seed) in [(7,1*104729+7),(8,0*104729+8),(9,0*104729+9),(10,0*104729+10),(10,2*104729+10)]:
    r=run(n,seed)
    print(r)