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
SWAP_FROM={('T2','T1'),('T1','P'),('T2','P')}
NEG={('P','T1'),('P','T2'),('T1','T2')}
ZERO={('T1','T1'),('T2','T2'),('P','P')}

def build(n, edges, T):
    m=len(edges); full=(1<<m)-1
    info={}
    for mask in range(1<<m):
        A=comp_info(n,edges,mask)
        if A is None: continue
        B=comp_info(n,edges,full^mask)
        if B is None: continue
        info[mask]=(typ(A,T),typ(B,T))
    return info, full

def matching(adjL, adjR):
    matchR={}
    def tryk(u,seen):
        for v in adjL[u]:
            if v in seen: continue
            seen.add(v)
            if v not in matchR or tryk(matchR[v],seen):
                matchR[v]=u; return True
        return False
    sz=0
    for u in sorted(adjL):
        if tryk(u,set()): sz+=1
    return sz

def probe(name,n,E,T):
    info,full=build(n,E,T)
    src=[k for k,v in info.items() if v==('S','I')]
    ordt=[k for k,v in info.items() if v in ORD]
    zero=[k for k,v in info.items() if v in ZERO]
    neg=[k for k,v in info.items() if v in NEG]
    m=len(E)
    # normalized flip adjacency (single step) source -> ORD
    adjL={}
    for s in src:
        lst=set()
        for i in range(m):
            nm=s^(1<<i)
            if nm not in info: continue
            ty=info[nm]
            if ty in ORD: lst.add(nm)
            elif ty in SWAP_FROM: lst.add(full^nm)
        adjL[s]=sorted(lst)
    msz=matching(adjL, ordt)
    dl=sorted(len(v) for v in adjL.values())
    print('%-22s d=%d |S|=%2d |ORD|=%2d |Z|=%2d  delta=%2d  degset=%s  PM=%d/%d'%(name,len(src)-0,0,0,0,0,'','') if False else
          '%-22s |S|=%2d |ORD|=%2d |Nsum|=%2d |Z|=%2d delta=%2d  Ldeg=%s  match=%d/%d'%(name,len(src),len(ordt),len(neg),len(zero),len(src)-len(ordt),{d:dl.count(d) for d in sorted(set(dl))},msz,len(src)))
    return len(src)==len(ordt)

def connected(n,E):
    par=list(range(n))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for (u,v) in E:
        ru,rv=find(u),find(v)
        if ru!=rv: par[ru]=rv
    return len({find(v) for v in range(n)})==1

def rand_conn(n,m,T,seed,tries=400):
    rng=random.Random(seed)
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    for _ in range(tries):
        rng.shuffle(allE)
        E=sorted(allE[:m])
        if not connected(n,E): continue
        if any((min(T[i],T[j]),max(T[i],T[j])) in E for i in range(3) for j in range(i+1,3)): continue
        return E
    return None

ok=True
for (n,m) in [(5,6),(6,8),(7,10),(8,12)]:
    got=0
    for s in range(3):
        E=rand_conn(n,m,(0,1,2),s*7919+n)
        if E is None: continue
        got+=1
        ok = probe('n%d m%d s%d'%(n,m,s),n,E,(0,1,2)) and ok
    if got==0: print('n%d m%d: no connected sample'%(n,m))
print('ALL delta=0:',ok)