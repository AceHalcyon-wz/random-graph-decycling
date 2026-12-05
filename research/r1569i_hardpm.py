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

def matching(adj):
    matchR={}
    def tryk(u,seen):
        for v in adj[u]:
            if v in seen: continue
            seen.add(v)
            if v not in matchR or tryk(matchR[v],seen):
                matchR[v]=u; return True
        return False
    sz=0
    for u in sorted(adj):
        if tryk(u,set()): sz+=1
    return sz

def analyze(n,E,T):
    m=len(E); info,full=build(n,E,T)
    src=[k for k,v in info.items() if v==('S','I')]
    ordt=[k for k,v in info.items() if v in ORD]
    neg=[k for k,v in info.items() if v in NEG]
    adj={}
    for s in src:
        lst=[]
        for i in range(m):
            nm=s^(1<<i)
            if nm not in info: continue
            ty=info[nm]
            if ty in ORD: lst.append((i,nm))
            elif ty in SWAP: lst.append((i,full^nm))
        adj[s]=lst
    deg=set(len(v) for v in adj.values())
    msz=matching({k:[t for _,t in v] for k,v in adj.items()})
    # right in-degrees
    from collections import Counter
    ind=Counter()
    for s in src:
        for _,t in adj[s]: ind[t]+=1
    rd=set(ind.values())
    # canonical rule tests
    def test_rule(keyf):
        seen={}; fail=0
        for s in src:
            cands=adj[s]
            if not cands: fail+=1; continue
            best=min(cands, key=lambda p: keyf(s,p))
            t=best[1]
            if t in seen: fail+=1; continue
            seen[t]=s
        return fail
    f_minedge=test_rule(lambda s,p:(p[0],))
    return dict(nS=len(src),nORD=len(ordt),nNEG=len(neg),delta=len(src)-len(neg),msz=msz,deg=sorted(deg),rdeg=sorted(rd),fail_minedge=f_minedge,m=m)

def connected(n,E):
    par=list(range(n))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for (u,v) in E:
        ru,rv=find(u),find(v)
        if ru!=rv: par[ru]=rv
    return len({find(v) for v in range(n)})==1

def rand_hard(n,m,T,seed,tries=2000):
    rng=random.Random(seed)
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    for _ in range(tries):
        rng.shuffle(allE); E=sorted(allE[:m])
        if not connected(n,E): continue
        if any((min(T[i],T[j]),max(T[i],T[j])) in E for i in range(3) for j in range(i+1,3)): continue
        deg={v:0 for v in range(n)}
        for (u,v) in E: deg[u]+=1; deg[v]+=1
        nt=[v for v in range(n) if v not in T]
        if any(deg[v]<3 for v in nt): continue
        return E
    return None

print('graph | |S| |ORD| |NEG| delta | match | Ldeg | Rdeg | rulefail')
allpm=True; alld=True
cnt=0
for n in range(6,11):
    m=2*n-4
    for s in range(4):
        E=rand_hard(n,m,(0,1,2),s*104729+n)
        if E is None:
            print('n=%d s=%d no hard sample'%(n,s)); continue
        r=analyze(n,E,(0,1,2)); cnt+=1
        allpm = allpm and (r['msz']==r['nS'])
        alld = alld and (r['delta']==0)
        print('n=%2d m=%2d s=%d | %3d %3d %3d %2d | %3d/%3d | %s | %s | %d'%(n,m,s,r['nS'],r['nORD'],r['nNEG'],r['delta'],r['msz'],r['nS'],r['deg'],r['rdeg'],r['fail_minedge']))
print('graphs',cnt,'ALL PM:',allpm,'ALL delta=0:',alld)