import itertools, random, sys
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

def delta(n,edges,T=(0,1,2)):
    m=len(edges); full=(1<<m)-1
    cnt={}
    for mask in range(1<<m):
        A=comps(n,edges,mask)
        if A is None: continue
        B=comps(n,edges,full^mask)
        if B is None: continue
        key=(typ(A,T),typ(B,T))
        cnt[key]=cnt.get(key,0)+1
    d=cnt.get(('S','I'),0)-cnt.get(('P','T1'),0)-cnt.get(('P','T2'),0)-cnt.get(('T1','T2'),0)
    return d,cnt

def conn(n,E):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for (u,v) in E:
        ru,rv=f(u),f(v)
        if ru!=rv: par[ru]=rv
    return len({f(v) for v in range(n)})==1

# PART A: simple graphs n=5, m=6 including terminal-terminal edges
n=5; pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
bad=[]; tot=0
for comb in itertools.combinations(pairs,6):
    d,cnt=delta(n,list(comb)); tot+=1
    if d!=0: bad.append((list(comb),d,conn(n,list(comb))))
print('PART A simple n=5 m=6: tot',tot,'nonzero',len(bad))
for e,d,c in bad[:10]: print('  ',e,'delta',d,'conn',c)

# PART B: multigraph n=6, m=8, terminals (0,1,2), allowed incl terminal pairs? use all pairs
n=6; pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
rng=random.Random(20261023)
TT={(0,1),(0,2),(1,2)}
allowed=[p for p in pairs if p not in TT]
bad2=[]; tot2=0
sets=set()
while len(sets)<1500:
    sets.add(tuple(sorted(rng.choices(allowed,k=8))))
for comb in sorted(sets):
    d,cnt=delta(n,list(comb)); tot2+=1
    if d!=0: bad2.append((list(comb),d,conn(n,list(comb))))
print('PART B multigraph n=6 m=8 (no TT edges): tot',tot2,'nonzero',len(bad2))
for e,d,c in bad2[:6]: print('  ',e,'delta',d,'conn',c)