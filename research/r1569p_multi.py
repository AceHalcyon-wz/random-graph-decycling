import itertools, sys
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

n=5; pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
TT={(0,1),(0,2),(1,2)}
allowed=[p for p in pairs if p not in TT]
print('allowed pairs',allowed)
bad=[]; tot=0; dz=0
for comb in itertools.combinations_with_replacement(allowed,6):
    edges=sorted(comb)
    d,cnt=delta(n,edges)
    tot+=1
    if d!=0: bad.append((edges,d))
print('multigraphs tested',tot,'delta nonzero',len(bad))
for e,d in bad[:8]: print(e,d)
# also check whether connected matters
import collections
def conn(n,E):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for (u,v) in E:
        ru,rv=f(u),f(v)
        if ru!=rv: par[ru]=rv
    return len({f(v) for v in range(n)})==1
print('of bad, connected',sum(1 for e,d in bad if conn(n,e)),'disconnected',sum(1 for e,d in bad if not conn(n,e)))