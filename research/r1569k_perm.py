import random, itertools, json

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

def tmatrix(n,E,T):
    m=len(E); full=(1<<m)-1
    M={}
    for mask in range(1<<m):
        A=comp_info(n,E,mask)
        if A is None: continue
        B=comp_info(n,E,full^mask)
        if B is None: continue
        k=(typ(A,T),typ(B,T)); M[k]=M.get(k,0)+1
    return M

def delta(M):
    return M.get(('S','I'),0)-(M.get(('P','T1'),0)+M.get(('P','T2'),0)+M.get(('T1','T2'),0))

def cube():
    E=[(i,i^d) for i in range(8) for d in (1,2,4) if i<(i^d)]
    return (8,sorted(E))

def connected(n,E):
    par=list(range(n))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for (u,v) in E:
        ru,rv=find(u),find(v)
        if ru!=rv: par[ru]=rv
    return len({find(v) for v in range(n)})==1

def randD4(n,seed):
    rng=random.Random(seed); m=2*n-4
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    for _ in range(4000):
        rng.shuffle(allE); E=sorted(allE[:m])
        if not connected(n,E): continue
        T=(0,1,2)
        if any((min(T[i],T[j]),max(T[i],T[j])) in E for i in range(3) for j in range(i+1,3)): continue
        return E
    return None

out={'cases':[],'perm_invariance':None}
n,E=cube(); T=(0,3,5); M=tmatrix(n,E,T)
perms=list(itertools.permutations(T))
ds=[delta(tmatrix(n,E,p)) for p in perms]
print('Q3 perms:',ds,'invariant:',len(set(ds))==1)
out['q3']={'n':n,'m':len(E),'T':list(T),'matrix':{str(k):v for k,v in sorted(M.items())},'delta':delta(M),'perm_deltas':ds}
cnt=0; inv=0; perms2=list(itertools.permutations((0,1,2)))
for n in range(5,10):
    for s in range(3):
        E=randD4(n,s*7919+n)
        if E is None: continue
        ds=[delta(tmatrix(n,E,p)) for p in perms2]
        cnt+=1; inv += (len(set(ds))==1)
        print('n=%d s=%d deltas %s'%(n,s,ds))
out['perm_invariance']={'graphs':cnt,'invariant':inv}
print('graphs',cnt,'invariant',inv)
json.dump(out, open('research/r1569a_results.json','w'), indent=1)