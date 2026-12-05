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
    m=len(E); full=(1<<m)-1; M={}
    for mask in range(1<<m):
        A=comp_info(n,E,mask)
        if A is None: continue
        B=comp_info(n,E,full^mask)
        if B is None: continue
        k=(typ(A,T),typ(B,T)); M[k]=M.get(k,0)+1
    return M

def delta_ordered(M):
    return M.get(('S','I'),0)-(M.get(('P','T1'),0)+M.get(('P','T2'),0)+M.get(('T1','T2'),0))

def delta_unordered(M):
    # U_SI = M_SI ; U_cross = (sum all six ordered crossing)/2
    six=0
    for q in [('P','T1'),('P','T2'),('T1','T2'),('T1','P'),('T2','P'),('T2','T1')]:
        six+=M.get(q,0)
    return M.get(('S','I'),0)-six//2, six%2

def connected(n,E):
    par=list(range(n))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for (u,v) in E:
        ru,rv=find(u),find(v)
        if ru!=rv: par[ru]=rv
    return len({find(v) for v in range(n)})==1

def rand(n,m,seed):
    rng=random.Random(seed)
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    for _ in range(4000):
        rng.shuffle(allE); E=sorted(allE[:m])
        if not connected(n,E): continue
        T=(0,1,2)
        if any((min(T[i],T[j]),max(T[i],T[j])) in E for i in range(3) for j in range(i+1,3)): continue
        return E, T
    return None, None

perms=list(itertools.permutations((0,1,2)))
cnt=0; inv=0; eq=0; nz=0
for n in range(5,9):
    m=2*n-5
    for s in range(4):
        E,T=rand(n,m,s*104729+n)
        if E is None: continue
        ds=[]; d2=[]
        for p in perms:
            M=tmatrix(n,E,p)
            ds.append(delta_ordered(M))
            d2.append(delta_unordered(M))
        cnt+=1
        inv += (len(set(ds))==1)
        eq += all(a==b[0] and b[1]==0 for a,b in zip(ds,d2))
        if ds[0]!=0: nz+=1; print('n=%d m=%d s=%d ordered deltas %s unordered %s'%(n,m,s,ds,[x[0] for x in d2]))
print('graphs',cnt,'perm-invariant',inv,'unordered==ordered',eq,'nonzero cases',nz)