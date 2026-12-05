import random, itertools
from fractions import Fraction

TP=['S','T1','T2','P','I']
IDX={t:i for i,t in enumerate(TP)}

def labels_of(n, edges, mask):
    par=list(range(n))
    def find(x):
        while par[x]!=x:
            par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if (mask>>i)&1:
            ru,rv=find(u),find(v)
            if ru==rv: return None
            par[ru]=rv
    return tuple(find(x) for x in range(n))

def type_of(lab, terms):
    g,a,b=terms
    lg,la,lb=lab[g],lab[a],lab[b]
    if lg==la==lb: return 'I'
    if lg==la: return 'T1'
    if lg==lb: return 'T2'
    if la==lb: return 'P'
    return 'S'

def type_matrix(n, edges, terms):
    m=len(edges); full=(1<<m)-1; M=[[0]*5 for _ in range(5)]
    for mask in range(1<<m):
        la=labels_of(n,edges,mask)
        if la is None: continue
        lb=labels_of(n,edges,full^mask)
        if lb is None: continue
        M[IDX[type_of(la,terms)]][IDX[type_of(lb,terms)]]+=1
    return M

def symvec(M):
    v=[]
    for i in range(5):
        for j in range(i,5):
            v.append(Fraction(M[i][j]))
    return v

def nullspace(rows, dim):
    # rows: list of vectors (Fraction); return basis of null space
    A=[list(r) for r in rows]
    nr=len(A); piv=[]; r=0
    for c in range(dim):
        p=None
        for i in range(r,nr):
            if A[i][c]!=0: p=i; break
        if p is None: continue
        A[r],A[p]=A[p],A[r]
        piv.append(c)
        pv=A[r][c]
        A[r]=[x/pv for x in A[r]]
        for i in range(nr):
            if i!=r and A[i][c]!=0:
                f=A[i][c]
                A[i]=[A[i][k]-f*A[r][k] for k in range(dim)]
        r+=1
        if r==nr: break
    free=[c for c in range(dim) if c not in piv]
    basis=[]
    for fc in free:
        v=[Fraction(0)]*dim; v[fc]=Fraction(1)
        for k,pc in enumerate(piv):
            v[pc]=-A[k][fc]
        basis.append(v)
    return basis, r

def run(tag, graphs, dim=15):
    rows=[symvec(type_matrix(*g)) for g in graphs]
    basis,rank=nullspace(rows,dim)
    F=[Fraction(0)]*15
    # F = +1 on (S,I) ; -1 on (P,T1),(P,T2),(T1,T2)
    def pos(x,y):
        i,j=IDX[x],IDX[y]
        if i>j: i,j=j,i
        return i*5-i*(i-1)//2 + (j-i)
    F[pos('S','I')]+=1
    F[pos('P','T1')]-=1; F[pos('P','T2')]-=1; F[pos('T1','T2')]-=1
    inF=any(all(b[k]==basis[0][k]*b[0] for k in range(15)) for b in basis) if False else None
    inF=False
    for b in basis:
        nz=[k for k in range(15) if b[k]!=0]
        if not nz: continue
        c=F[nz[0]]/b[nz[0]]
        if all(F[k]==c*b[k] for k in range(15)): inF=True
    print('%s: graphs=%d rank=%d nulldim=%d F_in_null=%s' % (tag,len(graphs),rank,len(basis),inF))
    return basis,rank

random.seed(20261023)
def rand_graph(n,m):
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    random.shuffle(allE)
    return allE[:m]

def all_graphs(n,m):
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    return [list(c) for c in itertools.combinations(allE,m)]

terms=(0,1,2)
# boundary m=2n-4
g5=all_graphs(5,6)
r5=run('boundary n=5 m=6',[(5,e,terms) for e in g5])
g6=[rand_graph(6,8) for _ in range(120)]
r6=run('boundary n=6 m=8',[(6,e,terms) for e in g6])
g7=[rand_graph(7,10) for _ in range(100)]
r7=run('boundary n=7 m=10',[(7,e,terms) for e in g7])
g8=[rand_graph(8,12) for _ in range(60)]
r8=run('boundary n=8 m=12',[(8,e,terms) for e in g8])