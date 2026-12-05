import itertools, sys
from fractions import Fraction

def laplacian(n,E):
    L=[[0]*n for _ in range(n)]
    for (u,v) in E:
        L[u][u]+=1; L[v][v]+=1; L[u][v]-=1; L[v][u]-=1
    return L

def detI(M):
    n=len(M)
    if n==0: return 1
    A=[[Fraction(x) for x in row] for row in M]
    d=Fraction(1)
    for c in range(n):
        p=None
        for k in range(c,n):
            if A[k][c]!=0: p=k; break
        if p is None: return 0
        if p!=c: A[c],A[p]=A[p],A[c]; d=-d
        d*=A[c][c]
        inv=Fraction(1,1)/A[c][c]
        for k in range(c+1,n):
            if A[k][c]!=0:
                f=A[k][c]*inv
                for j in range(c,n): A[k][j]-=f*A[c][j]
    return d

def subdet(L,idx):
    return detI([[L[i][j] for j in idx] for i in idx])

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

def classify(n,E,T=(0,1,2)):
    m=len(E); full=(1<<m)-1
    c={}
    for mask in range(1<<m):
        A=comps(n,E,mask)
        if A is None: continue
        B=comps(n,E,full^mask)
        if B is None: continue
        t=(typ(A,T),typ(B,T)); c[t]=c.get(t,0)+1
    return c

n=5; m=6; T=(0,1,2)
pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
rows=[]
for E in itertools.combinations(pairs,m):
    E=list(E)
    c=classify(n,E,T)
    NSI=c.get(('S','I'),0)
    NEG=c.get(('P','T1'),0)+c.get(('P','T2'),0)+c.get(('T1','T2'),0)
    if NSI==0 and NEG==0: continue
    L=laplacian(n,E)
    tau=int(subdet(L,list(range(1,n))))
    F3=subdet(L,[3,4])
    F2_01=subdet(L,[2,3,4]) if n>=4 else 0
    rows.append((tuple(E),NSI,NEG,tau,F3,F2_01,c))
print('rows',len(rows))
bad=[(r[1]-r[2]) for r in rows if r[1]!=r[2]]
print('delta nonzero rows',len(bad), bad[:10])
print('sample: E, NSI, NEG, tau, F3, F2_01')
for r in rows[:20]: print(r[0], r[1], r[2], r[3], r[4], r[5])
# look for relation NSI vs F3, tau
import collections
cnt=collections.Counter((r[1],r[4],r[3]) for r in rows)
print('distinct (NSI,F3,tau) count',len(cnt))
for k,v in list(cnt.items())[:25]: print(k,v)