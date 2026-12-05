import itertools, random, sys
from fractions import Fraction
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

def part_of(lab,T):
    ids={}; out=[]
    for t in T:
        r=lab[t]
        if r not in ids: ids[r]=len(ids)
        out.append(ids[r])
    return tuple(out)

PARTS=[]
def gen(i,mx,cur):
    if i==4: PARTS.append(tuple(cur)); return
    for b in range(mx+2):
        cur.append(b); gen(i+1,max(mx,b),cur); cur.pop()
gen(0,-1,[])
PARTS=sorted(set(PARTS)); idx={p:i for i,p in enumerate(PARTS)}; P=len(PARTS)
print('PARTS',P,PARTS)

def counts(n,edges,T):
    m=len(edges); full=(1<<m)-1
    M=[[0]*P for _ in range(P)]
    for mask in range(1<<m):
        A=comps(n,edges,mask)
        if A is None: continue
        B=comps(n,edges,full^mask)
        if B is None: continue
        M[idx[part_of(A,T)]][idx[part_of(B,T)]]+=1
    return M

def symvec(M):
    v=[]
    for i in range(P):
        for j in range(i,P): v.append(M[i][j])
    return v

def relations(rows,ncol):
    A=[[Fraction(x) for x in r] for r in rows]
    nrow=len(A); piv=[]; r=0
    for c in range(ncol):
        p=None
        for k in range(r,nrow):
            if A[k][c]!=0: p=k; break
        if p is None: continue
        A[r],A[p]=A[p],A[r]
        pv=A[r][c]; A[r]=[x/pv for x in A[r]]
        for k in range(nrow):
            if k!=r and A[k][c]!=0:
                f=A[k][c]; A[k]=[a-f*b for a,b in zip(A[k],A[r])]
        piv.append(c); r+=1
        if r==nrow: break
    free=[c for c in range(ncol) if c not in piv]
    basis=[]
    for f in free:
        v=[Fraction(0)]*ncol; v[f]=Fraction(1)
        for k,pc in enumerate(piv): v[pc]=-A[k][f]
        basis.append(v)
    return basis,piv

def decode(k,P):
    i=0
    while k>=P-i: k-=P-i; i+=1
    return i,i+k

n=6; m=8; T=(0,1,2,3)
pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
rng=random.Random(20261023)
graphs=[sorted(rng.sample(pairs,m)) for _ in range(300)]
NA=[(i,4) for i in range(4)]+[(i,5) for i in range(4)]+[(4,5)]
graphs+=[sorted(rng.sample(NA,m)) for _ in range(6)]
rows=[]; seen=set()
for E in graphs:
    key=tuple(E)
    if key in seen: continue
    seen.add(key); rows.append(symvec(counts(n,E,T)))
print('graphs',len(rows),'ncol',len(rows[0]))
basis,piv=relations(rows,len(rows[0]))
print('rank',len(piv),'nulldim',len(basis))
nontr=[v for v in basis if sum(1 for x in v if x!=0)>2]
print('nontrivial (support>2):',len(nontr))
for v in nontr:
    print('--- support',sum(1 for x in v if x!=0))
    for k,co in enumerate(v):
        if co!=0:
            i,j=decode(k,P); print('   ',str(co),PARTS[i],PARTS[j])