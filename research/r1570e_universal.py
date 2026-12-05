import itertools, random, sys, json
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

def counts_vec(n,edges,T):
    m=len(edges); full=(1<<m)-1
    M=[[0]*P for _ in range(P)]
    for mask in range(1<<m):
        A=comps(n,edges,mask)
        if A is None: continue
        B=comps(n,edges,full^mask)
        if B is None: continue
        M[idx[part_of(A,T)]][idx[part_of(B,T)]]+=1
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

T=(0,1,2,3)
rng=random.Random(20261024)
rows=[]
for (n,m,ntr) in [(5,6,100),(6,8,100),(7,10,60),(8,12,30)]:
    pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    seen=set()
    for _ in range(ntr):
        E=tuple(sorted(rng.sample(pairs,m)))
        if E in seen: continue
        seen.add(E)
        rows.append(counts_vec(n,E,T))
print('total graphs',len(rows),'ncol',len(rows[0]),flush=True)
basis,piv=relations(rows,len(rows[0]))
print('rank',len(piv),'nulldim',len(basis),flush=True)
vacs=[]; sup2=[]; multi=[]
for v in basis:
    nz=[k for k,co in enumerate(v) if co!=0]
    terms=[]
    for k in nz:
        i,j=decode(k,P); terms.append((str(v[k]),PARTS[i],PARTS[j]))
    if len(nz)==1: vacs.append(terms)
    elif len(nz)==2: sup2.append(terms)
    else: multi.append(terms)
print('vacancy relations',len(vacs),'support2',len(sup2),'multi',len(multi),flush=True)
print('--- MULTI relations ---',flush=True)
for t in multi: print('REL',t,flush=True)
print('--- SUPPORT2 relations ---',flush=True)
for t in sup2: print('EQ',t,flush=True)
json.dump({'rank':len(piv),'nulldim':len(basis),'vac':[[list(x) for x in t] for t in vacs],
           'sup2':[[list(x) for x in t] for t in sup2],'multi':[[list(x) for x in t] for t in multi]},
          open('research/r1570e_universal.json','w'),indent=0)