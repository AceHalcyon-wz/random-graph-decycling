# -*- coding: utf-8 -*-
import json, itertools
from fractions import Fraction

def gen(i,mx,cur):
    if i==4:
        yield tuple(cur); return
    for b in range(mx+2):
        cur.append(b); yield from gen(i+1,max(mx,b),cur); cur.pop()
PARTS=sorted(set(gen(0,-1,[]))); P=len(PARTS); idx={p:i for i,p in enumerate(PARTS)}
def coord(i,j):
    a,b=min(i,j),max(i,j)
    return sum(P-k for k in range(a))+(b-a)
def decode(k):
    i=0
    while k>=P-i: k-=P-i; i+=1
    return i,i+k
NAMES={}
def nm(p):
    blocks={}
    for pos,lab in enumerate(p):
        blocks.setdefault(lab,[]).append(pos+1)
    return '|'.join(''.join(str(x) for x in blocks[k]) for k in sorted(blocks))
for p in PARTS: NAMES[p]=nm(p)
data=json.load(open('research/r1570e_universal.json'))
rels=[]
for rel in data['multi']:
    v=[Fraction(0)]*120
    for (co,p1,p2) in rel:
        v[coord(idx[tuple(p1)],idx[tuple(p2)])]+=Fraction(co)
    rels.append(v)
def perm_part(p,sigma):
    q=[None]*4
    for i in range(4): q[sigma[i]]=p[i]
    ids={}; out=[]
    for x in q:
        if x not in ids: ids[x]=len(ids)
        out.append(ids[x])
    return tuple(out)
def perm_rel(v,sigma):
    out=[Fraction(0)]*120
    for k,co in enumerate(v):
        if co==0: continue
        i,j=decode(k)
        out[coord(idx[perm_part(PARTS[i],sigma)],idx[perm_part(PARTS[j],sigma)])]+=co
    return out
def rank(vecs):
    A=[[Fraction(x) for x in v] for v in vecs]; nrow=len(A); r=0
    for c in range(120):
        p=None
        for k in range(r,nrow):
            if A[k][c]!=0: p=k; break
        if p is None: continue
        A[r],A[p]=A[p],A[r]; pv=A[r][c]; A[r]=[x/pv for x in A[r]]
        for k in range(nrow):
            if k!=r and A[k][c]!=0:
                f=A[k][c]; A[k]=[a-f*b for a,b in zip(A[k],A[r])]
        r+=1
        if r==nrow: break
    return r
perms=list(itertools.permutations(range(4)))
# basis of relation space: use first 6 independent from all orbits
pool=[]
for s in perms: pool.append(perm_rel(rels[0],s))
basis=[]
for v in pool:
    if rank(basis+[v])>len(basis): basis.append(v)
    if len(basis)==6: break
print('basis size',len(basis))
def reduced(v):
    # scale to integer primitive
    from math import gcd
    den=1
    for x in v: den=den*x.denominator//gcd(den,x.denominator) if x.denominator else den
    ints=[int(x*den) for x in v]
    g=0
    for x in ints: g=gcd(g,abs(x))
    if g: ints=[x//g for x in ints]
    return ints
# character of S4 action on relation space: use permutation matrices in the 120-dim, restrict via basis (least squares? instead compute trace of action by counting fixed vectors: trace = dim of fixed space? no). 
# Compute matrices of action on basis via coordinates: build matrix B (6x120); action g: v -> g.v. Solve coordinates.
def matmul_action(g):
    cols=[]
    for v in basis:
        w=perm_rel(v,g)
        cols.append(w)
    return cols
# solve representation matrix: express w in basis (basis independent), use row-reduction on 120 x 6
def solve_coeffs(w):
    # build augmented system: columns = basis vectors (as vectors in R^120), solve Bc = w
    n=120; m=len(basis)
    A=[[basis[j][i] for j in range(m)]+[w[i]] for i in range(n)]
    r=0; piv=[]
    for c in range(m):
        p=None
        for k in range(r,n):
            if A[k][c]!=0: p=k; break
        if p is None: continue
        A[r],A[p]=A[p],A[r]; pv=A[r][c]; A[r]=[x/pv for x in A[r]]
        for k in range(n):
            if k!=r and A[k][c]!=0:
                f=A[k][c]; A[k]=[a-f*b for a,b in zip(A[k],A[r])]
        piv.append(c); r+=1
    sol=[Fraction(0)]*m
    for k,c in enumerate(piv):
        sol[c]=A[k][m]
    # verify
    for i in range(n):
        s=sum(basis[j][i]*sol[j] for j in range(m))
        assert s==w[i], 'not in span'
    return sol
chars={}
for g in perms:
    cols=[solve_coeffs(perm_rel(v,g)) for v in basis]
    # matrix M with columns = coords of g.basis_i; trace
    tr=sum(cols[i][i] for i in range(6))
    cyc=[]; seen=[False]*4
    for i in range(4):
        if seen[i]: continue
        L=0; j=i
        while not seen[j]: seen[j]=True; j=g[j]; L+=1
        cyc.append(L)
    ct=tuple(sorted(cyc,reverse=True))
    chars.setdefault(ct,set()).add(tr)
print('S4 characters of relation space:')
for k,v in sorted(chars.items()): print(' cycletype',k,'trace',v)
# orbit sums: projection onto trivial rep
orb_sum=[Fraction(0)]*120
for s in perms:
    v=perm_rel(rels[0],s)
    for i in range(120): orb_sum[i]+=v[i]
red=reduced(orb_sum)
items=[(red[k],decode(k)) for k in range(120) if red[k]!=0]
print('orbit-sum relation entries:',len(items))
for co,(i,j) in items: print('  ',co,NAMES[PARTS[i]],NAMES[PARTS[j]])
