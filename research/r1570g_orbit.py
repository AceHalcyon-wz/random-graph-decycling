import json, itertools
from fractions import Fraction

PARTS=[]
def gen(i,mx,cur):
    if i==4: PARTS.append(tuple(cur)); return
    for b in range(mx+2):
        cur.append(b); gen(i+1,max(mx,b),cur); cur.pop()
gen(0,-1,[])
PARTS=sorted(set(PARTS)); P=len(PARTS); idx={p:i for i,p in enumerate(PARTS)}

def coord(i,j):
    a,b=min(i,j),max(i,j)
    return sum(P-k for k in range(a))+ (b-a)

def decode(k):
    i=0
    while k>=P-i: k-=P-i; i+=1
    return i,i+k

data=json.load(open('research/r1570e_universal.json'))
multi=data['multi']
print('num multi',len(multi))
def parse(rel):
    v=[Fraction(0)]*120
    for (co,p1,p2) in rel:
        i=idx[tuple(p1)]; j=idx[tuple(p2)]
        v[coord(i,j)]+=Fraction(co)
    return v
rels=[parse(r) for r in multi]

def perm_part(p,sigma):
    # sigma: tuple giving new label of each original position; partition label array p over positions 0..3
    # apply: new array q where q[sigma[i]] = p[i]; then canonicalize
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
        pi=perm_part(PARTS[i],sigma); pj=perm_part(PARTS[j],sigma)
        a,b=idx[pi],idx[pj]
        out[coord(a,b)]+=co
    return out

def rank(vecs):
    A=[[Fraction(x) for x in v] for v in vecs]
    nrow=len(A); ncol=120; piv=[]; r=0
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
    return r

print('rank of 6 relations:',rank(rels))
# S4 orbit of first relation
perms=list(itertools.permutations(range(4)))
orb=[perm_rel(rels[0],s) for s in perms]
print('orbit size',len(orb),'orbit rank',rank(orb))
# check each of the 6 relations lies in orbit span
oRank=rank(orb)
print('orbit rank == 6 relation space?', oRank==rank(rels))
# check every relation is in span of orbit (rank of orbit+rel unchanged)
for k,v in enumerate(rels):
    print('rel',k,'in orbit span:',rank(orb+[v])==oRank)