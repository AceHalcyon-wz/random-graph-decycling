import random, itertools
from fractions import Fraction
exec(open('research/r1568b_nullspace.py').read().split('random.seed')[0])

random.seed(4242)
def rand_graph(n,m,exclude_tt=True):
    allE=[(i,j) for i in range(n) for j in range(i+1,n) if not (exclude_tt and i<3 and j<3)]
    random.shuffle(allE)
    return allE[:m]

def is_connected(n,E):
    par=list(range(n))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for (u,v) in E:
        ru,rv=find(u),find(v)
        if ru!=rv: par[ru]=rv
    return len(set(find(x) for x in range(n)))==1

terms=(0,1,2)

print('=== (A) entrywise path law test: M(U+z-path) vs 2M(U)+M(U+st) ===')
for trial in range(3):
    n=random.choice([5,6]);
    m=random.randint(4,min(2*n-4,8))
    E=rand_graph(n,m)
    s,t=0,1
    # build U' = U + s-z-t
    n2=n+1; E2=list(E)+[(s,n),(n,t)]
    M2=type_matrix(n2,E2,terms)
    M0=type_matrix(n,E,terms)
    E3=list(E)+[(s,t)]
    M3=type_matrix(n,E3,terms)
    pred=[[2*M0[i][j]+M3[i][j] for j in range(5)] for i in range(5)]
    diff=[[M2[i][j]-pred[i][j] for j in range(5)] for i in range(5)]
    nz=[(TP[i],TP[j],diff[i][j]) for i in range(5) for j in range(5) if diff[i][j]!=0]
    print(' n=%d m=%d : D=M(U+zpath)-[2M(U)+M(U+st)] nonzero:'%(n,m), nz[:8], '...cnt',len(nz))

print()
print('=== (C) Delta=0 on core boundary graphs, n=5..9 ===')
tot=0; bad=0; graphs=0
for n in range(5,10):
    m=2*n-4
    cnt=0; tries=0
    while cnt<8 and tries<4000:
        tries+=1
        E=rand_graph(n,m)
        if not is_connected(n,E): continue
        deg={v:0 for v in range(n)}
        for (u,v) in E: deg[u]+=1; deg[v]+=1
        if any(deg[v]<3 for v in range(3,n)): continue
        if any(deg[v]<1 for v in range(3)): continue
        M=type_matrix(n,E,terms)
        d=M[0][4]-M[3][1]-M[3][2]-M[1][2]
        graphs+=1; cnt+=1
        if d!=0: bad+=1; print('  BAD n=%d E=%s delta=%d'%(n,E,d))
    print('  n=%d core graphs tested %d'%(n,cnt))
print('core graphs',graphs,'delta nonzero',bad)

print()
print('=== (B) boundary null space incl n=9 ===')
allrows=[]
all_graphs_5=[list(c) for c in itertools.combinations([(i,j) for i in range(5) for j in range(i+1,5)],6)]
for e in all_graphs_5: allrows.append(symvec(type_matrix(5,e,terms)))
for n,mcount in [(6,120),(7,100),(8,60),(9,25)]:
    m=2*n-4; got=0; tries=0
    while got<mcount and tries<mcount*20:
        tries+=1
        E=rand_graph(n,m)
        allrows.append(symvec(type_matrix(n,E,terms))); got+=1
basis,rank=nullspace(allrows,15)
lab=[]
for i in range(5):
    for j in range(i,5): lab.append(TP[i]+'|'+TP[j])
print('TOTAL graphs',len(allrows),'rank',rank,'nulldim',len(basis))
for b in basis:
    ints=[int(x) for x in b]
    from math import gcd
    g=0
    for x in ints: g=gcd(g,abs(x))
    if g>1: ints=[x//g for x in ints]
    print('  REL:',', '.join('%s:%d'%(lab[k],ints[k]) for k in range(15) if ints[k]!=0))