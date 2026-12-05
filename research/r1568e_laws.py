import random, itertools
exec(open('research/r1568b_nullspace.py').read().split('random.seed')[0])

def N_total(n,edges,terms):
    m=len(edges); full=(1<<m)-1; c=0
    for mask in range(1<<m):
        if labels_of(n,edges,mask) is None: continue
        if labels_of(n,edges,full^mask) is None: continue
        c+=1
    return c

def M_eq(A,B):
    return all(A[i][j]==B[i][j] for i in range(5) for j in range(5))

def relabel(n,edges,terms,keep):
    idx={v:i for i,v in enumerate(keep)}
    e2=[(idx[u],idx[v]) for (u,v) in edges if u in idx and v in idx]
    return len(keep), e2, tuple(idx[t] for t in terms)

random.seed(777)
def rand_graph(n,m):
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    random.shuffle(allE)
    return allE[:m]

terms=(0,1,2)
print('=== (A) leaf law entrywise: M(U) == 2 M(U-z) ===')
f=0; t=0
for trial in range(40):
    n=random.choice([5,6,7]); m=random.randint(3,min(2*n-2,9))
    E=rand_graph(n,m)
    deg={v:0 for v in range(n)}
    for (u,v) in E: deg[u]+=1; deg[v]+=1
    for z in range(3,n):
        if deg[z]!=1: continue
        keep=[v for v in range(n) if v!=z]
        n0,e0,t0=relabel(n,E,terms,keep)
        A=type_matrix(n,E,terms); B=[[2*type_matrix(n0,e0,t0)[i][j] for j in range(5)] for i in range(5)]
        t+=1
        if not M_eq(A,B): f+=1; print(' leaf fail',n,E,z)
print(' leaf entrywise tests',t,'fails',f)

print('=== (B) deg2 law entrywise: M(U) == 2M(U-z)+M(U-z+xy) ===')
f=0; t=0
for trial in range(40):
    n=random.choice([5,6,7]); m=random.randint(4,min(2*n-2,9))
    E=rand_graph(n,m)
    deg={v:0 for v in range(n)}; nb={v:[] for v in range(n)}
    for (u,v) in E: deg[u]+=1; deg[v]+=1; nb[u].append(v); nb[v].append(u)
    for z in range(3,n):
        if deg[z]!=2: continue
        x,y=nb[z]
        keep=[v for v in range(n) if v!=z]
        n0,e0,t0=relabel(n,E,terms,keep)
        i0=keep.index(x); i1=keep.index(y)
        M0=type_matrix(n0,e0,t0)
        e1=list(e0)+[(i0,i1)]
        M1=type_matrix(n0,e1,t0)
        pred=[[2*M0[i][j]+M1[i][j] for j in range(5)] for i in range(5)]
        t+=1
        if not M_eq(type_matrix(n,E,terms),pred): f+=1; print(' deg2 fail',n,E,z)
print(' deg2 entrywise tests',t,'fails',f)

print('=== (C) 2-path law entrywise h=2,3 ===')
f=0; t=0
for trial in range(20):
    n=random.choice([5,6]); m=random.randint(3,min(2*n-3,7))
    E=rand_graph(n,m); s,tv=0,1
    for h in (2,3):
        n2=n+h-1; E2=list(E); cur=s
        for i in range(h-1): E2.append((cur,n+i)); cur=n+i
        E2.append((cur,tv))
        E3=list(E)+[(s,tv)]
        M2=type_matrix(n2,E2,terms); M0=type_matrix(n,E,terms); M3=type_matrix(n,E3,terms)
        pred=[[(2**h-2)*M0[i][j]+M3[i][j] for j in range(5)] for i in range(5)]
        t+=1
        if not M_eq(M2,pred): f+=1; print(' path fail',n,h,E)
print(' path entrywise tests',t,'fails',f)

print('=== (D) 1-sum law entrywise: M(U) = N(U2)*M(U1) ===')
f=0; t=0
for trial in range(20):
    n1=random.choice([5,6]); m1=random.randint(4,min(2*n1-4,7))
    E1=rand_graph(n1,m1)
    n2=random.choice([3,4]); m2=random.randint(2,min(n2*(n2-1)//2,4))
    E2=rand_graph(n2,m2)
    # glue: identify U2 vertex 0 with U1 vertex c=3 (nonterminal)
    c=3
    shift={v:(c if v==0 else n1+v-1) for v in range(n2)}
    nU=n1+n2-1
    EU=list(E1)+[(shift[u],shift[v]) for (u,v) in E2]
    N2=N_total(n2,E2,(0,))
    M1=type_matrix(n1,E1,terms); MU=type_matrix(nU,EU,terms)
    pred=[[N2*M1[i][j] for j in range(5)] for i in range(5)]
    t+=1
    if not M_eq(MU,pred): f+=1; print(' onesum fail',n1,E1,n2,E2,N2)
print(' 1-sum entrywise tests',t,'fails',f)

print('=== (E) bridge law entrywise: M(U) = 2*N(B)*M(A) ===')
f=0; t=0
for trial in range(20):
    nA=random.choice([5,6]); mA=random.randint(4,min(2*nA-4,7))
    EA=rand_graph(nA,mA)
    nB=random.choice([3,4]); mB=random.randint(1,min(nB*(nB-1)//2,3))
    EB=rand_graph(nB,mB)
    # attach via bridge from A's vertex 4 to B's vertex 0
    a=4 if nA>4 else 3
    shiftB={v:(a if v==0 else nA+v-1) for v in range(nB)}
    nU=nA+nB-1
    EU=list(EA)+[(shiftB[u],shiftB[v]) for (u,v) in EB]
    NB=N_total(nB,EB,(0,))
    MA=type_matrix(nA,EA,terms); MU=type_matrix(nU,EU,terms)
    pred=[[2*NB*MA[i][j] for j in range(5)] for i in range(5)]
    t+=1
    if not M_eq(MU,pred): f+=1; print(' bridge fail',nA,EA,nB,EB,NB)
print(' bridge entrywise tests',t,'fails',f)

print('=== (F) vacuous Delta=0 at deficiency 3 (m=2n-3) and 2 (m=2n-2) ===')
f3=0; f2=0; t3=0; t2=0
for trial in range(40):
    n=random.choice([5,6]); m=2*n-3
    E=rand_graph(n,m)
    M=type_matrix(n,E,terms); d=M[0][4]-M[3][1]-M[3][2]-M[1][2]
    t3+=1
    if d!=0: f3+=1
    m2=2*n-2
    if m2<=n*(n-1)//2:
        E2=rand_graph(n,m2)
        M2=type_matrix(n,E2,terms); d2=M2[0][4]-M2[3][1]-M2[3][2]-M2[1][2]
        t2+=1
        if d2!=0: f2+=1
print(' deficiency3 tests',t3,'delta nonzero',f3,'; deficiency2 tests',t2,'delta nonzero',f2)