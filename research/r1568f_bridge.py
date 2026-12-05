import random
exec(open('research/r1568b_nullspace.py').read().split('random.seed')[0])

def N_total(n,edges):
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
for trial in range(60):
    n=random.choice([5,6,7]); m=random.randint(3,min(2*n-2,9))
    E=rand_graph(n,m)
    deg={v:0 for v in range(n)}
    for (u,v) in E: deg[u]+=1; deg[v]+=1
    for z in range(3,n):
        if deg[z]!=1: continue
        keep=[v for v in range(n) if v!=z]
        n0,e0,t0=relabel(n,E,terms,keep)
        M0=type_matrix(n0,e0,t0)
        pred=[[2*M0[i][j] for j in range(5)] for i in range(5)]
        t+=1
        if not M_eq(type_matrix(n,E,terms),pred): f+=1; print(' leaf fail',n,E,z)
print(' leaf entrywise tests',t,'fails',f)

print('=== (E) bridge law entrywise: M(U) = 2*N(B)*M(A) (bridge added) ===')
f=0; t=0
for trial in range(30):
    nA=random.choice([5,6]); mA=random.randint(3,min(2*nA-4,7))
    EA=rand_graph(nA,mA)
    nB=random.choice([2,3,4]); mB=random.randint(1,max(1,min(nB*(nB-1)//2,3)))
    EB=rand_graph(nB,mB)
    a=3 if nA>3 else 2
    nU=nA+nB
    EU=list(EA)+[(u+nA,v+nA) for (u,v) in EB]+[(a,nA)]
    NB=N_total(nB,EB)
    MA=type_matrix(nA,EA,terms); MU=type_matrix(nU,EU,terms)
    pred=[[2*NB*MA[i][j] for j in range(5)] for i in range(5)]
    t+=1
    if not M_eq(MU,pred):
        f+=1
        if f<=3: print(' bridge fail nA=%d EA=%s nB=%d EB=%s NB=%d'%(nA,EA,nB,EB,NB))
print(' bridge entrywise tests',t,'fails',f)

print('=== (G) bridge at boundary check: deficiency shift ===')
# U = A + bridge + B: D(U)=2n-m; A has D_A, B has D_B
for nA,mA,nB,mB in [(5,6,3,2),(6,8,2,1),(7,10,2,1)]:
    print('  nA=%d mA=%d D_A=%d ; nB=%d mB=%d D_B=%d ; U: n=%d m=%d D=%d'%(
      nA,mA,2*nA-mA,nB,mB,2*nB-mB,nA+nB,mA+mB+1,2*(nA+nB)-(mA+mB+1)))