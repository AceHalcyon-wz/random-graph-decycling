
import sys, math, itertools
sys.stdout.reconfigure(encoding='utf-8')
def smul(a,b,N):
    c=[0.0]*(N+1)
    for i in range(N+1):
        ai=a[i]
        if ai==0: continue
        for j in range(N+1-i):
            bj=b[j]
            if bj: c[i+j]+=ai*bj
    return c
def sinv(a,N):
    inv=[0.0]*(N+1); inv[0]=1.0/a[0]
    for n in range(1,N+1):
        s=0.0
        for i in range(1,n+1): s+=a[i]*inv[n-i]
        inv[n]=-s*inv[0]
    return inv
def ssqrt(a,N):
    r=[0.0]*(N+1); r[0]=math.sqrt(a[0])
    for n in range(1,N+1):
        s=0.0
        for i in range(1,n): s+=r[i]*r[n-i]
        r[n]=(a[n]-s)/(2*r[0])
    return r
def gcoef(d,j): return math.factorial(j)*math.comb(d,j)/2.0**d
def series(d,N):
    # unscaled: P = x*phi(P), phi(u)=sum_r g(r+1)u^r/r!
    phi=[0.0]*(N+1)
    for r in range(d): phi[r]=gcoef(d,r+1)/math.factorial(r)
    P=[0.0]*(N+1)
    for _ in range(1000):
        acc=[0.0]*(N+1); p=[0.0]*(N+1); p[0]=1.0
        for r in range(d):
            cr=phi[r]
            if cr:
                for i in range(N+1): acc[i]+=cr*p[i]
            p=smul(p,P,N)
        new=[0.0]*(N+1)
        for i in range(N): new[i+1]=acc[i]
        done=max(abs(new[i]-P[i]) for i in range(N+1))<1e-19
        P=new
        if done: break
    # F = sqrt((1+P)/(1+(2-d)P))  [phi_full=(d-1)P/(1+P) for Bin(1/2) weights]
    num=[0.0]*(N+1); num[0]=1.0
    for i in range(1,N+1): num[i]=P[i]
    den=[0.0]*(N+1); den[0]=1.0
    for i in range(1,N+1): den[i]=(2-d)*P[i]
    F=ssqrt(smul(num,sinv(den,N),N),N)
    acc=[0.0]*(N+1); p=[0.0]*(N+1); p[0]=1.0
    for j in range(d+1):
        cj=gcoef(d,j)/math.factorial(j)
        if cj:
            for i in range(N+1): acc[i]+=cj*p[i]
        p=smul(p,P,N)
    V=[0.0]*(N+1)
    for i in range(N): V[i+1]=acc[i]
    P2=smul(P,P,N)
    T=[V[i]-(P2[i]/2 if i>0 else 0) for i in range(N+1)]
    return P,F,T
def Etree_series(d,k):
    P,F,T=series(d,k+2)
    TF=smul(T,F,k+2)
    return TF[k]/F[k]
# exact enumeration for d=3,n=4: k=3,m=1, stubs 9, choose 6, pair 15
def pairings(items):
    if not items: yield []; return
    a=items[0]
    for i in range(1,len(items)):
        for p in pairings(items[1:i]+items[i+1:]): yield [(a,items[i])]+p
def exact_tree(d,n):
    k=(d*n)//(2*d-2); N=d*k
    stubs=list(range(N))
    # stub i belongs to vertex i//d
    tot=0.0; cnt=0
    for S in itertools.combinations(stubs,2*k):
        deg=[0]*k
        for s in S: deg[s//d]+=1
        pairs=list(pairings(list(S)))
        for P in pairs:
            par=list(range(k))
            def find(x):
                while par[x]!=x: par[x]=par[par[x]]; x=par[x]
                return x
            for u,v in P:
                ru,rv=find(u//d),find(v//d)
                if ru!=rv: par[ru]=rv
            comp={}
            for v in range(k): comp.setdefault(find(v),[0,0])[0]+=1
            for u,v in P: comp[find(u//d)][1]+=1
            nt=sum(1 for r in comp if comp[r][1]==comp[r][0]-1)
            tot+=nt; cnt+=1
    return tot/cnt,cnt,k
e,c,k=exact_tree(3,4)
print('exact d=3 n=4 (k=%d): E[#tree]=%.10f  (%d configs)   series=%.10f'%(k,e,c,Etree_series(3,k)))
e2,c2,k2=exact_tree(3,8) if False else (None,None,None)
print('series E[#tree] for d=3: ', [round(Etree_series(3,k),5) for k in range(1,9)])
print('series E[#tree] for d=4: ', [round(Etree_series(4,k),5) for k in range(1,9)])
# limits T(rho) with correct P*=1/(d-2)
for d in (3,4,5,6,7,8):
    Pstar=1.0/(d-2)
    G=lambda u: ((1+u)/2)**d
    Gp=lambda u: (d/2)*((1+u)/2)**(d-1)
    rho=Pstar/Gp(Pstar)
    Tlim=rho*G(Pstar)-Pstar*Pstar/2
    print('d=%d  P*=%.6f rho=%.6f T(rho)=%.6f'%(d,Pstar,rho,Tlim))
