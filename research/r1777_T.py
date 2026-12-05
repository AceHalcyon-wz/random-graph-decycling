
import sys, math, itertools, random
sys.stdout.reconfigure(encoding='utf-8')
def gcoef(d,j): return math.factorial(j)*math.comb(d,j)/2.0**d
def smul(a,b,N):
    c=[0.0]*(N+1)
    for i in range(N+1):
        ai=a[i]
        if ai==0: continue
        for j in range(N+1-i):
            bj=b[j]
            if bj: c[i+j]+=ai*bj
    return c
def T_bruteforce(d,N):
    # T_s = 1/s! sum over prufer sequences of prod g(deg)
    T=[0.0]*(N+1)
    for s in range(1,N+1):
        if s==1:
            T[1]=gcoef(d,0); continue
        tot=0.0
        for seq in itertools.product(range(s),repeat=s-2):
            deg=[1]*s
            for v in seq: deg[v]+=1
            w=1.0
            for v in range(s): w*=gcoef(d,deg[v])
            tot+=w
        T[s]=tot/math.factorial(s)
    return T
def T_series(d,N):
    # P = x phi(P), phi(u)=sum_r g(r+1) u^r/r!
    phi=[0.0]*(N+1)
    for r in range(d): phi[r]=gcoef(d,r+1)/math.factorial(r)
    P=[0.0]*(N+1)
    for _ in range(500):
        # compute phi(P)
        acc=[0.0]*(N+1); p=[0.0]*(N+1); p[0]=1.0
        for r in range(d):
            cr=phi[r]
            if cr:
                for i in range(N+1): acc[i]+=cr*p[i]
            p=smul(p,P,N)
        new=[0.0]*(N+1)
        for i in range(N): new[i+1]=acc[i]
        if max(abs(new[i]-P[i]) for i in range(N+1))<1e-18: P=new; break
        P=new
    # V = x*sum_j g(j) P^j/j!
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
    return T,P,V,P2
for d in (3,4):
    N=6
    Tb=T_bruteforce(d,N); Ts,_,_,_=T_series(d,N)
    print('d=%d  s: brute-force  vs  V-P^2/2'%d)
    for s in range(1,N+1):
        print('   s=%d  %.8f  %.8f  %s'%(s,Tb[s],Ts[s],'OK' if abs(Tb[s]-Ts[s])<1e-12 else 'MISMATCH'))
