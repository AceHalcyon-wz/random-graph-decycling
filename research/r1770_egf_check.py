
import sys, itertools, math
from fractions import Fraction as F
sys.stdout.reconfigure(encoding='utf-8')
def pairings(items):
    if not items: yield []; return
    a=items[0]
    for i in range(1,len(items)):
        for p in pairings(items[1:i]+items[i+1:]):
            yield [(a,items[i])]+p
def alluni_count(deg):
    """number of pairings of stubs with every component unicyclic"""
    k=len(deg); stubs=[]
    for i,x in enumerate(deg): stubs += [i]*x
    if len(stubs)%2: return 0
    tot=0
    for P in pairings(stubs):
        par=list(range(k))
        def find(x):
            while par[x]!=x: par[x]=par[par[x]]; x=par[x]
            return x
        for u,v in P:
            ra,rb=find(u),find(v)
            if ra!=rb: par[ra]=rb
        comp={}
        for i in range(k): comp.setdefault(find(i),[0,0])[0]+=1
        for u,v in P: comp[find(u)][1]+=1
        if all(comp[r][1]==comp[r][0] for r in comp): tot+=1
    return tot
def q_bin(d):
    return [F(math.comb(d,j))*(F(2,d)**j)*(F(d-2,d)**(d-j)) for j in range(d+1)]
def exact_sum(d,k):
    q=q_bin(d); tot=F(0)
    for deg in itertools.product(range(d+1),repeat=k):
        w=F(1)
        for x in deg: w*=q[x]
        if w==0: continue
        tot+= w*alluni_count(list(deg))
    return tot
# ---- EGF side (formal power series with Fractions) ----
def series_mul(a,b,N):
    c=[F(0)]*(N+1)
    for i,x in enumerate(a):
        if x==0: continue
        for j,y in enumerate(b):
            if i+j<=N: c[i+j]+=x*y
    return c
def series_inv(a,N):
    inv=[F(1)/a[0]]
    for n in range(1,N+1):
        s=sum(a[i]*inv[n-i] for i in range(1,n+1))
        inv.append(-s/a[0])
    return inv
def egf_coeffs(d,N):
    q=q_bin(d)
    g=[math.factorial(j)*q[j] for j in range(d+1)]
    # B = x*phi(B), phi(u)=sum_j (g(j+1)/j!) u^j   -> iterate
    B=[F(0)]*(N+1)
    for _ in range(50):
        phi=[F(0)]*(N+1)   # phi as series in B: coefficients c_j = g(j+1)/j!
        for j in range(d):
            cj=g[j+1]/math.factorial(j)
            if cj==0: continue
            # phi += cj * B^j
            p=[F(0)]*(N+1); p[0]=F(1)
            for _ in range(j): p=series_mul(p,B,N)
            for i in range(N+1): phi[i]+=cj*p[i]
        newB=[F(0)]*(N+1)
        for i in range(N): newB[i+1]=phi[i]
        if newB==B: break
        B=newB
    # phi2(x)=x*sum_j (g(j+2)/j!) B^j
    phi2=[F(0)]*(N+1)
    for j in range(d-1):
        cj=g[j+2]/math.factorial(j)
        if cj==0: continue
        p=[F(0)]*(N+1); p[0]=F(1)
        for _ in range(j): p=series_mul(p,B,N)
        for i in range(N):
            if i+1<=N: phi2[i+1]+=cj*p[i]
    # U = -1/2 ln(1-phi2) - 1/4 phi2^2 + 1/2 B^2
    one_minus=[F(0)]*(N+1); one_minus[0]=F(1)
    for i in range(1,N+1): one_minus[i]=-phi2[i]
    inv=series_inv(one_minus,N)
    # ln(1-phi2) = -sum inv_k phi2^k/k ;  use derivative/integral: derive ln series via: ln(1-u) = -sum u^n/n
    # simpler: ln(1-phi2) = integral of (-phi2')/one_minus  -> do directly with series: L = -sum_{n>=1} phi2^n/n
    L=[F(0)]*(N+1); cur=[F(0)]*(N+1); cur[0]=F(1)
    for n in range(1,N+1):
        cur=series_mul(cur,phi2,N)
        for i in range(N+1): L[i]-=cur[i]/n
    U=[F(0)]*(N+1)
    for i in range(N+1): U[i]= -L[i]/2
    p2sq=series_mul(phi2,phi2,N)
    Bsq=series_mul(B,B,N)
    for i in range(N+1): U[i] += -p2sq[i]/4 + Bsq[i]/2
    # F=exp(U)
    Fc=[F(0)]*(N+1); Fc[0]=F(1)
    for n in range(1,N+1):
        s=sum((i)*U[i]*Fc[n-i] for i in range(1,n+1))
        Fc[n]=s/n
    return [Fc[n]*math.factorial(n) for n in range(N+1)]
for d in (3,4):
    N=6 if d==3 else 5
    c=egf_coeffs(d,N)
    print('d=%d EGF coeffs k![x^k]exp(U):'%d,[str(x) for x in c])
    for k in range(1,4 if d==4 else 4):
        if k> (4 if d==3 else 3): break
        try:
            ex=exact_sum(d,k)
        except Exception as e:
            print('  enum fail',e); continue
        print('   k=%d  exact=%s  egf=%s  EQ=%s  float_exact=%.8f'%(k,ex,c[k],ex==c[k],float(ex)))
