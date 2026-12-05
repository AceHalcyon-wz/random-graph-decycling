# research/r2074_simple_decomp.py
# Simple-graph pf counting: exact stub-bijection decomposition + verification
# + weighted-structure EGF identity + rate-equality theorem (z_c = d! * z_inf)
import sys, itertools, math
from fractions import Fraction
from math import comb, factorial, log, lgamma, pi

sys.setrecursionlimit(10000)

# ---------------- exact brute force verification ----------------
def valid_structs(k, d):
    """enumerate graphs on k labelled vertices with every component unicyclic and max degree <= d"""
    E=[(i,j) for i in range(k) for j in range(i+1,k)]
    m=len(E)
    out=[]
    for mask in range(1<<m):
        adj=[[] for _ in range(k)]
        ok=True
        for b,(i,j) in enumerate(E):
            if (mask>>b)&1:
                adj[i].append(j); adj[j].append(i)
        deg=[len(a) for a in adj]
        if any(x>d for x in deg): continue
        seen=[False]*k; good=True
        for s in range(k):
            if seen[s]: continue
            st=[s]; seen[s]=True; vs=0; es=0
            while st:
                u=st.pop(); vs+=1; es+=len(adj[u])
                for v in adj[u]:
                    if not seen[v]: seen[v]=True; st.append(v)
            if es//2 != vs: good=False; break
        if good: out.append(deg)
    return out

def count_matrices(k, d, rows, caps):
    states={tuple([0]*k):1}
    for _ in range(rows):
        new={}
        for stt,c in states.items():
            free=[i for i in range(k) if stt[i]<caps[i]]
            for S in itertools.combinations(free,d):
                lst=list(stt)
                for i in S: lst[i]+=1
                t=tuple(lst); new[t]=new.get(t,0)+c
        states=new
    res=0
    for stt,c in states.items():
        if all(stt[i]==caps[i] for i in range(k)): res+=c
    return res

print('=== (A) exact stub-bijection decomposition at four points ===')
pts=[(3,4,1),(4,6,15),(3,8,19355),(4,9,1024380)]
known={(3,4):'4.0',(4,6):'3.0',(3,8):'8704/553',(4,9):'1596/271'}
for d,n,G in pts:
    k=d*n//(2*d-2)
    rows=n-k
    ds=valid_structs(k,d)
    S=0; W1=Fraction(0); hist={}
    for deg in ds:
        caps=[d-x for x in deg]
        c=count_matrices(k,d,rows,caps)
        S+=c
        w=Fraction(1)
        for r in caps: w*=Fraction(1,factorial(r))
        W1+=w
        hist[c]=hist.get(c,0)+1
    EX=Fraction(comb(n,k)*S, G)
    print(' d=%d n=%2d k=%d rows=%d #H=%d S=%d EX=%s (=%.9f) known=%s ; W1=%s ; mat/hist=%s'%(
        d,n,k,rows,len(ds),S,EX,float(EX),known[(d,n)],W1,sorted(hist.items())))

# ---------------- weighted structure EGF identity ----------------
def series_mul(A,B,N):
    C=[Fraction(0)]*(N+1)
    for i,a in enumerate(A):
        if a==0: continue
        for j,b in enumerate(B):
            if i+j>N: break
            if b!=0: C[i+j]+=a*b
    return C

def series_pow(A,p,N):
    R=[Fraction(1)]+[Fraction(0)]*N
    for _ in range(p): R=series_mul(R,A,N)
    return R

def egf_weighted(k,d):
    """k! [z^k] exp(U_s), U_s = sum_{l>=3} w^l/(2l), w = z(1+T)^{d-2}/(d-2)!, T = z(1+T)^{d-1}/(d-1)!"""
    N=k
    # T coefficients via Lagrange: [z^i]T = C(i(d-1), i-1)/(i ((d-1)!)^i)
    T=[Fraction(0)]*(N+1)
    for i in range(1,N+1):
        T[i]=Fraction(comb(i*(d-1), i-1), i*(factorial(d-1)**i))
    # (1+T)^{d-2}
    one_plus=[Fraction(1)]+[Fraction(0)]*N
    for i in range(1,N+1): one_plus[i]=T[i]
    P=series_pow(one_plus,d-2,N)
    w=[Fraction(0)]*(N+1)
    for i in range(1,N+1): w[i]=P[i-1]/factorial(d-2)
    U=[Fraction(0)]*(N+1)
    wp=[Fraction(1)]+[Fraction(0)]*N
    for l in range(1,N+1):
        wp=series_mul(wp,w,N)
        if l>=3:
            for i in range(N+1): U[i]+=wp[i]*Fraction(1,2*l)
    # exp(U)
    R=[Fraction(1)]+[Fraction(0)]*N
    term=[Fraction(1)]+[Fraction(0)]*N
    for q in range(1,N+1):
        term=series_mul(term,U,N)
        for i in range(N+1): R[i]+=term[i]*Fraction(1,factorial(q))
    return R[N]*factorial(k)

print()
print('=== (B) weighted structure identity  sum_H 1/prod r_a! = k![z^k]exp(U_s) ===')
for d,n in [(3,4),(4,6),(3,8),(4,9)]:
    k=d*n//(2*d-2)
    ds=valid_structs(k,d)
    W1=Fraction(0)
    for deg in ds:
        caps=[d-x for x in deg]
        w=Fraction(1)
        for r in caps: w*=Fraction(1,factorial(r))
        W1+=w
    E1=egf_weighted(k,d)
    print(' d=%d k=%d brute=%s egf=%s equal=%s'%(d,k,W1,E1,W1==E1))
for d,k in [(3,5),(4,5),(4,6),(3,6)]:
    ds=valid_structs(k,d)
    W1=Fraction(0)
    for deg in ds:
        w=Fraction(1)
        for x in deg: w*=Fraction(1,factorial(d-x))
        W1+=w
    E1=egf_weighted(k,d)
    print(' d=%d k=%d brute=%s egf=%s equal=%s'%(d,k,W1,E1,W1==E1))

# ---------------- critical points and rate identity ----------------
print()
print('=== (C) critical point identity  z_c = (d-2)!((d-2)/(d-1))^{d-2} = d! z_inf ===')
def zinf(d): return (d-2)**(d-2)/(d*(d-1)**(d-1))
def zc(d): return factorial(d-2)*((d-2)/(d-1))**(d-2)
for d in range(3,13):
    print(' d=%2d z_c=%.15f d!*z_inf=%.15f rel=%.2e z_inf=%.15f'%(d,zc(d),factorial(d)*zinf(d),abs(zc(d)/(factorial(d)*zinf(d))-1),zinf(d)))

def H(x): return -x*log(x)-(1-x)*log(1-x)
def c_of(d):
    rho=d/(2*d-2)
    return H(rho)+(d-2)*rho*log((d-2)*rho)+rho*log(rho)-0.5*d*log(d)+rho*log(1/zinf(d))
def h_simple(d):
    rho=d/(2*d-2)
    return c_of(d)+rho*log(factorial(d)*zinf(d)/zc(d))
print()
print('=== (D) rate equality h_simple(d) = c_d ===')
for d in range(3,13):
    print(' d=%2d c_d=%+.9f h_simple=%+.9f diff=%.2e'%(d,c_of(d),h_simple(d),abs(c_of(d)-h_simple(d))))

# ---------------- numerical saddle check of EGF-based prediction (d=4, d=3) ----------------
print()
print('=== (E) numerical saddle: relaxed simple-side count vs c_d n - (1/4) ln n ===')
def relaxed_logEX(d,n):
    k=d*n//(2*d-2)
    if abs(k-n*d/(2*d-2))>1e-9: return None
    M=(d-2)*k
    W=egf_weighted(k,d)  # exact rational for small k
    lnW=float(log(W.numerator)-log(W.denominator))
    lnC=float(lgamma(n+1)-lgamma(k+1)-lgamma(n-k+1))
    lnM=float(lgamma(M+1))
    lnG=float(lgamma(d*n)-lgamma(d*n//2+1)- (d*n//2)*log(2))  # ln((dn-1)!!)
    lnpi=-((d*d-1)/4.0)
    return lnC+lnM+k*log(factorial(d))+lnW-lnG-lnpi
import mpmath as mp
mp.mp.dps=60
def egf_weighted_mp(k,d):
    mp.mp.dps=60
    N=k
    T=[mp.mpf(0)]*(N+1)
    for i in range(1,N+1):
        T[i]=mp.mpf(comb(i*(d-1),i-1))/(i*mp.mpf(factorial(d-1))**i)
    def mul(A,B):
        C=[mp.mpf(0)]*(N+1)
        for i in range(N+1):
            if A[i]==0: continue
            for j in range(N+1-i):
                if B[j]!=0: C[i+j]+=A[i]*B[j]
        return C
    def pw(A,p):
        R=[mp.mpf(1)]+[mp.mpf(0)]*N
        for _ in range(p): R=mul(R,A,N)
        return R
    one_plus=[mp.mpf(1)]+[mp.mpf(0)]*N
    for i in range(1,N+1): one_plus[i]=T[i]
    P=pw(one_plus,d-2)
    w=[mp.mpf(0)]*(N+1)
    for i in range(1,N+1): w[i]=P[i-1]/mp.mpf(factorial(d-2))
    U=[mp.mpf(0)]*(N+1)
    wp=[mp.mpf(1)]+[mp.mpf(0)]*N
    for l in range(1,N+1):
        wp=mul(wp,w,N)
        if l>=3:
            for i in range(N+1): U[i]+=wp[i]/(2*l)
    R=[mp.mpf(1)]+[mp.mpf(0)]*N
    term=[mp.mpf(1)]+[mp.mpf(0)]*N
    for q in range(1,N+1):
        term=mul(term,U,N)
        for i in range(N+1): R[i]+=term[i]/mp.mpf(factorial(q))
    return R[N]*mp.mpf(factorial(k)), R[k] if False else None
for d in (4,3):
    print(' d=%d'%d)
    for k in (24,48,96,144,192):
        n=Fraction(2*d-2,d)*k
        if n.denominator!=1: continue
        n=int(n)
        W,_=egf_weighted_mp(k,d)
        lnW=float(mp.log(W))
        lnC=float(lgamma(n+1)-lgamma(k+1)-lgamma(n-k+1))
        M=(d-2)*k
        lnM=float(lgamma(M+1))
        lnG=float(lgamma(d*n)-lgamma(d*n//2+1)-(d*n//2)*log(2))
        lnpi=-((d*d-1)/4.0)
        lnEX=lnC+lnM+k*log(factorial(d))+lnW-lnG-lnpi
        print('   n=%4d k=%3d lnEX=%.6f  lnEX/n=%.6f  c_d=%.6f  resid=lnEX-c_d n=%.4f -0.25 ln n=%.4f'%(
            n,k,lnEX,lnEX/n,c_of(d),lnEX-c_of(d)*n,-0.25*log(n)))
