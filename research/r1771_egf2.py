
import sys, math, itertools
from fractions import Fraction as F
sys.stdout.reconfigure(encoding='utf-8')
def q_bin(d): return [F(math.comb(d,j))*(F(2,d)**j)*(F(d-2,d)**(d-j)) for j in range(d+1)]
def pairings(items):
    if not items: yield []; return
    a=items[0]
    for i in range(1,len(items)):
        for p in pairings(items[1:i]+items[i+1:]): yield [(a,items[i])]+p
def alluni_count(deg):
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
# ---------- corrected EGF: U(x) = -(1/2) ln(1-phi), phi=x*G''(B), B=x*G'(B) ----------
def egf_c(d,N):
    q=q_bin(d)
    Gp=[F(0)]*(N+1)   # G'(u) coefficients: (j+1) q(j+1)
    Gpp=[F(0)]*(N+1)  # G''(u): (j+2)(j+1) q(j+2)
    for j in range(d): Gp[j]=(j+1)*q[j+1]
    for j in range(d-1): Gpp[j]=(j+2)*(j+1)*q[j+2]
    def smul(a,b):
        c=[F(0)]*(N+1)
        for i,x in enumerate(a):
            if x:
                for j,y in enumerate(b):
                    if i+j>N: break
                    if y: c[i+j]+=x*y
        return c
    def compose_eval(coef,B):  # sum_j coef[j] B^j
        out=[F(0)]*(N+1); p=[F(0)]*(N+1); p[0]=F(1)
        for j,cf in enumerate(coef):
            if cf:
                for i in range(N+1): out[i]+=cf*p[i]
            p=smul(p,B)
        return out
    # solve B = x*G'(B)
    B=[F(0)]*(N+1)
    for _ in range(200):
        ph=compose_eval(Gp,B)
        new=[F(0)]*(N+1)
        for i in range(N): new[i+1]=ph[i]
        if new==B: break
        B=new
    phi_b=compose_eval(Gpp,B)
    phi=[F(0)]*(N+1)
    for i in range(N): phi[i+1]=phi_b[i]
    # U = -(1/2) ln(1-phi) = (1/2) sum_n phi^n/n
    U=[F(0)]*(N+1); cur=[F(0)]*(N+1); cur[0]=F(1)
    for n in range(1,N+1):
        cur=smul(cur,phi)
        for i in range(N+1): U[i]+=cur[i]/(2*n)
    # F=exp(U)
    Fc=[F(0)]*(N+1); Fc[0]=F(1)
    for n in range(1,N+1):
        s=sum(i*U[i]*Fc[n-i] for i in range(1,n+1))
        Fc[n]=s/n
    return [Fc[n]*math.factorial(n) for n in range(N+1)]
def convolve_sum(dist,k):
    # distribution of sum of k iid from dist (list of Fractions)
    cur={0:F(1)}
    for _ in range(k):
        nxt={}
        for s,p in cur.items():
            for j,qq in enumerate(dist):
                if qq: nxt[s+j]=nxt.get(s+j,F(0))+p*qq
        cur=nxt
    return cur
for d,ks in ((3,[1,2,3,4,5]),(4,[1,2,3])):
    N=max(ks)+2
    c=egf_c(d,N)
    print('=== d=%d corrected EGF coeffs:'%d,[str(c[k]) for k in range(0,min(len(c),6))])
    for k in ks:
        ex=sum(qq*alluni_count([int(j),]) for j,qq in [])
        # exact iid sum over degree vectors
        q=q_bin(d); tot=F(0)
        for deg in itertools.product(range(d+1),repeat=k):
            w=F(1)
            for x in deg: w*=q[x]
            if w: tot+=w*alluni_count(list(deg))
        print('  k=%d exact_iid=%s (%0.10f)  egf=%s  EQ=%s'%(k,tot,float(tot),c[k],tot==c[k]))
