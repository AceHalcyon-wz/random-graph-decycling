
import sys, math, json, random
sys.stdout.reconfigure(encoding='utf-8')
def smul(a,b,N):
    c=[0.0]*(N+1)
    for i in range(N+1):
        ai=a[i]
        if ai==0.0: continue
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
def gcoef(d,j):  # g(j)=j! * C(d,j)/2^d
    return math.factorial(j)*math.comb(d,j)/2.0**d
def Bcoef2(d,k):
    if k==0: return 0.0
    lg=math.lgamma(k*(d-1)+1)-math.lgamma(k)-math.lgamma(k*(d-1)-k+2)
    return math.exp(k*math.log(d/2.0)-k*(d-1)*math.log(2.0)+lg)/k
def rho_of(d): return 0.25*(d/(d-1))**(d-1)
def series_setup(d,N):
    rho=rho_of(d)
    R=[0.0]*(N+1); sc=1.0
    for k in range(1,N+1):
        sc*=rho; R[k]=Bcoef2(d,k)*sc     # R(rho*x)
    # F = sqrt((1+R)/(1+(2-d)R))
    num=[0.0]*(N+1); num[0]=1.0
    for i in range(1,N+1): num[i]=R[i]
    den=[0.0]*(N+1); den[0]=1.0
    for i in range(1,N+1): den[i]=(2-d)*R[i]
    F=ssqrt(smul(num,sinv(den,N),N),N)
    # V = x*sum_j g(j) R^j/j!   (unrooted vertex-rooted);  T = V - R^2/2
    V=[0.0]*(N+1)
    # build sum_j g(j)R^j/j! incrementally
    p=[0.0]*(N+1); p[0]=1.0
    acc=[0.0]*(N+1)
    for j in range(0,d+1):
        cj=gcoef(d,j)/math.factorial(j)
        for i in range(N+1): acc[i]+=cj*p[i]
        p=smul(p,R,N)
    for i in range(N): V[i+1]=acc[i]
    R2=smul(R,R,N)
    T=[V[i]-(R2[i]/2.0 if i>0 else 0.0) for i in range(N+1)]
    return R,F,T,rho
def Etree_analytic(d,k,N=None):
    if N is None: N=k+3
    R,F,T,rho=series_setup(d,N)
    TF=smul(T,F,N)
    return TF[k]/F[k], F[k], T, R
for d,k,n in ((4,8,12),(3,15,20),(4,20,30),(3,30,40)):
    v,Fk,_,_=Etree_analytic(d,k)
    print('analytic  d=%d k=%d (n=%d): E[#tree]=%.4f   E[#tree]/n=%.5f'%(d,k,n,v,v/n))
print('limit T(rho) values:')
for d in (3,4,5,6):
    rho=rho_of(d); Ghalf=((1+0.5)/2)**d
    print('  d=%d rho=%.6f T(rho)=rho*G(1/2)-1/8=%.6f'%(d,rho,rho*Ghalf-0.125))
# ---------- MC sampler for conditional measure ----------
def mc_tree(d,n,G=20000,seed=1):
    rnd=random.Random(seed)
    k=(d*n)//(2*d-2); m=n-k
    tot_tree=0.0; tot_uni=0.0; tot_comp=0.0; tot_tree2=0.0
    for _ in range(G):
        A=list(range(k)); deg=[0]*k
        # choose 2k leftover stubs among dk uniformly: sample per-vertex counts by sequential hypergeom
        remaining=d*k; need=2*k
        for v in range(k):
            rest=k-v-1
            # number chosen at v: hypergeom
            num=0
            for w in range(d+1):
                # probability choose w here given remaining stubs and remaining vertices
                pass
            # simple sequential draw
            chosen=0
            for s in range(d):
                if remaining<=rest or need<=0: break
                if rnd.random()<need/remaining:
                    chosen+=1; need-=1
                remaining-=1
            deg[v]=chosen
        # build stub list, pair uniformly
        stubs=[]
        for v in range(k): stubs += [v]*deg[v]
        # ensure total even
        if len(stubs)%2: continue
        rnd.shuffle(stubs)
        edges=[]
        for i in range(0,len(stubs),2): edges.append((stubs[i],stubs[i+1]))
        # union find with excess
        par=list(range(k))
        def find(x):
            while par[x]!=x:
                par[x]=par[par[x]]; x=par[x]
            return x
        for u,v in edges:
            ru,rv=find(u),find(v)
            if ru!=rv: par[ru]=rv
        comp={}
        for v in range(k): comp.setdefault(find(v),[0,0])[0]+=1
        for u,v in edges: comp[find(u)][1]+=1
        nt=sum(1 for r in comp if comp[r][1]==comp[r][0]-1)
        nu=sum(1 for r in comp if comp[r][1]==comp[r][0])
        tot_tree+=nt; tot_uni+=nu; tot_comp+=len(comp); tot_tree2+=nt*nt
    G=G
    return dict(d=d,n=n,k=k,Etree=tot_tree/G,Euni=tot_uni/G,Ecomp=tot_comp/G,Etree2=tot_tree2/G,G=G)
print()
print('MC conditional-measure #tree:')
out=[]
for d,n,G in ((4,12,20000),(3,20,20000)):
    r=mc_tree(d,n,G); out.append(r)
    print('  d=%d n=%d k=%d  E[#tree]=%.4f (analytic %.4f)  E[#uni]=%.2f E[#comp]=%.2f'%(d,n,r['k'],r['Etree'],Etree_analytic(d,r['k'])[0],r['Euni'],r['Ecomp']))
json.dump(out,open('logs/r1776_tree_mc.json','w'),indent=1)
