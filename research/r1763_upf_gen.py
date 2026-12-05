
import sys, math, random, json, time
sys.stdout.reconfigure(encoding='utf-8')
# generic single-copy conditional sampler: B independent, A = V\B with k=alpha*n vertices
# dm B-stubs inject uniformly into dk A-stubs; leftover A-stubs uniform matching.
def alpha(d):
    num=d; den=2*d-2
    g=math.gcd(num,den); return num//g, den//g
def comps_ok(edges, verts, n):
    par=list(range(n))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for u,v in edges:
        if verts[u] and verts[v]:
            a,b=find(u),find(v)
            if a!=b: par[a]=b
    vc={}; ec={}
    for w in range(n):
        if verts[w]: vc[find(w)]=vc.get(find(w),0)+1
    for u,v in edges:
        if verts[u] and verts[v]: ec[find(u)]=ec.get(find(u),0)+1
    return all(ec.get(r,0)==c for r,c in vc.items())
def sample(n,d,k,rng):
    A=list(range(k))*d; Bs=list(range(k,n))*d
    rng.shuffle(A); rng.shuffle(Bs)
    edges=list(zip(Bs,A[:len(Bs)]))
    left=A[len(Bs):]; rng.shuffle(left)
    for i in range(0,len(left),2): edges.append((left[i],left[i+1]))
    mask=[v<k for v in range(n)]
    return comps_ok(edges,mask,n)
out=open('logs/r1763_upf_gen.jsonl','w',encoding='utf-8')
t0=time.time()
plan=[]
for d,ns in ((4,(60,66,72,78,84)),(3,(20,28,36,44,52,60)),(5,(16,24,32,40)),(6,(15,25,35,45))):
    num,den=alpha(d)
    for n in ns:
        if (num*n)%den: continue
        plan.append((n,d,num*n//den))
for (n,d,k) in plan:
    m=n-k
    # estimate U with pilot
    rng=random.Random(1000+n*7+d)
    G=max(3,min(400000, 300))
    hits=sum(1 for _ in range(G) if sample(n,d,k,rng))
    p=hits/G if hits else 1.0/G
    need=int(min(4.0e6, max(2.0e5, 8.0/p)))
    rng=random.Random(2000+n*7+d)
    hits=sum(1 for _ in range(need) if sample(n,d,k,rng))
    U=hits/need
    sem=math.sqrt(max(U*(1-U),1.0)/need)
    rec=dict(n=n,d=d,k=k,m=m,U=U,sem=sem,G=need,pilot=hits,lnUoverN=math.log(U)/n if U>0 else None)
    out.write(json.dumps(rec)+'\n'); out.flush()
    print(json.dumps({kk:(round(vv,6) if isinstance(vv,float) else vv) for kk,vv in rec.items()}),'t=%.0f'%(time.time()-t0)); sys.stdout.flush()
out.close()
