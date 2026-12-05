import sys, json, random, math, time
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
import r1655_theory as T

def pairing_simple(stubs, n, d, Amask, Bmask):
    # stubs: list of vertices in pairing order, pair i,i+1
    seen=set()
    for i in range(0,len(stubs),2):
        u,v=stubs[i],stubs[i+1]
        if u==v: return False          # loop
        key=(u,v) if u<v else (v,u)
        if key in seen: return False   # double edge
        seen.add(key)
    return True

def gen_noBB_pairing(n,d,m,rng):
    # B = 0..m-1, A = m..n-1 ; B-stubs (d each) inject into A-stubs, remaining A-stubs pair
    Bst=[v for v in range(m) for _ in range(d)]
    Ast=[v for v in range(m,n) for _ in range(d)]
    rng.shuffle(Ast)
    targets=Ast[:d*m]; rest=Ast[d*m:]
    stubs=[]
    for b,t in zip(Bst,targets): stubs.append(b); stubs.append(t)
    rng.shuffle(rest)
    stubs=stubs+rest
    return stubs

def measure(d,n,G,seed):
    k=(d*n)//(2*d-2); m=n-k
    rng=random.Random(seed)
    base=[v for v in range(n) for _ in range(d)]
    ns=0
    for _ in range(G):
        s=base[:]; rng.shuffle(s)
        if pairing_simple(s,n,d,None,None): ns+=1
    pi=ns/G; se_pi=math.sqrt(pi*(1-pi)/G)
    ns1=0
    for _ in range(G):
        s=gen_noBB_pairing(n,d,m,rng)
        if pairing_simple(s,n,d,None,None): ns1+=1
    P1=ns1/G; se_P1=math.sqrt(P1*(1-P1)/G)
    R=P1/pi; se_R=R*math.sqrt((se_P1/P1)**2+(se_pi/pi)**2)
    return dict(d=d,n=n,m=m,k=k,G=G,pi=pi,se_pi=se_pi,P1=P1,se_P1=se_P1,R=R,se_R=se_R)
res=[]
for (d,n,G) in [(4,12,300000),(5,16,300000),(5,24,300000),(5,32,300000),(6,15,300000),(6,20,300000)]:
    t0=time.time(); r=measure(d,n,G,seed=7*n+d); r['seconds']=time.time()-t0
    res.append(r)
    print('d=%d n=%2d pi=%.6f+-%.6f P1=%.5f+-%.5f  R_meas(P1/pi)=%.4f+-%.4f  %.1fs'%(
        d,n,r['pi'],r['se_pi'],r['P1'],r['se_P1'],r['R'],r['se_R'],r['seconds']))
json.dump(res,open('logs/r1664_piP1.json','w'),indent=1)
