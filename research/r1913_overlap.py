# r1913: CORRECTED overlap structure (block1=B\B'=m-s, block2=B&B'=s, block3=m-s, block4=n-2m+s)
import math, json
lg=math.lgamma
def lnC(a,b): return lg(a+1)-lg(b+1)-lg(a-b+1)
def ln_total(d,n): return lg(d*n+1)-(d*n/2.0)*math.log(2.0)-lg(d*n//2+1)
def lcount(blocks,edges,d):
    v=0.0
    for nn in blocks: v+=lg(d*nn+1)
    for (i,j),e in edges.items():
        if i==j: v-= e*math.log(2.0)+lg(e+1)
        else: v-=lg(e+1)
    return v
def ln_single(m,n,d):
    e22=(d*(n-m)-d*m)//2
    return lcount([m,n-m],{(0,1):d*m,(1,1):e22},d)
def joint(s,m,n,d):
    n1=m-s; n2=s; n3=m-s; n4=n-2*m+s
    N1,N2,N3,N4=d*n1,d*n2,d*n3,d*n4
    need=N1+N2+N3-N4
    xlo=max(0,-(-need//2)); xhi=min(N1,N3)
    out=[]
    for x in range(xlo,xhi+1):
        e44=(N4-N1-N2-N3+2*x)//2
        if e44<0: continue
        out.append((x,lcount([n1,n2,n3,n4],{(0,2):x,(0,3):N1-x,(1,3):N2,(2,2):e44},d)))
    return out
# ---- validate against brute force d=2,n=6,m=2
def brute_check():
    import itertools
    d=2;n=6;m=2
    stubs=[v for v in range(n) for _ in range(d)]
    matchings=[]
    def rec(rem,pairs):
        if not rem: matchings.append(list(pairs)); return
        a=rem[0]
        for i in range(1,len(rem)):
            rec(rem[1:i]+rem[i+1:],pairs+[(a,rem[i])])
    rec(list(range(len(stubs))),[])
    def indep(mt,B):
        Bs=set(B); return all(not(stubs[a] in Bs and stubs[b] in Bs) for a,b in mt)
    sets=list(itertools.combinations(range(n),m))
    X=[sum(1 for B in sets if indep(mt,B)) for mt in matchings]
    EX=sum(X)/len(X); EX2=sum(x*x for x in X)/len(X)
    tot=ln_total(d,n); lns=ln_single(m,n,d)
    pEX=math.exp(lnC(n,m)+lns-tot); pEX2=0.0
    for s in range(m+1):
        lnN=lnC(n,m)+lnC(m,s)+lnC(n-m,m-s)
        for x,v in joint(s,m,n,d): pEX2+=math.exp(lnN+v-tot)
    print('BRUTE n=6 d=2: EX %.6f/%.6f  EX2 %.6f/%.6f  ratio %.6f/%.6f'%(EX,pEX,EX2,pEX2,EX2/EX**2,pEX2/pEX**2))
brute_check()
# ---- R(sigma) table, d=4
d=4
def rate(sigma,nmock=100000):
    # densities with m/n=1/3
    beta=1.0/3.0; s=sigma*beta
    b1=beta-s; b2=s; b3=beta-s; b4=1-2*beta+s
    N1,N2,N3,N4=d*b1,d*b2,d*b3,d*b4
    best=None
    lo=max(0.0,(N1+N2+N3-N4)/2.0); hi=min(N1,N3)
    if hi<lo-1e-12: return None
    for i in range(nmock+1):
        x=lo+(hi-lo)*i/nmock
        e14=N1-x; e34=N3-x; e44=(N4-N1-N2-N3+2*x)/2.0
        if e14<-1e-12 or e34<-1e-12 or e44<-1e-12: continue
        v=0.0
        for z in (N1,N2,N3,N4): v+= z*math.log(z)-z if z>0 else 0.0
        for z in (x,N1-x,N3-x): v-= z*math.log(z)-z if z>0 else 0.0
        v-= e44*math.log(2.0) + (e44*math.log(e44)-e44 if e44>0 else 0.0)
        if best is None or v>best: best=v
    L0=(d/2.0)*(math.log(d)-1.0)
    return -(best-L0)
r=0.348832
print('sigma      R         R-2r')
tab=[]
for sig in [0.0,0.1,0.2,1/3,0.5,0.7,0.85,0.95,1.0]:
    R=rate(sig)
    print('%.3f  %.6f  %+.6f'%(sig,R,R-2*r)); tab.append((sig,R))
json.dump(tab,open('logs/r1913_rate.json','w'))
# ---- exact CM ratio_n
print('n    m   ratio-1    sqrt(n)*(ratio-1)  s_dom  s_typ')
res=[]
for n in [12,15,18,21,24,27,30,33,36,42,48,54,60,72,84,96,120]:
    if n%3: continue
    m=n//3; tot=ln_total(d,n); lns=ln_single(m,n,d)
    lnEX=lnC(n,m)+lns-tot
    EX2=0.0; best=None
    for s in range(m+1):
        lnN=lnC(n,m)+lnC(m,s)+lnC(n-m,m-s)
        for x,v in joint(s,m,n,d):
            EX2+=math.exp(lnN+v-tot)
            if best is None or lnN+v>best[0]: best=(lnN+v,s,x)
    EX=math.exp(lnEX); rr=EX2/(EX*EX)
    print('%3d %3d %11.6f %13.6f  %3d  %5.1f'%(n,m,rr-1,math.sqrt(n)*(rr-1),best[1],m*m/n))
    res.append((n,m,rr,math.sqrt(n)*(rr-1),best[1]))
json.dump(res,open('logs/r1913_ratio_CM.json','w'))
