# r1914: FIXED joint count (missing class (3,4) restored). Validate vs brute force, R(sigma), exact CM ratio.
import math, json, itertools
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
        out.append((x,lcount([n1,n2,n3,n4],{(0,2):x,(0,3):N1-x,(1,3):N2,(2,3):N3-x,(2,2):e44},d)))
    return out
def brute(d,n,m):
    stubs=[v for v in range(n) for _ in range(d)]
    matchings=[]
    def rec(rem,pairs):
        if not rem: matchings.append(list(pairs)); return
        a=rem[0]
        for i in range(1,len(rem)): rec(rem[1:i]+rem[i+1:],pairs+[(a,rem[i])])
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
    print('BRUTE d=%d n=%d m=%d: EX %.6f/%.6f  EX2 %.6f/%.6f  ratio %.5f/%.5f'%(d,n,m,EX,pEX,EX2,pEX2,EX2/EX**2,pEX2/pEX**2))
brute(2,6,2)
brute(3,6,2)
