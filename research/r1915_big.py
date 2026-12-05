# r1915: exact CM ratio for large n + R''(sigma*) + Laplace constant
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
        out.append((x,lcount([n1,n2,n3,n4],{(0,2):x,(0,3):N1-x,(1,3):N2,(2,3):N3-x,(2,2):e44},d)))
    return out
d=4
print('n      m    ratio-1       1-(ratio-1)   sqrt(n)*(C0-(ratio-1)) with C0=1.198')
res=[]
for n in [12,24,48,96,150,240,360,600,900,1200]:
    if n%3: continue
    m=n//3; tot=ln_total(d,n); lns=ln_single(m,n,d)
    lnEX=lnC(n,m)+lns-tot; EX2=0.0
    for s in range(m+1):
        lnN=lnC(n,m)+lnC(m,s)+lnC(n-m,m-s)
        for x,v in joint(s,m,n,d): EX2+=math.exp(lnN+v-tot)
    EX=math.exp(lnEX); rr=EX2/(EX*EX)
    print('%4d %4d  %12.7f  %12.7f  %9.4f'%(n,m,rr-1,1.198-(rr-1),math.sqrt(n)*(1.198-(rr-1))))
    res.append((n,m,rr))
json.dump(res,open('logs/r1915_ratio_big.json','w'))
