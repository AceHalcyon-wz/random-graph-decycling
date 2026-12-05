# r1914b: R(sigma) corrected + exact CM ratio_n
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
def xlnx(z): return 0.0 if z<=1e-13 else z*math.log(z)-z
def rate(sigma,NS=200001):
    beta=1.0/3.0
    b1=beta*(1-sigma); b2=beta*sigma; b3=b1; b4=1.0-2*beta+beta*sigma
    N1,N2,N3,N4=d*b1,d*b2,d*b3,d*b4
    need=N1+N2+N3-N4
    lo=max(0.0,need/2.0); hi=min(N1,N3)
    if hi<lo-1e-12: return None,None
    best=-1e18; bx=None
    for i in range(NS+1):
        x=lo+(hi-lo)*i/NS
        e44=(N4-N1-N2-N3+2*x)/2.0
        if e44<-1e-12: continue
        v=xlnx(N1)+xlnx(N2)+xlnx(N3)+xlnx(N4)-xlnx(x)-xlnx(N1-x)-xlnx(N2)-xlnx(N3-x)-(e44*math.log(2.0)+xlnx(e44))
        if v>best: best=v; bx=x
    L0=(d/2.0)*(math.log(d)-1.0)
    return -(best-L0),bx
r4=0.348832
print('sigma     R         R-2r      x*')
tab=[]
for sig in [0.0,0.1,0.2,1/3,0.4,0.5,0.6,0.7,0.85,0.95,1.0]:
    R,x=rate(sig); print('%.3f  %.6f  %+.6f  %.4f'%(sig,R,R-2*r4,x)); tab.append((sig,R,x))
json.dump(tab,open('logs/r1914_rate.json','w'))
print()
print('n    m   ratio-1     sqrt(n)*(ratio-1)  argmax_s  s_typ  rho_max')
res=[]
for n in [12,15,18,21,24,27,30,33,36,42,48,54,60,72,84,96,120,150]:
    if n%3: continue
    m=n//3; tot=ln_total(d,n); lns=ln_single(m,n,d)
    lnEX=lnC(n,m)+lns-tot; EX2=0.0; best=None
    for s in range(m+1):
        lnN=lnC(n,m)+lnC(m,s)+lnC(n-m,m-s)
        for x,v in joint(s,m,n,d):
            term=lnN+v-tot; EX2+=math.exp(term)
            if best is None or term>best[0]: best=(term,s,x)
    EX=math.exp(lnEX); rr=EX2/(EX*EX)
    print('%3d %3d %12.7f %13.6f   %3d  %5.1f  %8.3f'%(n,m,rr-1,math.sqrt(n)*(rr-1),best[1],m*m/n, math.exp(best[0]-2*lnEX)))
    res.append((n,m,rr,math.sqrt(n)*(rr-1),best[1]))
json.dump(res,open('logs/r1914_ratio_CM.json','w'))
