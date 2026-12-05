# r1912b: corrected feasibility + EXACT CM ratio_n (RAW/independent-set side, k=2n/3)
import math, json
lg=math.lgamma
def lnC(a,b): return lg(a+1)-lg(b+1)-lg(a-b+1)
def lcount(blocks,edges,d=4):
    s=0.0
    for n in blocks: s+=lg(d*n+1)
    for (i,j),e in edges.items():
        if i==j: s-= e*math.log(2.0)+lg(e+1)
        else: s-=lg(e+1)
    return s
def ln_single(m,n,d=4):
    e_rest=(d*(n-m)-d*m)//2
    return lcount([m,n-m],{(0,1):d*m,(1,1):e_rest},d)
def ln_joint(s,m,n,d=4):
    n1=s; n2=m-s; n3=m-s; n4=n-2*m+s
    N1,N2,N3,N4=d*n1,d*n2,d*n3,d*n4
    need=N1+N2+N3-N4
    xlo=max(0,-(-need//2))   # ceil(need/2) if positive
    xhi=min(N1,N3)
    if xhi<xlo: return None
    best=None;tot=None;bx=None
    for x in range(xlo,xhi+1):
        e44=(N4-N1-N2-N3+2*x)//2
        if e44<0: continue
        v=lcount([n1,n2,n3,n4],{(0,2):x,(0,3):N1-x,(1,3):N2,(2,2):e44},d)
        if best is None or v>best: best=v;bx=x
        if tot is None: tot=v
        elif v>tot: tot=v+math.log1p(math.exp(tot-v))
        else: tot=tot+math.log1p(math.exp(v-tot))
    if best is None: return None
    return (best,bx,tot)
def ratio_CM(n,d=4):
    m=n//3
    ln_s=ln_single(m,n,d); lnEX=lnC(n,m)+ln_s
    terms=[]
    for s in range(0,m+1):
        r=ln_joint(s,m,n,d)
        if r is None: continue
        best,bs,tot=r
        lnN=lnC(n,m)+lnC(m,s)+lnC(n-m,m-s)
        terms.append((s,lnN+tot,bs))
    mx=max(t for _,t,_ in terms)
    lnEX2=mx+math.log(sum(math.exp(t-mx) for _,t,_ in terms))
    return lnEX2-2*lnEX, terms, lnEX
print('n   m    ratio-1     sqrt(n)*(ratio-1)  lnEX/n  s_dom  s_typ  x_at_sdom')
res=[]
for n in [12,15,18,21,24,27,30,33,36,42,48,54,60,72,84,96]:
    if n%3: continue
    r,terms,lnEX=ratio_CM(n)
    m=n//3
    sd=max(terms,key=lambda z:z[1])
    print('%3d %3d %11.6f %13.6f  %8.5f  %3d   %5.1f  %d'%(n,m,r,math.sqrt(n)*r,lnEX/n,sd[0],m*m/n,sd[2]))
    res.append((n,m,r,math.sqrt(n)*r,sd[0],m*m/n,sd[2]))
json.dump(res,open('logs/r1912_ratio_CM.json','w'))
