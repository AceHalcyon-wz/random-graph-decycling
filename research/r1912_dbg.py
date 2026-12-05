import math
lg=math.lgamma
def lnC(a,b): return lg(a+1)-lg(b+1)-lg(a-b+1)
def lcount(blocks,edges,d=4):
    s=0.0
    for n in blocks: s+=lg(d*n+1)
    for (i,j),e in edges.items():
        if i==j: s-= e*math.log(2.0)+lg(e+1)
        else: s-=lg(e+1)
    return s
n=12; m=4; d=4
e22=(d*(n-m)-d*m)//2
ln_single=lcount([m,n-m],{(0,1):d*m,(1,1):e22},d)
print('ln_single count=%.4f'%ln_single)
ln_tot=lg(d*n+1)- (d*n/2)*math.log(2.0) - lg(d*n//2+1)
print('ln_total(47!!)=%.4f'%ln_tot)
print('p=%.6f  EX=%.4f'%(math.exp(ln_single-ln_tot), math.exp(lnC(n,m)+ln_single-ln_tot)))
print('s  x   e44    ln_count    lnN+count    lnnorm')
for s in range(0,m+1):
    n1=s;n2=m-s;n3=m-s;n4=n-2*m+s
    N1,N2,N3,N4=d*n1,d*n2,d*n3,d*n4
    need=N1+N2+N3-N4
    xlo=max(0,-(-need//2)); xhi=min(N1,N3)
    for x in range(xlo,xhi+1):
        e44=(N4-N1-N2-N3+2*x)//2
        if e44<0: continue
        v=lcount([n1,n2,n3,n4],{(0,2):x,(0,3):N1-x,(1,3):N2,(2,2):e44},d)
        lnN=lnC(n,m)+lnC(m,s)+lnC(n-m,m-s)
        print('%d %3d %4d %12.3f %12.3f  %12.3f'%(s,x,e44,v,lnN+v,lnN+v-ln_tot-2*(lnC(n,m)+ln_single-ln_tot)/1))
