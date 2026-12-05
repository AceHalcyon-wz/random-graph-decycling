
import math
def stats_f(n,d,s):
    e=d*n/2.0
    def P(j):
        r=1.0
        for i in range(j):
            r*= (s-i)/(n-i)
        return r
    p2,p3,p4=P(2),P(3),P(4)
    cherry=n*d*(d-1)/2.0; disj=e*(e-1)/2.0-cherry
    E1=e*p2; E2=E1+2*(cherry*p3+disj*p4)
    return E1,E2-E1*E1
print("== large-n constants (float, exact product form) ==")
for d,ks in ((4,lambda n:2*n//3),(3,lambda n:3*n//4)):
    print("d=%d"%d)
    for n in (10**4,10**5,10**6,10**7,10**8):
        if ks(n)*0: pass
        k=ks(n)
        if d==4 and n%3: continue
        if d==3 and n%4: continue
        E,V=stats_f(n,d,k)
        # Richardson: Q(n)=V/n -> v + c/n
        v=V/n
        print("  n=%9d  (E-k)/n=%.9f  V/n=%.9f  sd/sqrt(n)=%.9f  depth/sqrt(n)=%.9f"%(n,(E-k)/n,v,math.sqrt(V)/math.sqrt(n),(E-k)/math.sqrt(V)/math.sqrt(n)))
print()
print("candidate rationals: 8/81=%.9f  27/512=%.9f  2/9=%.9f  3/32=%.9f  1/sqrt2=%.9f  1/sqrt6=%.9f"%(8/81,27/512,2/9,3/32,1/math.sqrt(2),1/math.sqrt(6)))
