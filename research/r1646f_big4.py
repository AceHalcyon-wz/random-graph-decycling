
import math
def stats_f(n,d,s):
    e=d*n/2.0
    def P(j):
        r=1.0
        for i in range(j): r*=(s-i)/(n-i)
        return r
    p2,p3,p4=P(2),P(3),P(4)
    cherry=n*d*(d-1)/2.0; disj=e*(e-1)/2.0-cherry
    E1=e*p2; E2=E1+2*(cherry*p3+disj*p4)
    return E1,E2-E1*E1
print("== d=4, k=2n/3, n=3*10^k ==")
for k in (2,3,4,5,6):
    n=3*10**k
    E,V=stats_f(n,4,2*n//3)
    print("  n=%9d (E-k)/n=%.9f V/n=%.9f sd/sqrt(n)=%.9f depth/sqrt(n)=%.9f"%(n,(E-2*n//3)/n,V/n,math.sqrt(V)/math.sqrt(n),(E-2*n//3)/math.sqrt(V)/math.sqrt(n)))
print("refs: 2/9=%.9f 8/81=%.9f 1/sqrt2=%.9f"%((2/9),(8/81),1/math.sqrt(2)))
