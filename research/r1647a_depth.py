
import math, json
B={3:0.24999,4:0.33333,5:0.37844,6:0.42262,7:0.46002,8:0.49190,9:0.51949,10:0.54365,11:0.56505249,12:0.58418461}
def stats_f(n,d,s):
    e=d*n/2.0
    def P(j):
        r=1.0
        for i in range(j): r*=(s-i)/(n-i)
        return r
    p2,p3,p4=P(2),P(3),P(4)
    cherry=n*d*(d-1)/2.0; disj=e*(e-1)/2.0-cherry
    E1=e*p2; E2=E1+2*(cherry*p3+disj*p4)
    return E1,max(E2-E1*E1,0.0)
print("== tail depth at the first-moment threshold k=(1-b(d))n, n=10^5 (float) ==")
print(" d |  b(d)    |  k/n    | (E-k)/n  |  Var/n   | sd/sqrt(n) | depth/sqrt(n) c_d")
rows=[]
for d in range(3,13):
    n=100000
    b=B[d]; k=int(round((1-b)*n)); s=n-k
    E,V=stats_f(n,d,k)
    c=(E-k)/math.sqrt(V)/math.sqrt(n)
    rows.append((d,b,k/n,(E-k)/n,V/n,math.sqrt(V)/math.sqrt(n),c))
    print("%2d | %.5f | %.5f | %.6f | %.6f | %.6f   | %.5f"%(d,b,k/n,(E-k)/n,V/n,math.sqrt(V)/math.sqrt(n),c))
json.dump([{"d":r[0],"b":r[1],"kn":r[2],"Ekn":r[3],"Vn":r[4],"sdn":r[5],"c":r[6]} for r in rows], open('logs/r1647a_depth.json','w'), indent=0)
print()
print("d=3: 1/sqrt6=%.5f ; d=4: 1/sqrt2=%.5f"%((1/math.sqrt(6)),(1/math.sqrt(2))))
print()
print("== high-precision refit at n=3*10^6 for d=3..8 (exact formula) ==")
for d in range(3,9):
    n=3000000 if d!=3 else 3000000
    b=B[d]; k=int(round((1-b)*n))
    E,V=stats_f(n,d,k)
    print(" d=%2d  (E-k)/n=%.7f  Var/n=%.7f  c_d=%.5f"%(d,(E-k)/n,V/n,(E-k)/math.sqrt(V)/math.sqrt(n)))
