
import math, json
B={3:0.24999,4:0.33333,5:0.3784523,6:0.42262,7:0.46002,8:0.49190,9:0.51949,10:0.54365,11:0.56505249,12:0.58418461}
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
print("== closed form test: Var = (d/2)a^2(1-a)^2 n + O(1), E-k = ((d/2)a^2-a)n ==")
rows=[]
for d in range(3,13):
    a=1-B[d]
    n=2000000
    k=int(round(a*n)); s=k
    E,V=stats_f(n,d,k)
    vcf=(d/2.0)*a*a*(1-a)*(1-a)
    Ekcf=((d/2.0)*a*a-a)
    ccf=(Ekcf)/math.sqrt(vcf)
    rows.append(dict(d=d,b=B[d],a=a,Ekn=(E-k)/n,Ekcf=Ekcf,Vn=V/n,vcf=vcf,cdn=(E-k)/math.sqrt(V)/math.sqrt(n),ccf=ccf))
    print("d=%2d a=%.5f | (E-k)/n %.7f vs cf %.7f | Var/n %.7f vs cf %.7f | c_d %.5f vs cf %.5f"%(
        d,a,(E-k)/n,Ekcf,V/n,vcf,(E-k)/math.sqrt(V)/math.sqrt(n),ccf))
json.dump(rows,open('logs/r1647e_depth_cf.json','w'),indent=0)
print()
print("closed forms: E-k=[(d/2)a^2-a]n ; Var=(d/2)a^2(1-a)^2 n ; c_d=[(d a/2)-1]/[(1-a)sqrt(d/2)]")
