
import json, glob, math
from math import comb

def stats(n,d,s):
    e = d*n//2
    def P(j):
        if s - j < 0 or n - j < 0: return 0.0
        return comb(n-j, s-j)/comb(n,s) if comb(n,s) else 0.0
    p2,p3,p4 = P(2),P(3),P(4)
    cherry = n*(d*(d-1)//2)
    disj = comb(e,2) - cherry
    E1 = e*p2
    E2 = E1 + 2*(cherry*p3 + disj*p4)
    return E1, E2 - E1*E1

print("== measured (probe, 200 random k-sets/graph, k=2n/3) vs exact formula ==")
f = lambda n,d,s: stats(n,d,s)
rows=[]
for p in sorted(glob.glob('logs/r1626g_n*.json')):
    dd=json.load(open(p))
    if not isinstance(dd,dict) or 'rows' not in dd: continue
    n=dd['n']; rows=[r for r in dd['rows'] if 'mu_e' in r]
    if not rows: continue
    k=2*n//3
    mu=[r['mu_e'] for r in rows]; sd=[r['sd_e'] for r in rows]
    E1,V1 = f(n,4,k)
    print("n=%2d G=%4d  meas mean %.4f sd %.4f | exact mean %.4f sd %.4f  ratio sd %.3f"%(n,len(rows),sum(mu)/len(mu),sum(sd)/len(sd),E1,math.sqrt(V1), (sum(sd)/len(sd))/math.sqrt(V1)))

print()
print("== exact asymptotics for d=4, s=k=2n/3 and s=m=n/3 ==")
print(" n   |  e(A)=k+e(B): mean e(A)  sd e(A)  depth=(mean-k)/sd | sd(e(B)) | sd*n^0.25 | depth/sqrt(n)")
prev=None
for n in [12,15,18,21,24,27,30,36,42,48,60,75,90,120,150,210,300,420,600,900,1200]:
    if (2*n)%3: continue
    k=2*n//3; m=n-k
    E1,V1 = f(n,4,k); Eb,Vb = f(n,4,m)
    sd=math.sqrt(V1); sdb=math.sqrt(Vb)
    depth=(E1-k)/sd
    print("%5d | %18.3f %8.4f %10.3f | %8.4f | %9.4f | %8.3f"%(n,E1,sd,depth,sdb,sdb*n**0.25,depth/math.sqrt(n)))
