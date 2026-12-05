
import json, glob, math
from math import comb

def stats(n,d,s):
    e = d*n//2
    def P(j):
        if s-j<0: return 0.0
        return comb(n-j,s-j)/comb(n,s)
    p2,p3,p4=P(2),P(3),P(4)
    cherry=n*(d*(d-1)//2); disj=comb(e,2)-cherry
    E1=e*p2; E2=E1+2*(cherry*p3+disj*p4)
    return E1, E2-E1*E1

print("== d=3 probe files: measured mu_e/sd_e vs exact ==")
for p in sorted(glob.glob('logs/r1627b_d3_n*.json'))+sorted(glob.glob('logs/r1626g*_d3*.json')):
    try: dd=json.load(open(p))
    except Exception: continue
    rows = dd.get('rows') if isinstance(dd,dict) else None
    if not rows or 'mu_e' not in rows[0]: continue
    n=rows[0]['n']; k=3*n//4
    mu=[r['mu_e'] for r in rows]; sd=[r['sd_e'] for r in rows]
    E1,V1=stats(n,3,k)
    print("%s n=%2d G=%4d meas %.4f/%.4f exact %.4f/%.4f sdratio %.3f"%(p.split('/')[-1],n,len(rows),sum(mu)/len(mu),sum(sd)/len(sd),E1,math.sqrt(V1),(sum(sd)/len(sd))/math.sqrt(V1)))

print()
print("== exact LD-depth hierarchy (depth=(E-k)/sd, sd=sqrt(Var)) ==")
print(" n  | d=4 k=2n/3:  mean-k    sd    depth  depth/sqrt(n) | d=3 k=3n/4: mean-k   sd    depth depth/sqrt(n)")
for n in [12,24,36,48,60,120,300,600,1200,4800]:
    if n%3: continue
    k4=2*n//3; E4,V4=stats(n,4,k4); sd4=math.sqrt(V4)
    row="%4d | %10.4f %7.3f %8.3f %8.4f"%(n,E4-k4,sd4,(E4-k4)/sd4,(E4-k4)/sd4/math.sqrt(n))
    if n%4==0:
        k3=3*n//4; E3,V3=stats(n,3,k3); sd3=math.sqrt(V3)
        row+=" | %10.4f %7.3f %8.3f %8.4f"%(E3-k3,sd3,(E3-k3)/sd3,(E3-k3)/sd3/math.sqrt(n))
    print(row)
print()
print("== asymptotic coefficients: Var(e(A))/n and (E-k)/n ==")
for d in (3,4):
    for n in (1200,4800,19200):
        if d==4 and n%3: continue
        if d==3 and n%4: continue
        k=d*n//(2*d-2); E,V=stats(n,d,k)
        print("d=%d n=%5d  (E-k)/n=%.6f   Var/n=%.6f  sd/sqrt(n)=%.6f  depth/sqrt(n)=%.5f"%(d,n,(E-k)/n,V/n,math.sqrt(V)/math.sqrt(n),(E-k)/math.sqrt(V)/math.sqrt(n)))
