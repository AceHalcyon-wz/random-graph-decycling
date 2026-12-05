
import math, json, sys, time
from collections import Counter
sys.stdout.reconfigure(encoding='utf-8')

def comps(lst, dmax, total):
    def gen(j, rem):
        if rem == 0:
            yield ()
            return
        if j > dmax: return
        mx = min(lst[j], rem)
        for t in range(mx+1):
            for rest in gen(j+1, rem-t):
                yield ((j, t),) + rest
    return gen(1, total)

def count(degrees, caps):
    st = [0]*(max(caps)+1)
    for v in caps: st[v] += 1
    cur = {tuple(st): 1}
    for q in degrees:
        if q == 0: continue
        nxt = {}
        for s, w in cur.items():
            lst = list(s)
            for ch in comps(lst, len(lst)-1, q):
                mult = 1
                for j, t in ch: mult *= math.comb(lst[j], t)
                if mult == 0: continue
                new = lst[:]
                for j, t in ch:
                    new[j] -= t; new[j-1] += t
                key = tuple(new)
                nxt[key] = nxt.get(key, 0) + w*mult
        cur = nxt
    fin = [0]*(max(caps)+1); fin[0] = len(caps)
    return cur.get(tuple(fin), 0)

def Pnum(r, d, R):
    M = d*R
    num = count([d]*R, r)
    den = math.factorial(M)//math.prod(math.factorial(x) for x in r)//(math.factorial(d)**R)
    return num, den

def lam(r, d, R):
    return (d-1)/d * sum(x*(x-1) for x in r)/R

def p_b(r, d, R):
    k=len(r); M=d*R
    cnt = Counter(r)
    poly = {0:1.0}
    for v,c in cnt.items():
        new={}
        for dg,co in poly.items():
            for j in range(c+1):
                new[dg+j]=new.get(dg+j,0.0)+co*math.comb(c,j)*(v**j)
        poly=new
    ed = poly.get(d,0.0)
    num = ed*math.factorial(d); den=1.0
    for j in range(d): den*=(M-j)
    return num/den

def fit_c(vals):
    # vals: list of (R, lnP); fit lnP = c + a/R by least squares on given points
    n=len(vals); S=sum(1.0/R for R,_ in vals); S2=sum(1.0/R**2 for R,_ in vals)
    Y=sum(y for _,y in vals); SY=sum(y/R for R,y in vals)
    det=n*S2-S*S
    a=(n*SY-S*Y)/det; c=(Y*S2-S*SY)/det
    res=[y-(c+a/R) for R,y in vals]; rms=math.sqrt(sum(x*x for x in res)/n)
    return c,a,rms

data={}
def report(tag, d, R, r):
    t0=time.time()
    num,den=Pnum(r,d,R)
    lnP=math.log(num)-math.log(den)
    pb=p_b(r,d,R); lpred=R*math.log(pb)
    lm=lam(r,d,R)
    print('%s d=%d R=%d k=%d lnP=%.6f P=%.6f | pred=%.6f ratio=%.5f | -lam/2=%.5f dev=%.6f | secs %.2f'%(
        tag,d,R,len(r),lnP,math.exp(lnP),math.exp(lpred),math.exp(lnP-lpred),-lm/2,lnP+lm/2,time.time()-t0))
    sys.stdout.flush()
    data.setdefault(tag,[]).append([d,R,lnP,-lm/2,lpred])
    return lnP

print('=== A: d=4 all r=2, k=2R ===')
for R in [4,6,8,10,12,16,20,24,30,40,60,80,100,120,160]:
    report('A',4,R,[2]*(2*R))
print(' fit lnP=c+a/R on R>=40:', fit_c([(x[1],x[2]) for x in data['A'] if x[1]>=40]))
print(' fit lnP=c+a/R+b/R^2 on R>=20:')
def fit3(vals):
    import itertools
    # normal equations for basis 1, 1/R, 1/R^2
    import numpy as np
    XtX=np.zeros((3,3)); Xty=np.zeros(3)
    for R,y in vals:
        f=np.array([1.0,1.0/R,1.0/R**2])
        XtX+=np.outer(f,f); Xty+=f*y
    sol=np.linalg.solve(XtX,Xty)
    return sol
print('  ', fit3([(x[1],x[2]) for x in data['A'] if x[1]>=20]))

print()
print('=== B: d=4 half 3 half 1 (k=2R) ===')
for R in [8,12,20,30,40,50]:
    report('B',4,R,[3]*R+[1]*R)
print(' fit (R>=20):', fit3([(x[1],x[2]) for x in data['B'] if x[1]>=20]))

print()
print('=== C: d=4 R/2 fours, R/2 zeros, R twos (k=2R) ===')
for R in [8,12,20,28,36,40]:
    report('C',4,R,[4]*(R//2)+[0]*(R//2)+[2]*R)
print(' fit (R>=12):', fit3([(x[1],x[2]) for x in data['C'] if x[1]>=12]))

print()
print('=== D: d=3, R twos + R ones + R zeros (k=3R) ===')
for R in [4,6,8,10,14,20,30,40]:
    report('D',3,R,[2]*R+[1]*R+[0]*R)
print(' fit (R>=8):', fit3([(x[1],x[2]) for x in data['D'] if x[1]>=8]))

print()
print('=== E: d=3 all r=1 (k=3R) ===')
for R in [2,4,6,8,10]:
    report('E',3,R,[1]*(3*R))
json.dump(data,open('logs/r2092_families.json','w'),indent=1)
print('saved logs/r2092_families.json')
