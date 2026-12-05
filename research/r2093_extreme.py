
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
def Pexact(r, d, R):
    M = d*R
    num = count([d]*R, r)
    den = math.factorial(M)//math.prod(math.factorial(x) for x in r)//(math.factorial(d)**R)
    return num, den
def ED(r, d, R):
    # exact first moment of double edges in random bipartite pairing
    M = d*R
    S = sum(x*(x-1)//2 for x in r)
    return S * (d*(d-1)*R) / (M*(M-1))
def lam(r,d,R): return (d-1)/d*sum(x*(x-1) for x in r)/R
res = {}
print('=== F: d=4, R fours + R zeros (k=2R), lam/2 = 4.5 (extreme) ===')
for R in [6,8,12,16,20,28,36]:
    r=[4]*R+[0]*R
    num,den=Pexact(r,4,R); lnP=math.log(num)-math.log(den)
    print('R',R,'lnP=%.5f'%lnP,'-lam/2=%.4f'%(-lam(r,4,R)/2),'dev=%.5f'%(lnP+lam(r,4,R)/2),'ED=%.5f'%ED(r,4,R),'e^-ED=%.5f'%math.exp(-ED(r,4,R)),'lnP-(-ED)=%.5f'%(lnP+ED(r,4,R)))
    sys.stdout.flush()
print()
print('=== ED vs lnP across all families (mechanism check) ===')
fam = {}
for R in [8,12,20,30,40]:
    fam['A_R%d'%R]=([2]*(2*R),4,R)
    fam['B_R%d'%R]=([3]*R+[1]*R,4,R)
    fam['C_R%d'%R]=([4]*(R//2)+[0]*(R//2)+[2]*R,4,R)
for R in [8,12,20,30,40]:
    fam['D_R%d'%R]=([2]*R+[1]*R+[0]*R,3,R)
out={}
for tag,(r,d,R) in fam.items():
    num,den=Pexact(r,d,R); lnP=math.log(num)-math.log(den)
    e=ED(r,d,R); lm=lam(r,d,R)
    out[tag]=dict(d=d,R=R,k=len(r),lnP=lnP,lam2=lm/2,ED=e)
    print(tag,'lnP=%.5f'%lnP,'-ED=%.5f'%-e,'-lam/2=%.5f'%(-lm/2),'lnP+ED=%.5f'%(lnP+e),'lnP+lam2=%.5f'%(lnP+lm/2))
json.dump(out,open('logs/r2092_ED.json','w'),indent=1)
print('saved logs/r2092_ED.json')
