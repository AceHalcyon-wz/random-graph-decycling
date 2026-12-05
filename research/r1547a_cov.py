# -*- coding: utf-8 -*-
import sys, os, json, random, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.stdout.reconfigure(encoding='utf-8')
import r1531a_Rrec as rr

def paddv(ps):
    r=[]
    for p in ps: r=rr.padd(r,p)
    return r
def coef_nonneg(p): return rr.nonneg(rr.trim(p))
def same(p,i,j): return p[i]==p[j]

def pieces(n,E):
    Z=rr.partition_polys(n,E,(0,1,2,3))
    keys=list(Z.keys())
    def sel(f): return [Z[k] for k in keys if f(k)]
    All=paddv(sel(lambda p: same(p,0,1) and same(p,2,3)))
    A  =paddv(sel(lambda p: (not same(p,0,1)) and (not same(p,2,3))))
    Pv =paddv(sel(lambda p: (not same(p,0,1)) and same(p,2,3)))
    Qv =paddv(sel(lambda p: same(p,0,1) and (not same(p,2,3))))
    d1v=paddv(sel(lambda p: same(p,0,2) and same(p,1,3) and not same(p,0,1)))
    d2v=paddv(sel(lambda p: same(p,0,3) and same(p,1,2) and not same(p,0,1)))
    bad=rr.psub(A, rr.padd(d1v,d2v))
    Zt =paddv([Z[k] for k in keys])
    return dict(Z=Zt,A=A,P=Pv,Q=Qv,d1=d1v,d2=d2v,b=bad,Z4=All)

def check(n,E):
    pc=pieces(n,E)
    Z,A,P,Q,d1,d2,b,Z4=pc['Z'],pc['A'],pc['P'],pc['Q'],pc['d1'],pc['d2'],pc['b'],pc['Z4']
    dsum=rr.padd(d1,d2)
    R_id=rr.padd(rr.psub(rr.pmul(P,Q), rr.pmul(b,Z4)), rr.padd(rr.pmul(dsum,rr.psub(Z,dsum)), [(4 if i==0 else 0) for i in range(0)]))
    # 4 d1 d2
    R_id=rr.padd(R_id, rr.pmul(d1,d2) and [4*x for x in rr.pmul(d1,d2)])
    R=rr.N_X_R(n,E)[2]
    ok_id=rr.trim(rr.psub(R,R_id))==[]
    out={'id':ok_id}
    # candidate partial inequalities
    cands={
     'R_pos': rr.psub(rr.padd(rr.padd(rr.pmul(P,Q), rr.pmul(dsum,rr.padd(b,rr.padd(P,Q)))), [4*x for x in rr.pmul(d1,d2)]), rr.pmul(b,Z4)),
     'i2_no4d12': rr.psub(rr.padd(rr.pmul(P,Q), rr.pmul(dsum,rr.padd(b,rr.padd(P,Q)))), rr.pmul(b,Z4)),
     'i3_4d12': rr.psub(rr.padd(rr.pmul(P,Q), [4*x for x in rr.pmul(d1,d2)]), rr.pmul(b,Z4)),
     'i4_dsumZ': rr.psub(rr.padd(rr.pmul(P,Q), rr.pmul(dsum,Z)), rr.pmul(b,Z4)),
     'i6_all': rr.psub(rr.padd(rr.padd(rr.pmul(P,Q), rr.pmul(dsum,rr.padd(b,rr.padd(P,Q)))), [4*x for x in rr.pmul(d1,d2)]), rr.pmul(b,Z4)),
     'i7_pq_part': rr.psub(rr.padd(P,Q), rr.pmul(b,All) if False else rr.pmul(b,Z4)),
     'i8_PQ_ge_bZ4': rr.psub(rr.pmul(P,Q), rr.pmul(b,Z4)),
     'i9_PQ_ge_AZ4': rr.psub(rr.pmul(P,Q), rr.pmul(A,Z4)),
    }
    for k,v in cands.items():
        out[k]=coef_nonneg(v)
        out[k+'_minmax']=(min((c for c in rr.trim(v)), default=0))
    return out

res={'graphs':0,'id_fail':0,'cands':{}}
random.seed(7)
graphs=[]
n=5
allE=[(i,j) for i in range(5) for j in range(i+1,5)]
for m in range(4,11):
    for comb in itertools.combinations(allE,m):
        graphs.append((5,list(comb)))
for n in (6,7):
    for _ in range(120):
        m=random.randint(4,9)
        allE=[(i,j) for i in range(n) for j in range(i+1,n)]
        graphs.append((n,list(random.sample(allE,m))))
for (n,E) in graphs:
    # need 4 terminals in same component, else skip
    par=list(range(n))
    def f(x):
        while par[x]!=x:
            par[x]=par[par[x]]; x=par[x]
        return x
    for (u,v) in E: par[f(u)]=f(v)
    if len({f(t) for t in (0,1,2,3)})>1: continue
    try:
        o=check(n,E)
    except Exception as e:
        continue
    res['graphs']+=1
    if not o['id']: res['id_fail']+=1
    for k in list(o.keys()):
        if k=='id': continue
        if k.endswith('_minmax'): continue
        st=res['cands'].setdefault(k,{'fail':0,'worst':0})
        if not o[k]:
            st['fail']+=1
            mm=o[k+'_minmax']
            st['worst']=min(st['worst'],mm)
print(json.dumps(res,indent=1)[:2000])
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'r1547a_cov.json'),'w'), indent=1)
