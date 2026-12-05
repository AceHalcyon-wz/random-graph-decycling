# -*- coding: utf-8 -*-
"""R1542-C: R 在单项式基 {v_a v_b} 下的系数矩阵结构（BAD 集 = 5 个划分）。"""
import importlib.util, os, random, itertools, json
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('rr',os.path.join(HERE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
TERMS=(0,1,2,3)
def parts4():
    out=[]
    def rec(i,cur,mx):
        if i==4: out.append(tuple(cur)); return
        for b in range(mx+2):
            cur.append(b); rec(i+1,cur,max(mx,b)); cur.pop()
    rec(0,[],-1); return out
PARTS=parts4(); same=lambda p,i,j: p[i]==p[j]
A=[p for p in PARTS if not same(p,0,1)]
B=[p for p in PARTS if not same(p,2,3)]
d1=[p for p in PARTS if same(p,0,2) and same(p,1,3) and not same(p,0,1)][0]
d2=[p for p in PARTS if same(p,0,3) and same(p,1,2) and not same(p,0,1)][0]
S5=[p for p in PARTS if (p in A) and (p in B) and p!=d1 and p!=d2]   # ZBAD = (¬X∩¬Y)\{D1,D2}
assert len(A)==10 and len(B)==10 and len(S5)==5, (len(A),len(B),len(S5),S5)
SA,SB,SS5=set(A),set(B),set(S5)
def matrix():
    C={}
    for a in PARTS:
        for b in PARTS:
            if a>b: continue
            xa = (1 if a==d1 else 0) - (1 if a==d2 else 0)
            xb = (1 if b==d1 else 0) - (1 if b==d2 else 0)
            if a==b:
                q = (1 if (a in SA and a in SB) else 0) - (1 if a in SS5 else 0) - xa*xa
            else:
                q = (1 if (a in SA and b in SB) else 0) + (1 if (b in SA and a in SB) else 0) - (1 if a in SS5 else 0) - (1 if b in SS5 else 0) - 2*xa*xb
            C[(a,b)]=q
    return C
C=matrix()
neg=[(k,v) for k,v in C.items() if v<0]
print("负系数项数",len(neg))
for k,v in neg: print("  ",k,v)
def vdict(n,E):
    d=rr.partition_polys(n,E,TERMS)
    return {p:rr.trim(d.get(p,[0])) for p in PARTS}
def paddv(ps):
    out=[]
    for p in ps: out=rr.padd(out,p)
    return out
def Q(v):
    tot=[]
    for (a,b),c in C.items():
        if c==0: continue
        prod=rr.pmul(v[a],v[b])
        tot=rr.padd(tot,[c*x for x in prod])
    return rr.trim(tot)
def run(n,E):
    v=vdict(n,E)
    N,X,R=rr.N_X_R(n,E,TERMS)
    Nf=rr.trim(rr.psub(rr.pmul(paddv([v[p] for p in A]),paddv([v[p] for p in B])),
                       rr.pmul(paddv([v[p] for p in PARTS]),paddv([v[p] for p in S5]))))
    Xf=rr.trim(rr.psub(v[d1],v[d2]))
    RR=rr.trim(rr.psub(Nf,rr.pmul(Xf,Xf)))
    Rq=Q(v)
    return (Nf==rr.trim(N), Xf==rr.trim(X), RR==rr.trim(R), Rq==rr.trim(R))
res=[]; random.seed(5)
for n in (5,6,7):
    V=list(itertools.combinations(range(n),2))
    for _ in range(30):
        E=[e for e in V if random.random()<0.5]
        if not E: continue
        res.append((n,E,run(n,E)))
bad=[r for r in res if not all(r[2])]
print("tests",len(res),"fail",len(bad))
for r in bad[:4]: print("FAIL",r[0],r[1],r[2])
json.dump({"neg":[[list(k),v] for k,v in neg],"S5":[list(p) for p in S5],"d1":list(d1),"d2":list(d2),
           "A":len(A),"B":len(B),"tests":len(res),"fail":len(bad)},
          open(os.path.join(HERE,"r1542d_struct.json"),"w"),ensure_ascii=False,indent=1)