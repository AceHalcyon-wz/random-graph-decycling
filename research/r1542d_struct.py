# -*- coding: utf-8 -*-
"""R1542-A/C/D: (A) 广义 Z-向量可加性结构; (C) N 的单项式基系数全非负、且不含 v_{D1},v_{D2};
(D) R = N - (v_{D1}-v_{D2})^2 的系数矩阵结构（唯二负系数 (D1,D1),(D2,D2)）。"""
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
PARTS=parts4()
def vdict(n,E):
    d=rr.partition_polys(n,E,TERMS)
    return {p:rr.trim(d.get(p,[0])) for p in PARTS}
def padd2(a,b): return rr.padd(a,b)
def psum(ps):
    out=[]
    for p in ps: out=rr.padd(out,p)
    return out
# 划分分类
def blk(p,t): return [i for i in range(4) if p[i]==p[t]]
def same(p,i,j): return p[i]==p[j]
A=[p for p in PARTS if not same(p,0,1)]                 # Z_{not X}
B=[p for p in PARTS if not same(p,2,3)]                 # Z_{not Y}
ALL=list(PARTS)
ZZS=[p for p in PARTS if len(set(p))==4]                # Z_s
D1=[p for p in PARTS if same(p,0,2) and same(p,1,3) and not same(p,0,1)]    # {0,2},{1,3}
D2=[p for p in PARTS if same(p,0,3) and same(p,1,2) and not same(p,0,1)]    # {0,3},{1,2}
assert len(A)==10 and len(B)==10 and len(ZZS)==1 and len(D1)==1 and len(D2)==1, (len(A),len(B),len(ZZS),len(D1),len(D2))
SA,SB,SALL,SS=set(A),set(B),set(ALL),set(ZZS)
d1,d2=D1[0],D2[0]
# 线性型指标
def coeffmatrix():
    """返回 c[a][b] 的‘单项式基’系数（对称化约定：R = sum_{a<=b} C[a][b] v_a v_b）"""
    C={}
    for a in PARTS:
        for b in PARTS:
            if a>b: continue
            c=0
            if a in SA and b in SB: c+=1
            if b in SA and a in SB: c+=1
            if a in SS: c-=1
            if b in SS: c-=1
            # -X^2 = -(v_d1-v_d2)^2 = -v_d1^2 +2 v_d1 v_d2 - v_d2^2
            if a==d1 and b==d1: c-=1
            if a==d2 and b==d2: c-=1
            if (a==d1 and b==d2): c+=2
            if a==b and (a in SA and a in SB): c+=1  # 同项计两次再减一次=1
            if a==b and (a in SS): c+=1              # 上面减了一次；实际 a∈s => 1-1=0
            C[(a,b)]=c
    return C
C=coeffmatrix()
neg=[(k,v) for k,v in C.items() if v<0]
supp_D1=[k for k in C if (d1 in k or d2 in k) and C[k]!=0]
print("PARTS",len(PARTS),"|A|",len(A),"|B|",len(B),"s",ZZS,"D1",d1,"D2",d2)
print("负系数项:",neg)
print("涉及 D1/D2 的项:",supp_D1)

def Q(v, p1, p2):
    """用系数矩阵评估二次型（用于校验 Q(e_a+e_b)-... ）"""
    tot=[]
    for (a,b),c in C.items():
        va=v[a]; vb=v[b]
        prod=rr.pmul(va,vb)
        if a==b: prod=prod
        tot=rr.padd(tot,[c*x for x in prod])
    return rr.trim(tot)

def run(n,E,tag):
    v=vdict(n,E)
    N,X,R=rr.N_X_R(n,E,TERMS)
    Nf=rr.psub(rr.pmul(psum([v[p] for p in A]),psum([v[p] for p in B])), rr.pmul(psum([v[p] for p in PARTS]),psum([v[p] for p in ZZS])))
    Nf=rr.trim(Nf)
    Xf=rr.psub(v[d1],v[d2]); Xf=rr.trim(Xf)
    Rq=Q(v,d1,d2)
    okN = Nf==rr.trim(N); okX = Xf==rr.trim(X); okQ = Rq==rr.trim(R)
    # R = N - X^2 校验
    RR=rr.trim(rr.psub(Nf, rr.pmul(Xf,Xf)))
    okR = RR==rr.trim(R)
    return dict(tag=tag,n=n,m=len(E),okN=okN,okX=okX,okQ=okQ,okR=okR)

res=[]
random.seed(3)
for n in (5,6,7):
    V=list(itertools.combinations(range(n),2))
    for _ in range(40):
        E=[e for e in V if random.random()<0.5]
        if not E: continue
        res.append(run(n,E,"rand"))
# base family: K4 etc
for E in ([(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)],[(0,1),(0,2),(1,3)],[(0,1),(0,2),(0,3),(1,2)]):
    res.append(run(4,E,"base"))
bad=[r for r in res if not(r["okN"] and r["okX"] and r["okQ"] and r["okR"])]
print("tests",len(res),"fail",len(bad))
for r in bad[:5]: print("FAIL",r)
json.dump({"neg":[[list(k),v] for k,v in neg],"supp_D1":[[list(k) for k in supp_D1]],"tests":len(res),"fail":len(bad)},
          open(os.path.join(HERE,"r1542d_struct.json"),"w"),ensure_ascii=False,indent=1)