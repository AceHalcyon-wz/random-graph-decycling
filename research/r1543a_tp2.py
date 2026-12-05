# -*- coding: utf-8 -*-
"""R1543-A（重组恒等式）与 R1543-B（系数级 TP2 / 负相关）数值检验。"""
import importlib.util, os, random, itertools, json, sys
sys.stdout.reconfigure(encoding='utf-8')
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('rr',os.path.join(HERE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
TERMS=(0,1,2,3)
# 划分常数（15 划分表，与 r1541a.parts4 的顺序一致）
PARTS=[(0,0,0,0),(0,0,0,1),(0,0,1,0),(0,0,1,1),(0,0,1,2),(0,1,0,0),(0,1,0,1),(0,1,0,2),(0,1,1,0),(0,1,1,1),(0,1,1,2),(0,1,2,0),(0,1,2,1),(0,1,2,2),(0,1,2,3)]
def same(p,i,j): return p[i]==p[j]
IDX={p:i for i,p in enumerate(PARTS)}
S=(0,1,2,3)                      # 全分离
D1=(0,1,0,1)                     # {0,2}{1,3}
D2=(0,1,1,0)                     # {0,3}{1,2}
P01_23=(0,0,1,1)
ALL=(0,0,0,0)
def sel(n,E,terms):
    d=rr.partition_polys(n,E,terms)
    return [d.get(p,[0]) for p in PARTS]
def paddv(a,b):
    m=max(len(a),len(b)); r=[0]*m
    for i,x in enumerate(a): r[i]+=x
    for i,x in enumerate(b): r[i]+=x
    return rr.trim(r)
def Zs(n,E):
    return sel(n,E,TERMS)
CACHE={}
def Zc(n,E):
    key=(n,tuple(sorted(tuple(sorted(e)) for e in E)))
    if key not in CACHE: CACHE[key]=Zs(n,E)
    return CACHE[key]
def classify(Z):
    # 返回 (P,Q,b,a1,a2,Z4) 其中 P=¬X∧Y, Q=X∧¬Y, b=BAD, a1=D1,a2=D2,Z4=X∧Y, A=¬X∧¬Y
    X=set([IDX[D1],IDX[D2]]); bad=[]
    P=[];Q=[];Z4=[];A=[];b=[]
    for i,p in enumerate(PARTS):
        notX = not same(p,0,1); notY = not same(p,2,3)
        if notX and p[2]==p[3]: P.append(i)
        if p[0]==p[1] and notY: Q.append(i)
        if p[0]==p[1] and p[2]==p[3]: Z4.append(i)
        if notX and notY: A.append(i)
        if notX and notY and i not in (IDX[D1],IDX[D2]): b.append(i)
    def summ(idx):
        r=[0]
        for i in idx: r=paddv(r,Z[i])
        return rr.trim(r)
    return summ(P),summ(Q),summ(b),Z[IDX[D1]],Z[IDX[D2]],summ(Z4),summ(A),summ([IDX[ALL]])
def pm(a,b):
    r=rr.pmul(a,b)
    return rr.trim(r)
def ge_coeff(x,y):
    # x >= y 系数级
    m=max(len(x),len(y)); x=x+[0]*(m-len(x)); y=y+[0]*(m-len(y))
    return all(x[i]>=y[i] for i in range(m))
def main():
    random.seed(7); graphs=[]
    V5=list(itertools.combinations(range(5),2))
    for mask in range(1,1<<10):
        graphs.append((5,[V5[i] for i in range(10) if mask>>i&1]))
    for n,cnt,p in ((6,120,0.42),(7,70,0.38),(8,40,0.34)):
        Vn=list(itertools.combinations(range(n),2)); random.seed(100+n)
        for _ in range(cnt):
            E=[e for e in Vn if random.random()<p]
            if 3<=len(E)<=11: graphs.append((n,E))
    nA=0; nTP2=0; exA=[]; exTP2=[]
    for (n,E) in graphs:
        Z=Zc(n,E)
        P,Q,b,a1,a2,Z4,A,ALLz=classify(Z)
        R=rr.N_X_R(n,list(E),TERMS)[2]
        # 恒等式 R = (PQ - A*Z4) + (a1+a2)*(b+P+Q+Z4) + 4*a1*a2
        lhs=pm(P,Q); rhsA=pm(A,Z4)
        term=rr.padd(rr.psub(lhs,rhsA), pm(rr.padd(a1,a2), paddv(paddv(b,P),paddv(Q,Z4))))
        term=rr.padd(term,[4*c for c in pm(a1,a2)])
        ok=rr.trim(term)==rr.trim(R)
        if not ok: nA+=1; exA.append((n,[list(e) for e in E]))
        if not ge_coeff(P[0] if False else lhs, rhsA): nTP2+=1; exTP2.append((n,[list(e) for e in E]))
    print("graphs",len(graphs),"identity-fail",nA,"TP2-fail",nTP2)
    for x in exA[:3]: print("  A:",x)
    for x in exTP2[:3]: print("  T:",x)
main()
