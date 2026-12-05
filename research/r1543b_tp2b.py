# -*- coding: utf-8 -*-
"""R1543-B' : 检验系数级 PQ >= b*Z4（b=BAD，不含 D1/D2）。"""
import importlib.util, os, random, itertools, sys
sys.stdout.reconfigure(encoding='utf-8')
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('rr',os.path.join(HERE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
TERMS=(0,1,2,3)
PARTS=[(0,0,0,0),(0,0,0,1),(0,0,1,0),(0,0,1,1),(0,0,1,2),(0,1,0,0),(0,1,0,1),(0,1,0,2),(0,1,1,0),(0,1,1,1),(0,1,1,2),(0,1,2,0),(0,1,2,1),(0,1,2,2),(0,1,2,3)]
IDX={p:i for i,p in enumerate(PARTS)}
D1=(0,1,0,1); D2=(0,1,1,0); ALL=(0,0,0,0)
def same(p,i,j): return p[i]==p[j]
def paddv(a,b):
    m=max(len(a),len(b)); r=[0]*m
    for i,x in enumerate(a): r[i]+=x
    for i,x in enumerate(b): r[i]+=x
    return rr.trim(r)
CACHE={}
def Zc(n,E):
    key=(n,tuple(sorted(tuple(sorted(e)) for e in E)))
    if key not in CACHE:
        d=rr.partition_polys(n,list(key[1]),TERMS)
        CACHE[key]=[rr.trim(d.get(p,[0])) for p in PARTS]
    return CACHE[key]
def parts_of(Z):
    P=[];Q=[];b=[];Z4=[]
    for i,p in enumerate(PARTS):
        notX=not same(p,0,1); notY=not same(p,2,3)
        if notX and p[2]==p[3]: P.append(i)
        if p[0]==p[1] and notY: Q.append(i)
        if p[0]==p[1] and p[2]==p[3]: Z4.append(i)
        if notX and notY and i not in (IDX[D1],IDX[D2]): b.append(i)
    def s(idx):
        r=[0]
        for i in idx: r=paddv(r,Z[i])
        return r
    return s(P),s(Q),s(b),s(Z4)
def ge(x,y):
    m=max(len(x),len(y)); x=x+[0]*(m-len(x)); y=y+[0]*(m-len(y))
    return all(x[i]>=y[i] for i in range(m))
def worst(x,y):
    m=max(len(x),len(y)); x=x+[0]*(m-len(x)); y=y+[0]*(m-len(y))
    return min(x[i]-y[i] for i in range(m))
def main():
    graphs=[]
    V5=list(itertools.combinations(range(5),2))
    for mask in range(1,1<<10): graphs.append((5,[V5[i] for i in range(10) if mask>>i&1]))
    for n,cnt,p in ((6,120,0.42),(7,70,0.38),(8,40,0.34)):
        Vn=list(itertools.combinations(range(n),2)); random.seed(100+n)
        for _ in range(cnt):
            E=[e for e in Vn if random.random()<p]
            if 3<=len(E)<=11: graphs.append((n,E))
    nf=0; ex=[]
    for (n,E) in graphs:
        Z=Zc(n,E); P,Q,b,Z4=parts_of(Z)
        lhs=rr.trim(rr.pmul(P,Q)); rhs=rr.trim(rr.pmul(b,Z4))
        if not ge(lhs,rhs):
            nf+=1; ex.append((n,[list(e) for e in E],lhs,rhs,worst(lhs,rhs)))
    print("graphs",len(graphs),"PQ>=bZ4 fail",nf)
    for n,E,l,r,w in ex[:5]:
        print(" n",n,"E",E,"worst",w); print("   PQ",l); print("   bZ4",r)
main()
