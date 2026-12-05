# -*- coding: utf-8 -*-
"""R1544-A 桥边引理数值验证：M_R(e) == 2*R(A)*Z(B)^2 （A=终端侧，B=无终端侧）。"""
import importlib.util, os, random, itertools, sys
sys.stdout.reconfigure(encoding='utf-8')
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('rr',os.path.join(HERE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
TERMS=(0,1,2,3)
CACHE={}
def keyf(n,E): return (n,tuple(sorted(tuple(sorted(e)) for e in E)))
def Rof(n,E):
    k=keyf(n,E)
    if k not in CACHE: CACHE[k]=rr.N_X_R(n,list(k[1]),TERMS)[2]
    return CACHE[k]
def Ztot(n,E):
    return rr.trim(rr.padd([],[]) or [0]) if not E else None
def ztot(n,E):
    # Z = 总森林生成函数（用单终端取总森林计数）
    if n==0: return [1]
    d=rr.partition_polys(n,list(E),(0,))
    r=[0]
    for p,v in d.items(): r=rr.padd(r,v)
    return rr.trim(r)
def comps(n,E):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for a,b in E:
        ra,rb=f(a),f(b)
        if ra!=rb: par[ra]=rb
    return [f(i) for i in range(n)]
def main():
    random.seed(11); tested=0; fail=0
    graphs=[]
    for (n,m) in ((5,4),(6,5),(6,6),(7,6),(7,7),(8,7),(8,8)):
        Vn=list(itertools.combinations(range(n),2))
        for _ in range(40):
            E=random.sample(Vn,m); graphs.append((n,E))
    for (n,E) in graphs:
        R=Rof(n,E)
        cc=comps(n,E)
        # 找桥：删去后连通分量数增加
        for e in E:
            E1=[x for x in E if tuple(sorted(x))!=tuple(sorted(e))]
            if len(comps(n,E1))!=len(cc) or True:
                # 判断桥：e 是否在某个环上 -> 用删边比较分量标签等价关系
                if comps(n,E1).count(comps(n,E1)[0])==n: pass
            # 真正桥判定：u,v 在 E1 中不连通
            c1=comps(n,E1)
            if len({c1[t] for t in TERMS})>1: continue  # 终端不同侧，跳过
            if c1[e[0]]==c1[e[1]]:  continue  # 非桥
            # A = 含终端的侧
            A_side={i for i in range(n) if c1[i]==c1[TERMS[0]]}
            # 构造 A 与 B 的边集
            EA=[x for x in E1 if x[0] in A_side and x[1] in A_side]
            EB=[x for x in E1 if x[0] not in A_side and x[1] not in A_side]
            nA=len(A_side); mapA={v:i for i,v in enumerate(sorted(A_side))}
            nB=len(set(range(n))-A_side); mapB={v:i for i,v in enumerate(sorted(set(range(n))-A_side))}
            EA2=[(mapA[a],mapA[b]) for a,b in EA]; EB2=[(mapB[a],mapB[b]) for a,b in EB]
            RA=Rof(nA,EA2); ZB=ztot(nB,EB2)
            pred=rr.trim(rr.pmul([2*c for c in RA], rr.pmul(ZB,ZB)))
            # 实测 M_R
            R1=Rof(n,E1)
            n3,E3,t3=rr.contract(n,list(E),e,TERMS)
            if len(set(t3))<4: continue
            R2=Rof(n3,E3)
            num=rr.trim(rr.psub(rr.psub(R,R1),[0,0]+R2))
            if len(num)==0 or num[0]!=0: fail+=1; print("SHIFT",n,E,e,num); continue
            M=rr.trim(num[1:]); tested+=1
            norm=lambda p: rr.trim([c for c in p]) or [0]
            if norm(M)!=norm(pred):
                fail+=1
                if fail<=4: print("FAIL n",n,"e",e,"M",M,"pred",pred)
    print("bridges tested",tested,"fail",fail)
main()
