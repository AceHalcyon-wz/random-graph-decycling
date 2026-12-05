# -*- coding: utf-8 -*-
"""R 对三种配对的依赖性检验：R 是否与"X 对/Y 对"的选择无关？"""
import importlib.util, os, sys, itertools, random
sys.stdout.reconfigure(encoding='utf-8')
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('rr',os.path.join(HERE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
def Rfor(n,E,pairs,terms=(0,1,2,3)):
    # pairs = ((u,v),(a,b)) -> 用 rr.N_X_R 但需重命名终端：直接借用其内部定义
    (u,v),(a,b)=pairs
    # 重命名映射：把 0->u,1->v,2->a,3->b
    mp={0:u,1:v,2:a,3:b}
    d=rr.partition_polys(n,list(E),terms)
    def Z(p):
        # 目标划分 p 定义在标签 0..3 上，映射到真实终端
        # 重写：对每森林，需要按真实终端计算划分 -> 用引擎不直接支持，改为自行构造 terms 映射
        return None
    return None
# 更简单：rr.N_X_R 假设终端标签就是 0,1,2,3 且 X={0~1}, Y={2~3}。
# 要换配对，把图顶点重命名（终端标签的置换），使新配对应到 (0,1),(2,3)。
def perm_edges(E,mp):
    out=[]
    for x,y in E:
        out.append(tuple(sorted((mp.get(x,x),mp.get(y,y)))))
    return [e for e in out if e[0]!=e[1]]
def main():
    random.seed(7)
    cnt=0
    for trial in range(40):
        n=random.choice([5,6,7])
        m=random.randint(n, min(10, n*(n-1)//2))
        E=random.sample(list(itertools.combinations(range(n),2)),m)
        if len({0,1,2,3})>n: continue
        # 三种配对
        variants={
          'uv|ab':{0:0,1:1,2:2,3:3},
          'ua|vb':{0:0,1:2,2:1,3:3},
          'ub|va':{0:0,1:3,2:2,3:1},
        }
        Rs={}
        for name,mp in variants.items():
            E2=perm_edges(E,mp)
            Rs[name]=rr.N_X_R(n,E2,(0,1,2,3))[2]
        if len(set(tuple(x) for x in Rs.values()))>1:
            cnt+=1
            if cnt<=4:
                print("n",n,"E",E)
                for k,v in Rs.items(): print("   ",k,v)
    print("distinct-pairing R differs in",cnt,"of 40 graphs")
main()
