# -*- coding: utf-8 -*-
# r2039_counterex.py : 全局计数条件不充分的显式反例 + 块塌缩与精确支撑
import sys
from math import factorial
sys.stdout.reconfigure(encoding='utf-8')

def comps(vertices,edges):
    par={v:v for v in vertices}
    def find(a):
        while par[a]!=a: par[a]=par[par[a]]; a=par[a]
        return a
    for (u,v) in edges:
        a=find(u); b=find(v)
        if a!=b: par[b]=a
    out={}
    for v in vertices: out.setdefault(find(v),[0,0])
    for v in vertices: out[find(v)][0]+=1
    for (u,v) in edges: out[find(u)][1]+=1
    return out

# 反例: P={0,1}(树: 边 0-1) 与 P'={2,3,4}(三角); Q={5,6} 只连三角
P=[0,1,2,3,4]; Q=[5,6]; A=P+Q
PP=[(0,1),(2,3),(3,4),(4,2)]
PQ=[(5,2),(6,3),(6,4)]   # e_PQ=3 = |Q| + r - Sigma kappa = 2+2-1
edges=PP+PQ
cc=comps(A,edges)
print('e(A)=%d |A|=%d'%(len(edges),len(A)))
print('P-core comps:',comps(P,PP))
print('A comps (v,e):',cc, ' pf?',all(c==e for c,e in cc.values()))
print('全局条件: e_PP=%d 应为 s-r+Sk=%d ; e_PQ=%d 应为 q+r-Sk=%d'%(len(PP),len(P)-2+1,len(PQ),len(Q)+2-1))

# 同构型但 Q 各连一个分量 (no-merge) -> pf 成立
PQ2=[(5,2),(6,0)]
edges2=PP+PQ2
cc2=comps(A,edges2)
print('no-merge 版: e(A)=%d comps=%s pf?%s'%(len(edges2),cc2,all(c==e for c,e in cc2.values())))
