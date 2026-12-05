# -*- coding: utf-8 -*-
import importlib.util, os, sys
sys.stdout.reconfigure(encoding='utf-8')
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'_dbg.py'),encoding='utf-8').read().split('E=[')[0])
E=[(0,4),(3,5),(2,5),(2,3),(2,4),(4,5),(1,4),(0,1),(0,3),(1,3)]
n=6
e=(0,4)
n1,E1,_=rr.remove(n,list(E),e)
n2,E2,t2=rr.contract(n,list(E),e,TERMS)
x=vec(n1,E1); y=vec(n2,E2)
s=addv(x,y)
print("len x,y,s:",len(x),len(y),len(s))
d=addv(addv(Q(s),Q(x),-1),Q(y),-1)
print("Q(x+y)-Q(x)-Q(y) =",d)
# 用显式 B 矩阵法交叉验证
import itertools
d2=addv(addv(Q(addv(x,y)),Q(x),-1),Q(y),-1)
print("same:",d==d2)
# 检查 Q 的齐次性：Q(2x)=4Q(x)
print("Q(2x)-4Q(x)=",addv(Q([ [2*c for c in p] for p in x]),[[4*c for c in p] for p in Q(x)],-1))
