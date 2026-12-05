# -*- coding: utf-8 -*-
import importlib.util, os, sys
sys.stdout.reconfigure(encoding='utf-8')
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'_dbg.py'),encoding='utf-8').read().split('E=[')[0])
E=[(0,4),(3,5),(2,5),(2,3),(2,4),(4,5),(1,4),(0,1),(0,3),(1,3)]
n=6; e=(0,4)
n1,E1,_=rr.remove(n,list(E),e)
n2,E2,t2=rr.contract(n,list(E),e,TERMS)
x=vec(n1,E1); y=vec(n2,E2)
# 单位向量
def unit(i):
    v=[[0] for _ in range(15)]; v[i]=[1]; return v
M=[[None]*15 for _ in range(15)]
for a in range(15):
    for b in range(a,15):
        if a==b:
            d=Q(unit(a)); M[a][a]=d
        else:
            d=addv(addv(Q(addv(unit(a),unit(b))),Q(unit(a)),-1),Q(unit(b)),-1)
            if any(c%2 for c in d):
                print("ODD at",a,b,d)
            M[a][b]=[c//2 for c in d]
            M[b][a]=M[a][b]
# 用矩阵算 B
def Bmat(xx,yy):
    out=[0]*(len(xx[0])+len(yy[0]))
    for a in range(15):
        for b in range(15):
            if M[a][b]:
                t=pmul(xx[a],yy[b])
                t=[c*M[a][b] for c in t] if M[a][b]!=1 else t
                out=addv(out,t)
    return trim(out)
Bm=Bmat(x,y)
# 极性化
d=addv(addv(Q(addv(x,y)),Q(x),-1),Q(y),-1)
print("polar d =",d)
print("2*Bmat  =",trim([2*c for c in Bm]))
print("equal:",d==trim([2*c for c in Bm]))
