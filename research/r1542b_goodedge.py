# -*- coding: utf-8 -*-
import io, os, sys, json, itertools, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1531a_Rrec import N_X_R, contract, remove, padd, psub, trim, nonneg

TERMS=(0,1,2,3)
def Rof(n,E):
    return N_X_R(n,E,TERMS)[2]

def edge_M(n,E,e):
    """返回 (feasible, M, ok) ；只对至多一个终端端点的边可行"""
    tt=sum(1 for v in e if v in TERMS)
    if tt==2: return (False,None,None)
    ne,nr,_=remove(n,E,e)
    nc,Ec,tc=contract(n,E,e,TERMS)
    if len(set(tc))!=4: return (False,None,None)
    R=Rof(n,E); R1=Rof(ne,nr); R2=Rof(nc,Ec)
    num=psub(psub(R,R1),[0,0]+list(R2))
    num=trim(num)
    if not num: return (True,[0],True)
    if num[0]!=0: return (True,num,False)   # 移位失败
    M=trim(num[1:])
    return (True,M,nonneg(M))

def scan(n,E,detail=False):
    E=[tuple(sorted(e)) for e in E]
    good=[]; bad=[]; infeas=0
    for e in E:
        ok_flag,M,goodb=edge_M(n,E,e)
        if not ok_flag: infeas+=1; continue
        (good if goodb else bad).append((e,M))
    return good,bad,infeas

P1=[(0,1),(0,2),(4,1),(4,2),(4,5),(5,0),(5,3)]
P2=P1+[(4,0)]
P3=[(0,1),(0,2),(4,0),(4,3),(4,5),(5,1),(5,2)]
P4=P3+[(5,0)]
E7=[[5,6],[0,5],[2,4],[2,5],[0,6],[0,4],[3,4],[1,6],[4,6]]
cases={"P1":(6,P1),"P2":(6,P2),"P3":(6,P3),"P4":(6,P4),"n7double":(7,[tuple(e) for e in E7])}
out={}
for name,(n,E) in cases.items():
    g,b,inf=scan(n,E)
    out[name]={"good":[[list(e),m] for e,m in g],"bad":[[list(e),m] for e,m in b],"infeasible":inf,
               "R":Rof(n,[tuple(sorted(e)) for e in E])}
    print(name,"good",[e for e,_ in g],"bad",[(e,str(m)) for e,m in b],"infeas",inf)
print("R(P1)",out["P1"]["R"])
io.open("decycling_results/finiten/r1542b_goodedge.json","w",encoding="utf-8").write(json.dumps(out,ensure_ascii=False,indent=1))
