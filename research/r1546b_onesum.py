# -*- coding: utf-8 -*-
"""R1546-B：1-sum（非终端割点粘合）引理 R(H)=Z(H2)^2 R(H1) 验证 + 二边割公式检验。"""
import importlib.util, os, sys, itertools, random, json, collections
sys.stdout.reconfigure(encoding='utf-8')
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('rr',os.path.join(HERE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
TERMS=(0,1,2,3)
def trim(a):
    a=list(a)
    while a and a[-1]==0: a.pop()
    return a
def addp(x,y,s=1):
    n=max(len(x),len(y)); return trim([(x[i] if i<len(x) else 0)+s*(y[i] if i<len(y) else 0) for i in range(n)])
def pmul(a,b):
    if not a or not b: return []
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y: out[i+j]+=x*y
    return trim(out)
def Rof(n,E,terms=TERMS): return trim(rr.N_X_R(n,list(E),terms)[2])
def Zof(n,E):
    # 总森林生成函数：单终端图
    d=rr.partition_polys(n,list(E),(0,))
    return trim(d.get((0,),[]))
def comps(n,E):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for a,b in E:
        ra,rb=f(a),f(b)
        if ra!=rb: par[ra]=rb
    return [f(i) for i in range(n)]
random.seed(21)
stat=collections.Counter()
for _ in range(80):
    n1=random.choice([5,6]); 
    V1=[(a,b) for a in range(n1) for b in range(a+1,n1)]
    E1=sorted(random.sample(V1,random.randint(n1-1,min(8,len(V1)))))
    c=comps(n1,E1)
    if len({c[t] for t in TERMS})>1: continue
    # H2：新增 k 个顶点，全部与割点 c0=n1 相连（c0 是 H 的割点，非终端）
    k=random.randint(1,3)
    n2v=[n1+i for i in range(k)]
    n2=k+1  # 重编号：H2 顶点 0..k，其中 0 = 割点 c0
    E2=[(0,i) for i in range(1,k+1)]
    for _ in range(random.randint(0,2)):
        a,b=random.sample(range(1,k+1),2) if k>=2 else (None,None)
        if a is None: break
        E2.append((a,b))
    E2=sorted(set(E2))
    # 组装 H：顶点 0..n1-1 为 H1；新增顶点 n1..n1+k-1
    EH=list(E1)+[(n1+(a-1) if a>0 else n1-1, n1+(b-1) if b>0 else n1-1) for a,b in E2 if (a>0 or b>0)]
    EH=[(min(a,b),max(a,b)) for a,b in EH]
    nH=n1+k
    cH=comps(nH,EH)
    if len({cH[t] for t in TERMS})>1: continue
    stat['graphs']+=1
    try:
        R=trim(rr.N_X_R(nH,list(EH),TERMS)[2]); R1=trim(rr.N_X_R(n1,list(E1),TERMS)[2]); Z2=Zof(n2,E2)
    except Exception as ex:
        stat['exc']+=1; continue
    pred=pmul(pmul(Z2,Z2),R1)
    if pred==R: stat['onesum_ok']+=1
    else:
        stat['onesum_fail']+=1
        if stat['onesum_fail']<4: print("FAIL n1",n1,"E1",E1,"E2",E2,"Z2",Z2,"R",R,"pred",pred)
print("1-sum:",dict(stat))
