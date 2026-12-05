# -*- coding: utf-8 -*-
"""R1542-B/E: 广义好边存在性普查 + 规范选边规则测试（可用边 = 至多一个终端端点）。"""
import importlib.util, os, random, itertools, json, time
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('rr',os.path.join(HERE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
TERMS=(0,1,2,3)
CACHE={}
def Rof(n,E):
    key=(n,tuple(sorted(tuple(sorted(e)) for e in E)))
    if key in CACHE: return CACHE[key]
    v=rr.N_X_R(n,list(key[1]),TERMS)[2]
    CACHE[key]=v; return v
def usable(E):
    return [e for e in E if sum(1 for v in tuple(e) if v in TERMS)<=1]
def edge_M(n,E,e):
    ne,nr,_=rr.remove(n,E,e)
    nc,Ec,tc=rr.contract(n,E,e,TERMS)
    if len(set(tc))!=4: return None
    R=Rof(n,E); R1=Rof(ne,nr); R2=Rof(nc,Ec)
    num=rr.trim(rr.psub(rr.psub(R,R1),[0,0]+list(R2)))
    if not num: return [0]
    if num[0]!=0: return None
    return rr.trim(num[1:])
def degs(n,E):
    d=[0]*n
    for a,b in E: d[a]+=1; d[b]+=1
    return d
def analyze(n,E):
    E=[tuple(sorted(e)) for e in E]
    U=usable(E)
    if not U: return {"empty":True}
    R=Rof(n,E); Rneg=not rr.nonneg(R)
    d=degs(n,E)
    # 规范规则：deg 和最小（并列取字典序最小）
    rule=min(U,key=lambda e:(d[e[0]]+d[e[1]],e))
    Mr=edge_M(n,E,rule)
    rule_good = Mr is not None and rr.nonneg(Mr)
    good=None
    for e in U:
        M=edge_M(n,E,e)
        if M is not None and rr.nonneg(M):
            good=e; break
    return {"Rneg":Rneg,"nusable":len(U),"rule":rule,"rule_good":rule_good,
            "good":good,"has_good":good is not None}

def main():
    t0=time.time(); out={}
    cases=[("n5_exh",[(5,[list(itertools.combinations(range(5),2))[i] for i in range(10) if mask>>i&1])
                       for mask in range(1,1<<10)],True)]
    V6=list(itertools.combinations(range(6),2))
    random.seed(21); g6=[]
    for _ in range(220):
        E=[e for e in V6 if random.random()<0.42]
        if 1<=len(E)<=10: g6.append((6,[tuple(e) for e in E]))
    cases.append(("rand_n6",g6,False))
    for n,cnt,p in ((7,140,0.36),(8,80,0.32),(9,40,0.28)):
        Vn=list(itertools.combinations(range(n),2)); g=[]
        random.seed(100+n)
        for _ in range(cnt):
            E=[e for e in Vn if random.random()<p]
            if 1<=len(E)<=12: g.append((n,[tuple(e) for e in E]))
        cases.append(("rand_n%d"%n,g,False))
    for name,gl,exh in cases:
        nbad=0; nempty=0; nrulefail=0; nRneg=0; ex=[]
        for (n,E) in gl:
            a=analyze(n,E)
            if a.get("empty"): nempty+=1; continue
            if a["Rneg"]: nRneg+=1; ex.append(("Rneg",n,E))
            if not a["has_good"]:
                nbad+=1; ex.append(("NOGOOD",n,[list(e) for e in E]))
            if not a["rule_good"]:
                nrulefail+=1; ex.append(("RULEFAIL",n,[list(e) for e in E],list(a["rule"])))
        out[name]={"graphs":len(gl),"empty":nempty,"nogood":nbad,"rulefail":nrulefail,"Rneg":nRneg,
                   "examples":ex[:6]}
        print(name,"graphs",len(gl),"empty",nempty,"NOGOOD",nbad,"RULEFAIL",nrulefail,"Rneg",nRneg,"%.1fs"%(time.time()-t0))
        for x in ex[:3]: print("   ",x)
    json.dump(out,open(os.path.join(HERE,"r1542e_census.json"),"w"),ensure_ascii=False,indent=1)
main()
