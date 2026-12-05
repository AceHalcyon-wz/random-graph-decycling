# -*- coding: utf-8 -*-
"""R1542-E: 可用边的好/坏标签数据集 + 候选规范选边规则对比（含 R1536-A min-deg-sum 的反例）。"""
import importlib.util, os, random, itertools, json
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('rr',os.path.join(HERE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
TERMS=(0,1,2,3)
CACHE={}
def Rof(n,E):
    key=(n,tuple(sorted(tuple(sorted(e)) for e in E)))
    if key in CACHE: return CACHE[key]
    v=rr.N_X_R(n,list(key[1]),TERMS)[2]; CACHE[key]=v; return v
def edge_M(n,E,e):
    ne,nr,_=rr.remove(n,E,e); nc,Ec,tc=rr.contract(n,E,e,TERMS)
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
def feats(n,E,e,d):
    u,v=e
    tu = u in TERMS; tv = v in TERMS
    term = u if tu else (v if tv else None)
    nont = v if tu else u
    return {"degsum":d[u]+d[v],"dt":(d[term] if term is not None else None),"dn":d[nont],
            "nn_term":sum(1 for f in E if (f[0]==nont and f[1] in TERMS) or (f[1]==nont and f[0] in TERMS))}
RULES={
 "min_degsum": lambda U,F: min(U,key=lambda e:(F[e]["degsum"],e)),
 "max_degsum": lambda U,F: min(U,key=lambda e:(-F[e]["degsum"],e)),
 "min_degsum_maxdt": lambda U,F: min(U,key=lambda e:(F[e]["degsum"],-(F[e]["dt"] or 0),e)),
 "max_dt_then_degsum": lambda U,F: min(U,key=lambda e:(-(F[e]["dt"] or 0),F[e]["degsum"],e)),
 "max_dn": lambda U,F: min(U,key=lambda e:(-F[e]["dn"],F[e]["degsum"],e)),
 "min_dn": lambda U,F: min(U,key=lambda e:(F[e]["dn"],F[e]["degsum"],e)),
 "max_nn_term": lambda U,F: min(U,key=lambda e:(-F[e]["nn_term"],F[e]["degsum"],e)),
 "min_nn_term": lambda U,F: min(U,key=lambda e:(F[e]["nn_term"],F[e]["degsum"],e)),
}
def main():
    random.seed(21); graphs=[]
    V5=list(itertools.combinations(range(5),2))
    for mask in range(1,1<<10):
        E=[V5[i] for i in range(10) if mask>>i&1]
        if E: graphs.append((5,[tuple(sorted(e)) for e in E]))
    for n,cnt,p in ((6,220,0.42),(7,140,0.36),(8,70,0.32)):
        Vn=list(itertools.combinations(range(n),2)); random.seed(100+n)
        for _ in range(cnt):
            E=[e for e in Vn if random.random()<p]
            if 1<=len(E)<=11: graphs.append((n,[tuple(sorted(e)) for e in E]))
    fails={k:[] for k in RULES}
    data=[]; ngraph=0
    for (n,E) in graphs:
        U=[e for e in E if sum(1 for v in e if v in TERMS)<=1]
        if not U: continue
        d=degs(n,E); F={e:feats(n,E,e,d) for e in U}
        lab={}
        for e in U:
            M=edge_M(n,E,e)
            lab[e]= (M is not None and rr.nonneg(M))
        if not any(lab.values()): data.append({"n":n,"E":[list(e) for e in E],"NOGOOD":True}); continue
        ngraph+=1
        for rn,rf in RULES.items():
            pick=rf(U,F)
            if not lab.get(pick,False): fails[rn].append({"n":n,"E":[list(e) for e in E],"pick":list(pick),
                "good":[list(e) for e in U if lab[e]],"F":{str(list(e)):F[e] for e in U}})
    print("graphs with usable edges and a good edge:",ngraph)
    for rn in RULES:
        print(rn,"fail",len(fails[rn]))
        for x in fails[rn][:2]: print("   ",x["n"],x["E"],"pick",x["pick"],"good",x["good"])
    json.dump({"ngraph":ngraph,"fails":{k:v[:8] for k,v in fails.items()},"counts":{k:len(v) for k,v in fails.items()}},
              open(os.path.join(HERE,"r1542f_rules.json"),"w"),ensure_ascii=False,indent=1)
main()
