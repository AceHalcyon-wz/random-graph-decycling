# -*- coding: utf-8 -*-
import io, os, sys, json, random, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1531a_Rrec import partition_polys, contract, remove, padd

TERMS=(0,1,2,3)
def sh(p,k): return [0]*k + list(p)
def addv(A,B,k=1):
    out={p:list(v) for p,v in A.items()}
    for p,v in B.items():
        w=sh(v,k)
        cur=out.get(p)
        out[p]=padd(cur,w) if cur else w
    return out
def eqv(A,B):
    for p in set(A)|set(B):
        a=A.get(p,[]); b=B.get(p,[])
        n=max(len(a),len(b)); a=a+[0]*(n-len(a)); b=b+[0]*(n-len(b))
        if a!=b: return False,p
    return True,None

def check_graph(n,E,tag,stats):
    # classify edges
    for e in E:
        tt=sum(1 for v in e if v in TERMS)
        ne,nr,_=remove(n,E,e)
        nc,Ec,tc=contract(n,E,e,TERMS)
        V=partition_polys(n,E,TERMS)
        V1=partition_polys(ne,nr,TERMS)
        distinct=len(set(tc))
        if distinct!=4:
            # terminal-terminal edge: expect additivity to FAIL
            try:
                V2=partition_polys(nc,Ec,tc)
            except Exception:
                stats["TT_skip"]=stats.get("TT_skip",0)+1; continue
            ok,_=eqv(V,addv(V1,V2,1))
            kk="TT_fail_as_expected" if not ok else "TT_mirage"
            stats[kk]=stats.get(kk,0)+1
        else:
            V2=partition_polys(nc,Ec,tc)
            ok,where=eqv(V,addv(V1,V2,1))
            key="one_term" if tt==1 else "nonterm"
            kk=key+"_ok" if ok else key+"_FAIL"
            stats[kk]=stats.get(kk,0)+1
            if not ok: stats.setdefault("bad_examples",[]).append((tag,tuple(e),tt,str(where)))

def main():
    random.seed(7)
    stats={}
    # exhaustive n=5: all graphs on 5 vertices (all 10 edges)
    V5=list(itertools.combinations(range(5),2))
    cnt=0
    for mask in range(1<<len(V5)):
        E=[V5[i] for i in range(len(V5)) if mask>>i&1]
        if len(E)>8: continue
        check_graph(5,E,"n5",stats); cnt+=1
    # random n=6,7
    for n in (6,7):
        Vn=list(itertools.combinations(range(n),2))
        for _ in range(150):
            E=[e for e in Vn if random.random()<0.45]
            if not E: continue
            check_graph(n,E,"n%d"%n,stats); cnt+=1
    stats["graphs"]=cnt
    print(json.dumps({k:v for k,v in stats.items() if k!="bad_examples"},ensure_ascii=False))
    for x in stats.get("bad_examples",[])[:5]: print("BAD",x)
    io.open("decycling_results/finiten/r1542a_additivity.json","w",encoding="utf-8").write(json.dumps(stats,ensure_ascii=False,indent=1))
main()