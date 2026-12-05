# -*- coding: utf-8 -*-
"""坏边特征普查：按 (端点为终端?/次数/桥?) 统计好坏率 + 反例清单。"""
import importlib.util, os, random, itertools, sys, json, collections
sys.stdout.reconfigure(encoding='utf-8')
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('rr',os.path.join(HERE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
TERMS=(0,1,2,3); TS=set(TERMS)
CACHE={}
def keyf(n,E): return (n,tuple(sorted(tuple(sorted(e)) for e in E)))
def Rof(n,E):
    k=keyf(n,E)
    if k not in CACHE: CACHE[k]=rr.N_X_R(n,list(k[1]),TERMS)[2]
    return CACHE[k]
def nonneg(p): return all(c>=0 for c in p)
def Mof(n,E,e):
    R=Rof(n,E)
    n2,E2,_=rr.remove(n,list(E),e); R1=Rof(n2,E2)
    n3,E3,t3=rr.contract(n,list(E),e,TERMS)
    if len(set(t3))<4: return None
    R2=Rof(n3,E3)
    num=rr.trim(rr.psub(rr.psub(R,R1),[0,0]+R2))
    if len(num)==0 or num[0]!=0: return None
    return rr.trim(num[1:])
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
    random.seed(4242)
    stat=collections.Counter(); stat_good=collections.Counter(); stat_bad=collections.Counter()
    exbad=[]
    for n,reps in ((6,260),(7,220),(8,160),(5,511)):
        Vn=list(itertools.combinations(range(n),2))
        for _ in range(reps):
            m=random.randint(n-1, min(11,len(Vn)))
            E=random.sample(Vn,m)
            c=comps(n,E)
            if len({c[t] for t in TERMS})>1: continue
            use=[e for e in E if not (e[0] in TS and e[1] in TS)]
            if not use or len(E)>11: continue
            for e in use:
                M=Mof(n,E,e)
                if M is None: continue
                E1=[x for x in E if tuple(sorted(x))!=tuple(sorted(e))]
                c1=comps(n,E1)
                isbr = c1[e[0]]!=c1[e[1]]
                degx=sum(1 for x in E if e[0] in x); degy=sum(1 for x in E if e[1] in x)
                ntx = e[0] not in TS; nty = e[1] not in TS
                feat=(ntx,nty,isbr)
                good=nonneg(M)
                stat[feat]+=1
                (stat_good if good else stat_bad)[feat]+=1
                if not good and len(exbad)<8:
                    exbad.append({'n':n,'E':[list(x) for x in E],'e':list(e),'M':M,
                                  'deg':[degx,degy],'bridge':isbr,'nt':[ntx,nty]})
    print("=== feat (nt_x,nt_y,is_bridge) -> good/total ===")
    for k in sorted(stat): print(" ",k, f"{stat_good[k]}/{stat[k]}")
    print("=== bad count:",sum(stat_bad.values()),"of",sum(stat.values()))
    for b in exbad[:6]: print(json.dumps(b,ensure_ascii=False)[:400])
main()
