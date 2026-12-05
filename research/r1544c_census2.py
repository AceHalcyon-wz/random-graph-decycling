# -*- coding: utf-8 -*-
"""R1544-B 普查（精简）：只测 m<=13 的图，记录 R>=0、好边存在性、坏边模式、桥边是否必好。"""
import importlib.util, os, random, itertools, sys, json
sys.stdout.reconfigure(encoding='utf-8')
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('rr',os.path.join(HERE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
TERMS=(0,1,2,3)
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
    if len(num)==0 or num[0]!=0: return ('SHIFT',num)
    return rr.trim(num[1:])
def usable(e): return not (e[0] in TERMS and e[1] in TERMS)
def comps(n,E):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for a,b in E:
        ra,rb=f(a),f(b)
        if ra!=rb: par[ra]=rb
    return [f(i) for i in range(n)]
def bridges(n,E):
    c0=comps(n,E); out=[]
    for e in E:
        E1=[x for x in E if tuple(sorted(x))!=tuple(sorted(e))]
        c1=comps(n,E1)
        if c1[e[0]]!=c1[e[1]]: out.append(tuple(e))
    return out
def gen():
    out=[]
    V5=list(itertools.combinations(range(5),2))
    for mask in range(1,1<<10):
        E=[V5[i] for i in range(10) if mask>>i&1]
        if len(E)<=13: out.append((5,E))
    random.seed(3033)
    for n in (6,7,8,9,10,11,12):
        Vn=list(itertools.combinations(range(n),2))
        cnt=140 if n<=8 else 90
        for _ in range(cnt):
            m=random.randint(n, min(13,len(Vn)))
            E=random.sample(Vn,m)
            out.append((n,E))
    return out
def main():
    gr=gen(); st={'graphs':0,'Rneg':0,'NOGOOD':0,'bridge_bad':0,'bad_total':0,'good_total':0,
                  'badpat':{},'ex':[]}
    for (n,E) in gr:
        if not E: continue
        if len({comps(n,E)[t] for t in TERMS})>1: continue   # 终端须在同一连通分量
        use=[e for e in E if usable(e)]
        if not use: continue
        st['graphs']+=1
        R=Rof(n,E)
        if not nonneg(R):
            st['Rneg']+=1
            if len(st['ex'])<4: st['ex'].append(('Rneg',n,[list(x) for x in E],R))
        br=set(bridges(n,E)); good=[]
        for e in use:
            M=Mof(n,E,e)
            if M is None or isinstance(M,tuple): continue
            if nonneg(M): good.append(tuple(e))
            else:
                st['bad_total']+=1
                if tuple(e) in br: st['bridge_bad']+=1
                neg=tuple(i for i,c in enumerate(M) if c<0)
                st['badpat'][neg]=st['badpat'].get(neg,0)+1
                if len(st['ex'])<12 and tuple(e) in br: st['ex'].append(('BRIDGEBAD',n,[list(x) for x in E],list(e),M))
        st['good_total']+=len(good)
        if not good:
            st['NOGOOD']+=1
            if len(st['ex'])<12: st['ex'].append(('NOGOOD',n,[list(x) for x in E]))
    st['badpat']={str(k):v for k,v in sorted(st['badpat'].items(),key=lambda kv:-kv[1])[:10]}
    print(json.dumps(st,ensure_ascii=False)[:2500])
    with open(os.path.join(HERE,'r1544b_census.json'),'w',encoding='utf-8') as f: json.dump(st,f,ensure_ascii=False)
main()
