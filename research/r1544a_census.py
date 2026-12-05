# -*- coding: utf-8 -*-
"""R1544-A 普查：R>=coeff0、好边数、坏边 M 的负部模式、Sum_e M_R(e) 的符号。"""
import importlib.util, os, random, itertools, sys, json
sys.stdout.reconfigure(encoding='utf-8')
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('rr',os.path.join(HERE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
TERMS=(0,1,2,3)
def keyf(n,E): return (n,tuple(sorted(tuple(sorted(e)) for e in E)))
CACHE={}
def Rof(n,E):
    k=keyf(n,E)
    if k not in CACHE: CACHE[k]=rr.N_X_R(n,list(k[1]),TERMS)[2]
    return CACHE[k]
def nonneg(p): return all(c>=0 for c in p)
def Mof(n,E,e):
    R=Rof(n,E)
    E1=[x for x in E if tuple(sorted(x))!=tuple(sorted(e))]
    n2,E2,_=rr.remove(n,list(E),e)
    R1=Rof(n2,E2)
    n3,E3,t3=rr.contract(n,list(E),e,TERMS)
    if len(set(t3))<4: return None
    R2=Rof(n3,E3)
    num=rr.trim(rr.psub(rr.psub(R,R1),[0,0]+R2))
    if len(num)==0 or num[0]!=0: return ('SHIFT',num)
    return rr.trim(num[1:])
def usable(n,E,e):
    return not (e[0] in TERMS and e[1] in TERMS)
def gen_graphs():
    out=[]
    V5=list(itertools.combinations(range(5),2))
    for mask in range(1,1<<10): out.append((5,[V5[i] for i in range(10) if mask>>i&1]))
    random.seed(2026)
    for n,cnt in ((6,120),(7,110),(8,90),(9,70),(10,50),(11,35),(12,25)):
        Vn=list(itertools.combinations(range(n),2))
        for _ in range(cnt):
            p=min(0.95,4.2/n)
            E=[e for e in Vn if random.random()<p]
            out.append((n,E))
    return out
def main():
    gr=gen_graphs(); res={'graphs':0,'Rneg':0,'NOGOOD':0,'usable_edges':0,'bad_edges':0,
        'bad_examples':[], 'sumeM_neg_cnt':0, 'sumeM_examples':[], 'badpat':{}}
    for (n,E) in gr:
        if not E: continue
        use=[e for e in E if usable(n,E,e)]
        if not use: continue
        res['graphs']+=1
        R=Rof(n,E)
        if not nonneg(R):
            res['Rneg']+=1
            if len(res['bad_examples'])<3: res['bad_examples'].append(('Rneg',n,[list(x) for x in E],R))
        Ms={}; good=[]
        for e in use:
            M=Mof(n,E,e)
            if M is None or (isinstance(M,tuple)): continue
            Ms[tuple(e)]=M
        res['usable_edges']+=len(Ms)
        for e,M in Ms.items():
            if nonneg(M): good.append(e)
            else:
                res['bad_edges']+=1
                neg=[(i,c) for i,c in enumerate(M) if c<0]
                pat=tuple(i for i,c in neg)
                res['badpat'][pat]=res['badpat'].get(pat,0)+1
        if not good:
            res['NOGOOD']+=1
            if len(res['bad_examples'])<6: res['bad_examples'].append(('NOGOOD',n,[list(x) for x in E]))
        if Ms:
            tot=[sum(M[i] if i<len(M) else 0 for M in Ms.values()) for i in range(max(len(M) for M in Ms.values()))]
            if not nonneg(tot):
                res['sumeM_neg_cnt']+=1
                if len(res['sumeM_examples'])<3: res['sumeM_examples'].append((n,[list(x) for x in E],tot))
    res['badpat']={str(k):v for k,v in sorted(res['badpat'].items(), key=lambda kv:-kv[1])[:12]}
    print(json.dumps(res,ensure_ascii=False,indent=1)[:3000])
    with open(os.path.join(HERE,'r1544a_census.json'),'w',encoding='utf-8') as f:
        json.dump(res,f,ensure_ascii=False)
main()
