# -*- coding: utf-8 -*-
import sys, os, itertools, random, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1531a_Rrec as rr

def trim(p):
    p = [c for c in p]
    while len(p) > 1 and p[-1] == 0: p.pop()
    return p if p else [0]

def psub(a,b):
    L=max(len(a),len(b)); return trim([ (a[i] if i<len(a) else 0)-(b[i] if i<len(b) else 0) for i in range(L)])

def nonneg(p): return all(c>=0 for c in trim(p))

def M_of(P, P1, P2):
    # M = (P - P1 - t^2 P2)/t  -> coefficients: num = P-P1-t^2P2 ; return num[1:]
    n = psub(psub(P,P1),[0,0]+list(P2))
    assert n[0]==0 or True
    return trim(n[1:]) if len(n)>1 else [0]

def usable_edges(n, terms=(0,1,2,3)):
    ts=set(terms)
    out=[]
    for a in range(n):
        for b in range(a+1,n):
            if (a in ts)+(b in ts) <= 1: out.append((a,b))
    return out

def analyze(n, E, terms=(0,1,2,3)):
    E=[tuple(sorted(e)) for e in E]
    NH,XH,RH = rr.N_X_R(n,E,terms)
    res=[]
    for e in usable_edges(n,terms):
        if e not in E: continue
        n1,E1,_ = rr.remove(n,E,e)
        NH1,_,RH1 = rr.N_X_R(n1,E1,terms)
        n2,E2,nt2 = rr.contract(n,E,e,terms)
        if len(set(nt2))<4: continue
        NH2,XH2,RH2 = rr.N_X_R(n2,E2,nt2)
        MR = M_of(RH,RH1,RH2)
        MN = M_of(NH,NH1,NH2)
        # identity check: MR == MN - 2 X1 X2
        X1=RH and None
        # X of H-e and H/e: need them
        # recompute to get X1,X2
        _,X1,_ = rr.N_X_R(n1,E1,terms)
        _,X2,_ = rr.N_X_R(n2,E2,nt2)
        prod=[0]*(len(X1)+len(X2)-1)
        for i,a in enumerate(X1):
            for j,b in enumerate(X2):
                prod[i+j]+=a*b
        rhs = psub(MN,[2*c for c in prod])
        ident = (trim(MR)==trim(rhs))
        res.append({'e':e,'MR':MR,'MN':MN,'MRneg':not nonneg(MR),'MNneg':not nonneg(MN),'ident':ident})
    return res

random.seed(7)
stats={'graphs':0,'edges':0,'badMR':0,'badMR_with_MNneg':0,'badMR_with_MNnonneg':0,
       'MNnonneg_edges':0,'MNnonneg_but_MRneg':0,'ident_fail':0,'graphs_no_good':0,'graphs_no_MNnonneg':0,
       'badMR_support_worst':[]}
# n=5 full enumeration
edges5=[(a,b) for a in range(5) for b in range(a+1,5)]
for mask in range(1,1<<len(edges5)):
    E=[edges5[i] for i in range(len(edges5)) if mask>>i&1]
    if len(E)>12: continue
    r=analyze(5,E)
    if not r: continue
    stats['graphs']+=1
    good=any(nonneg(x['MR']) for x in r)
    if not good: stats['graphs_no_good']+=1
    anyMN=any(nonneg(x['MN']) for x in r)
    if not anyMN: stats['graphs_no_MNnonneg']+=1
    for x in r:
        stats['edges']+=1
        if not x['ident']: stats['ident_fail']+=1
        if nonneg(x['MN']): stats['MNnonneg_edges']+=1
        if x['MRneg']:
            stats['badMR']+=1
            if x['MNneg']: stats['badMR_with_MNneg']+=1
            if nonneg(x['MN']):
                stats['badMR_with_MNnonneg']+=1
                stats['MNnonneg_but_MRneg']+=1
print('n=5:',json.dumps({k:v for k,v in stats.items() if k!='badMR_support_worst'}))
