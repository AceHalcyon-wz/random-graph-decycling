# -*- coding: utf-8 -*-
"""R1540-A (corrected): Z-vector additivity; M_N vs M_R bad edges (both-ends-nonterminal edges);
stall graphs; leaf & degree-2 series-extension formulas."""
import importlib.util, os, random, itertools, json
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('rr',os.path.join(HERE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
TERMS=(0,1,2,3)
def parts15():
    out=[]
    def rec(i,cur,mx):
        if i==4: out.append(tuple(cur)); return
        for b in range(mx+1):
            cur.append(b); rec(i+1,cur,max(mx,b)); cur.pop()
    rec(0,[],-1); return out
PARTS=parts15()
def vvec(n,E,terms=TERMS):
    d=rr.partition_polys(n,E,terms)
    return {p:rr.trim(d.get(p,[0])) for p in PARTS}
def padd(a,b): return rr.trim(rr.padd(a,b))
def psub(a,b): return rr.trim(rr.psub(a,b))
def shift2(p): return [0,0]+list(p)
def divt(p):
    p=rr.trim(p)
    if len(p)==0: return [0]
    if p[0]!=0: raise ValueError(('nondiv',p))
    return rr.trim(p[1:])
def M_of(P,P1,P2):  # (P - P1 - t^2 P2)/t
    return divt(psub(psub(P,P1),shift2(P2)))
def NXR(n,E,terms=TERMS): return rr.N_X_R(n,E,terms)

def main():
    rng=random.Random(20261023)
    res={'graphs':0,'additivity_tested':0,'additivity_fail':0,
         'MR':{'edges':0,'bad':0,'samples':[]},
         'MN':{'edges':0,'bad':0,'samples':[]},
         'stallMR':[],'stallMN':[],'Nneg':0,'Rneg':0,
         'badMR_goodMN':0,'badMN_goodMR':0}
    for trial in range(400):
        n=rng.choice([5,6,7,8,9])
        m=rng.randint(n,min(13,n*(n-1)//2))
        allp=[(i,j) for i in range(n) for j in range(i+1,n)]
        rng.shuffle(allp)
        E=[tuple(sorted(x)) for x in allp[:m]]
        nonterm=[(x,y) for (x,y) in E if x not in TERMS and y not in TERMS]
        N,X,R=NXR(n,E)
        res['graphs']+=1
        if not rr.nonneg(N): res['Nneg']+=1
        if not rr.nonneg(R): res['Rneg']+=1
        if not nonterm: continue
        badR=0; badN=0; tot=0
        for e in nonterm:
            n1,E1,_=rr.remove(n,E,e)
            n2,E2,t2=rr.contract(n,E,e,TERMS)
            N1,X1,R1=NXR(n1,E1); N2,X2,R2=NXR(n2,E2,t2)
            MR=M_of(R,R1,R2); MN=M_of(N,N1,N2)
            # identity check MN = MR + 2 X1 X2
            pred=padd(MR,[2*c for c in rr.pmul(X1,X2)])
            if psub(MN,pred)!=[0] and psub(MN,pred)!=[]:
                res.setdefault('idMN_fail',[]).append({'n':n,'m':len(E),'e':list(e),'diff':psub(MN,pred)})
            tot+=1; res['MR']['edges']+=1; res['MN']['edges']+=1
            okR=rr.nonneg(MR); okN=rr.nonneg(MN)
            if not okR:
                badR+=1; res['MR']['bad']+=1
                if len(res['MR']['samples'])<8: res['MR']['samples'].append({'n':n,'m':len(E),'e':list(e),'MR':MR})
                if okN: res['badMR_goodMN']+=1
            else:
                if not okN: res['badMN_goodMR']+=1
            if not okN:
                badN+=1; res['MN']['bad']+=1
                if len(res['MN']['samples'])<8: res['MN']['samples'].append({'n':n,'m':len(E),'e':list(e),'MN':MN})
            v0=vvec(n,E); v1=vvec(n1,E1); v2=vvec(n2,E2,t2)
            res['additivity_tested']+=1
            for p in PARTS:
                if v0[p]!=padd(v1[p],shift2([0]+v2[p])):
                    res['additivity_fail']+=1; break
        if tot and badR==tot:
            res['stallMR'].append({'n':n,'m':len(E),'E':[list(x) for x in E],'R':R,'N_nonneg':rr.nonneg(N)})
        if tot and badN==tot:
            res['stallMN'].append({'n':n,'m':len(E),'E':[list(x) for x in E],'R':R,'N_nonneg':rr.nonneg(N)})
    print('graphs',res['graphs'],'Nneg',res['Nneg'],'Rneg',res['Rneg'])
    print('additivity',res['additivity_tested'],'fail',res['additivity_fail'])
    print('MR edges',res['MR']['edges'],'bad',res['MR']['bad'])
    print('MN edges',res['MN']['edges'],'bad',res['MN']['bad'])
    print('badMR_goodMN',res['badMR_goodMN'],'badMN_goodMR',res['badMN_goodMR'],'idMN_fail',len(res.get('idMN_fail',[])))
    print('stallMR',len(res['stallMR']),'stallMN',len(res['stallMN']))
    for s in res['stallMR'][:6]: print('STALL-MR n=%d m=%d E=%s Rnonneg=%s'%(s['n'],s['m'],s['E'],s['R'][:8]))
    for s in res['stallMN'][:6]: print('STALL-MN n=%d m=%d E=%s'%(s['n'],s['m'],s['E']))
    for s in res['MR']['samples'][:6]: print('BAD-MR',s)
    for s in res['MN']['samples'][:6]: print('BAD-MN',s)
    json.dump(res,open(os.path.join(HERE,'r1540a_MN.json'),'w'))
main()
