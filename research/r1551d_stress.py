# -*- coding: utf-8 -*-
import io, json, os, sys, itertools, random, importlib.util, time
from fractions import Fraction
BASE = os.path.dirname(os.path.abspath(__file__)); os.chdir(os.path.dirname(BASE))
spec = importlib.util.spec_from_file_location('rr', os.path.join(BASE,'r1531a_Rrec.py'))
rr = importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
T4=(0,1,2,3)
def trim(p): return rr.trim(p)
def isNN(p): return all(c>=0 for c in trim(p))
def shift(p,k): return [0]*k+list(p)
def psub(a,b): return rr.psub(a,b)
def NXR(n,E,t=T4): return rr.N_X_R(n,E,t)
def usable(e): return e[0]>3 or e[1]>3
def compM(P,P1,P2):
    num=trim(psub(psub(P,P1),shift(P2,2)))
    if num and num[0]!=0: return (False,None)
    return (True, trim(num[1:] if len(num)>1 else [0]))
def R_of(n,E): return trim(NXR(n,E)[2])
def N_of(n,E): return trim(NXR(n,E)[0])
def X_of(n,E): return trim(NXR(n,E)[1])
def val(p,t): return sum(c*(t**i) for i,c in enumerate(trim(p)))

res={}
t0=time.time()

# ---------- (A) R negativity on larger 2-connected graphs ----------
random.seed(20261023)
negA=[]; cntA=0
for n in range(9,14):
    for extra in [1,2,3]:
        m = n+extra
        if m>16: continue
        for trial in range(40):
            # random cycle + chords
            perm=list(range(n)); random.shuffle(perm)
            E=set()
            for i in range(n):
                a,b=perm[i],perm[(i+1)%n]
                E.add(tuple(sorted((a,b))))
            allpairs=[(i,j) for i in range(n) for j in range(i+1,n)]
            random.shuffle(allpairs)
            target=min(m, n+extra)
            for pr in allpairs:
                if len(E)>=target: break
                E.add(pr)
            E=sorted(E)
            if len(E)>16: continue
            # relabel: choose 4 terminals = 0..3 (relabel so terminals are first 4 of random pick)
            terms=random.sample(range(n),4)
            mp={}
            for new,old in enumerate(terms): mp[old]=new
            nxt=4
            for v in range(n):
                if v not in mp: mp[v]=nxt; nxt+=1
            E2=sorted(tuple(sorted((mp[a],mp[b]))) for a,b in E)
            try:
                R=R_of(n,E2)
            except Exception as ex:
                continue
            cntA+=1
            if not isNN(R):
                negA.append({'n':n,'E':E2,'R':R})
                print('NEG A',n,E2,R, flush=True)
print('(A) done graphs=%d neg=%d  (%.1fs)'%(cntA,len(negA),time.time()-t0), flush=True)
res['A']={'graphs':cntA,'neg':negA[:10],'nneg':len(negA)}

# ---------- (B) EC-1 stress ----------
violB=[]; stats={'edges':0,'badMR':0,'badMR_badMN':0,'MN_nonneg':0,'MN_nonneg_badMR':0,'graphs':0,'graphs_nogood':0,'graphs_noMN':0}
t1=time.time()
for n in [6,7,8,9]:
    for trial in range(60):
        maxm=min(12, n+4)
        if maxm<6: continue
        allpairs=[(i,j) for i in range(n) for j in range(i+1,n)]
        m=random.randint(n-1,maxm)
        E=sorted(random.sample(allpairs,m))
        # ensure connectivity of terminals? skip if terminals in different components (N,R still defined but semantics ok)
        try:
            N,X,R=NXR(n,E)
        except Exception:
            continue
        stats['graphs']+=1
        anygood=False; anyMN=False
        for e in E:
            if not usable(e): continue
            sub=tuple(x for x in E if x!=e)
            try:
                n1,E1,_=rr.remove(n,E,e)
                N1,X1,R1=NXR(n1,E1)
                n2,E2,nt2=rr.contract(n,E,e,T4)
                N2,X2,R2=NXR(n2,E2,nt2)
            except Exception:
                continue
            okR,MR=compM(R,R1,R2); okN,MN=compM(N,N1,N2)
            if not (okR and okN): continue
            stats['edges']+=1
            badMR = not isNN(MR)
            mnneg = not isNN(MN)
            if badMR: stats['badMR']+=1
            if badMR and mnneg: stats['badMR_badMN']+=1
            if badMR and not mnneg:
                violB.append({'n':n,'E':E,'e':list(e),'MR':MR,'MN':MN})
            if not mnneg: stats['MN_nonneg']+=1
            if (not mnneg) and badMR: stats['MN_nonneg_badMR']+=1
            if not badMR: anygood=True
            if not mnneg: anyMN=True
        if not anygood: stats['graphs_nogood']+=1
        if not anyMN: stats['graphs_noMN']+=1
print('(B) EC-1 stats', stats, 'viol',len(violB),' (%.1fs)'%(time.time()-t1), flush=True)
res['B']={'stats':stats,'viol':violB[:5]}

# ---------- (C) N monotonicity under adding one edge ----------
t2=time.time()
mono={'TT':[0,0,[]],'TNT':[0,0,[]],'NTNT':[0,0,[]]}
for n in [5,6]:
    allpairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    for trial in range(220):
        m=random.randint(3,9)
        E=sorted(random.sample(allpairs,m))
        try:
            N0=N_of(n,E)
        except Exception:
            continue
        for e in allpairs:
            if e in E: continue
            newE=sorted(E+[e])
            try:
                N1=N_of(n,newE)
            except Exception:
                continue
            d=trim(psub(N1,N0))
            nt = sum(1 for x in e if x<4)
            key = 'TT' if nt==2 else ('TNT' if nt==1 else 'NTNT')
            mono[key][0]+=1
            if isNN(d): mono[key][1]+=1
            elif len(mono[key][2])<4: mono[key][2].append({'n':n,'E':E,'e':list(e),'d':d})
print('(C) N monotonicity (total, NN, examples):', {k:(v[0],v[1]) for k,v in mono.items()}, ' (%.1fs)'%(time.time()-t2), flush=True)
res['C']={k:{'total':v[0],'nn':v[1],'ex':v[2]} for k,v in mono.items()}

# ---------- (D) Delta vs X^2 ratio ----------
t3=time.time()
ratios=[]
for n in [5,6,7]:
    allpairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    for trial in range(80):
        m=random.randint(max(3,n-1),min(n+3,10))
        E=sorted(random.sample(allpairs,m))
        try:
            N,X,R=NXR(n,E)
        except Exception: continue
        for t in [2,5,10]:
            dv=val(N,t); xv=val(X,t)
            if dv>0:
                ratios.append((t, Fraction(xv*xv,dv)))
print('(D) ratio X^2/Delta: n=%d'%len(ratios), flush=True)
for t in [2,5,10]:
    rs=[r for (tt,r) in ratios if tt==t]
    if rs: print('   t=%d  min=%.6f  max=%.6f  (n=%d)'%(t,float(min(rs)),float(max(rs)),len(rs)), flush=True)
res['D']={'mins':{str(t):float(min([r for (tt,r) in ratios if tt==t])) if any(tt==t for tt,_ in ratios) else None for t in [2,5,10]},
          'cnt':len(ratios)}
json.dump(res, io.open(os.path.join(BASE,'r1551d_stress.json'),'w',encoding='utf-8'), ensure_ascii=False)
print('ALL DONE (%.1fs)'%(time.time()-t0), flush=True)
