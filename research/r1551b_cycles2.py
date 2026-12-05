# -*- coding: utf-8 -*-
import io, json, os, importlib.util, math
BASE = os.path.dirname(os.path.abspath(__file__)); os.chdir(os.path.dirname(BASE))
spec = importlib.util.spec_from_file_location('rr', os.path.join(BASE,'r1531a_Rrec.py'))
rr = importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
T4=(0,1,2,3)
def trim(p): return rr.trim(p)
def psub(a,b): return rr.psub(a,b)
def shift(p,k): return [0]*k+list(p)
def isNN(p): return all(c>=0 for c in trim(p))
def NXR(n,E,t=T4): return rr.N_X_R(n,E,t)

def cyc_graph(n, place, pairing='adj'):
    E=[(i,(i+1)%n) for i in range(n)]
    pos=[0]
    for g in place[:3]: pos.append(pos[-1]+g)
    lab={}
    for t,p in enumerate(pos): lab[p]=t
    nxt=4
    for v in range(n):
        if v not in lab: lab[v]=nxt; nxt+=1
    if pairing=='cross':
        # engine label 0=t0, 1=t2, 2=t1, 3=t3  => invert old label->new
        inv={0:0,2:1,1:2,3:3}
        for v in list(lab):
            lab[v]=inv[lab[v]] if lab[v]<4 else lab[v]
    return sorted(tuple(sorted((lab[a],lab[b]))) for a,b in E)

def placements(n):
    res=[]
    for g1 in range(1,n-2):
        for g2 in range(1,n-g1-1):
            for g3 in range(1,n-g1-g2):
                g4=n-g1-g2-g3
                if g4>=1: res.append((g1,g2,g3,g4))
    return res

def binom_row(k):
    return [math.comb(k,i) for i in range(k+1)]

print('=== consecutive placement (1,1,1,n-3) ===')
for n in range(5,11):
    E=cyc_graph(n,(1,1,1,n-3),'adj'); N,X,R=NXR(n,E)
    tgt=trim(shift(binom_row(n-2), n-2))
    tgtR=trim(psub(tgt, shift([1],2*n-4)))
    print('n=%d N=%s X=%s' % (n,N,trim(X)))
    print('   R=%s  Rtarget=%s  eq=%s' % (trim(R),tgtR, trim(R)==tgtR))
print()
print('=== all placements: X forms vs (g) ===')
for n in [6,7,8]:
    rows=[]
    for pl in placements(n):
        E=cyc_graph(n,pl,'adj'); N,X,R=NXR(n,E)
        rows.append((pl,trim(N),trim(X),trim(R)))
    # test N == t^(n-2)(1+t)^(n-2) for all?
    tgt=trim(shift(binom_row(n-2),n-2))
    print('n=%d  N==tgt for %d/%d' % (n,sum(1 for _,N,X,R in rows if N==tgt),len(rows)))
    for pl,N,X,R in rows[:6]:
        print('   g=%s N=%s X=%s' % (pl,N,X))
print()
print('=== cross pairing: N,X,R for all placements ===')
for n in [6,7,8]:
    rows=[]
    for pl in placements(n):
        E=cyc_graph(n,pl,'cross'); N,X,R=NXR(n,E)
        rows.append((pl,trim(N),trim(X),trim(R)))
    print('n=%d  NN R: %d/%d' % (n,sum(1 for _,N,X,R in rows if isNN(R)),len(rows)))
    for pl,N,X,R in rows[:4]:
        print('   g=%s N=%s X=%s R=%s' % (pl,N,X,R))
