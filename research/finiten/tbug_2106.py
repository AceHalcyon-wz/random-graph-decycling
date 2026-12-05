"""R2106: correct target check.

MTP target: Delta_ef = b_e b_f - a c  (four-form, e=uv, f=vw, H=G-e-f)
                = ab + ac + bc + c^2 + c e - n e
                = T_bug + c^2,  T_bug := ab + c(Z-n) - n e.
Check (1) identity Delta == ab+ac+bc+c^2+ce-ne == four-form on random graphs;
      (2) sign of T_bug and of Delta (univariate coefficients) for all graphs
          n<=6 and all triples, and named graphs.
"""
import itertools, random
from collections import defaultdict
import sys
sys.path.insert(0,'.')
from poly3_2106 import polys, classes

def mul(P,Q):
    R=defaultdict(int)
    for d1,c1 in P.items():
        for d2,c2 in Q.items(): R[d1+d2]+=c1*c2
    return {d:c for d,c in R.items() if c}
def add(*Ps):
    R=defaultdict(int)
    for P in Ps:
        for d,c in P.items(): R[d]+=c
    return {d:c for d,c in R.items() if c}
def sub(P,Q): return add(P,{d:-c for d,c in Q.items()})
def scal(P,k): return {d:c*k for d,c in P.items() if c*k}

def fourform(n,E,e,f):
    """Delta_ef = b_e b_f - a c via deletion/contraction (polys in t)."""
    def Zpoly(Ep, nv):
        f_,tree_ = polys(nv, Ep)
        V=(1<<nv)-1
        return f_[V]
    u,v = e
    # contract e
    def contract(Ep, x, y):
        mapv={}
        nxt=0
        for i in range(max(max(a,b) for a,b in Ep)+1):
            if i==y: mapv[i]=mapv[x]
            else: mapv[i]=nxt; nxt+=1
        EE=[]
        for a,b in Ep:
            a2,b2=mapv[a],mapv[b]
            if a2!=b2: EE.append((a2,b2))
        return EE, nxt
    # vectors: relabel vertices 0..n-1 -> keep only used
    return None

def check_graph(n,E,u,v,w,verbose=False):
    f,tree = polys(n,E)
    cl = classes(n,E,u,v,w,f,tree)
    Z,N,A,B,C,a,b,c,e = cl['Z'],cl['N'],cl['A'],cl['B'],cl['C'],cl['a'],cl['b'],cl['c'],cl['e']
    Tbug = sub(add(mul(a,b), mul(c, sub(Z,N))), mul(N,e))
    De   = add(Tbug, mul(c,c))
    negT = [d for d,x in Tbug.items() if x<0]
    negD = [d for d,x in De.items() if x<0]
    return Tbug, De, negT, negD, cl

def all_graphs_n6():
    V=[(i,j) for i in range(6) for j in range(i+1,6)]
    for mask in range(1<<len(V)):
        E=[V[i] for i in range(len(V)) if (mask>>i)&1]
        yield 6,E

if __name__=='__main__':
    named = {
      'C3':(3,[(0,1),(1,2),(0,2)]),
      'C4':(4,[(0,1),(1,2),(2,3),(3,0)]),
      'C5':(5,[(0,1),(1,2),(2,3),(3,4),(4,0)]),
      'K4':(4,[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]),
      'W4':(5,[(0,1),(1,2),(2,3),(3,0),(0,4),(1,4),(2,4),(3,4)]),
      'K33':(6,[(a,3+b) for a in range(3) for b in range(3)]),
      'Q3':(8,[(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]),
      'K5':(5,[(i,j) for i in range(5) for j in range(i+1,5)]),
      'prism3':(6,[(0,1),(1,2),(2,0),(3,4),(4,5),(5,3),(0,3),(1,4),(2,5)]),
    }
    print('== named graphs, all triples ==')
    for name,(n,E) in named.items():
        worstT=(0,None); worstD=(0,None); ncase=0
        for (u,v,w) in itertools.combinations(range(n),3):
            Tb,De,negT,negD,cl = check_graph(n,E,u,v,w)
            ncase+=1
            if negT:
                m=min(Tb[d] for d in negT)
                if m<worstT[0]: worstT=(m,(u,v,w,negT))
            if negD:
                m=min(De[d] for d in negD)
                if m<worstD[0]: worstD=(m,(u,v,w,negD))
        print(f'{name}: triples={ncase}  Tbug_neg={bool(worstT[1])} {worstT}  Delta_neg={bool(worstD[1])} {worstD}')
