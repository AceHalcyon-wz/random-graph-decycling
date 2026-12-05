# -*- coding: utf-8 -*-
import io, json, os, sys, itertools, random, importlib.util
BASE = os.path.dirname(os.path.abspath(__file__)); os.chdir(os.path.dirname(BASE))
spec = importlib.util.spec_from_file_location('rr', os.path.join(BASE,'r1531a_Rrec.py'))
rr = importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
T4 = (0,1,2,3)

def trim(p): return rr.trim(p)
def padd(a,b): return rr.padd(a,b)
def psub(a,b): return rr.psub(a,b)
def pmul(a,b): return rr.pmul(a,b)
def shift(p,k): return [0]*k + list(p) if p and any(p) else [0]
def dis(p,k):
    p = trim(p); out = [0]*max(1,len(p)-k)
    for i in range(k,len(p)): out[i-k]=p[i]
    return trim(out) if out else [0]
def iszero(p): return all(c==0 for c in trim(p))
def isNN(p): return all(c>=0 for c in trim(p))
def NXR(n,E): return rr.N_X_R(n,E,T4)

def comp_poly(P, P1, P2):
    # M = (P - P1 - t^2 P2)/t ; return (ok_div, M)
    num = psub(psub(P,P1), shift(P2,2))
    num = trim(num)
    if num and num[0]!=0: return (False, num)
    return (True, num[1:] if len(num)>1 else [0])

def usable(e): return e[0]>3 or e[1]>3

out = {}

# ---------- 1. cycle families ----------
def cycle(n):
    return [(i,(i+1)%n) for i in range(n)]

def placements(n):
    # 4 terminals on cycle with gaps
    res = []
    for g1 in range(1,n-2):
        for g2 in range(1,n-g1-1):
            for g3 in range(1,n-g1-g2):
                g4 = n-g1-g2-g3
                if g4 < 1: continue
                res.append((g1,g2,g3,g4))
    return res

def cyc_graph(n, place):
    # vertices: 0..n-1 on cycle; terminals placed at positions 0, p1, p2, p3 -> relabel to 0,1,2,3
    E = cycle(n)
    pos = [0]
    for g in place[:3]: pos.append(pos[-1]+g)
    # map cycle-vertex -> label: terminals first
    lab = {}
    for t,p in enumerate(pos): lab[p]=t
    nxt=4
    for v in range(n):
        if v not in lab: lab[v]=nxt; nxt+=1
    E2 = sorted(tuple(sorted((lab[a],lab[b]))) for a,b in E)
    return E2

cyc = {}
for n in range(5,13):
    rows=[]
    for place in placements(n):
        E2 = cyc_graph(n, place)
        N,X,R = NXR(n,E2)
        rows.append((place,N,X,R))
    cyc[n]=rows
    print('cycle n=%d types=%d' % (n,len(rows)))
# check: adjacent pairing == engine pairing {0,1},{2,3} automatically by labeling; cross pairing needs relabel
def relabel(N,X,R): return (N,X,R)
cyc_summary = {}
for n,rows in cyc.items():
    good_adj=0; good_cross=0; Nforms=set(); Xforms=set(); crossN=set(); crossX=set()
    for place,N,X,R in rows:
        # adjacent pairing is what engine computes with labels 0,1,2,3 in that order
        if isNN(R): good_adj+=1
        # cross pairing: swap labels 1<->2 so pairs become {0,1}={t0,t2}, {2,3}={t1,t3}
        perm=[0,2,1,3]
        E3=None
        # rebuild graph with swapped labels: easier recompute by permuting vertex labels
        # we have E2 implicitly; recompute
        pass
    cyc_summary[n]=(len(rows),good_adj)
print('adj NN per n:', {n:(len(r),sum(1 for _,_,_,R in r if isNN(R))) for n,r in cyc.items()})

# N for adjacent pairing: test N == t^(n-2)(1+t)^(n-2) ?
for n,rows in cyc.items():
    target = [1]*(n-1)  # (1+t)^(n-2) coefficients
    target = [0]*(n-2) + [1]*(n-1)
    tgt = trim(target)
    ok = sum(1 for place,N,X,R in rows if trim(N)==tgt)
    print('  n=%d  N==t^(n-2)(1+t)^(n-2): %d/%d' % (n,ok,len(rows)))
    # R target t^(n-2)((1+t)^(n-2)-t^(n-2))
    t2 = [0]*(n-2) + [1]*(n-1)
    base=[0]*(n-2)+[1]
    Rtg = trim(psub(t2, [0]*(2*n-4)+[1]))
    okR = sum(1 for place,N,X,R in rows if trim(R)==Rtg)
    print('  n=%d  R==t^(n-2)((1+t)^(n-2)-t^(n-2)): %d/%d' % (n,okR,len(rows)))
    # X: check X == +-t^(n-2) or 0 ?
    shapes = {}
    for place,N,X,R in rows:
        key = tuple(trim(X))
        shapes[key]=shapes.get(key,0)+1
    print('  n=%d  distinct X polys: %d, sample:' % (n,len(shapes)), list(shapes.items())[:4])

out['cycles'] = {str(n): [[list(pl),N,X,R] for pl,N,X,R in rows] for n,rows in cyc.items()}
json.dump(out, io.open(os.path.join(BASE,'r1551a_cycles.json'),'w',encoding='utf-8'), ensure_ascii=False)
print('saved cycles')
