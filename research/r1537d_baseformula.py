# -*- coding: utf-8 -*-
"""R1537-D: verify base-family closed form  R = W_ua W_vb (1+W_ua+W_vb) + W_ub W_va (1+W_ub+W_va)
against direct forest enumeration, for random multigraphs and all terminal degenerations.
W_xy = total weight of edges between distinct vertices x,y (loops dropped, never in a forest)."""
import itertools, random

def canon(comp, terms):
    mp={}; out=[]
    for t in terms:
        c=comp[t]
        if c not in mp: mp[c]=len(mp)
        out.append(mp[c])
    return tuple(out)

def eval_R(n, E, W, terms):
    m=len(E); Zpi={}
    for mask in range(1<<m):
        p=list(range(n))
        def find(x):
            while p[x]!=x:
                p[x]=p[p[x]]; x=p[x]
            return x
        ok=True; w=1.0
        for i in range(m):
            if mask>>i&1:
                a,b=E[i]
                if a==b: ok=False; break
                ra,rb=find(a),find(b)
                if ra==rb: ok=False; break
                p[ra]=rb; w*=W[i]
        if not ok: continue
        comp=[find(x) for x in range(n)]
        part=canon(comp,terms)
        Zpi[part]=Zpi.get(part,0.0)+w
    def S(pred): return sum(v for k,v in Zpi.items() if pred(k))
    Z=S(lambda k: True)
    ZnotX=S(lambda k: k[0]!=k[1]); ZnotY=S(lambda k: k[2]!=k[3])
    ZBAD=S(lambda k: k[0]!=k[1] and k[2]!=k[3] and not(k[0]==k[2] and k[1]==k[3]) and not(k[0]==k[3] and k[1]==k[2]))
    ZD1=S(lambda k: k[0]==k[2] and k[1]==k[3] and k[0]!=k[1])
    ZD2=S(lambda k: k[0]==k[3] and k[1]==k[2] and k[0]!=k[1])
    X=ZD1-ZD2
    return ZnotX*ZnotY - Z*ZBAD - X*X

def formula(n, E, W, terms):
    u,v,a,b = terms
    Wc={}
    for (x,y),w in zip(E,W):
        if x==y: continue
        key=(min(x,y),max(x,y))
        Wc[key]=Wc.get(key,0.0)+w
    def w(x,y):
        if x==y: return 0.0
        return Wc.get((min(x,y),max(x,y)),0.0)
    return w(u,a)*w(v,b)*(1+w(u,a)+w(v,b)) + w(u,b)*w(v,a)*(1+w(u,b)+w(v,a))

rng=random.Random(99)
bad=[]; tested=0
# all surjections of 4 terminal labels onto <=4 vertices
for nv in (4,3,2):
    for terms in itertools.product(range(nv), repeat=4):
        if len(set(terms)) != nv: continue
        for trial in range(3):
            pairs=[(i,j) for i in range(nv) for j in range(i+1,nv)]
            E=[]; W=[]
            for pr in pairs:
                for _ in range(rng.choice([0,0,1,1,2])):
                    E.append(pr); W.append(rng.choice([1.0,2.0,0.5,3.0]))
            # occasionally loops
            if rng.random()<0.3:
                E.append((0,0)); W.append(1.5)
            tested+=1
            r1=eval_R(nv,E,W,terms); r2=formula(nv,E,W,terms)
            if abs(r1-r2)>1e-6:
                bad.append({'terms':terms,'E':E,'W':W,'direct':r1,'formula':r2})
print('tested',tested,'mismatches',len(bad))
for b in bad[:6]:
    print(' MISMATCH terms=%s E=%s W=%s direct=%.6f formula=%.6f' % (b['terms'],b['E'],b['W'],b['direct'],b['formula']))
