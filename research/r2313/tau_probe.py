# -*- coding: utf-8 -*-
"""Analyze the involution tau(F,Q)=(Q-h,F+h) on pairs (F in H_0, Q=G+h, h in Q)."""
import random, sympy as sp
from general_dc import classes_marks
t=sp.symbols('t')

def find(p,x):
    while p[x]!=x: p[x]=p[p[x]]; x=p[x]
    return x
def cl_of(mask,H,nv,marks):
    p=list(range(nv)); ok=True
    for e,(i,j) in enumerate(H):
        if (mask>>e)&1:
            ri,rj=find(p,i),find(p,j)
            if ri==rj: return None
            p[ri]=rj
    c=[find(p,m) for m in marks]
    uv=c[0]==c[1]; vw=c[1]==c[2]; uw=c[0]==c[2]
    return 'e' if uv and vw else 'a' if uv else 'b' if vw else 'c' if uw else 'n'
A={'n','b','c'}; B={'n','a','c'}
def kappa(x,y):
    return (1 if x in A else 0)*(1 if y in B else 0)+(1 if y in A else 0)*(1 if x in B else 0)-(1 if x=='n' else 0)-(1 if y=='n' else 0)

def analyze(H,nv,marks,h):
    i,j=H[h]
    m0=len(H)
    H0=[e for k,e in enumerate(H) if k!=h]
    # contraction for the H_1 side is not needed: use G in R subset of H_0, y=cl(G+h)
    Fs=[]; Fclass={}
    for mask in range(1<<len(H0)):
        c=cl_of(mask,H0,nv,marks)
        if c is not None: Fs.append(mask); Fclass[mask]=c
    # G in R: forests of H_0 with i~j not connected, and G+h forest
    stats={'orbits':0,'badsum':0,'neg_undef':0,'negcell':{}} 
    for Gm in Fs:
        # check i~j in G
        p=list(range(nv))
        for e,(x,y) in enumerate(H0):
            if (Gm>>e)&1:
                ri,rj=find(p,x),find(p,y); p[ri]=rj
        if find(p,i)==find(p,j): continue  # G not in R
        # Q=G+h forest; y class
        # compute y by adding edge h to H
        Hplus=[(x,yy) for x,yy in H]  # same as H
        # mask over H edges: Gm corresponds to H edges except h
        Hm=0
        kk=0
        for e,(x,yy) in enumerate(H):
            if e==h: continue
            if (Gm>>kk)&1: Hm|=1<<e
            kk+=1
        y=cl_of(Hm | (1<<h),H,nv,marks)
        for Fm in Fs:
            x=Fclass[Fm]
            kap=kappa(x,y)
            # tau defined iff F+h is a forest: i not~ j in F
            p=list(range(nv))
            for e,(xx,yy) in enumerate(H0):
                if (Fm>>e)&1:
                    ri,rj=find(p,xx),find(p,yy); p[ri]=rj
            if find(p,i)!=find(p,j):
                # partner: (G, F+h)
                x2=cl_of(Gm,H0,nv,marks)
                HmF=0; kk=0
                for e,(xx,yy) in enumerate(H):
                    if e==h: continue
                    if (Fm>>kk)&1: HmF|=1<<e
                    kk+=1
                y2=cl_of(HmF | (1<<h),H,nv,marks)
                if kap + kappa(x2,y2) < 0:
                    stats['badsum']+=1
                    stats['negcell'][(x,y,x2,y2)]=stats['negcell'].get((x,y,x2,y2),0)+1
                stats['orbits']+=1
            else:
                if kap<0:
                    stats['neg_undef']+=1
                    stats['negcell'][('U',x,y)]=stats['negcell'].get(('U',x,y),0)+1
    return stats

from deficit_struct import named
for name in ('K4','K5','C6','W4'):
    H,nv=named()[name]
    for h in range(min(len(H),3)):
        s=analyze(H,nv,(0,1,2),h)
        print(name,'h',h,'orbits',s['orbits'],'neg-undef',s['neg_undef'],'neg-pairs',s['badsum'])
        for k,v in list(s['negcell'].items())[:4]: print('   ',k,v)
