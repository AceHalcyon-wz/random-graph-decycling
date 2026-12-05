# -*- coding: utf-8 -*-
"""Check the v-arm exchange rule for bad pairs (F,G) with h in Q=G+h."""
import random, sys
from collections import deque

def find(p,x):
    while p[x]!=x: p[x]=p[p[x]]; x=p[x]
    return x
def cl(mask,H,nv,marks):
    p=list(range(nv))
    for e,(i,j) in enumerate(H):
        if (mask>>e)&1:
            ri,rj=find(p,i),find(p,j)
            if ri==rj: return None
            p[ri]=rj
    c=[find(p,m) for m in marks]
    uv=c[0]==c[1]; vw=c[1]==c[2]; uw=c[0]==c[2]
    return 'e' if uv and vw else 'a' if uv else 'b' if vw else 'c' if uw else 'n'
def tree_adj(mask,H,nv):
    adj={v:[] for v in range(nv)}
    for e,(i,j) in enumerate(H):
        if (mask>>e)&1:
            adj[i].append((j,e)); adj[j].append((i,e))
    return adj
def path_edges(adj,src,dst):
    # BFS in tree
    par={src:(None,None)}; q=deque([src])
    while q:
        x=q.popleft()
        for y,e in adj[x]:
            if y not in par:
                par[y]=(x,e); q.append(y)
    if dst not in par: return None
    out=[]; cur=dst
    while cur!=src:
        px,e=par[cur]; out.append(e); cur=px
    return out[::-1]
def median(adj,terms):
    u,v,w=terms
    du={u:0}; pu={u:(None,None)}; q=deque([u])
    while q:
        x=q.popleft()
        for y,e in adj[x]:
            if y not in du: du[y]=du[x]+1; pu[y]=(x,e); q.append(y)
    dv={v:0}; q=deque([v])
    while q:
        x=q.popleft()
        for y,e in adj[x]:
            if y not in dv: dv[y]=dv[x]+1; q.append(y)
    dw={w:0}; q=deque([w])
    while q:
        x=q.popleft()
        for y,e in adj[x]:
            if y not in dw: dw[y]=dw[x]+1; q.append(y)
    best=None; bm=None
    for x in du:
        if x in dv and x in dw:
            s=du[x]+dv[x]+dw[x]
            if best is None or s<best: best=s; bm=x
    return bm
A={'n','b','c'}; B={'n','a','c'}
def kappa(x,y):
    return (1 if x in A else 0)*(1 if y in B else 0)+(1 if y in A else 0)*(1 if x in B else 0)-(1 if x=='n' else 0)-(1 if y=='n' else 0)

def check(H,nv,marks,h):
    i,j=H[h]
    H0=[e for k,e in enumerate(H) if k!=h]
    Fs=[]; Fclass={}
    for mask in range(1<<len(H0)):
        c=cl(mask,H0,nv,marks)
        if c is not None: Fs.append(mask); Fclass[mask]=c
    res={'bad1':0,'bad1_norule':0,'bad2':0,'bad2_norule':0,'badexamples':[]}
    for Fm in Fs:
        x=Fclass[Fm]
        for Gm in Fs:
            # G in R and Q=G+h forest
            Hm=0; kk=0
            for e in range(len(H)):
                if e==h: continue
                if (Gm>>kk)&1: Hm|=1<<e
                kk+=1
            y=cl(Hm|(1<<h),H,nv,marks)
            if y is None: continue
            kap=kappa(x,y)
            if kap>=0: continue
            if x=='n' and y=='e':
                # Bad1: find v-arm edge q of Q=G+h in G, q not in F, F+q acyclic
                Qm=Hm|(1<<h)
                adj=tree_adj(Qm,H,nv); m=median(adj,marks)
                if m is None: res['bad1_norule']+=1; continue
                arm=path_edges(adj,marks[1],m)
                found=None
                for q in arm:
                    if q==h: continue
                    # q in G?
                    # map q (H index) to H0 index
                    qh0 = q if q<h else q-1
                    if not ((Gm>>qh0)&1): continue
                    if (Fm>>qh0)&1: continue
                    # acyclic in F: endpoints disconnected
                    p=list(range(nv))
                    for e,(a,b) in enumerate(H0):
                        if (Fm>>e)&1:
                            ra,rb=find(p,a),find(p,b); p[ra]=rb
                    a,b=H[q]
                    if find(p,a)==find(p,b): continue
                    found=q; break
                res['bad1']+=1
                if found is None:
                    res['bad1_norule']+=1
                    if len(res['badexamples'])<5: res['badexamples'].append(('B1',Fm,Gm,marks,h,arm))
            elif x=='e' and y=='n':
                # Bad2: F in e; v-arm of F; q in F not in G, G+q acyclic
                adj=tree_adj(Fm,H0,nv); m=median(adj,marks)
                if m is None: res['bad2_norule']+=1; continue
                arm=path_edges(adj,marks[1],m)
                found=None
                for q in arm:
                    if not ((Fm>>q)&1): continue
                    qh = q if q<h else q+1
                    if (Gm>>q)&1: continue
                    p=list(range(nv))
                    for e,(a,b) in enumerate(H0):
                        if (Gm>>e)&1:
                            ra,rb=find(p,a),find(p,b); p[ra]=rb
                    a,b=H0[q]
                    if find(p,a)==find(p,b): continue
                    found=q; break
                res['bad2']+=1
                if found is None:
                    res['bad2_norule']+=1
                    if len(res['badexamples'])<5: res['badexamples'].append(('B2',Fm,Gm,marks,h,arm))
    return res

from deficit_struct import named
import time
for name in ('K4','K5','C6','W4','K33'):
    H,nv=named()[name]
    for h in range(len(H)):
        st=time.time(); r=check(H,nv,(0,1,2),h)
        print(name,'h',h,'B1',r['bad1'],'no-rule',r['bad1_norule'],'B2',r['bad2'],'no-rule',r['bad2_norule'],'%.1fs'%(time.time()-st))
