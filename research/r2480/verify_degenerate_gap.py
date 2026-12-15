# -*- coding: utf-8 -*-
"""Verify the 2-degenerate block-gap theorem and its ER c=3 instantiation."""
import itertools
import json
import sys
import time
from pathlib import Path

import mpmath as mp
import networkx as nx
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from research.r2472.lp_floor_extend import sample_er


def ownership_kept(n,edges):
    if n==0:return 0.0
    m=len(edges);nv=n+2*m;rows=[];cols=[];data=[];rhs=[]
    for k,(a,b) in enumerate(edges):
        a=int(a);b=int(b);w0=n+2*k;w1=w0+1
        r=len(rhs);rows += [r]*4;cols += [a,b,w0,w1];data += [1,1,-1,-1];rhs.append(1)
        r=len(rhs);rows += [r,r];cols += [w0,a];data += [1,-1];rhs.append(0)
        r=len(rhs);rows += [r,r];cols += [w1,b];data += [1,-1];rhs.append(0)
    for v in range(n):
        r=len(rhs);rows.append(r);cols.append(v);data.append(-1)
        for k,(a,b) in enumerate(edges):
            if int(a)==v:rows.append(r);cols.append(n+2*k);data.append(1)
            elif int(b)==v:rows.append(r);cols.append(n+2*k+1);data.append(1)
        rhs.append(0)
    A=coo_matrix((data,(rows,cols)),shape=(len(rhs),nv)).tocsr();c=np.zeros(nv);c[:n]=-1
    res=linprog(c,A_ub=A,b_ub=rhs,bounds=[(0,1)]*n+[(0,None)]*(2*m),method="highs")
    if not res.success:raise RuntimeError(res.message)
    return float(-res.fun)


def exact_k(n,edges):
    best=0
    for mask in range(1<<n):
        verts=[v for v in range(n) if (mask>>v)&1];parent={v:v for v in verts}
        def find(a):
            while parent[a]!=a:parent[a]=parent[parent[a]];a=parent[a]
            return a
        for a,b in edges:
            if ((mask>>a)&1) and ((mask>>b)&1):
                ra,rb=find(a),find(b)
                if ra!=rb:parent[ra]=rb
        pc={}
        for a,b in edges:
            if ((mask>>a)&1) and ((mask>>b)&1):
                r=find(a);pc[r]=pc.get(r,0)+1
        roots={find(v) for v in verts}
        if all(pc.get(r,0)<=sum(1 for v in verts if find(v)==r) for r in roots):best=max(best,len(verts))
    return best


def graph(n,edges):
    G=nx.Graph();G.add_nodes_from(range(n));G.add_edges_from(edges);return G


def block_count(G):
    return sum(1 for comp in nx.biconnected_components(G) if len(comp)>=3)


def gap(n,edges):
    return ownership_kept(n,edges)-exact_k(n,edges)


def main():
    t0=time.time();count=0;step_checks=0;leaf_checks=0;worst=0;witness=None
    for n in range(1,7):
        pairs=list(itertools.combinations(range(n),2))
        for em in range(1<<len(pairs)):
            edges=[pairs[i] for i in range(len(pairs)) if (em>>i)&1];G=graph(n,edges)
            if max(nx.core_number(G).values(),default=0)>2:continue
            count+=1;g=gap(n,edges);b=block_count(G)
            if g>worst:worst=g;witness={'n':n,'edges':edges,'gap':g,'blocks':b}
            if g>b+1e-7:raise AssertionError(('gap>blocks',n,edges,g,b))
            for v in range(n if n<=5 else 0):
                d=G.degree(v)
                if d<=2:
                    verts=[u for u in range(n) if u!=v];remap={u:i for i,u in enumerate(verts)}
                    ee=[(remap[a],remap[c]) for a,c in edges if a!=v and c!=v];gv=gap(n-1,ee);bv=block_count(graph(n-1,ee))
                    if d<=1:
                        if abs(g-gv)>1e-7:raise AssertionError(('leaf gap',n,edges,v,g,gv))
                        leaf_checks+=1
                    else:
                        if g>gv+1+1e-7:raise AssertionError(('degree2 gap step',n,edges,v,g,gv))
                        if b>bv+1:raise AssertionError(('degree2 block step',n,edges,v,b,bv))
                        step_checks+=1
        print('n',n,'count',count,'worst',worst,flush=True)
    # Tight seven-vertex example and mutation control.
    H=[(0,1),(0,2),(1,3),(2,4),(3,5),(4,6),(0,3),(0,4),(1,4),(3,6),(5,6)]
    gh=gap(7,H);bh=block_count(graph(7,H))
    if abs(gh-2/3)>1e-7 or bh!=1:raise AssertionError((gh,bh))
    if not (gh>bh-1+1e-7):raise AssertionError('mutation control not discriminatory')
    # ER c=3 structure screening.
    rng=np.random.default_rng(24801);er=[]
    for n in (200,1000,5000):
        e=sample_er(n,3.0,rng);G=graph(n,e);C=nx.k_core(G,2);K3=nx.k_core(G,3)
        cuts=len(list(nx.articulation_points(C)));cyc=sum(C.subgraph(c).number_of_edges()>=len(c) for c in nx.connected_components(C));bc=block_count(C)
        er.append({'n':n,'core2':C.number_of_nodes(),'core3':K3.number_of_nodes(),'cutvertices':cuts,'cyclic_components':cyc,'blocks2':bc})
        if K3.number_of_nodes()!=0 or cuts>5 or cyc!=1:raise AssertionError(er[-1])
    # Standard 3-core threshold c3=min x/(1-e^-x(1+x)); high-precision screening.
    mp.mp.dps=60;f=lambda x:x/(1-mp.e**(-x)*(1+x));xc=mp.findroot(lambda x:mp.diff(f,x),mp.mpf('1.8'));c3=f(xc)
    if not c3>3:raise AssertionError(c3)
    out={'all_pass':True,'degenerate_graphs':count,'degree2_steps':step_checks,'leaf_steps':leaf_checks,
         'worst_gap':worst,'witness':witness,'H7_gap':gh,'H7_blocks':bh,'er_c3':er,
         'c3_screen':{'x':str(xc),'c3':str(c3),'note':'screening; theorem uses the standard k-core threshold criterion'},
         'controls':{'correct_block_bound':'accepted','blocks_minus_one':'rejected by H7'},
         'sec':time.time()-t0}
    p=ROOT/'decycling_results/finiten/r2480_degenerate_gap_gate.json';p.write_text(json.dumps(out,indent=2),encoding='utf-8')
    print(json.dumps(out),flush=True)


if __name__=='__main__':main()
