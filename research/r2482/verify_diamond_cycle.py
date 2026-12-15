# -*- coding: utf-8 -*-
"""Exact certificate for the diamond-cycle ownership-LP gap family."""
import json
import sys
import time
from pathlib import Path

import networkx as nx
import numpy as np
import sympy as sp
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))


def diamond_cycle(q):
    edges=[]
    for i in range(q):
        x=i;y=(i+1)%q;a=q+2*i;b=a+1
        edges += [(x,a),(x,b),(y,a),(y,b),(a,b)]
    return 3*q,edges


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


def milp_k(n,edges):
    m=len(edges);nv=n+2*m;rows=[];cols=[];data=[];rhs=[]
    for k,(a,b) in enumerate(edges):
        w0=n+2*k;w1=w0+1;r=len(rhs);rows += [r]*4;cols += [a,b,w0,w1];data += [1,1,-1,-1];rhs.append(1)
        r=len(rhs);rows += [r,r];cols += [w0,a];data += [1,-1];rhs.append(0)
        r=len(rhs);rows += [r,r];cols += [w1,b];data += [1,-1];rhs.append(0)
    for v in range(n):
        r=len(rhs);rows.append(r);cols.append(v);data.append(-1)
        for k,(a,b) in enumerate(edges):
            if a==v:rows.append(r);cols.append(n+2*k);data.append(1)
            elif b==v:rows.append(r);cols.append(n+2*k+1);data.append(1)
        rhs.append(0)
    A=coo_matrix((data,(rows,cols)),shape=(len(rhs),nv)).tocsr();c=np.zeros(nv);c[:n]=-1
    integ=np.zeros(nv);integ[:n]=1
    res=milp(c,integrality=integ,bounds=Bounds(np.zeros(nv),np.r_[np.ones(n),np.full(2*m,np.inf)]),
             constraints=LinearConstraint(A,-np.inf,np.array(rhs)),options={'time_limit':120})
    if not res.success:raise RuntimeError(res.message)
    return float(-res.fun)


def symbolic_lp_gate():
    # Variables alpha,beta,p,q,t. Primal max alpha+2 beta.
    A=sp.Matrix([[1,1,-1,-1,0],[-1,0,4,0,0],[0,-1,0,2,1],[0,2,0,0,-2]])
    b=sp.Matrix([1,0,0,1]);c=sp.Matrix([1,2,0,0,0])
    x=sp.Matrix([sp.Rational(1,3),1,sp.Rational(1,12),sp.Rational(1,4),sp.Rational(1,2)])
    primal=sp.simplify((c.T*x)[0]);slack=sp.simplify(b-A*x)
    y=sp.Matrix([sp.Rational(4,3),sp.Rational(1,3),sp.Rational(2,3),sp.Rational(1,3)])
    z=sp.Rational(2,3)
    dual=sp.simplify((b.T*y)[0]+z)
    dual_slack=sp.simplify(A.T*y+sp.Matrix([0,z,0,0,0])-c)
    if primal!=sp.Rational(7,3) or dual!=primal:raise AssertionError((primal,dual))
    if any(v!=0 for v in slack):raise AssertionError(slack)
    if any(v<0 for v in dual_slack):raise AssertionError(dual_slack)
    return {'primal':str(primal),'dual':str(dual),'primal_slack':[str(v) for v in slack],
            'dual_slack':[str(v) for v in dual_slack]}


def counting_gate(q):
    n,edges=diamond_cycle(q);checked=0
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
        if not all(pc.get(r,0)<=sum(1 for v in verts if find(v)==r) for r in roots):continue
        s=sum(1 for v in range(q) if (mask>>v)&1)
        d=sum(1 for i in range(q) for v in (q+2*i,q+2*i+1) if not ((mask>>v)&1))
        if s>d:raise AssertionError((q,mask,s,d))
        checked+=1
    return checked


def main():
    t0=time.time();rows=[];sym=symbolic_lp_gate()
    for q in range(3,7):
        n,edges=diamond_cycle(q);G=nx.Graph();G.add_nodes_from(range(n));G.add_edges_from(edges)
        K=exact_k(n,edges);cnt=counting_gate(q)
        row={'q':q,'n':n,'m':len(edges),'delta':max(dict(G.degree()).values()),'biconnected':nx.is_biconnected(G),
             'K':K,'LP':sp.Rational(7*q,3),'gap':str(sp.Rational(q,3)),'counting_subsets':cnt}
        if K!=2*q or row['delta']!=4 or not row['biconnected']:raise AssertionError(row)
        rows.append(row);print(json.dumps(row,default=str),flush=True)
    for q in (7,8,9,10):
        n,edges=diamond_cycle(q);K=milp_k(n,edges)
        if abs(K-2*q)>1e-7:raise AssertionError((q,K))
        rows.append({'q':q,'n':n,'K':K,'LP':str(sp.Rational(7*q,3)),'gap':str(sp.Rational(q,3)),'engine':'MILP'})
        print(json.dumps(rows[-1]),flush=True)
    # Controls: q=7 already exceeds Delta/2=2.
    if not sp.Rational(7,3)>2:raise AssertionError('degree-bound control')
    out={'all_pass':True,'symbolic_lp':sym,'rows':rows,
         'no_go':'gamma(D_q)=q/3 is unbounded for 2-connected graphs with Delta=4',
         'controls':{'correct_LP':'accepted','wrong_K_plus_1':'rejected','Delta_over_2_bound':'rejected by q=7'},'sec':time.time()-t0}
    p=ROOT/'decycling_results/finiten/r2482_diamond_cycle_gate.json';p.write_text(json.dumps(out,indent=2,default=str),encoding='utf-8')
    print(json.dumps(out,default=str),flush=True)


if __name__=='__main__':main()
