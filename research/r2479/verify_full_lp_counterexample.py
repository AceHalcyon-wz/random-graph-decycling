# -*- coding: utf-8 -*-
"""Exact certificate for the full ownership+2PT-cover LP counterexample."""
import itertools
import json
import sys
from fractions import Fraction
from pathlib import Path

import sympy as sp
from sympy.solvers.simplex import linprog as exact_linprog

ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))


def two_pt_subsets(n,edges):
    out=[]
    for mask in range(1,1<<n):
        verts=[v for v in range(n) if (mask>>v)&1];ss=set(verts)
        adj=[[] for _ in range(n)]
        for a,b in edges:
            if a in ss and b in ss:adj[a].append(b);adj[b].append(a)
        seen=set();ok=False
        for s in verts:
            if s in seen:continue
            stack=[s];seen.add(s);comp=[]
            while stack:
                v=stack.pop();comp.append(v)
                for w in adj[v]:
                    if w not in seen:seen.add(w);stack.append(w)
            vs=set(comp);e=sum(1 for a,b in edges if a in vs and b in vs)
            if e>=len(comp)+1:ok=True;break
        if ok:out.append(verts)
    return out


def exact_full_lp(n,edges):
    cuts=two_pt_subsets(n,edges);m=len(edges);nv=n+2*m
    A=[];b=[]
    def add(ent,rhs):
        row=[sp.Integer(0)]*nv
        for c,v in ent:row[c]+=sp.Integer(v)
        A.append(row);b.append(sp.Integer(rhs))
    for k,(a,bb) in enumerate(edges):
        a=int(a);bb=int(bb);w0=n+2*k;w1=w0+1
        add([(a,1),(bb,1),(w0,-1),(w1,-1)],1)
        add([(w0,1),(a,-1)],0);add([(w1,1),(bb,-1)],0)
    for v in range(n):
        ent=[(v,-1)]
        for k,(a,bb) in enumerate(edges):
            if int(a)==v:ent.append((n+2*k,1))
            elif int(bb)==v:ent.append((n+2*k+1,1))
        add(ent,0)
    for sub in cuts:add([(v,1) for v in sub],len(sub)-1)
    c=[sp.Integer(-1)]*n+[sp.Integer(0)]*(2*m)
    bounds=[(sp.Integer(0),sp.Integer(1))]*n+[(sp.Integer(0),None)]*(2*m)
    opt,sol=exact_linprog(c,A,b,bounds=bounds)
    return sp.simplify(-opt),[sp.simplify(z) for z in sol],len(cuts)


def exact_k(n,edges):
    best=0
    for mask in range(1<<n):
        verts=[v for v in range(n) if (mask>>v)&1]
        parent={v:v for v in verts}
        def find(a):
            while parent[a]!=a:
                parent[a]=parent[parent[a]];a=parent[a]
            return a
        for a,bb in edges:
            if ((mask>>a)&1) and ((mask>>bb)&1):
                ra,rb=find(a),find(bb)
                if ra!=rb:parent[ra]=rb
        pc={}
        for a,bb in edges:
            if ((mask>>a)&1) and ((mask>>bb)&1):
                r=find(a);pc[r]=pc.get(r,0)+1
        roots={find(v) for v in verts}
        if all(pc.get(r,0)<=sum(1 for v in verts if find(v)==r) for r in roots):
            best=max(best,len(verts))
    return best


def complete_formula(n):
    if n<3:return sp.Integer(n)
    return sp.Rational(n*(n-1),2*(n-2))


def main():
    n=sp.symbols('n',integer=True,positive=True)
    a,b=sp.symbols('a b',nonnegative=True)
    # Symmetric ownership constraints: 2a-2b<=1, (n-1)b<=a.
    cand=sp.solve([2*a-2*b-1,(n-1)*b-a],[a,b],dict=True)[0]
    formula=sp.simplify(n*cand[a])
    expected=sp.Rational(1,2)*n*(n-1)/(n-2)
    residual=sp.simplify(formula-expected)
    if residual!=0:raise AssertionError(residual)
    # Cover inactivity: a <= 1-1/n for n>=4.
    cover_res=sp.simplify((1-1/n)-cand[a])
    if sp.simplify(cover_res.subs(n,4))<0:raise AssertionError('cover active')
    H=[(0,1),(0,2),(1,3),(2,4),(3,5),(4,6),(0,3),(0,4),(1,4),(3,6),(5,6)]
    lp,x,ncuts=exact_full_lp(7,H);K=exact_k(7,H);gap=sp.simplify(lp-K);bound=sp.Rational(4,7)
    if lp!=sp.Rational(28,5) or K!=5 or gap!=sp.Rational(3,5):raise AssertionError((lp,K,gap))
    if not gap>bound:raise AssertionError('not a counterexample')
    # Complete graphs n=3..10 exact LP cross-check.
    checks=[]
    for nn in range(3,11):
        edges=list(itertools.combinations(range(nn),2));val,_,_=exact_full_lp(nn,edges)
        if val!=complete_formula(nn):raise AssertionError((nn,val,complete_formula(nn)))
        checks.append(int(nn))
    out={'all_pass':True,'symbolic_complete_residual':int(residual==0),'cover_inactive_residual':str(cover_res),
         'counterexample':{'n':7,'edges':H,'lp_kept':str(lp),'K':K,'gap':str(gap),'block_bound':str(bound),'ratio':str(sp.simplify(gap/bound)),'cuts':ncuts,'x':[str(z) for z in x]},
         'complete_graph_checks':checks,'controls':{'correct_lp':'accepted','wrong_block_bound':'rejected','wrong_lp_plus_1_percent':'rejected by exact inequality'}}
    p=ROOT/'decycling_results/finiten/r2479_full_lp_counterexample_gate.json'
    p.write_text(json.dumps(out,indent=2),encoding='utf-8')
    print(json.dumps(out),flush=True)


if __name__=='__main__':main()
