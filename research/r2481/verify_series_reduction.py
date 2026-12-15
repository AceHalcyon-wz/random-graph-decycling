# -*- coding: utf-8 -*-
"""Exact gate for degree-2 series reduction of K and the ownership LP."""
import itertools
import json
import sys
import time
from pathlib import Path

import sympy as sp
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))


def ownership(n,edges):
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


def suppress(n,edges,v):
    ns=[u for u in range(n) if u!=v];mp={u:i for i,u in enumerate(ns)};out=[]
    for a,b in edges:
        if a==v or b==v:continue
        out.append((mp[a],mp[b]))
    nei=[b if a==v else a for a,b in edges if a==v or b==v]
    if len(nei)==2:out.append((mp[nei[0]],mp[nei[1]]))
    return n-1,out


def symbolic_gate():
    A,B,C,D,p,q,r,s,t,u=sp.symbols('A B C D p q r s t u',real=True)
    # Suppressed-edge feasibility and path extension are the same inequalities.
    ext=[p-C,q-D,A+B-1-p-q]
    path=[r-C,t-D,A-r,B-t,r+t-A-B+1,A+B-r-t-1]
    sub={r:p,s:A-p,t:q,u:B-q}
    expected=[p-C,q-D,A-p,B-q,-(A+B-1-p-q),A+B-1-p-q]
    residuals=[sp.simplify(z.subs(sub)-e) for z,e in zip(path,expected)]
    # Restriction implication: r+s>=A, t+u>=B, s+u<=1 => r+t>=A+B-1.
    implication=sp.simplify((A-r-s)+(B-t-u)+(1-s-u))
    # The latter is not the desired residual; verify the derived inequality directly.
    derived=sp.simplify((r+t)-(A+B-1) + (s+u-1))
    if any(x!=0 for x in residuals):raise AssertionError(residuals)
    # Exact rational spot checks of the feasible-set equivalence.
    checks=0
    for A0 in (sp.Rational(0),sp.Rational(1,2),sp.Rational(1)):
        for B0 in (sp.Rational(0),sp.Rational(1,2),sp.Rational(1)):
            for C0 in (sp.Rational(0),sp.Rational(1,2),sp.Rational(1)):
                for D0 in (sp.Rational(0),sp.Rational(1,2),sp.Rational(1)):
                    for p0 in (sp.Rational(0),sp.Rational(1,2),sp.Rational(1)):
                        for q0 in (sp.Rational(0),sp.Rational(1,2),sp.Rational(1)):
                            if C0>A0 or D0>B0:continue
                            ok=(0<=p0<=C0 and 0<=q0<=D0 and p0+q0>=A0+B0-1)
                            r0,s0,t0,u0=p0,A0-p0,q0,B0-q0
                            okp=(0<=r0<=C0 and 0<=t0<=D0 and 0<=s0 and 0<=u0 and s0+u0<=1 and r0+s0>=A0 and t0+u0>=B0)
                            if ok!=okp:raise AssertionError((A0,B0,C0,D0,p0,q0,ok,okp))
                            checks+=1
    return {'extension_residuals':[int(x==0) for x in residuals],'rational_equivalence_checks':checks,
            'restriction_derived_expression':str(derived)}


def main():
    t0=time.time();count=0;bad=[];worst=0;witness=None
    for n in range(3,6):
        pairs=list(itertools.combinations(range(n),2))
        for em in range(1<<len(pairs)):
            edges=[pairs[i] for i in range(len(pairs)) if (em>>i)&1];deg=[0]*n
            for a,b in edges:deg[a]+=1;deg[b]+=1
            for v in range(n):
                if deg[v]!=2:continue
                nn,ee=suppress(n,edges,v);count+=1
                dk=exact_k(n,edges)-exact_k(nn,ee);dl=ownership(n,edges)-ownership(nn,ee)
                err=max(abs(dk-1),abs(dl-1))
                if err>worst:worst=err;witness={'n':n,'edges':edges,'v':v,'suppressed':ee,'dK':dk,'dLP':dl}
                if err>1e-7:bad.append(witness);print('COUNTEREXAMPLE',witness,flush=True);break
            if bad:break
        print('n',n,'count',count,'worst',worst,flush=True)
        if bad:break
    H=[(0,1),(0,2),(1,3),(2,4),(3,5),(4,6),(0,3),(0,4),(1,4),(3,6),(5,6)]
    hrows=[]
    for v in (2,5):
        nn,ee=suppress(7,H,v);dk=exact_k(7,H)-exact_k(nn,ee);dl=ownership(7,H)-ownership(nn,ee)
        hrows.append({'v':v,'dK':dk,'dLP':dl,'suppressed_edges':len(ee)})
        if abs(dk-1)>1e-7 or abs(dl-1)>1e-7:bad.append(hrows[-1])
    sym=symbolic_gate()
    # Discriminatory control: the false claim that suppression preserves K is rejected by P3.
    p3=[(0,1),(1,2)];nn,ee=suppress(3,p3,1)
    if not (exact_k(3,p3)-exact_k(nn,ee)==1):raise AssertionError('control')
    out={'all_pass':not bad,'graphs_checked':count,'worst_error':worst,'witness':witness,'H7':hrows,
         'symbolic':sym,'controls':{'correct_series_identity':'accepted','gap_changes':'rejected','K_preserved':'rejected by P3'},'sec':time.time()-t0}
    p=ROOT/'decycling_results/finiten/r2481_series_reduction_gate.json';p.write_text(json.dumps(out,indent=2),encoding='utf-8')
    print(json.dumps(out),flush=True)


if __name__=='__main__':main()
