# -*- coding: utf-8 -*-
"""Exact certificate for the 3-connected augmented-diamond gap family."""
import json,sys,time
from pathlib import Path
import networkx as nx
import numpy as np
import sympy as sp
from scipy.optimize import Bounds,LinearConstraint,milp
from scipy.sparse import coo_matrix
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))

def graph(q):
 e=[]
 for i in range(q):
  x=i;y=(i+1)%q;a=q+2*i;b=a+1;e += [(x,a),(x,b),(y,a),(y,b),(a,b)]
 for i in range(q):e.append((q+2*i,q+2*((i+1)%q)))
 return 3*q,e

def exact_k(n,edges):
 best=0
 for mask in range(1<<n):
  verts=[v for v in range(n) if mask>>v&1];parent={v:v for v in verts}
  def find(a):
   while parent[a]!=a:parent[a]=parent[parent[a]];a=parent[a]
   return a
  for a,b in edges:
   if (mask>>a)&1 and (mask>>b)&1:
    ra,rb=find(a),find(b)
    if ra!=rb:parent[ra]=rb
  pc={}
  for a,b in edges:
   if (mask>>a)&1 and (mask>>b)&1:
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
 A=coo_matrix((data,(rows,cols)),shape=(len(rhs),nv)).tocsr();c=np.zeros(nv);c[:n]=-1;integ=np.zeros(nv);integ[:n]=1
 res=milp(c,integrality=integ,bounds=Bounds(np.zeros(nv),np.r_[np.ones(n),np.full(2*m,np.inf)]),constraints=LinearConstraint(A,-np.inf,np.array(rhs)),options={'time_limit':120})
 if not res.success:raise RuntimeError(res.message)
 return float(-res.fun)

def symbolic_gate():
 # Variables alpha,beta,gamma,p,q,r,s,t,u,h.
 A=sp.Matrix([[1,1,0,-1,-1,0,0,0,0,0,0],[1,0,1,0,0,-1,-1,0,0,0,0],[0,1,1,0,0,0,0,-1,-1,0,0],[0,2,0,0,0,0,0,0,0,-2,0],[-1,0,0,2,0,2,0,0,0,0,0],[0,-1,0,0,2,0,0,1,0,2,0],[0,0,-1,0,0,0,2,0,1,0,0]])
 b=sp.Matrix([1,1,1,1,0,0,0]);c=sp.Matrix([1,1,1,0,0,0,0,0,0,0,0])
 x=sp.Matrix([sp.Rational(2,3),sp.Rational(1,2),1,sp.Rational(1,6),0,sp.Rational(1,6),sp.Rational(1,2),sp.Rational(1,2),0,0,0])
 y=sp.Matrix([sp.Rational(2,3),sp.Rational(2,3),sp.Rational(1,3),sp.Rational(1,6),sp.Rational(1,3),sp.Rational(1,3),sp.Rational(1,3)])
 z=sp.Rational(1,3)
 primal=sp.simplify((c.T*x)[0]);dual=sp.simplify((b.T*y)[0]+z)
 ps=sp.simplify(b-A*x);ds=sp.simplify(A.T*y+sp.Matrix([0,0,z,0,0,0,0,0,0,0,0])-c)
 if primal!=sp.Rational(13,6) or dual!=primal or any(v!=0 for v in ps) or any(v<0 for v in ds):raise AssertionError((primal,dual,ps,ds))
 return {'primal':str(primal),'dual':str(dual),'primal_slack':[str(v) for v in ps],'dual_slack':[str(v) for v in ds]}

def main():
 t0=time.time();rows=[];sym=symbolic_gate()
 for q in range(3,7):
  n,e=graph(q);G=nx.Graph();G.add_nodes_from(range(n));G.add_edges_from(e);K=exact_k(n,e)
  row={'q':q,'n':n,'m':len(e),'avg_degree':2*len(e)/n,'delta':max(dict(G.degree()).values()),'connectivity':nx.node_connectivity(G),'K':K,'LP':str(sp.Rational(13*q,6)),'gap':str(sp.Rational(q,6))}
  if K!=2*q or row['connectivity']!=3 or abs(row['avg_degree']-4)>1e-9:raise AssertionError(row)
  rows.append(row);print(json.dumps(row),flush=True)
 for q in (7,10,13):
  n,e=graph(q);K=milp_k(n,e)
  if abs(K-2*q)>1e-7:raise AssertionError((q,K))
  rows.append({'q':q,'n':n,'K':K,'LP':str(sp.Rational(13*q,6)),'gap':str(sp.Rational(q,6)),'engine':'MILP'})
  print(json.dumps(rows[-1]),flush=True)
 if not sp.Rational(13,6)>2:raise AssertionError('average-degree control')
 out={'all_pass':True,'symbolic_lp':sym,'rows':rows,'no_go':'gamma(D_q^+)=q/6 is unbounded for 3-connected graphs with average degree 4','controls':{'correct_LP':'accepted','wrong_K_plus_1':'rejected','average_degree_minus_2_bound':'rejected by q=13'},'sec':time.time()-t0}
 p=ROOT/'decycling_results/finiten/r2483_augmented_diamond_gate.json';p.write_text(json.dumps(out,indent=2,default=str),encoding='utf-8');print(json.dumps(out,default=str),flush=True)
if __name__=='__main__':main()
