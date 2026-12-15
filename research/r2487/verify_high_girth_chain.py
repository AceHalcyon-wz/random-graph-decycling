# -*- coding: utf-8 -*-
"""High-girth degree-four block chain with linear ownership-LP gap."""
import json,sys,time
from fractions import Fraction
from pathlib import Path
import networkx as nx
import numpy as np
from scipy.optimize import linprog,milp,Bounds,LinearConstraint
from scipy.sparse import coo_matrix
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from research.r2480.verify_degenerate_gap import ownership_kept

B_EDGES=[(0,23),(0,4),(0,18),(1,5),(1,11),(1,26),(2,7),(2,25),(2,15),(3,25),(3,17),(3,26),(4,14),(4,28),(5,7),(5,20),(6,8),(6,19),(6,9),(7,12),(8,18),(8,22),(9,13),(9,25),(10,12),(10,21),(10,28),(11,19),(11,22),(12,17),(13,16),(13,15),(14,16),(14,27),(15,29),(16,21),(17,20),(18,27),(19,24),(20,28),(21,24),(22,23),(23,26),(24,29),(27,29)]
BASE_DELETE=[3,7,8,9,21,23,27,28]

def solve_base():
 n=30;edges=B_EDGES;m=len(edges);nv=n+2*m;rows=[];cols=[];vals=[];rhs=[]
 for k,(a,b) in enumerate(edges):
  w0=n+2*k;w1=w0+1;r=len(rhs);rows += [r]*4;cols += [a,b,w0,w1];vals += [1,1,-1,-1];rhs.append(1)
  r=len(rhs);rows += [r,r];cols += [w0,a];vals += [1,-1];rhs.append(0)
  r=len(rhs);rows += [r,r];cols += [w1,b];vals += [1,-1];rhs.append(0)
 for v in range(n):
  r=len(rhs);rows.append(r);cols.append(v);vals.append(-1)
  for k,(a,b) in enumerate(edges):
   if a==v:rows.append(r);cols.append(n+2*k);vals.append(1)
   elif b==v:rows.append(r);cols.append(n+2*k+1);vals.append(1)
  rhs.append(0)
 A=coo_matrix((vals,(rows,cols)),shape=(len(rhs),nv)).tocsr();c=np.zeros(nv);c[:n]=-1
 bounds=[(0,1)]*n+[(0,None)]*(2*m);bounds[8]=(0,0);bounds[9]=(0,0)
 res=linprog(c,A_ub=A,b_ub=rhs,bounds=bounds,method='highs')
 if not res.success:raise RuntimeError(res.message)
 z=[Fraction(int(round(2*float(v))),2) for v in res.x];x=z[:n];w=z[n:]
 if sum(x)!=Fraction(45,2):raise AssertionError(sum(x))
 if Fraction(3*30,4)!=sum(x):raise AssertionError('cubic floor')
 for k,(a,b) in enumerate(edges):
  w0=w[2*k];w1=w[2*k+1]
  if not (x[a]+x[b]-w0-w1<=1 and w0<=x[a] and w1<=x[b]):raise AssertionError((k,a,b))
 for v in range(n):
  load=sum(w[2*k+(1 if b==v else 0)] for k,(a,b) in enumerate(edges) if a==v or b==v)
  if load>x[v]:raise AssertionError(('capacity',v,load,x[v]))
 return x,w

def exact_k(n,edges):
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
 res=milp(c,integrality=np.ones(nv),bounds=Bounds(np.zeros(nv),np.r_[np.ones(n),np.full(2*m,np.inf)]),constraints=LinearConstraint(A,-np.inf,np.array(rhs)))
 if not res.success:raise RuntimeError(res.message)
 return float(-res.fun)

def main():
 t0=time.time();B=nx.Graph();B.add_nodes_from(range(30));B.add_edges_from(B_EDGES)
 assert B.number_of_edges()==45 and max(dict(B.degree()).values())==3 and nx.girth(B)==5
 x,w=solve_base();rows=[]
 for q in (2,3,4):
  n=30*q;edges=[]
  for i in range(q):
   off=30*i;edges += [(a+off,b+off) for a,b in B_EDGES]
  for i in range(q-1):edges.append((30*i+8,30*(i+1)+9))
  G=nx.Graph(edges);lp=ownership_kept(n,edges);K=exact_k(n,edges);gap=lp-K
  deleted={30*i+v for i in range(q) for v in BASE_DELETE};F=G.copy();F.remove_nodes_from(deleted)
  if not nx.is_forest(F) or F.number_of_nodes()!=22*q:raise AssertionError(('forest certificate',q))
  if max(dict(G.degree()).values())!=4 or nx.girth(G)!=5 or gap+1e-6<q/2:raise AssertionError((q,lp,K,gap))
  rows.append({'q':q,'n':n,'m':len(edges),'delta':4,'girth':5,'LP':lp,'K':K,'gap':gap,'gap_lower':q/2})
  print(json.dumps(rows[-1]),flush=True)
 out={'all_pass':True,'base_edges':B_EDGES,'base_delete':BASE_DELETE,'base_x':[str(v) for v in x],'base_objective':'45/2','rows':rows,
      'no_go':'maximum degree 4 and girth 5 do not bound the ownership-LP gap',
      'controls':{'correct_half_integral_certificate':'accepted','wrong_constant_gap':'rejected by q=2,3,4'},'sec':time.time()-t0}
 p=ROOT/'decycling_results/finiten/r2487_high_girth_chain_gate.json';p.write_text(json.dumps(out,indent=2),encoding='utf-8');print(json.dumps(out),flush=True)
if __name__=='__main__':main()
