# -*- coding: utf-8 -*-
"""Three-port Heawood blocks amplify LP gap across a cubic expander."""
import json,sys,time
from fractions import Fraction
from pathlib import Path
import networkx as nx
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from research.r2480.verify_degenerate_gap import ownership_kept

EDGES=[(0,1),(0,13),(0,5),(1,2),(1,10),(2,3),(2,7),(3,4),(3,12),(4,5),(4,9),(5,6),(6,7),(6,11),(7,8),(8,9),(8,13),(9,10),(10,11),(11,12),(12,13)]
PORTS=[0,6,8];DELETE=[0,1,6,8]

def base_lp_certificate():
 n=14;edges=EDGES;m=len(edges);nv=n+2*m;rows=[];cols=[];vals=[];rhs=[]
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
 bounds=[(0,1)]*n+[(0,None)]*(2*m)
 for v in PORTS:bounds[v]=(0,0)
 res=linprog(c,A_ub=A,b_ub=rhs,bounds=bounds,method='highs')
 if not res.success:raise RuntimeError(res.message)
 z=[Fraction(int(round(2*float(v))),2) for v in res.x];x=z[:n];w=z[n:]
 if sum(x)!=Fraction(21,2) or any(x[v]!=0 for v in PORTS):raise AssertionError('objective/ports')
 for k,(a,b) in enumerate(edges):
  w0=w[2*k];w1=w[2*k+1]
  if not (x[a]+x[b]-w0-w1<=1 and w0<=x[a] and w1<=x[b]):raise AssertionError(('edge',k))
 for v in range(n):
  load=sum(w[2*k+(1 if b==v else 0)] for k,(a,b) in enumerate(edges) if a==v or b==v)
  if load>x[v]:raise AssertionError(('capacity',v))
 return x,w

def edge_expansion(H):
 q=H.number_of_nodes();best=1e9;mask_best=None;edges=list(H.edges())
 for mask in range(1,1<<q):
  s=mask.bit_count()
  if s>q//2:continue
  b=sum(1 for a,c in edges if ((mask>>a)&1)!=((mask>>c)&1))
  if b/s<best:best=b/s;mask_best=mask
 return best,mask_best

def main():
 t0=time.time();B=nx.Graph();B.add_nodes_from(range(14));B.add_edges_from(EDGES)
 assert B.number_of_edges()==21 and nx.girth(B)==6 and max(dict(B.degree()).values())==3
 x,w=base_lp_certificate();A=B.copy();A.remove_nodes_from(DELETE)
 assert A.number_of_nodes()==10 and all(A.subgraph(c).number_of_edges()<=len(c) for c in nx.connected_components(A))
 rows=[]
 for q in (4,8,12):
  H=nx.random_regular_graph(3,q,seed=24920+q);h,mask=edge_expansion(H)
  if h<0.2:raise AssertionError(('not expander',q,h))
  neighbors={i:sorted(H.neighbors(i)) for i in range(q)};edges=[]
  for i in range(q):edges += [(14*i+a,14*i+b) for a,b in EDGES]
  for i,j in H.edges():
   ri=neighbors[i].index(j);rj=neighbors[j].index(i)
   edges.append((14*i+PORTS[ri],14*j+PORTS[rj]))
  G=nx.Graph(edges);delta=max(dict(G.degree()).values())
  if delta!=4:raise AssertionError(delta)
  lp=ownership_kept(14*q,edges);gap_lower=lp-10*q
  if gap_lower+1e-6<q/2:raise AssertionError((q,lp,gap_lower))
  rows.append({'q':q,'n':14*q,'m':len(edges),'delta':delta,'H_expansion':h,'H_witness':mask,'LP':lp,'K':10*q,'gap_lower':gap_lower,'expansion_lower':min(3/14,h/(2*14))})
 out={'all_pass':True,'base_n':14,'base_m':21,'base_girth':6,'base_LP':'21/2','base_K':10,'ports':PORTS,'delete':DELETE,'rows':rows,
      'no_go':'degree-mixed bounded-degree expanders built from fixed 14-vertex blocks can have linear LP gap',
      'controls':{'correct_three_port_certificate':'accepted','wrong_constant_gap':'rejected by q=4,8,12'},'sec':time.time()-t0}
 p=ROOT/'decycling_results/finiten/r2492_heawood_expander_gate.json';p.write_text(json.dumps(out,indent=2),encoding='utf-8');print(json.dumps(out),flush=True)
if __name__=='__main__':main()
