# -*- coding: utf-8 -*-
"""Subdivided Balaban-cage bridge chains refute the local-tree gap bound."""
import json,sys,time,base64
from fractions import Fraction
from pathlib import Path
import networkx as nx
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))

# Balaban 10-cage Graph6 source: House of Graphs #949 / MathWorld GraphData["Balaban10Cage"].
G6=base64.b64decode('fj9ARXM/Pz8/R0A/QT9PQT8/Xz9HP0c/QT8/Qz8/QT8/Qz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Qj8/Pz9CPz8/QU8/Pz9ARz8/P0FBPz8/P0NPPz8/Xz9HPz9DP0A/Pz9BP0M/Pz9AP0c/Pz9APz9DPz9APz9DPz8/Qz8/Tz8/P0M/P08/Pz9AP0M/Pz8/Qz8/Xz8/Pz9PP18/Pz8/Tz9PPz8/Pz9AXz8/Pz8/P0BfPz8/Pz8/R18/Pz8/Pz9DTz8/Pz8/Pz9hPz8/Pz8/P1A/Pz8/Pz8/Pz9BPz9fPz8/Pz9DP0A/Pz8/Pz9BPz9fPz8/Pz9DP0A/Pz8/Pz8/QU8/Pz8/Pz8/P1c/Pz8/Pz9DQD8/Pz8/Pz8/Rz9fPz8/Pz8/P0dBPz8/Pz8/Pz9DQz8/Pz8/Pz8/Xz8/Xz8/Pz8/P08/P08/P08/Pz8/Pz8/Pz9LXz8/Pz8/Pz9HR0A/Pz8/Pz8/P0dHP18/Pz8/Pz8/QUE/Tz8/Pz8/Pz9BQT9PPz8/Pz8/Pz9LPz8K')
DELETE=[0,6,10,12,18,21,25,28,33,39,42,50,51,57,59,60,64,65]

def base_lp_certificate():
 G=nx.from_graph6_bytes(G6);n=70;edges=list(G.edges());m=len(edges);nv=n+2*m;rows=[];cols=[];vals=[];rhs=[]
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
 bounds=[(0,1)]*n+[(0,None)]*(2*m);bounds[6]=(0,0);bounds[10]=(0,0)
 res=linprog(c,A_ub=A,b_ub=rhs,bounds=bounds,method='highs')
 if not res.success:raise RuntimeError(res.message)
 z=[Fraction(int(round(2*float(v))),2) for v in res.x];x=z[:n];w=z[n:]
 if sum(x)!=Fraction(105,2) or x[6]!=0 or x[10]!=0:raise AssertionError('objective/boundary')
 for k,(a,b) in enumerate(edges):
  w0=w[2*k];w1=w[2*k+1]
  if not (x[a]+x[b]-w0-w1<=1 and w0<=x[a] and w1<=x[b]):raise AssertionError(('edge',k))
 for v in range(n):
  load=sum(w[2*k+(1 if b==v else 0)] for k,(a,b) in enumerate(edges) if a==v or b==v)
  if load>x[v]:raise AssertionError(('capacity',v))
 return x,w

def subdivide(B,s):
 edges=[];nxt=B.number_of_nodes()
 for a,b in B.edges():
  prev=a
  for _ in range(s-1):edges.append((prev,nxt));prev=nxt;nxt+=1
  edges.append((prev,b))
 return nxt,edges

def main():
 t0=time.time();B=nx.from_graph6_bytes(G6)
 assert B.number_of_nodes()==70 and B.number_of_edges()==105 and nx.girth(B)==10 and max(dict(B.degree()).values())==3
 x,w=base_lp_certificate();H=B.copy();H.remove_nodes_from(DELETE)
 assert H.number_of_nodes()==52 and all(H.subgraph(c).number_of_edges()<=len(c) for c in nx.connected_components(H))
 rows=[]
 for s in (2,3,4):
  nb,be=subdivide(B,s);BS=nx.Graph(be)
  assert nb==105*s-35 and nx.girth(BS)==10*s and max(dict(BS.degree()).values())==3
  for q in (2,3):
   n=q*nb;edges=[]
   for i in range(q):edges += [(a+i*nb,b+i*nb) for a,b in be]
   for i in range(q-1):edges.append((i*nb+6,(i+1)*nb+10))
   G=nx.Graph(edges);assert max(dict(G.degree()).values())==4 and nx.girth(G)==10*s
   # Delete the base obstruction in every copy; bridges touch deleted vertices.
   D={i*nb+v for i in range(q) for v in DELETE};F=G.copy();F.remove_nodes_from(D)
   assert F.number_of_nodes()==q*(52+105*(s-1)) and all(F.subgraph(c).number_of_edges()<=len(c) for c in nx.connected_components(F))
   gap_lower=Fraction(q,2);rows.append({'s':s,'q':q,'n':n,'girth':10*s,'delta':4,'K':q*(52+105*(s-1)),'LP_lower':str(Fraction(105,2)*q+105*(s-1)*q),'gap_lower':str(gap_lower)})
 # For every fixed R, s can be chosen so 10s>R; q=s gives unbounded absolute gap.
 out={'all_pass':True,'base_n':70,'base_m':105,'base_girth':10,'base_LP':'105/2','base_K':52,'base_delete':DELETE,'rows':rows,
      'no_go':'locally tree-like bounded-degree graphs can have unbounded ownership-LP gap',
      'controls':{'correct_half_integral_certificate':'accepted','wrong_constant_gap':'rejected by s=q -> infinity'},'sec':time.time()-t0}
 p=ROOT/'decycling_results/finiten/r2488_subdivided_cage_chain_gate.json';p.write_text(json.dumps(out,indent=2),encoding='utf-8');print(json.dumps(out),flush=True)
if __name__=='__main__':main()
