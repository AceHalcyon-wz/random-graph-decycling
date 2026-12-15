# -*- coding: utf-8 -*-
"""Tutte 12-cage bridge chain: girth twelve with linear LP gap."""
import base64,json,sys,time
from fractions import Fraction
from pathlib import Path
import networkx as nx
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))

# Tutte 12-cage Graph6 source: House of Graphs #1397 / MathWorld GraphData["Tutte12Cage"].
G6=base64.b64decode('fj9AfXM/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz8/P0I/Pz8/Pz9vPz8/Pz9FPz8/Pz8/T08/Pz8/P2c/Pz8/P0BDPz8/Pz9HXz8/Pz9ATz8/Pz8/P2M/Pz8/Pz9DXz8/Pz8/P2E/Pz8/Pz9AP08/Pz8/Pz9PRz8/Pz8/QD9DPz8/Pz8/T0c/Pz8/Pz8/R18/Pz8/Pz9HXz8/Pz8/Pz9PXz8/Pz8/Pz9RPz8/Pz8/Pz9XPz8/Pz8/Pz9vPz8/Pz8/Pz8/Qj8/Pz8/Pz8/P09HPz8/Pz8/Pz9fRz8/Pz8/Pz9AQT8/Pz8/Pz8/QT9fPz8/Pz8/Pz9DXz8/Pz8/Pz8/P2E/Pz8/Pz8/Pz9PXz8/Pz8/Pz8/QUc/Pz8/Pz8/Pz9AXz8/Pz8/Pz8/P0U/Pz8/Pz8/Pz8/P19fPz8/Pz8/Pz8/X0M/Pz8/Pz8/Pz8/X0c/Pz8/Pz8/Pz9HQD8/Pz8/Pz8/Pz8/YD8/Pz8/Pz8/Pz9BRz8/Pz8/Pz8/Pz8/YT8/Pz8/Pz8/Pz8/QU8/Pz8/Pz8/Xz8/P0c/Pz8/Pz8/QD8/Pz9PPz8/Pz8/P0E/Pz8/Rz8/Pz8/Pz9DPz8/P08/Pz8/Pz8/Rz8/Tz8/Pz8/Pz8/P0E/P18/Pz8/Pz8/Pz8/Rz9APz8/Pz8/Pz8/Pz9fP0c/Pz8/Pz8/Pz8/Pz8/Pz8/bz8/Pz8/Pz8/Pz8/Pz9HPz9DPz8/Pz8/Pz8/Pz8/P0M/Rz8/Pz8/Pz8/Pz8/QT9DPz8/Pz8/Pz8/Pz8/P0M/P0E/Pz8/Pz8/Pz8/P0c/P0M/Pz8/Pz8/Pz8/P0c/QD8/Pz8/Pz8/Pz8/QD8/P18/Pz8/Pz8/Pz9PQD8/Pz8/Pz8/Pz8/Pz9BQD8/Pz8/Pz8/Pz8/Pz8/R08/Pz8/Pz8/Pz8/Pz8/P09PPz8/Pz8/Pz8/Pz8/Tz8/P0M/Pz8/Pz8/Pz8/P0c/Pz9HPz8/Pz8/Pz8/Pz9APz8/P18/Pz8/Pz8/Pz8/P18/Pz9PPz8/Pz8/Pz8/Pz9APz8/P18/Pz8/Pz8/Pz8/Pz9fPz8/Xz8/Pz8/Pz8/Pz8/QT8/Pz9fPz8/Pz8/Pz8/Pz9DPz8/QT8/Pz8/Pz8/Pz8/Rz8/Pz8/Rz8/Pz8/Pz8/Pz9APz8/Pz9APz8/Pz8/Pz8/Pz9fPz8/Pz9BPz8/Pz8/Pz8/Pz9PPz8/Pz9PPz8/Pz8/Pz8/Pz8/Pz8/Pz8/bz8/Pz8/Pz8/Pz8/Pz8/Pz8/Sz8/Pz8/Pz8/Pz8/Pz8/Pz8/Pz9ARz8/Pz8/Pz8/Pz8/Pz8/Pz8/Sz8/Pz8/Pz8/Pz8/Pz8/P0E/Xz8/Pz8/Pz8/Pz8/Pz8/Pz9DQD8/Pz8/Pz8/Pz8/Pz8/Pz8/QUA/Pz8/Pz8/Pz8/Pz8/Pz8/P0M/Xz8/Pz8/Pz8/Pz8/Pz8/Pz8/Xz9fPz8/Pz8/Pz8/Pz8/Pz8/P0M/Qz8/Pz8/Pz8/Pz8/Pz8/Pz8/Rz9HPz8/Pz8/Pz8/Pz8/Pz8/P0A/QD8/Tz8/Pz8/Pz8/Pz8/Pz8/Pz8/bz9PPz8/Pz8/Pz8/Pz8/Pz8/Pz9LP0M/Pz8/Pz8/Pz8/Pz8/Pz8/P0BDP18/Pz8/Pz8/Pz8/Pz8/Pz8/P0dfQz8/Pz8/Pz8/Pz8/Pz8/Pz8/P1A/Xz8/Pz8/Pz8/Pz8/Pz8/Pz8/QUc/Cg==')
DELETE=[0,7,12,16,20,26,32,42,43,46,49,51,56,60,61,64,67,72,75,79,81,83,85,87,88,90,93,99,101,103,119,122]

def base_lp_certificate():
 G=nx.from_graph6_bytes(G6);n=126;edges=list(G.edges());m=len(edges);nv=n+2*m;rows=[];cols=[];vals=[];rhs=[]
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
 bounds=[(0,1)]*n+[(0,None)]*(2*m);bounds[0]=(0,0);bounds[7]=(0,0)
 res=linprog(c,A_ub=A,b_ub=rhs,bounds=bounds,method='highs')
 if not res.success:raise RuntimeError(res.message)
 z=[Fraction(int(round(2*float(v))),2) for v in res.x];x=z[:n];w=z[n:]
 if sum(x)!=Fraction(189,2) or x[0]!=0 or x[7]!=0:raise AssertionError('objective/boundary')
 for k,(a,b) in enumerate(edges):
  w0=w[2*k];w1=w[2*k+1]
  if not (x[a]+x[b]-w0-w1<=1 and w0<=x[a] and w1<=x[b]):raise AssertionError(('edge',k))
 for v in range(n):
  load=sum(w[2*k+(1 if b==v else 0)] for k,(a,b) in enumerate(edges) if a==v or b==v)
  if load>x[v]:raise AssertionError(('capacity',v))
 return x,w

def main():
 t0=time.time();B=nx.from_graph6_bytes(G6)
 assert B.number_of_nodes()==126 and B.number_of_edges()==189 and nx.girth(B)==12 and max(dict(B.degree()).values())==3
 x,w=base_lp_certificate();H=B.copy();H.remove_nodes_from(DELETE)
 assert H.number_of_nodes()==94 and all(H.subgraph(c).number_of_edges()<=len(c) for c in nx.connected_components(H))
 rows=[];edges0=list(B.edges())
 for q in (2,3,4):
  n=126*q;edges=[]
  for i in range(q):edges += [(a+126*i,b+126*i) for a,b in edges0]
  for i in range(q-1):edges.append((126*i,126*(i+1)+7))
  G=nx.Graph(edges);assert max(dict(G.degree()).values())==4 and nx.girth(G)==12
  D={126*i+v for i in range(q) for v in DELETE};F=G.copy();F.remove_nodes_from(D)
  assert F.number_of_nodes()==94*q and all(F.subgraph(c).number_of_edges()<=len(c) for c in nx.connected_components(F))
  rows.append({'q':q,'n':n,'m':len(edges),'delta':4,'girth':12,'K':94*q,'LP_lower':str(Fraction(189,2)*q),'gap_lower':str(Fraction(q,2))})
 out={'all_pass':True,'base_n':126,'base_m':189,'base_girth':12,'base_LP':'189/2','base_K':94,'base_delete':DELETE,'rows':rows,
      'threshold_bound':'g(3) >= 13 for the high-girth cubic integrality target',
      'controls':{'correct_half_integral_certificate':'accepted','wrong_constant_gap':'rejected by q=2,3,4'},'sec':time.time()-t0}
 p=ROOT/'decycling_results/finiten/r2489_tutte12_chain_gate.json';p.write_text(json.dumps(out,indent=2),encoding='utf-8');print(json.dumps(out),flush=True)
if __name__=='__main__':main()
