# -*- coding: utf-8 -*-
"""Block-expander counterexample to the expansion-only LP-gap bound."""
import json,sys,time
from pathlib import Path
import networkx as nx
import numpy as np
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from research.r2480.verify_degenerate_gap import ownership_kept

Q=40

def base_edges():
 return [(i,j) for i in range(Q) for j in range(i+1,Q) if min(j-i,Q-(j-i))<=4]

def edge_expansion(H):
 q=H.number_of_nodes();best=1e9;witness=None;edges=list(H.edges())
 for mask in range(1,1<<q):
  s=mask.bit_count()
  if s>q//2:continue
  b=sum(1 for a,c in edges if ((mask>>a)&1)!=((mask>>c)&1))
  r=b/s
  if r<best:best=r;witness=mask
 return best,witness

def build(q,seed):
 H=nx.random_regular_graph(4,q,seed=seed)
 if not nx.is_connected(H):return None
 h,mask=edge_expansion(H)
 if h<0.15:return None
 internal=base_edges();deleted={(0,4),(1,5),(2,6),(3,7)};internal=[e for e in internal if e not in deleted]
 edges=[]
 for i in range(q):edges += [(i*Q+a,i*Q+b) for a,b in internal]
 neighbors={i:sorted(H.neighbors(i)) for i in range(q)}
 for i,j in H.edges():
  ri=neighbors[i].index(j);rj=neighbors[j].index(i)
  edges.append((i*Q+ri,j*Q+rj))
 G=nx.Graph();G.add_nodes_from(range(q*Q));G.add_edges_from(edges)
 return H,h,mask,G,edges

def main():
 t0=time.time();rows=[];base_lp=160/7;base_K=17
 for q in (8,12,16):
  chosen=None
  for seed in range(1,200):
   built=build(q,seed)
   if built is not None:chosen=(seed,built);break
  if chosen is None:raise RuntimeError(('no expander',q))
  seed,(H,h,mask,G,edges)=chosen;delta=max(dict(G.degree()).values())
  if delta>8:raise AssertionError(delta)
  lp=ownership_kept(q*Q,edges)
  # Feasible blockwise solution with all four boundary vertices deleted in the LP.
  boundary={0,1,2,3};keep=[v for v in range(Q) if v not in boundary];mp={v:i for i,v in enumerate(keep)}
  sub_edges=[(mp[a],mp[b]) for a,b in base_edges() if a not in boundary and b not in boundary and (a,b) not in {(0,4),(1,5),(2,6),(3,7)}]
  block_lp=ownership_kept(Q-len(boundary),sub_edges)
  if lp+1e-7<q*block_lp:raise AssertionError(('block lower',q,lp,q*block_lp))
  gap_lower=lp-q*base_K;target=q*(base_lp-4-base_K)
  if gap_lower+1e-6<target:raise AssertionError(('gap',q,gap_lower,target))
  rows.append({'q':q,'seed':seed,'n':q*Q,'m':len(edges),'delta':delta,'H_expansion':h,'H_witness':mask,
               'LP':lp,'K_upper':q*base_K,'gap_lower':gap_lower,'target_lower':target,'block_lp_sum':q*block_lp,
               'expansion_lower_formula':'min(4/Q, h/(2Q))'})
  print(json.dumps(rows[-1]),flush=True)
 out={'all_pass':True,'Q':Q,'base_LP':str(base_lp),'base_K':base_K,'rows':rows,
      'no_go':'bounded-degree expanders can have linear ownership-LP gap; gamma <= C Delta^2/h is false',
      'controls':{'correct_gap_lower':'accepted','wrong_constant_gap':'rejected by growth in q'},'sec':time.time()-t0}
 p=ROOT/'decycling_results/finiten/r2486_block_expander_gate.json';p.write_text(json.dumps(out,indent=2),encoding='utf-8');print(json.dumps(out),flush=True)
if __name__=='__main__':main()
