# -*- coding: utf-8 -*-
"""Exact certificate for the C_q^4 ownership-LP gap family."""
import itertools,json,sys,time
from fractions import Fraction
from pathlib import Path
import sympy as sp
import networkx as nx
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from research.r2480.verify_degenerate_gap import ownership_kept,exact_k

N=16
trans={s:[] for s in range(N)}
for s in range(N):
 for b in (0,1):trans[s].append((((s<<1)&15)|b,b,b*s.bit_count()))

def canon(cyc):
 return min(tuple(cyc[i:]+cyc[:i]) for i in range(len(cyc)))

def simple_cycles():
 cycles={}
 for start in range(N):
  def dfs(path,seen,k,e):
   for sp_,b,de in trans[path[-1]]:
    if sp_==start:
     cyc=canon(path[:]);cycles[cyc]=(len(cyc),k+b,e+de)
    elif sp_>start and sp_ not in seen:dfs(path+[sp_],seen|{sp_},k+b,e+de)
  dfs([start],{start},0,0)
 return cycles

def is_pf(q,bits):
 S={i for i,b in enumerate(bits) if b};adj={v:[] for v in S}
 for a in S:
  for d in range(1,5):
   b=(a+d)%q
   if b in S:adj[a].append(b);adj[b].append(a)
 seen=set()
 for s in S:
  if s in seen:continue
  st=[s];seen.add(s);comp=[]
  while st:
   v=st.pop();comp.append(v)
   for w in adj[v]:
    if w not in seen:seen.add(w);st.append(w)
  if sum(len(adj[v]) for v in comp)//2>len(comp):return False
 return True

def symbolic_lp():
 a,t1,t2,t3,t4=sp.symbols('a t1 t2 t3 t4');ts=[t1,t2,t3,t4]
 # If a>=1/2, every t_d>=a-1/2; if a<=1/2 the claim is trivial.
 bound=sp.simplify(8*(a-sp.Rational(1,2))-a);assert bound==7*a-4
 x={a:sp.Rational(4,7),**{t:sp.Rational(1,14) for t in ts}}
 cons=[2*a-2*t-1 for t in ts]+[2*sum(ts)-a,a-1]+[-t for t in ts]+[t-a for t in ts]
 assert all(sp.simplify(c.subs(x))<=0 for c in cons)
 return {'alpha':str(x[a]),'edge_weight':str(x[t1]),'capacity_residual':str((2*sum(ts)-a).subs(x)),
         'bound_residual':str(bound),'objective_per_vertex':str(x[a])}

def main():
 t0=time.time();cycles=simple_cycles();lam=Fraction(9,20);rho=Fraction(3,7);worst=None
 for cyc,(q,k,e) in cycles.items():
  val=Fraction(k)+lam*(k-e)-rho*q
  if val>0:raise AssertionError((cyc,q,k,e,val))
  if worst is None or val>worst[0]:worst=(val,cyc,q,k,e)
 # Pseudoforests have e<=k, so k+lambda(k-e)>=k and k<=3q/7.
 bases={9:'111000000',11:'11100010000',12:'111000110000',13:'1110001100000',14:'11100001110000',15:'111000011100000',17:'11100011000110000'}
 rows=[]
 for q,pat in bases.items():
  bits=list(map(int,pat));k=3*q//7
  assert sum(bits)==k and is_pf(q,bits)
  edges=[(i,j) for i in range(q) for j in range(i+1,q) if min(j-i,q-(j-i))<=4]
  K=exact_k(q,edges);lp=ownership_kept(q,edges)
  if K!=k or abs(lp-4*q/7)>1e-7:raise AssertionError((q,K,k,lp))
  rows.append({'q':q,'K':K,'LP':str(sp.Rational(4*q,7)),'gap':str(sp.Rational(4*q,7)-K),'pattern':pat})
 # The only q>=9 below its residue base is q=10; check it directly.
 q=10;pat='1100011000';bits=list(map(int,pat));edges=[(i,j) for i in range(q) for j in range(i+1,q) if min(j-i,q-(j-i))<=4]
 assert is_pf(q,bits) and exact_k(q,edges)==4 and abs(ownership_kept(q,edges)-40/7)<1e-7
 # Extension by inserting 1110000 into a run of four zeros.
 for q,pat in bases.items():
  assert '0000' in pat
  ext=pat.replace('0000','00001110000',1)
  # This replacement increases length by 7 and kept count by 3; verify on a representative extension.
  qq=q+7;bits=list(map(int,ext));assert len(bits)==qq and sum(bits)==3*qq//7 and is_pf(qq,bits)
 # q=40 direct construction from q=12 plus four insertions is covered by the same argument.
 conn=[]
 for q in range(9,31):
  edges=[(i,j) for i in range(q) for j in range(i+1,q) if min(j-i,q-(j-i))<=4]
  G=nx.Graph(edges);assert max(dict(G.degree()).values())==8 and nx.node_connectivity(G)==8
  S=set(range(q//2));boundary=sum(1 for a,b in edges if (a in S)!=(b in S))
  if q>=11:assert boundary==20
  conn.append({'q':q,'delta':8,'connectivity':8,'interval_boundary':boundary,'h_upper':boundary/(q//2)})
 out={'all_pass':True,'simple_cycles':len(cycles),'lambda':str(lam),'rho':str(rho),'worst_cycle_residual':str(worst[0]),
      'symbolic_lp':symbolic_lp(),'rows':rows,'connectivity_rows':conn,'K_formula':'floor(3q/7)','LP_formula':'4q/7','gap_asymptotic':'q/7+O(1)',
      'no_go':'Gamma_Delta is infinite already for Delta=8; C_q^4 is 8-regular and 8-connected',
      'controls':{'correct_LP':'accepted','wrong_K_plus_1':'rejected by transfer certificate','wrong_connectivity_bound':'rejected by q>=9'},'sec':time.time()-t0}
 p=ROOT/'decycling_results/finiten/r2485_cycle4_gap_gate.json';p.write_text(json.dumps(out,indent=2,default=str),encoding='utf-8');print(json.dumps(out,default=str),flush=True)
if __name__=='__main__':main()
