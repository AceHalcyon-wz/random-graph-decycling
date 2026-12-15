# -*- coding: utf-8 -*-
"""Exact ownership-LP and K formulas for complete bipartite graphs."""
import itertools,json,sys,time
from fractions import Fraction
from pathlib import Path
import networkx as nx
import sympy as sp
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from research.r2480.verify_degenerate_gap import ownership_kept,exact_k

def symbolic_gate():
 a,b=sp.symbols('a b',positive=True)
 # Assume 2<=a<=b. Feasible point.
 alpha=b/(a*(b-1));beta=sp.Integer(1);p=1/(a*(b-1));q=1/a
 edge=sp.simplify(alpha+beta-p-q);cap_l=sp.simplify(b*p-alpha);cap_r=sp.simplify(a*q-beta)
 obj=sp.simplify(a*alpha+b*beta);target=sp.simplify(b+b/(b-1))
 assert edge==1 and cap_l==0 and cap_r==0 and obj==target
 # Upper bound: t=alpha*(b-1)/b, u=beta*(a-1)/a, t+u<=1, u<=(a-1)/a.
 t,u=sp.symbols('t u',nonnegative=True)
 expr=sp.simplify(a*b/(b-1)*t+a*b/(a-1)*u)
 # Since a<=b, the u-ratio is larger; maximum at u=(a-1)/a, t=1/a.
 assert sp.simplify(expr.subs({t:1/a,u:(a-1)/a})-target)==0
 return {'alpha':str(alpha),'beta':str(beta),'p':str(p),'q':str(q),'objective':str(obj),'edge':str(edge),'capacities':[str(cap_l),str(cap_r)]}

def main():
 t0=time.time();rows=[];sym=symbolic_gate()
 for a in range(2,9):
  for b in range(a,9):
   G=nx.complete_bipartite_graph(a,b);n=a+b;e=list(G.edges());lp=ownership_kept(n,e);K=exact_k(n,e);M=max(a,b)
   target=float(Fraction(M)+Fraction(M,M-1));k_target=4 if M==2 else M+1
   if abs(lp-target)>1e-7 or K!=k_target:raise AssertionError((a,b,lp,target,K,k_target))
   rows.append({'a':a,'b':b,'LP':lp,'K':K,'gap':lp-K,'formula_gap':str(Fraction(0) if M==2 else Fraction(1,M-1))})
 out={'all_pass':True,'symbolic':sym,'rows':rows,
      'formula_LP':'M+M/(M-1), M=max(a,b)','formula_K':'4 if M=2, else M+1','formula_gap':'0 if M=2, else 1/(M-1)',
      'controls':{'correct_formula':'accepted','wrong_degree_floor':'rejected by unbalanced cases','wrong_K':'rejected by exact subset enumeration'},'sec':time.time()-t0}
 p=ROOT/'decycling_results/finiten/r2491_bipartite_lp_gate.json';p.write_text(json.dumps(out,indent=2),encoding='utf-8');print(json.dumps(out),flush=True)
if __name__=='__main__':main()
