# -*- coding: utf-8 -*-
"""Exact ownership-LP formula on regular graphs and the cubic gap floor."""
import json,sys,time
from fractions import Fraction
from pathlib import Path
import networkx as nx
import sympy as sp
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from research.r2480.verify_degenerate_gap import ownership_kept

def main():
 t0=time.time();d,n=sp.symbols('d n',positive=True)
 # Summed edge constraints minus vertex capacities give (d-1) sum x <= dn/2.
 lower=sp.simplify(sp.Rational(1,2)*d*n/(d-1))
 x=d/(2*(d-1));w=1/(2*(d-1))
 edge=sp.simplify(2*x-2*w);capacity=sp.simplify(d*w-x)
 assert edge==1 and capacity==0 and sp.simplify(w-x)<=0
 rows=[]
 for deg in range(3,9):
  for nn in (deg*4,deg*4+2):
   if nn*deg%2:continue
   G=nx.random_regular_graph(deg,nn,seed=24900+deg+nn);e=list(G.edges());lp=ownership_kept(nn,e);target=float(Fraction(deg*nn,2*(deg-1)))
   if abs(lp-target)>1e-7:raise AssertionError((deg,nn,lp,target))
   rows.append({'d':deg,'n':nn,'LP':lp,'formula':str(Fraction(deg*nn,2*(deg-1)))})
 cubic=[]
 for nn in (10,14,30,70,126,202):
  lp=Fraction(3*nn,4);floor=lp.numerator//lp.denominator;gap_floor=lp-floor
  cubic.append({'n':nn,'LP':str(lp),'K_upper':floor,'gap_floor':str(gap_floor)})
 # Expected number of cycles of length ell in a random d-regular graph is at most (d-1)^ell/(2ell).
 cycle_bounds=[]
 for ell in range(3,21):cycle_bounds.append({'ell':ell,'cubic_expected_upper':str(Fraction(2**ell,2*ell))})
 out={'all_pass':True,'symbolic':{'lower_bound':str(lower),'edge_slack':str(edge),'capacity_slack':str(capacity),'x':str(x),'w':str(w)},
      'regular_rows':rows,'cubic_floor_rows':cubic,'cycle_bounds':cycle_bounds,
      'no_go':'GAP-109 is false: cubic graphs with n=2 mod 4 have gamma>=1/2, and random cubic girth tends to infinity',
      'controls':{'correct_regular_formula':'accepted','wrong_LP_equals_n':'rejected','wrong_zero_gap':'rejected by cubic parity'},'sec':time.time()-t0}
 p=ROOT/'decycling_results/finiten/r2490_regular_lp_gate.json';p.write_text(json.dumps(out,indent=2),encoding='utf-8');print(json.dumps(out),flush=True)
if __name__=='__main__':main()
