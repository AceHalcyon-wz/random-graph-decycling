# -*- coding: utf-8 -*-
"""Verify subadditivity of the ownership-LP gap under clique-sum gluing."""
import itertools,json,random,sys,time
from pathlib import Path
import sympy as sp
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from research.r2480.verify_degenerate_gap import ownership_kept,exact_k

def induced(n,edges,mask):
 verts=[v for v in range(n) if mask>>v&1];mp={v:i for i,v in enumerate(verts)}
 ee=[(mp[a],mp[b]) for a,b in edges if (mask>>a)&1 and (mask>>b)&1]
 return len(verts),ee

def main():
 t0=time.time();checks=0;graphs=0;worst=-1;witness=None;bad=[];strict=0
 for n in range(1,6):
  pairs=list(itertools.combinations(range(n),2));full=(1<<n)-1
  for em in range(1<<len(pairs)):
   edges=[pairs[i] for i in range(len(pairs)) if em>>i&1];graphs+=1;cache={}
   def met(mask):
    if mask not in cache:
     nn,ee=induced(n,edges,mask);lp=ownership_kept(nn,ee);K=exact_k(nn,ee);cache[mask]=(lp,K)
    return cache[mask]
   lp,K=met(full);gamma=lp-K
   for ass in itertools.product((1,2,3),repeat=n):
    m1=sum(1<<i for i,a in enumerate(ass) if a&1);m2=sum(1<<i for i,a in enumerate(ass) if a&2)
    if m1==0 or m2==0:continue
    if any((ass[a]==1 and ass[b]==2) or (ass[a]==2 and ass[b]==1) for a,b in edges):continue
    lp1,K1=met(m1);lp2,K2=met(m2);k=(m1&m2).bit_count();checks+=1
    if not (K1+K2-2*k<=K+1e-7<=K1+K2+1e-7):raise AssertionError(('K',n,edges,ass,K,K1,K2,k))
    if not (lp1+lp2-2*k-1e-7<=lp+1e-7<=lp1+lp2+k+1e-7):raise AssertionError(('LP',n,edges,ass,lp,lp1,lp2,k))
    rhs=gamma-(lp1-K1)-(lp2-K2)-3*k
    if rhs>worst:worst=rhs;witness={'n':n,'edges':edges,'assignment':ass,'gamma':gamma,'gamma1':lp1-K1,'gamma2':lp2-K2,'k':k}
    if rhs<-1e-7:strict+=1
    if rhs>1e-7:
     bad.append(witness);print('COUNTEREXAMPLE',witness,flush=True);break
   if bad:break
  print('n',n,'graphs',graphs,'checks',checks,'worst',worst,flush=True)
  if bad:break
 # Symbolic cancellation of the two intermediate bounds.
 if strict==0:raise AssertionError('reverse-inequality control not discriminatory')
 lp1,lp2,K1,K2,k=sp.symbols('lp1 lp2 K1 K2 k');res=sp.simplify((lp1+lp2+k)-(K1+K2-2*k)-((lp1-K1)+(lp2-K2)+3*k));assert res==0
 out={'all_pass':not bad,'graphs':graphs,'gluings':checks,'strict_controls':strict,'worst_slack':worst,'witness':witness,'symbolic_residual':int(res==0),
      'controls':{'correct_subadditivity':'accepted','wrong_superadditivity':'rejected by exhaustive search'},'sec':time.time()-t0}
 p=ROOT/'decycling_results/finiten/r2484_gluing_gap_gate.json';p.write_text(json.dumps(out,indent=2),encoding='utf-8');print(json.dumps(out),flush=True)
if __name__=='__main__':main()
