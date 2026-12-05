# -*- coding: utf-8 -*-
import json, os, sys
import sympy as sp
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE,'..','r2331'))
import A_sum_general as AG
MULTS=AG.build_mults(2, shared=False)
val=AG.coefficient((2,), [(0,1)], 2, MULTS)
syms=list(sp.symbols('m0_0 m0_1 m0_2 m1_0 m1_1 m1_2'))+[AG.tv]
cf=[int(x) for x in sp.Poly(val,*syms).coeffs()]
rep={'n_terms':len(cf),'min':min(cf),'n_neg':sum(1 for x in cf if x<0)}
json.dump(rep, open(os.path.join(HERE,'path1_a2.json'),'w'), ensure_ascii=False, indent=1)
print(rep)
