# -*- coding: utf-8 -*-
"""Diagnose which class polynomial disagrees between the brute engine and the
factor model on a mismatching instance."""
import sympy as sp
from base_edge_verify import (t, star, add, build_F, factor_of_bundle,
                              forest_classes, make_graph, contract_h,
                              tc_from_classes, model_ch_value)

pv = (1, 1, 0)
qv = (1, 2, 1)
facs = {'b01': 1, 'b12': 1, 'b02': 2, 'stars': []}
mfacs = [factor_of_bundle(0, facs['b01']), factor_of_bundle(1, facs['b12']),
         factor_of_bundle(2, facs['b02'])]

# model families: F + mu + nu and F + lambda
mu, nu = star(pv), star(qv)
lam = star(tuple(pv[i]+qv[i] for i in range(3)))
fam0 = build_F(mfacs + [mu, nu])
fam1 = build_F(mfacs + [lam])


def five(fam):
    G0, a0, b0, c0, w0, s0 = fam
    return [G0, a0, b0, c0, sp.expand(w0+s0)]


def show(name, model, brute):
    print(name)
    for lab, m, b in zip('nabce', model, brute):
        m = sp.expand(m)
        b = sp.expand(b.as_expr() if hasattr(b, 'as_expr') else b)
        d = sp.expand(m-b)
        print('  ', lab, 'model=', m, 'brute=', b, 'diff=', d)


e0 = make_graph(pv, qv, facs, False)
e1 = contract_h(make_graph(pv, qv, facs, True))
print('edges H-h', e0)
print('edges H/h', e1)
show('H-h', five(fam0), forest_classes(e0))
show('H/h', five(fam1), forest_classes(e1))

# also T_c(H) via brute and via T_0 + t C_h + t^2 T_1 of model
eH = make_graph(pv, qv, facs, True)
tcH = tc_from_classes(forest_classes(eH))
tc0 = tc_from_classes(forest_classes(e0))
tc1 = tc_from_classes(forest_classes(e1))
ch_model = model_ch_value(pv, qv, mfacs).as_expr()
print('T_c(H) brute =', tcH)
print('T_0 brute =', tc0)
print('T_1 brute =', tc1)
print('C_h model =', sp.expand(ch_model))
print('T_0 + t*Ch_model + t^2*T_1(brute) =',
      sp.expand(tc0 + t*ch_model + t**2*tc1))
print('difference =', sp.expand(tcH - (tc0 + t*ch_model + t**2*tc1)))
